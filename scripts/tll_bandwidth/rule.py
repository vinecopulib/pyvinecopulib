"""The bandwidth rule of vinecopulib#816, for a batch of pairs."""

import math

import torch
from torch import Tensor

#: Largest frequency, and the squared length up to which frequencies count.
MAX_FREQ = 10
#: Distance at which two rows count as repeats of each other.
SOFT_SCALE = math.sqrt(torch.finfo(torch.float64).eps)
#: Rows per matrix product, and the memory the waves aim to stay under.
SEGMENT = 256
BUDGET_BYTES = 64 * 1024 * 1024
#: Shifts of the sorted rows compared before each look at the host.
SHIFTS_PER_LOOK = 4


def _partial_sums(dtype: torch.dtype, device: torch.device) -> Tensor:
  """Weights ``(121, 101)`` from the powers to the sums up to each length."""
  j = torch.arange(MAX_FREQ + 1)
  length = (j[:, None] ** 2 + j**2).flatten()
  # a frequency stands for itself and its negative
  count = torch.where(j > 0, 2.0, 1.0).double()
  weight = (count[:, None] * count).flatten() * length.double() ** 2
  keep = length <= MAX_FREQ**2
  table = torch.zeros(len(length), MAX_FREQ**2 + 1, dtype=torch.float64)
  table[torch.arange(len(length))[keep], length[keep]] = weight[keep]
  return table.cumsum(1).to(dtype=dtype, device=device)


def waves(t: Tensor) -> Tensor:
  """``cos(k t)`` for k = 0, ..., 10, then ``sin(k t)``, in a last axis."""
  power = torch.polar(torch.ones_like(t), t)[..., None]
  out = torch.cat([torch.ones_like(power), power], -1)
  while out.shape[-1] <= MAX_FREQ:
    power = power * power
    more = out[..., : MAX_FREQ + 1 - out.shape[-1]]
    out = torch.cat([out, power * more], -1)
  return torch.cat([out.real, out.imag], -1)


def relative_curvature(z: Tensor, rho: Tensor, noise: Tensor) -> Tensor:
  """``tools_stats::relative_curvature`` of normal scores ``(P, n, 2)``."""
  lanes, n = z.shape[:2]
  total = z.sum(-1) / (2.0 * (1.0 + rho)).sqrt()[:, None]
  diff = (z[..., 0] - z[..., 1]) / (2.0 * (1.0 - rho)).sqrt()[:, None]
  k = MAX_FREQ + 1
  # both variables' waves, and as much again while they are computed
  segment_bytes = lanes * SEGMENT * 4 * k * z.element_size() * 3
  step = max(1, BUDGET_BYTES // segment_bytes) * SEGMENT
  phi = z.new_zeros(lanes, 2 * k, 2 * k)
  for a, b in zip(total.split(step, 1), diff.split(step, 1), strict=True):
    left, right = waves(a), waves(b)
    pad = (0, 0, 0, -a.shape[1] % SEGMENT)
    left = torch.nn.functional.pad(left, pad)
    right = torch.nn.functional.pad(right, pad)
    left = left.reshape(lanes, -1, SEGMENT, 2 * k)
    right = right.reshape(lanes, -1, SEGMENT, 2 * k)
    phi += (left.mT @ right).sum(1)
  power = (phi / n) ** 2
  power = power.unflatten(2, (2, k)).sum(2).unflatten(1, (2, k)).sum(1)
  excess = (power - 2.0 * noise[:, None, None]).flatten(1)
  sums = excess @ _partial_sums(z.dtype, z.device)
  return sums.amax(1).clamp_min(0.0) / (2.0 * math.pi)


def sampling_noise(u: Tensor, both_discrete: Tensor | None = None) -> Tensor:
  """The sum of the squared weights, where repeated rows count as one.

  Sorted by a combination of the two variables, rows that repeat each other
  are neighbors, also where one variable has few distinct values. The loop
  ends at the first shift that leaves no two rows within reach.
  """
  lanes, n = u.shape[:2]
  slope = 0.6180339887498949
  key, order = (u[..., 0] + slope * u[..., 1]).sort(-1)
  rows = u.gather(1, order[..., None].expand(-1, -1, 2)) / SOFT_SCALE
  reach = 9.0 * math.sqrt(1.0 + slope**2) * SOFT_SCALE
  repeats = u.new_zeros(lanes)
  for start in range(1, n, SHIFTS_PER_LOOK):
    for s in range(start, min(start + SHIFTS_PER_LOOK, n)):
      near = key[:, s:] - key[:, :-s] <= reach
      distance = ((rows[:, s:] - rows[:, :-s]) ** 2).sum(-1)
      kernel = torch.exp(-0.5 * distance)
      repeats += torch.where(near, kernel, 0.0).sum(-1)
    if not near.any():
      break
  noise = (n + 2.0 * repeats) / n**2
  if both_discrete is None:
    return noise
  # ties are natural there
  return torch.where(both_discrete, 1.0 / n, noise)


def bandwidth(
  z: Tensor, u: Tensor, rho: Tensor, both_discrete: Tensor | None = None
) -> Tensor:
  """``h2`` of each pair, whose matrix is ``h2 * [[1, rho], [rho, 1]]``.

  ``z`` are the normal scores of the ranks, ``u`` the observations as recorded
  (the midpoint of the atom for a discrete variable), both ``(P, n, 2)``.
  """
  noise = sampling_noise(u, both_discrete)
  curvature = relative_curvature(z, rho, noise)
  scale = 1.15 * z.shape[1] ** (-1.0 / 3.0)
  return scale * curvature.clamp_min(1.0) ** (-1.0 / 3.0)
