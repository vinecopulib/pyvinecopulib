"""Compare ``rule.py`` with a direct evaluation of the definitions."""

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from boot import boot

boot()
import numpy as np
import rule
import torch

import pyvinecopulib as pv
from pyvinecopulib.torch import _bicop_fit_tll as fit

FAMILIES = (
  (pv.BicopFamily.indep, 0, []),
  (pv.BicopFamily.gaussian, 0, [[0.5]]),
  (pv.BicopFamily.gaussian, 0, [[0.95]]),
  (pv.BicopFamily.clayton, 90, [[5.0]]),
  (pv.BicopFamily.frank, 0, [[20.0]]),
  (pv.BicopFamily.student, 0, [[0.0], [2.0]]),
  (pv.BicopFamily.joe, 0, [[20.0]]),
)


def direct(z, u, rho, both_discrete):
  """The definitions, term by term, for one pair."""
  n = len(z)
  s = (z[:, 0] + z[:, 1]) / math.sqrt(2 * (1 + rho))
  d = (z[:, 0] - z[:, 1]) / math.sqrt(2 * (1 - rho))
  noise = 1 / n
  if not both_discrete:
    squared = ((u[:, None] - u[None]) ** 2).sum(-1)
    noise = np.exp(-squared / (2 * np.finfo(float).eps)).sum() / n**2
  terms = np.zeros(101)
  for j in range(-10, 11):
    for k in range(-10, 11):
      q = j * j + k * k
      if q <= 100:
        phi = np.exp(1j * (j * s + k * d)).mean()
        terms[q] += q**2 * (abs(phi) ** 2 - 2 * noise)
  curvature = max(0.0, np.cumsum(terms).max()) / (2 * math.pi)
  return 1.15 * n ** (-1 / 3) * max(1.0, curvature) ** (-1 / 3)


def sample(kind, n):
  """One sample per family, stacked."""
  out = []
  for i, (family, rotation, parameters) in enumerate(FAMILIES):
    par = np.array(parameters) if parameters else np.zeros((0, 0))
    u = pv.Bicop(family, rotation, par).sample(n, seeds=[i + 1])
    if kind == "bootstrap":
      u = u[np.random.default_rng(i).integers(0, n, n)]
    if kind in ("one discrete", "both discrete"):
      u[:, 0] = (np.floor(u[:, 0] * 4) + 0.5) / 4
    if kind == "both discrete":
      u[:, 1] = (np.floor(u[:, 1] * 3) + 0.5) / 3
    out.append(u)
  return torch.as_tensor(np.stack(out))


device = sys.argv[1]
for kind in ("plain", "bootstrap", "one discrete", "both discrete"):
  both = kind == "both discrete"
  worst = 0.0
  for n in (2, 3, 8, 50, 255, 256, 257, 1100):
    u = sample(kind, n)
    z = fit._qnorm(fit._to_pseudo_obs(u, None, None)).contiguous()
    rho = fit._pearson_cor(z).nan_to_num(0.0).clamp(-0.95, 0.95)
    lanes = torch.full((len(u),), both, device=device)
    h2 = rule.bandwidth(z.to(device), u.to(device), rho.to(device), lanes)
    expected = torch.tensor(
      [
        direct(a.numpy(), b.numpy(), float(r), both)
        for a, b, r in zip(z, u, rho, strict=True)
      ],
      dtype=torch.float64,
    )
    worst = max(worst, float((h2.cpu() / expected - 1.0).abs().max()))
  print(f"{device}, {kind}: relative error at most {worst:.0e}")
