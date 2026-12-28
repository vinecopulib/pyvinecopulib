"""Pure-PyTorch port of the C++ ``TllBicop::fit`` for the ``constant`` method.

Mirrors the algorithm in ``lib/vinecopulib/.../bicop/implementation/tll.ipp``
end-to-end so :meth:`TorchTllBicop.from_data` produces an ``(m, m)`` density
grid that matches the C++ ``pv.Bicop.from_data`` output to machine
precision after :meth:`InterpolationGrid2D.normalize_margins`.

Four pieces:

* :func:`_to_pseudo_obs` — empirical CDF ``rank/(n+1)``, ranked the way
  ``TllBicop::fit`` ranks, through the compiled function where ties or
  near-ties make that differ from ranking by value.
* :func:`_pairwise_mcor` — alternating conditional expectations (ACE) for the
  maximal correlation, with :func:`_smooth` as its smoother and
  :func:`_ace_settled` as its stopping rule.
* :func:`_kernel_sum` — the local-constant density estimate. The Gaussian
  kernel factorizes over the two axes of the grid, so the ``m * m`` sums over
  the sample are one matrix product instead of ``m * m * n`` kernels.
* :func:`fit_tll_constant` — the entry point, returning the unnormalized
  ``(m, m)`` values grid.

Only the ``constant`` method is supported here; the ``linear`` and
``quadratic`` variants need more elaborate per-grid-point bookkeeping
(see C++ ``TllBicop::fit_local_likelihood`` and ``calculate_infl``).
"""

from __future__ import annotations

import functools
import math
import os
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from typing import cast

import numpy as np
import torch
import torch.nn.functional as F
from torch import Tensor

from ._bicop_interp import InterpolationGrid2D

# --------------------------------------------------------------------------- #
# Helpers                                                                      #
# --------------------------------------------------------------------------- #


def _qnorm(p: Tensor) -> Tensor:
  """Inverse standard normal CDF; matches C++ ``tools_stats::qnorm``."""
  return cast("Tensor", torch.special.ndtri(p))


@functools.lru_cache(maxsize=8)
def _tie_key_order(n: int, device: torch.device) -> Tensor:
  """Each column's observations in the order its ties are broken in.

  ``pair_soft_pseudo_obs`` orders a tie by a key fixed per observation and
  column, so the order depends on ``n`` alone and is read off the compiled
  function once: in a column of ties, each observation's rank is its key's.

  Parameters
  ----------
  n : int
      Observations per column.
  device : torch.device
      Where to hold the order.

  Returns
  -------
  Tensor, shape (2, n), dtype int64
      Per column of a pair in its own order, the observations by key.
  """
  from ..pyvinecopulib_ext import _pair_soft_pseudo_obs

  ranks = np.rint(_pair_soft_pseudo_obs(np.zeros((n, 2)), 0.0) * (n + 1))
  order = np.argsort(ranks, axis=0, kind="stable").T
  return torch.as_tensor(np.ascontiguousarray(order), device=device)


def _to_pseudo_obs(
  u: Tensor,
  discrete_data: Tensor | None = None,
  discrete_lanes: Sequence[int] | None = None,
) -> Tensor:
  """The pseudo-observations ``TllBicop::fit`` selects its bandwidth from.

  ``tools_stats::pair_soft_pseudo_obs``, per lane: ties ordered by a fixed key
  per observation, and on a discrete lane values within rounding of each
  other ranked partly by key, so that the ranks move continuously with the
  data. A continuous lane is ranked by value and key on its own device, which
  is the same thing exactly; a discrete one with near-ties is ranked on the
  host by the compiled function itself, so that the two lanes rank alike.

  Parameters
  ----------
  u : Tensor, shape (n, 2) or (P, n, 2), dtype float
      The pairs' values.
  discrete_data : Tensor, shape (n, 4) or (P, n, 4), dtype float, optional
      ``[u1, u2, u1^-, u2^-]`` alongside ``u``, where any lane is discrete.
  discrete_lanes : sequence of int, optional
      The discrete lanes of a stack; ``None`` means every lane when
      ``discrete_data`` is given.

  Returns
  -------
  Tensor
      ``u``'s shape, ``rank / (n + 1)``.
  """
  from ..pyvinecopulib_ext import _SOFT_RANK_SCALE

  n = u.shape[-2]
  pairs = u.reshape(-1, n, 2)
  lanes = pairs.shape[0]
  discrete = torch.zeros(lanes, dtype=torch.bool, device=u.device)
  wide = None if discrete_data is None else discrete_data.reshape(-1, n, 4)
  if wide is not None:
    discrete[
      slice(None) if discrete_lanes is None else list(discrete_lanes)
    ] = True
  # One row per (lane, column), ranked by value and its ties by key. The keys
  # belong to the columns of the pair in its own order, so a lane that order
  # swaps reads them the other way round.
  swapped = _swaps_pair(pairs)
  if wide is not None:
    swapped = torch.where(discrete, _swaps_pair(wide), swapped)
  column = torch.stack([swapped, ~swapped], dim=-1).long().reshape(-1)
  by_key = _tie_key_order(n, u.device)[column]
  lines = pairs.movedim(-1, -2).reshape(-1, n)
  order = by_key.gather(
    -1, lines.gather(-1, by_key).argsort(dim=-1, stable=True)
  )
  # The compiled function's division, then the lane's own dtype. The divisor
  # is a tensor because CUDA divides by a Python scalar as a multiply by its
  # reciprocal, which is an ulp off at some ranks.
  position = torch.arange(1, n + 1, device=u.device, dtype=torch.float64)
  psobs = torch.empty_like(lines).scatter_(
    -1,
    order,
    (position / torch.full_like(position, n + 1)).to(u.dtype).expand_as(lines),
  )
  psobs = psobs.reshape(lanes, 2, n).movedim(-2, -1)
  if wide is None:
    return psobs.reshape(u.shape)

  srt = lines.gather(-1, order)
  close = srt[:, 1:] - srt[:, :-1] <= 9.0 * _SOFT_RANK_SCALE
  near = close.reshape(lanes, 2, -1).any(dim=(-1, -2)) & discrete
  host = torch.nonzero(near).flatten()
  if host.numel() > 0:
    from ..core.extend import to_numpy
    from ..pyvinecopulib_ext import _pair_soft_pseudo_obs

    out = psobs.clone()
    for k in host.tolist():
      data = to_numpy(wide[k], dtype=np.float64)
      soft = _pair_soft_pseudo_obs(data, _SOFT_RANK_SCALE)
      out[k] = torch.as_tensor(soft, dtype=u.dtype, device=u.device)
    psobs = out
  return psobs.reshape(u.shape)


def _swaps_pair(data: Tensor) -> Tensor:
  """``tools_stats::swaps_pair`` for each pair: whether its own order swaps it.

  The first row whose two values differ decides, by which of them is smaller;
  in the four-column layout of a discrete pair, a row whose values agree
  decides by its left limits instead. A pair whose columns agree throughout
  keeps its order.

  Parameters
  ----------
  data : Tensor, shape (..., n, 2) or (..., n, 4), dtype float
      One pair per leading index.

  Returns
  -------
  Tensor, shape (...), dtype bool
      Whether each pair is swapped.
  """
  differ = data[..., 0] != data[..., 1]
  verdict = data[..., 1] < data[..., 0]
  if data.shape[-1] == 4:
    verdict = torch.where(differ, verdict, data[..., 3] < data[..., 2])
    differ = differ | (data[..., 2] != data[..., 3])
  # `argmax` returns the first of the deciding rows
  first = differ.to(torch.uint8).argmax(dim=-1, keepdim=True)
  return (differ & verdict).gather(-1, first).squeeze(-1)


#: Rounds :func:`_pairwise_mcor` takes at most, as ``tools_stats::ace``, and
#: how many of them between two looks at the host. A look waits for the device,
#: which costs more than a round over the sample sizes a vine is fitted at.
_ACE_ROUNDS: int = 100
_ACE_ROUNDS_PER_LOOK: int = 4


def _smooth(v: Tensor, wl: int) -> Tensor:
  """Centered moving sums of half-window ``wl``, flat at either end.

  ``tools_stats::win`` up to its constant factor, which :func:`_normalize`
  removes: the first and last ``wl`` entries repeat the nearest one whose
  window lies inside the data.

  Parameters
  ----------
  v : Tensor, shape (P, n), dtype float
      Centered scores, so that differencing prefix sums loses little.
  wl : int
      Half-window, with ``2 * wl < n``.

  Returns
  -------
  Tensor, shape (P, n)
      The smoothed scores.
  """
  prefix = F.pad(v.cumsum(-1), (1, 0))
  inner = prefix[:, 2 * wl + 1 :] - prefix[:, : -2 * wl - 1]
  return F.pad(inner, (wl, wl), mode="replicate")


def _normalize(v: Tensor) -> Tensor:
  """``v`` centered and of unit length per row; next to nothing if constant."""
  n = v.shape[-1]
  v = v - v.mean(-1, keepdim=True)
  # `floor` is about what rounding leaves of a constant in moving sums of a
  # score of unit length, and too small to matter beside anything else
  floor = n**3 * torch.finfo(v.dtype).eps ** 2
  return v * ((v * v).sum(-1, keepdim=True) + floor).rsqrt()


def _ace_round(
  phi: Tensor, first: Tensor, second: Tensor, wl: int
) -> tuple[Tensor, Tensor]:
  """One round of ACE: each variable's score is the smoothed other one.

  Parameters
  ----------
  phi : Tensor, shape (P, n), dtype float
      The first variable's score, in that variable's order.
  first, second : Tensor, shape (P, n), dtype int
      For each observation in the order of the variable named, its position in
      the order of the other.
  wl : int
      Smoothing half-window.

  Returns
  -------
  phi : Tensor, shape (P, n)
      The first variable's new score.
  mcor : Tensor, shape (P,)
      Its correlation with the second variable's.
  """
  other = _normalize(_smooth(phi.gather(-1, second), wl)).gather(-1, first)
  phi = _normalize(_smooth(other, wl))
  return phi, (other * phi).sum(-1)


def _ace_settled(before: Tensor, after: Tensor) -> Tensor:
  """Whether a round moved ``mcor`` by no more than rounding does.

  The tolerance of ``tools_stats::ace``, 2e-15 on ``2 * (1 - mcor)``, at the
  working precision.
  """
  return (after - before).abs() <= 4 * torch.finfo(after.dtype).eps


_AceRound = Callable[[Tensor, Tensor, Tensor, int], "tuple[Tensor, Tensor]"]

#: The compiled :func:`_ace_round`, built on first use. Compiling costs seconds
#: of Inductor, so it is not paid by a process that never asks for it.
_COMPILED_ACE_ROUND: _AceRound | None = None


def _compiled_ace_round() -> _AceRound:
  """:func:`_ace_round` fused into a few kernels, compiled once per process.

  ``dynamic=True`` because a vine hands the round one lane count per tree
  level -- nineteen of them at ``d = 20``. Specializing on each would exceed
  ``torch._dynamo.config.cache_size_limit`` (8 by default) and silently drop
  the widest levels back to eager, and raising that limit from inside a
  library would reach every other compiled function in the process.

  Returns
  -------
  callable
      The compiled round, with :func:`_ace_round`'s signature.
  """
  global _COMPILED_ACE_ROUND  # noqa: PLW0603
  if _COMPILED_ACE_ROUND is None:
    _COMPILED_ACE_ROUND = torch.compile(_ace_round, dynamic=True)
  return _COMPILED_ACE_ROUND


def _pairwise_mcor(x: Tensor, *, compile_step: bool = False) -> Tensor:
  """Maximal correlation of each pair, by alternating conditional expectations.

  ``tools_stats::pairwise_mcor`` for unweighted data. Its inner loop always
  ends on a repeat of its first pass, so a round here is one pass per
  variable, and the correlation it stops on is the one it returns.

  Every pair's answer is the correlation at the round where its own search
  settles, so which pairs it is batched with does not change it on cpu. Pairs
  that have settled leave the batch at the next look at the host. The closer a
  pair is to independence, the more rounds it takes.

  Parameters
  ----------
  x : Tensor, shape (P, n, 2), dtype float
      The pairs. Their order matters only through the ranks.
  compile_step : bool, default=False
      Fuse each round with ``torch.compile``.

  Returns
  -------
  Tensor, shape (P,), dtype float
      The correlations; 0 for a sample too small for a smoothing window, or
      where the smoothed scores are constant.
  """
  lanes, n = x.shape[:2]
  wl = math.ceil(n / 5.0)
  out = torch.zeros(lanes, dtype=x.dtype)
  if n <= 2 * wl:
    return out.to(x.device)
  # ACE starts from one variable, so the pair's own order decides which
  x = torch.where(_swaps_pair(x)[:, None, None], x.flip(-1), x)
  order = x.mT.argsort(dim=-1, stable=True)
  at = torch.arange(n, device=x.device)
  rank = torch.empty_like(order).scatter_(-1, order, at.expand_as(order))
  first, second = rank.flip(1).gather(-1, order).unbind(1)
  phi = _normalize(at.to(x.dtype).expand(lanes, n))

  step = _compiled_ace_round() if compile_step else _ace_round
  work = torch.arange(lanes)
  last = torch.full((1, lanes), math.nan, dtype=x.dtype)
  for _ in range(_ACE_ROUNDS // _ACE_ROUNDS_PER_LOOK):
    trace = []
    for _ in range(_ACE_ROUNDS_PER_LOOK):
      phi, mcor = step(phi, first, second, wl)
      trace.append(mcor)
    seen = torch.cat([last, torch.stack(trace).cpu()])
    settled = _ace_settled(seen[:-1], seen[1:])
    live = ~settled.any(0)
    stop = settled.to(torch.uint8).argmax(0).where(~live, len(trace) - 1)
    out[work] = seen[1:].gather(0, stop[None])[0]
    if not live.any():
      break
    if not live.all():
      keep = live.nonzero().squeeze(-1)
      work, seen = work[keep], seen[:, keep]
      keep = keep.to(x.device)
      phi, first, second = phi[keep], first[keep], second[keep]
    last = seen[-1:]
  return out.to(x.device)


def _pearson_cor(x: Tensor) -> Tensor:
  """Pearson correlation of the two columns of ``x: (..., n, 2)``.

  Returns one value per leading lane, so a 0-D tensor for a single pair.
  """
  x0 = x[..., 0] - x[..., 0].mean(-1, keepdim=True)
  x1 = x[..., 1] - x[..., 1].mean(-1, keepdim=True)
  return (x0 * x1).sum(-1) / ((x0**2).sum(-1).sqrt() * (x1**2).sum(-1).sqrt())


def _select_bandwidth_constant(
  z: Tensor, *, compile_step: bool = False
) -> tuple[Tensor, Tensor]:
  """Bandwidth of the constant-method local-likelihood KDE.

  Mirrors ``TllBicop::select_bandwidth`` for ``method == "constant"``, whose
  matrix is ``h2 * [[1, rho], [rho, 1]]``.

  Staying on device is what matches C++ at ``mcor == 0``, where
  ``std::pow(std::fabs(cor / mcor), 0.5 * mcor)`` is ``pow(inf, 0.0)`` --
  ``1.0`` by IEEE, where a host-float division raises instead. The division
  must stay unguarded: a ``clamp_min`` would diverge from upstream rather
  than agree with it.

  Parameters
  ----------
  z : Tensor, shape (P, n, 2), dtype float
      The pairs' ranks on the normal scale.
  compile_step : bool, default=False
      As ``fit_tll_constant``'s ``compile_fit``.

  Returns
  -------
  tuple of Tensor, each of shape (P,)
      ``h2`` and ``rho``.
  """
  # a single observation has no correlation
  rho = _pearson_cor(z).nan_to_num(0.0).clamp(-0.95, 0.95)
  mcor = _pairwise_mcor(z, compile_step=compile_step)
  scale = (rho / mcor).abs() ** (0.5 * mcor)
  return scale * math.pow(z.shape[-2], -1.0 / 3.0), rho


#: Peak the kernel factors in :func:`_kernel_sum` aim to stay under; the
#: sample is split to hold it, which changes only the order of a sum.
_KDE_MEM_BUDGET_BYTES: int = 64 * 1024 * 1024

#: Observations per matrix product in :func:`_kernel_sum`. A GPU multiplies a
#: batch of short factors several times faster than one tall pair of them.
_KDE_SEGMENT: int = 1024


def _node_blocks(nodes: Sequence[float], curvature: float, limit: float) -> int:
  """The fewest equal blocks of nodes whose kernel factors stay finite.

  Parameters
  ----------
  nodes : sequence of float
      The grid nodes along one axis, increasing.
  curvature : float
      ``(1 + |rho|) / (h2 * (1 - rho**2))``.
  limit : float
      Largest exponent allowed: over a block of half-width ``w``, the factors
      and their product reach ``exp(curvature * w**2)``.

  Returns
  -------
  int
      Between 1 and ``len(nodes)``. The latter puts a node at every center,
      where the factors cannot exceed one.
  """
  m = len(nodes)
  for k in range(1, m):
    q = -(-m // k)
    w = max(nodes[min(i + q, m) - 1] - nodes[i] for i in range(0, m, q)) / 2
    if curvature * w**2 <= limit:
      return k
  return m


def _kernel_sum(nodes: Tensor, z: Tensor, h2: Tensor, rho: Tensor) -> Tensor:
  """The local-constant density estimate over the standard normal one.

  Mirrors ``TllBicop::fit_local_likelihood`` for ``method == "constant"``, at
  every pair of ``nodes``. For an observation ``v`` and nodes ``e`` and ``f``
  along the two axes, all whitened and relative to a center, the kernel is::

      exp(-|v - e - f|^2 / 2) = exp(-|v|^2 / 4 + v.e)
                                * exp(-|v|^2 / 4 + v.f) * exp(-|e + f|^2 / 2)

  so its sum over the observations is a product of two matrices with one row
  per observation and one column per node of an axis. The first two factors
  grow with the distance to the center, so each axis is split into as few
  blocks of nodes, each with its own center, as keep them finite. Pairs that
  need the same number of blocks are evaluated together.

  Parameters
  ----------
  nodes : Tensor, shape (m,), dtype float
      The grid on the normal scale, shared by both axes.
  z : Tensor, shape (P, n, 2), dtype float
      The samples on the normal scale.
  h2, rho : Tensor, shape (P,), dtype float
      The bandwidths, as ``_select_bandwidth_constant`` returns them.

  Returns
  -------
  Tensor, shape (P, m, m), dtype float
      The estimates, the first argument along the rows.
  """
  m = nodes.shape[0]
  curvature = (1.0 + rho.abs()) / (h2 * (1.0 - rho**2))
  host = torch.cat([nodes, curvature]).tolist()
  # the slack below the overflow threshold is for the sum over the sample
  limit = 0.85 * math.log(torch.finfo(z.dtype).max)
  groups: dict[int, list[int]] = {}
  for lane, c in enumerate(host[m:]):
    groups.setdefault(_node_blocks(host[:m], c, limit), []).append(lane)
  out = z.new_empty((z.shape[0], m, m))
  for k, lanes in groups.items():
    at = torch.tensor(lanes, device=z.device)
    out[at] = _block_kernel_sum(nodes, z[at], h2[at], rho[at], k)
  return out


def _block_kernel_sum(
  nodes: Tensor, z: Tensor, h2: Tensor, rho: Tensor, k: int
) -> Tensor:
  """:func:`_kernel_sum` with each axis in ``k`` blocks of nodes."""
  p, n = z.shape[:2]
  m = nodes.shape[0]
  q = -(-m // k)
  # the last block repeats the last node where `k` does not divide `m`
  tiles = nodes[torch.arange(k * q, device=z.device).clamp(max=m - 1)]
  tiles = tiles.view(k, q)
  center = 0.5 * (tiles[:, 0] + tiles[:, -1])
  offset = tiles - center[:, None]
  # the inverse Cholesky factor [[ia, 0], [ib, ic]] of the bandwidth matrix
  ia = h2.rsqrt().view(p, 1, 1, 1)
  ic = ia * (1.0 - rho**2).rsqrt().view(p, 1, 1, 1)
  ib = -rho.view(p, 1, 1, 1) * ic

  # axes: pair, block of the first axis, block of the second, observation, node
  total = z.new_zeros((p, k, k, q, q))
  chunk = _KDE_MEM_BUDGET_BYTES // (6 * p * k * k * q * z.element_size())
  chunk = max(chunk - chunk % _KDE_SEGMENT, min(chunk, _KDE_SEGMENT), 1)
  for part in z.split(chunk, dim=1):
    d0 = part[:, None, None, :, 0] - center.view(k, 1, 1)
    d1 = part[:, None, None, :, 1] - center.view(k, 1)
    v0 = ia * d0
    v1 = ib * d0 + ic * d1
    r = (-0.25 * (v0**2 + v1**2)).unsqueeze(-1)
    slope0 = (ia * v0 + ib * v1).unsqueeze(-1)
    slope1 = (ic * v1).unsqueeze(-1)
    left = torch.addcmul(r, slope0, offset.view(k, 1, 1, q)).exp()
    right = torch.addcmul(r, slope1, offset.view(k, 1, q)).exp()
    full = part.shape[1] // _KDE_SEGMENT
    cut = full * _KDE_SEGMENT
    a, b = (
      t[..., :cut, :].unflatten(-2, (full, _KDE_SEGMENT)) for t in (left, right)
    )
    total += (a.mT @ b).sum(-3) + left[..., cut:, :].mT @ right[..., cut:, :]

  out = total.permute(0, 1, 3, 2, 4).reshape(p, k * q, k * q)[:, :m, :m]
  ia, ib, ic = (t.view(p, 1, 1) for t in (ia, ib, ic))
  e = offset.reshape(-1)[:m]
  # the kernel's third factor, and the normal density divided out
  log_scale = 0.5 * (
    nodes[:, None] ** 2
    + nodes**2
    - (ia * e[:, None]) ** 2
    - (ib * e[:, None] + ic * e) ** 2
  )
  return out * log_scale.exp() * (ia * ic / n)


# --------------------------------------------------------------------------- #
# Public entry point                                                           #
# --------------------------------------------------------------------------- #


def _latent_z(
  data: Tensor, h2: Tensor, z: Tensor, lanes: Sequence[int] | None
) -> Tensor:
  """``z`` with each discrete lane's sample replaced by its latent one.

  Reuses the compiled draw, as structure selection reuses ``wdm``: it is a
  stochastic iterative reconstruction over a spatial index, and reproducing it
  in torch would put the torch<->C++ grid parity at the mercy of a
  reimplementation rather than of the same code. Being compiled, it has no
  pair axis, so a stack draws one lane at a time -- on a thread pool, since the
  binding releases the GIL and each draw is seeded, so the result does not
  depend on the pool.

  Parameters
  ----------
  data : Tensor, shape (P, n, 4), dtype float
      ``[u1, u2, u1^-, u2^-]``, one block per lane.
  h2 : Tensor, shape (P,), dtype float
      The bandwidths selected from the jittered ranks.
  z : Tensor, shape (P, n, 2), dtype float
      The ranks on the normal scale.
  lanes : sequence of int, or None
      The discrete lanes; ``None`` means every lane.

  Returns
  -------
  Tensor, shape (P, n, 2)
      ``z``, discrete lanes replaced.
  """
  from ..core.extend import to_numpy
  from ..pyvinecopulib_ext import find_latent_sample

  idx = list(range(data.shape[0])) if lanes is None else list(lanes)
  host = to_numpy(data[idx])
  widths = h2[idx].tolist()

  def draw(i: int) -> np.ndarray:
    return find_latent_sample(host[i], math.sqrt(widths[i]))

  workers = min(len(idx), os.cpu_count() or 1)
  with ThreadPoolExecutor(max_workers=workers) as pool:
    latents = np.stack(list(pool.map(draw, range(len(idx)))))
  at = torch.tensor(idx, device=z.device)
  latent = torch.as_tensor(latents, dtype=z.dtype, device=z.device)
  return z.index_copy(0, at, _qnorm(latent))


def fit_tll_constant(
  u: Tensor,
  grid_size: int = 30,
  mult: float = 1.0,
  grid_type: str = "normal",
  discrete_data: Tensor | None = None,
  compile_fit: bool = False,
  discrete_lanes: Sequence[int] | None = None,
) -> tuple[Tensor, Tensor]:
  """Fit a TLL pair-copula via local-constant kernel density estimation.

  Pure-PyTorch port of ``TllBicop::fit`` for ``method == "constant"``.

  Args:
    u: ``(n, 2)`` pseudo-observations in ``(0, 1)``, or ``(P, n, 2)`` to fit
      ``P`` pairs together -- they share the grid, the window length and the
      eval points.
    grid_size: number of grid points per axis (default 30; matches C++).
    mult: bandwidth multiplier passed through to ``select_bandwidth``;
      the C++ default is 1.
    discrete_data: the ``(n, 4)`` layout ``[u1, u2, u1^-, u2^-]`` of a discrete
      or mixed edge, or ``(P, n, 4)`` alongside a stacked ``u``. When given,
      the fit runs on the *latent* sample recovered from it rather than on the
      ranks, which is what ``TllBicop::fit`` does: the bandwidth is selected
      from the jittered ranks and only then is the latent sample drawn, with
      its square root as the draw's own.
    discrete_lanes: which lanes of a stacked ``u`` are discrete, so that only
      those draw a latent sample; ``None`` means every lane.
    compile_fit: fuse the bandwidth search's per-pass body with
      ``torch.compile``. Off by default: the first call compiles for seconds,
      which only a caller fitting many pairs in one process earns back. See
      ``FitControlsTorchBicop.compile_fit``.
    grid_type: either ``"normal"`` (default, matches C++ — grid_points are
      ``pnorm(linspace(-3.25, 3.25, m))``) or ``"linear"`` (grid_points
      are uniformly spaced on ``[Phi(-3.25), 1-Phi(-3.25)]``, with the
      InterpolationGrid2D constructor forcing the endpoints to exactly
      0 / 1). The linear option matches the z-range of the normal grid so
      bandwidth selection is unaffected; only the *storage* grid changes,
      enabling O(1) cell-finding at eval time.

  Returns:
    A ``(grid_points, values)`` pair. ``values`` is the unnormalized
    ``(m, m)`` density; callers should pass it through
    ``InterpolationGrid2D(grid_points, values, norm_maxiter=2000,
    is_linear=(grid_type == "linear"))`` to match the C++
    ``Bicop.parameters`` output to machine precision for ``"normal"``.

    ``u`` may carry a leading pair axis, ``(P, n, 2)``, in which case
    ``values`` is ``(P, m, m)`` and the P pairs are fitted together: they
    share the grid, the window length and the eval points, and the bandwidth
    search advances every lane at once, each settling at its own round.
    ``grid_points`` is shared, so it is returned once.
  """
  if u.ndim not in (2, 3) or u.shape[-1] != 2:
    raise ValueError(
      f"u must have shape (n, 2) or (P, n, 2); got {tuple(u.shape)}"
    )
  if grid_size < 2:
    raise ValueError(f"grid_size must be >= 2; got {grid_size}")
  if mult <= 0:
    raise ValueError(f"mult must be > 0; got {mult}")
  dtype, device = u.dtype, u.device
  shape = u.shape[:-2]
  u = u.reshape(-1, *u.shape[-2:])

  # Each pair is fitted in its own order and its grid transposed back, as
  # ``TllBicop::fit`` does, so a pair and its flip are the same fit: the
  # estimate's arithmetic is not symmetric in its two arguments, and a vine's
  # later trees amplify a difference in its last bits.
  if discrete_data is None:
    swapped = _swaps_pair(u)[:, None, None]
  else:
    discrete_data = discrete_data.reshape(-1, u.shape[1], 4)
    swapped = _swaps_pair(discrete_data)[:, None, None]
    discrete_data = torch.where(
      swapped, discrete_data[..., [1, 0, 3, 2]], discrete_data
    )
  u = torch.where(swapped, u.flip(-1), u)

  # Pseudo-observations + qnorm to z-space.
  # On a discrete edge these ranks only select the bandwidth; see
  # ``discrete_data``. Contiguous, because the bandwidth search reduces along
  # the sample and a strided column sums in another order: the same ranks
  # would select another bandwidth by how their tensor was laid out.
  z_data = _qnorm(_to_pseudo_obs(u, discrete_data, discrete_lanes)).contiguous()

  h2, rho = _select_bandwidth_constant(z_data, compile_step=compile_fit)
  h2 = h2 * mult

  if discrete_data is not None:
    z_data = _latent_z(discrete_data, h2, z_data, discrete_lanes)

  # Storage and KDE-eval grids come from the centralized factory on
  # InterpolationGrid2D so any future grid type lives in one place.
  # For "normal" the two coincide and match C++; for "linear" the KDE
  # eval grid is uniform-then-clamped so qnorm stays finite while the
  # storage grid is the unclipped linspace(0, 1, m) — the resulting
  # densities at u=0/1 are stored at z=±3.25 (same trick as C++).
  grid_points = InterpolationGrid2D.make_grid_points(
    grid_type, grid_size, dtype=dtype, device=device
  )
  kde_points = InterpolationGrid2D.make_kde_eval_points(
    grid_type, grid_size, dtype=dtype, device=device
  )
  values = _kernel_sum(_qnorm(kde_points), z_data, h2, rho)
  # contiguous, since `where` keeps a transposed operand's layout and the
  # normalization reduces along the grid's lines
  values = torch.where(swapped, values.mT, values).contiguous()
  values = values.reshape(*shape, grid_size, grid_size)

  # The canonical TorchTllBicop builds an InterpolationGrid2D from
  # (grid_points, values) with norm_maxiter=2000 — that's what matches C++
  # to machine precision. The grid_points returned here are the
  # un-forced ones used for the fit positions; InterpolationGrid2D's
  # constructor will clamp the endpoints to 0/1 internally.
  return grid_points, values
