"""Tests for the optional ``pyvinecopulib.torch`` submodule.

Skipped when PyTorch isn't installed. Compares the torch ``TorchTllBicop``
against the C++ ``pv.Bicop`` (TLL family) for ``pdf`` / ``cdf`` / ``hfunc``
on the same fitted interpolation grid and verifies ``hinv`` round-trips.
"""

from __future__ import annotations

from fractions import Fraction
from typing import cast

import numpy as np
import pytest

import pyvinecopulib as pv

torch = pytest.importorskip("torch")

from pyvinecopulib.torch import FitControlsTorchBicop, TorchTllBicop

from .conftest import eval_grid, fit_tll_bicop

_TLL_CONTROLS = pv.FitControlsBicop(family_set=[pv.families.tll], num_threads=1)


@pytest.mark.parametrize("op", ["pdf", "cdf", "hfunc1", "hfunc2"])
def test_evaluation_matches_pvbicop(op: str) -> None:
  """Each member reproduces the compiled `Bicop` it was lifted from.

  Parametrized over the op rather than written out per member: the four bodies
  differed in one identifier, and the pdf and cdf versions measured 0.991
  textual similarity.

  Pinned to `cache_integrals=False`: this is parity with the C++ on-the-fly
  integration math at 1e-10. The default reconstructs the same integral in
  closed form from prefix tables, so it agrees to summation-order noise rather
  than trading accuracy, and `test_cached_*_smoke` below covers it.
  """
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.6]]))
  cop_tll = fit_tll_bicop(cop.sample(2000, seeds=[1, 2, 3]))
  bc = TorchTllBicop.from_bicop(cop_tll, cache_integrals=False)
  u_eval = eval_grid(500, seed=11)

  np.testing.assert_allclose(
    getattr(bc, op)(torch.from_numpy(u_eval)).numpy(),
    getattr(cop_tll, op)(u_eval),
    atol=1e-10,
    rtol=1e-10,
  )


def test_hinv_roundtrip() -> None:
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.7]]))
  u_fit = cop.sample(2000, seeds=[4, 5, 6])
  cop_tll = fit_tll_bicop(u_fit)

  # Pin cache=False: the closed-form inversion is the exact inverse of the
  # on-the-fly h-function, so the round-trip holds to machine precision. The
  # cached path inverts the same quadratic but reads `hfunc1` off the prefix
  # tables, so it round-trips to summation-order noise rather than exactly.
  bc = TorchTllBicop.from_bicop(cop_tll, cache_integrals=False)
  u_eval = eval_grid(400, seed=21)
  u_t = torch.from_numpy(u_eval)

  u2 = bc.hinv1(u_t).unsqueeze(-1)
  back = bc.hfunc1(torch.cat([u_t[:, 0:1], u2], dim=-1)).numpy()
  np.testing.assert_allclose(back, u_eval[:, 1], atol=1e-12, rtol=1e-12)

  u1 = bc.hinv2(u_t).unsqueeze(-1)
  back = bc.hfunc2(torch.cat([u1, u_t[:, 1:2]], dim=-1)).numpy()
  np.testing.assert_allclose(back, u_eval[:, 0], atol=1e-12, rtol=1e-12)


def test_hinv_closed_form_matches_cpp() -> None:
  """The no-cache torch h-inverse ports the C++ closed-form conditional
  quantile (vinecopulib#691), so torch and C++ agree to machine precision
  on the same fitted grid."""
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.7]]))
  u_fit = cop.sample(2000, seeds=[4, 5, 6])
  cop_tll = fit_tll_bicop(u_fit)

  bc = TorchTllBicop.from_bicop(cop_tll, cache_integrals=False)
  u_eval = eval_grid(400, seed=22)
  u_t = torch.from_numpy(u_eval)

  np.testing.assert_allclose(
    bc.hinv1(u_t).numpy(), cop_tll.hinv1(u_eval), atol=1e-12, rtol=1e-12
  )
  np.testing.assert_allclose(
    bc.hinv2(u_t).numpy(), cop_tll.hinv2(u_eval), atol=1e-12, rtol=1e-12
  )


def test_inverse_integrate_1d() -> None:
  """Unit test of the closed-form conditional quantile on the grid itself:
  exact inverse of ``integrate_1d``, NaN propagation, shape validation."""
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.5]]))
  u_fit = cop.sample(1500, seeds=[7, 8, 9])
  grid = TorchTllBicop.from_bicop(
    fit_tll_bicop(u_fit), cache_integrals=False
  ).interp_grid

  u_eval = eval_grid(300, seed=23)
  u_t = torch.from_numpy(u_eval)
  for cond_var in (1, 2):
    x = grid.inverse_integrate_1d(u_t, cond_var)
    assert ((x >= 0) & (x <= 1)).all()
    if cond_var == 1:
      u_back = torch.stack([u_t[:, 0], x], dim=-1)
      p = u_eval[:, 1]
    else:
      u_back = torch.stack([x, u_t[:, 1]], dim=-1)
      p = u_eval[:, 0]
    np.testing.assert_allclose(
      grid.integrate_1d(u_back, cond_var).numpy(), p, atol=1e-12, rtol=1e-12
    )

  # NaN rows return NaN (mirroring the C++ binaryExpr_or_nan wrapper).
  u_nan = u_t.clone()
  u_nan[0, 0] = torch.nan
  u_nan[1, 1] = torch.nan
  out = grid.inverse_integrate_1d(u_nan, 1)
  assert out[:2].isnan().all() and out[2:].isfinite().all()

  with pytest.raises(ValueError, match="shape"):
    grid.inverse_integrate_1d(u_t[:, 0], 1)


def test_from_bicop_rejects_rotated() -> None:
  """TLL pair-copulas in pyvinecopulib always have rotation=0; the
  TorchTllBicop wrapper enforces this at construction."""

  class _FakeCop:
    family = fit_tll_bicop(eval_grid(100, seed=0)).family
    rotation = 90
    parameters = np.eye(2)

  with pytest.raises(ValueError, match="rotation"):
    TorchTllBicop.from_bicop(_FakeCop())


# --------------------------------------------------------------------------- #
# TorchTllBicop.from_data — pure-torch TLL fit                                    #
# --------------------------------------------------------------------------- #


def _with_ties(u: np.ndarray) -> np.ndarray:
  """Round the normal scores to halves and re-rank, averaging over ties.

  What a continuous column with few distinct values looks like on the copula
  scale: a dozen or so tied blocks per column, and no declared atom.
  """
  z = np.round(2 * torch.special.ndtri(torch.from_numpy(u)).numpy()) / 2
  return pv.to_pseudo_obs(z, ties_method="average")


@pytest.mark.parametrize("ties", [False, True])
@pytest.mark.parametrize("n", [500, 2000])
@pytest.mark.parametrize("rho", [0.3, 0.6, 0.9])
def test_from_data_matches_cpp(n: int, rho: float, ties: bool) -> None:
  """The pure-torch TLL constant fit produces the same density grid as
  ``pv.Bicop.from_data`` to machine precision after the standard
  margin normalization in :class:`InterpolationGrid2D`.

  With ties too: ``TllBicop::fit`` breaks them at random from a fixed seed, and
  breaking them by row order instead lines up the tied blocks of the two
  columns, which moves the grid far beyond any tolerance.
  """
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[rho]]))
  u_np = cop.sample(n, seeds=[1, 2, 3])
  if ties:
    u_np = _with_ties(u_np)
  cop_cpp = pv.Bicop.from_data(
    u_np,
    controls=pv.FitControlsBicop(family_set=[pv.families.tll], num_threads=1),
  )
  bc_torch = TorchTllBicop.from_data(u_np)
  np.testing.assert_allclose(
    bc_torch.interp_grid.values.numpy(),
    cop_cpp.parameters,
    atol=1e-11,
    rtol=1e-11,
  )


def test_from_data_evaluates_consistently() -> None:
  """Fit on data, evaluate pdf/cdf/hfunc/hinv — sanity checks: finite,
  in-range, hinv round-trips. Doesn't pin to a reference; the
  matches-vs-cpp test covers the fit accuracy.

  Pin cache_integrals=False so the hinv round-trip below runs the on-the-fly
  cumulative rather than the prefix tables; the two agree to rounding."""
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.5]]))
  u_np = cop.sample(1000, seeds=[11, 22, 33])
  bc = TorchTllBicop.from_data(u_np, cache_integrals=False)

  u_eval = eval_grid(300, seed=99)
  u_t = torch.from_numpy(u_eval)

  pdf = bc.pdf(u_t)
  assert pdf.isfinite().all() and (pdf > 0).all()
  cdf = bc.cdf(u_t)
  assert ((cdf > 0) & (cdf < 1)).all()
  h1 = bc.hfunc1(u_t)
  h2 = bc.hfunc2(u_t)
  assert ((h1 >= 0) & (h1 <= 1)).all()
  assert ((h2 >= 0) & (h2 <= 1)).all()

  # hinv round-trip
  u2 = bc.hinv1(u_t).unsqueeze(-1)
  back = bc.hfunc1(torch.cat([u_t[:, 0:1], u2], dim=-1)).numpy()
  np.testing.assert_allclose(back, u_eval[:, 1], atol=1e-9, rtol=1e-9)


def test_cached_integrals_smoke() -> None:
  """Sanity check that ``cache_integrals=True`` produces finite outputs in
  range. We don't pin it to the trapezoidal path — the two paths agree only
  at grid nodes and the off-node gap depends on the local curvature.
  """
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.5]]))
  u_fit = cop.sample(2000, seeds=[10, 11, 12])
  cop_tll = fit_tll_bicop(u_fit)

  bc_cache = TorchTllBicop.from_bicop(cop_tll, cache_integrals=True)
  # All three prefix tables must be populated for a non-indep pair.
  assert bc_cache._sy is not None
  assert bc_cache._sx is not None
  assert bc_cache._prefix is not None

  u_t = torch.from_numpy(eval_grid(200, seed=42))
  for fn in (
    bc_cache.cdf,
    bc_cache.hfunc1,
    bc_cache.hfunc2,
    bc_cache.hinv1,
    bc_cache.hinv2,
  ):
    out = fn(u_t)
    assert torch.isfinite(out).all()
    assert (out >= 0.0).all() and (out <= 1.0).all()


@pytest.mark.parametrize("m", [2, 3, 5, 16, 30, 31])
@pytest.mark.parametrize("massless", [False, True])
def test_cached_and_uncached_hinv_agree(m: int, massless: bool) -> None:
  """``hinv1`` / ``hinv2`` invert the same quadratic in either mode.

  Integration is linear, so blending two lines of a prefix table is the same
  quantity as quadraturing the blended knots, and the two modes differ only in
  rounding. The cached one searches the table instead of the whole line, which
  has to find the same cell for any number of knots, across lines and cells
  that carry no mass, and for a missing value.
  """
  rng = np.random.default_rng(m)
  values = torch.from_numpy(rng.uniform(size=(m, m)) ** 4)
  if massless:
    values[m // 2] = 0.0
    values[:, m // 2 : m // 2 + 3] = 0.0
  points = torch.linspace(0.0, 1.0, m, dtype=torch.float64) ** 1.5
  modes = [
    TorchTllBicop(points, values, cache_integrals=cached, norm_maxiter=0)
    for cached in (False, True)
  ]
  u = torch.from_numpy(eval_grid(500, seed=77))
  u[0, 0] = u[1, 1] = torch.nan
  for which in ("hinv1", "hinv2"):
    uncached, cached = (getattr(bc, which)(u) for bc in modes)
    torch.testing.assert_close(
      cached, uncached, atol=1e-12, rtol=0.0, equal_nan=True
    )
    assert cached[:2].isnan().all()
    assert cached[2:].isfinite().all()


def test_independent_bicop() -> None:
  bc = TorchTllBicop()  # default: independence
  u = torch.tensor([[0.2, 0.7], [0.5, 0.5], [0.9, 0.1]], dtype=torch.float64)
  assert torch.allclose(bc.pdf(u), torch.ones(3, dtype=torch.float64))
  assert torch.allclose(bc.cdf(u), u[:, 0] * u[:, 1])
  assert torch.allclose(bc.hfunc1(u), u[:, 1])
  assert torch.allclose(bc.hfunc2(u), u[:, 0])


def test_simulate_smoke() -> None:
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.5]]))
  u_fit = cop.sample(2000, seeds=[20, 21, 22])
  cop_tll = fit_tll_bicop(u_fit)
  bc = TorchTllBicop.from_bicop(cop_tll)

  samples = bc.sample(n=1000, qrng=False, seeds=[0])
  assert samples.shape == (1000, 2)
  assert torch.isfinite(samples).all()
  assert ((samples > 0.0) & (samples < 1.0)).all()

  samples_sobol = bc.sample(n=500, qrng=True, seeds=[0])
  assert samples_sobol.shape == (500, 2)
  assert torch.isfinite(samples_sobol).all()
  assert ((samples_sobol > 0.0) & (samples_sobol < 1.0)).all()


def test_from_bicop_rejects_non_kernel_family() -> None:
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.5]]))
  with pytest.raises(ValueError, match="kernel-family"):
    TorchTllBicop.from_bicop(cop)


# --------------------------------------------------------------------------- #
# TorchTllBicop linear-grid path                                                  #
# --------------------------------------------------------------------------- #


def test_linear_grid_roundtrip_and_range() -> None:
  """``grid_type='linear'`` produces a usable fit: hinv round-trips and
  all outputs are in-range. The linear-vs-normal disagreement on pdf is
  small (~5e-2 max) since both fit the same KDE in z-space and only the
  storage grid differs.
  """
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.5]]))
  u_fit = cop.sample(2000, seeds=[10, 11, 12])
  # cache=False so the hinv round-trip below is the exact inverse of the
  # h-function it is composed with, holding at 1e-9.
  bc_lin = TorchTllBicop.from_data(
    u_fit, FitControlsTorchBicop(grid_type="linear"), cache_integrals=False
  )
  bc_nrm = TorchTllBicop.from_data(
    u_fit, FitControlsTorchBicop(grid_type="normal"), cache_integrals=False
  )

  assert bc_lin.interp_grid._is_linear is True
  assert bc_nrm.interp_grid._is_linear is False
  # Linear grid points are equispaced after the [0,1] endpoint clamp.
  gp = bc_lin.interp_grid.grid_points.numpy()
  d = np.diff(gp[1:-1])
  assert np.allclose(d, d[0], atol=1e-12), "interior spacing must be uniform"

  u_t = torch.from_numpy(eval_grid(300, seed=99))
  pdf = bc_lin.pdf(u_t)
  cdf = bc_lin.cdf(u_t)
  h1 = bc_lin.hfunc1(u_t)
  h2 = bc_lin.hfunc2(u_t)
  assert (pdf > 0).all() and torch.isfinite(pdf).all()
  assert ((cdf > 0) & (cdf < 1)).all()
  assert ((h1 >= 0) & (h1 <= 1)).all()
  assert ((h2 >= 0) & (h2 <= 1)).all()

  # hinv round-trip
  u2 = bc_lin.hinv1(u_t).unsqueeze(-1)
  back = bc_lin.hfunc1(torch.cat([u_t[:, 0:1], u2], dim=-1)).numpy()
  np.testing.assert_allclose(back, u_t[:, 1].numpy(), atol=1e-9, rtol=1e-9)


def test_linear_grid_cell_index_matches_searchsorted() -> None:
  """The O(1) floor-based cell index for the linear grid must agree with
  the generic searchsorted-based cell index — same indices at every input.
  """
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.4]]))
  u_fit = cop.sample(500, seeds=[1, 2, 3])
  bc_lin = TorchTllBicop.from_data(
    u_fit, FitControlsTorchBicop(grid_type="linear")
  )
  grid = bc_lin.interp_grid

  u = torch.linspace(0.0, 1.0, 1001, dtype=torch.float64)
  # O(1) floor path
  fast_idx = grid._cell_index(u)
  # Force the searchsorted path for the same grid
  grid._is_linear = False
  slow_idx = grid._cell_index(u)
  grid._is_linear = True
  assert torch.equal(fast_idx, slow_idx)


def test_linear_grid_cached_integrals_consistent() -> None:
  """``cache_integrals=True`` must build all three prefix tables and produce
  in-range outputs on the linear grid as well as on the normal grid."""
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.6]]))
  u_fit = cop.sample(1500, seeds=[7, 8, 9])
  bc = TorchTllBicop.from_data(
    u_fit, FitControlsTorchBicop(grid_type="linear"), cache_integrals=True
  )
  assert bc._sy is not None
  assert bc._sx is not None
  assert bc._prefix is not None

  u_t = torch.from_numpy(eval_grid(300, seed=21))
  for fn in (bc.cdf, bc.hfunc1, bc.hfunc2, bc.hinv1, bc.hinv2):
    out = fn(u_t)
    assert torch.isfinite(out).all()
    assert ((out >= 0.0) & (out <= 1.0)).all()


def test_linear_rejects_invalid_grid_type() -> None:
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.4]]))
  u_fit = cop.sample(200, seeds=[1, 2, 3])
  with pytest.raises(ValueError, match="grid_type"):
    TorchTllBicop.from_data(u_fit, FitControlsTorchBicop(grid_type="quadratic"))


# --------------------------------------------------------------------------- #
# User-facing input validation                                                #
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize(
  "op", ["pdf", "cdf", "hfunc1", "hfunc2", "hinv1", "hinv2"]
)
def test_eval_rejects_wrong_input_shape(op: str) -> None:
  """Every eval entry point requires (n, 2) and raises ValueError otherwise."""
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.5]]))
  u_fit = cop.sample(500, seeds=[1, 2, 3])
  bc = TorchTllBicop.from_data(u_fit)
  fn = getattr(bc, op)
  with pytest.raises(ValueError, match=r"shape \(n, 2\)"):
    fn(torch.zeros(100, dtype=torch.float64))  # 1-D
  with pytest.raises(ValueError, match=r"shape \(n, 2\)"):
    fn(torch.zeros(100, 3, dtype=torch.float64))  # wrong second dim


def test_from_data_rejects_wrong_input_shape() -> None:
  """`from_data` rejects inputs that aren't ``(n, 2)``."""
  with pytest.raises(ValueError, match="must have shape"):
    TorchTllBicop.from_data(torch.zeros(100, dtype=torch.float64))
  with pytest.raises(ValueError, match="must have shape"):
    TorchTllBicop.from_data(torch.zeros(100, 3, dtype=torch.float64))


def test_from_data_rejects_bad_args() -> None:
  """`from_data` rejects grid_size < 2 and mult <= 0."""
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.5]]))
  u_fit = cop.sample(200, seeds=[1, 2, 3])
  with pytest.raises(ValueError, match="grid_size"):
    TorchTllBicop.from_data(u_fit, FitControlsTorchBicop(grid_size=1))
  with pytest.raises(ValueError, match="mult"):
    TorchTllBicop.from_data(u_fit, FitControlsTorchBicop(mult=0.0))


def test_simulate_rejects_nonpositive_n() -> None:
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.5]]))
  u_fit = cop.sample(200, seeds=[1, 2, 3])
  bc = TorchTllBicop.from_data(u_fit)
  with pytest.raises(ValueError, match="must be > 0"):
    bc.sample(n=0)
  with pytest.raises(ValueError, match="must be > 0"):
    bc.sample(n=-5)


# ---------------------------------------------------------------------------
# InterpolationGrid2D.normalize_margins
# ---------------------------------------------------------------------------


def test_normalize_margins_balances_both_margins() -> None:
  """Both margins end up uniform, and equally so.

  A pass is the mean of the two sweep orders, so neither margin can carry the
  whole residual: a sweep that leaves one margin exact puts all of it on the
  other.
  """
  from pyvinecopulib.torch._bicop_interp import InterpolationGrid2D

  m = 16
  grid = torch.linspace(0.0, 1.0, m, dtype=torch.float64)
  rng = np.random.default_rng(0)
  values = torch.from_numpy(rng.uniform(0.5, 1.5, size=(m, m)))

  ig = InterpolationGrid2D(grid, values)
  w = ig.trap_weights
  r = (ig.values @ w - 1.0).abs().max().item()
  c = (ig.values.t().contiguous() @ w - 1.0).abs().max().item()
  assert max(r, c) < 1e-10
  # Neither margin is allowed to carry the whole residual.
  assert max(r, c) < 10 * max(min(r, c), 1e-18)


def test_normalize_margins_commutes_with_transposition() -> None:
  """`normalize(V).T == normalize(V.T)`, exactly.

  This is what makes `flip` correct: it transposes an already-normalized grid
  without renormalizing, so if the normalization were not equivariant then
  `fit(a, b).flip()` and `fit(b, a)` would be different models.
  """
  from pyvinecopulib.torch._bicop_interp import InterpolationGrid2D

  m = 16
  grid = torch.linspace(0.0, 1.0, m, dtype=torch.float64)
  rng = np.random.default_rng(1)
  values = torch.from_numpy(rng.uniform(0.2, 2.0, size=(m, m)))

  direct = InterpolationGrid2D(grid, values).values
  swapped = InterpolationGrid2D(grid, values.t().contiguous()).values
  torch.testing.assert_close(direct, swapped.t(), rtol=1e-13, atol=1e-15)


@pytest.mark.parametrize("shape", ["connected", "halves", "corner"])
@pytest.mark.parametrize("concentration", [40.0, 200.0, 400.0])
def test_normalize_margins_converges_on_a_concentrated_grid(
  shape: str, concentration: float
) -> None:
  """Uniform margins on a concentrated grid, connected or not; exact flips.

  A concentrated surface needs more passes than any bound on them would allow,
  and Newton's method finishes it. A grid whose support falls apart into
  blocks -- two halves of the diagonal, or a corner of its own -- can scale
  each block's rows against its columns without changing, which leaves every
  Newton step singular once per block rather than once.
  """
  from pyvinecopulib.torch._bicop_interp import InterpolationGrid2D

  m = 30
  grid = torch.linspace(0.0, 1.0, m, dtype=torch.float64)
  values = (
    torch.exp(-concentration * (grid[:, None] - grid[None, :]).abs())
    + 1e-3 * grid[:, None]
  )
  if shape == "halves":
    values[:15, 15:] = 0.0
    values[15:, :15] = 0.0
  elif shape == "corner":
    values[0, 1:] = 0.0
    values[1:, 0] = 0.0

  ig = InterpolationGrid2D(grid, values)
  w = ig.trap_weights
  r = (ig.values @ w - 1.0).abs().max().item()
  c = (ig.values.t().contiguous() @ w - 1.0).abs().max().item()
  assert max(r, c) < 1e-13
  swapped = InterpolationGrid2D(grid, values.t().contiguous()).values
  torch.testing.assert_close(swapped.t(), ig.values, rtol=0.0, atol=0.0)


def test_a_stack_normalizes_each_grid_as_it_would_alone() -> None:
  """A grid normalizes in a stack as it does alone, and flips exactly.

  A batched fit normalizes its pairs as one stack and the constructor one grid
  at a time. The stack mixes grids that converge in a few passes with grids
  that need Newton steps, connected or not, so a grid's neighbors stop at
  different times. Alone and stacked agree to rounding only: the kernels a
  stack is reduced with are chosen by its size, and differ between machines
  (AGENTS.md). A grid and its transpose in one stack go through the same
  kernels, and normalize to transposes of each other bit for bit.

  Rounding is measured on the grid's own scale, not each entry's. The sharpest
  surface's far corner is ``exp(-400)`` of its diagonal and tied to it only
  through neighbors a millionth as large, so moving the input by one ulp moves
  that corner by ``3e-9`` of itself, while no entry moves by more than
  ``5e-16`` of the grid's largest.
  """
  from pyvinecopulib.torch._bicop_interp import (
    InterpolationGrid2D,
    normalize_stack,
  )

  m = 30
  grid = torch.linspace(0.0, 1.0, m, dtype=torch.float64)
  rng = torch.Generator().manual_seed(0)
  distance = (grid[:, None] - grid[None, :]).abs()
  grids = []
  for concentration in (5.0, 40.0, 400.0):
    noise = torch.rand(m, m, generator=rng, dtype=torch.float64)
    surface = torch.exp(-concentration * distance) * (1.0 + noise)
    corner = surface.clone()
    corner[0, 1:] = 0.0
    corner[1:, 0] = 0.0
    grids += [surface, corner]
  stack = torch.stack(grids)
  stack = torch.cat([stack, stack.transpose(-1, -2)])

  weights = InterpolationGrid2D(grid, stack[0], norm_maxiter=0).trap_weights
  stacked = normalize_stack(stack, weights, 2000)
  for k in range(stack.shape[0]):
    alone = InterpolationGrid2D(grid, stack[k]).values
    torch.testing.assert_close(
      stacked[k], alone, rtol=0.0, atol=1e-14 * float(alone.max())
    )
  half = len(grids)
  torch.testing.assert_close(
    stacked[half:].transpose(-1, -2), stacked[:half], rtol=0.0, atol=0.0
  )


def test_normalize_margins_leaves_a_normalized_grid_alone() -> None:
  """An already-uniform grid costs one margin check and no scaling."""
  from pyvinecopulib.torch._bicop_interp import InterpolationGrid2D

  grid = torch.linspace(0.0, 1.0, 8, dtype=torch.float64)
  values = torch.ones(8, 8, dtype=torch.float64)
  ig = InterpolationGrid2D(grid, values)
  torch.testing.assert_close(ig.values, values, rtol=0.0, atol=0.0)


def test_flip_swaps_arguments() -> None:
  # Rotated Clayton data give an asymmetric TLL fit, so the flip is a actual
  # change (not a no-op). flip() must give c'(u1, u2) = c(u2, u1) with the
  # h-functions swapped, exactly (it transposes the interpolation grid), and
  # leave the original unchanged.
  cop = pv.Bicop.from_family(
    family=pv.families.clayton, rotation=90, parameters=np.array([[3.0]])
  )
  u_fit = cop.sample(4000, seeds=[1, 2, 3])
  tb = TorchTllBicop.from_data(
    u_fit, FitControlsTorchBicop(), cache_integrals=False
  )
  before = tb.pdf(torch.tensor([[0.3, 0.7]], dtype=torch.float64)).clone()
  flipped = tb.flip()
  u = torch.as_tensor(eval_grid(300, seed=7), dtype=torch.float64)
  swapped = u[:, [1, 0]]
  np.testing.assert_allclose(
    flipped.pdf(u).numpy(), tb.pdf(swapped).numpy(), atol=1e-12, rtol=1e-12
  )
  np.testing.assert_allclose(
    flipped.hfunc1(u).numpy(),
    tb.hfunc2(swapped).numpy(),
    atol=1e-12,
    rtol=1e-12,
  )
  np.testing.assert_allclose(
    flipped.hfunc2(u).numpy(),
    tb.hfunc1(swapped).numpy(),
    atol=1e-12,
    rtol=1e-12,
  )
  # Actually different from the unflipped copula on an asymmetric fit, and
  # the original is left unchanged.
  assert not np.allclose(flipped.pdf(u).numpy(), tb.pdf(u).numpy())
  np.testing.assert_array_equal(
    tb.pdf(torch.tensor([[0.3, 0.7]], dtype=torch.float64)).numpy(),
    before.numpy(),
  )


# --- gradients ---------------------------------------------------------------- #


def test_hinv_is_differentiable() -> None:
  """Both hinv paths carry a gradient, and it is the right one.

  Neither is a root-finder: cached is one bilinear lookup, uncached is the
  closed-form quadratic root of the interpolated conditional cdf. Both were
  nonetheless wrapped in `torch.no_grad()`, which detached them for no reason.
  """
  gauss = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.6]]))
  cop = fit_tll_bicop(gauss.sample(2000, seeds=[6, 7, 8]))
  q = torch.from_numpy(
    np.random.default_rng(25).uniform(0.15, 0.85, size=(6, 2))
  )

  for cache in (True, False):
    bc = TorchTllBicop.from_bicop(cop, cache_integrals=cache)
    for name in ("hinv1", "hinv2"):
      method = getattr(bc, name)
      x = q.clone().requires_grad_(True)
      out = method(x)
      assert out.requires_grad, f"{name}, cache={cache}"
      (grad,) = torch.autograd.grad(out.sum(), x)

      fd = torch.zeros_like(q)
      with torch.no_grad():
        for j in range(2):
          hi, lo = q.clone(), q.clone()
          hi[:, j] += 1e-6
          lo[:, j] -= 1e-6
          fd[:, j] = (method(hi) - method(lo)) / 2e-6
      rel = (grad - fd).abs().max().item() / fd.abs().max().item()
      assert rel < 1e-6, f"{name}, cache={cache}: {rel:.3e}"


def test_cached_integrals_carry_a_grid_gradient() -> None:
  """The cached ``cdf`` is differentiable in the grid, and agrees with the
  on-the-fly one.

  The prefix tables are cumulative trapezoids of ``values``, so the closed-form
  ``cdf`` read off them is an exact function of the grid -- not the bilinear
  surrogate the previous cache interposed, which carried no such gradient at
  all. Both directions matter: turning ``requires_grad`` on **after**
  construction has to reach the tables (they are buffers, so a stale detached
  copy would silently zero the gradient), and the two modes must agree.
  """
  gauss = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.6]]))
  cop = fit_tll_bicop(gauss.sample(2000, seeds=[7, 8, 9]))
  q = torch.from_numpy(
    np.random.default_rng(26).uniform(0.15, 0.85, size=(8, 2))
  )

  grads = {}
  for cache in (True, False):
    bc = TorchTllBicop.from_bicop(cop, cache_integrals=cache)
    bc.interp_grid.values.requires_grad_(True)
    assert bc.pdf(q).requires_grad
    out = bc.cdf(q)
    assert out.requires_grad, f"cache={cache}: cdf lost its grid gradient"
    (grad,) = torch.autograd.grad(out.sum(), bc.interp_grid.values)
    assert torch.isfinite(grad).all()
    assert grad.abs().sum().item() > 0.0
    grads[cache] = grad

  # Both are exact integrals of the same bilinear interpolant -- `integrate_2d`
  # is piecewise-exact in each direction, the tables are cumulative trapezoids
  # of the same pieces -- so they differ only in the order the terms are summed.
  torch.testing.assert_close(grads[True], grads[False], atol=1e-10, rtol=1e-7)


def _exact_rect_prob(
  grid: list[Fraction], values: list[list[Fraction]], rect: tuple[Fraction, ...]
) -> Fraction:
  """The rectangle's mass under the bilinear interpolant, exactly.

  Rational arithmetic throughout, so it is the reference the float routes are
  measured against. It is also the four-corner difference of the distribution
  function ``integrate_2d`` computes, which is the same mass from the origin.
  """
  m = len(grid)

  def weights(lo: Fraction, hi: Fraction) -> list[Fraction]:
    w = [Fraction(0)] * m

    def add(k: int, s0: Fraction, s1: Fraction) -> None:
      h = grid[k + 1] - grid[k]
      q = (s1 * s1 - s0 * s0) / 2
      w[k] += h * (s1 - s0 - q)
      w[k + 1] += h * q

    def cell(x: Fraction) -> int:
      k = 0
      while k < m - 2 and grid[k + 1] <= x:
        k += 1
      return k

    ka, kb = cell(lo), cell(hi)
    if ka == kb:
      h = grid[ka + 1] - grid[ka]
      add(ka, (lo - grid[ka]) / h, (hi - grid[ka]) / h)
      return w
    add(ka, (lo - grid[ka]) / (grid[ka + 1] - grid[ka]), Fraction(1))
    for k in range(ka + 1, kb):
      h = (grid[k + 1] - grid[k]) / 2
      w[k] += h
      w[k + 1] += h
    add(kb, Fraction(0), (hi - grid[kb]) / (grid[kb + 1] - grid[kb]))
    return w

  def mass(a1: Fraction, b1: Fraction, a2: Fraction, b2: Fraction) -> Fraction:
    wx, wy = weights(a1, b1), weights(a2, b2)
    return sum(
      (
        wx[i] * wy[j] * values[i][j]
        for i in range(m)
        if wx[i]
        for j in range(m)
        if wy[j]
      ),
      Fraction(0),
    )

  return mass(*rect)


# Differencing four distribution values amplifies any absolute error by
# ~4 / (w1 w2), while `rect_mass` sums nonnegative terms and cancels nothing, so
# its error does not grow with the width at all. Measuring both in one run is
# what shows the gap is the construction rather than the test data: the two
# agree at 3/8 and are six orders apart at 1/8192. Dyadic endpoints and values
# keep `float(x) == x`, so the comparison is against the algorithm and not
# against how the inputs round.
@pytest.mark.parametrize(
  "width,tol_rect,tol_diff",
  [
    # Flat for `rect_mass`, two decades per decade of width for the
    # difference -- which is the finding, stated as the shape of the table.
    (Fraction(3, 8), 1e-14, 1e-14),
    (Fraction(1, 16), 1e-14, 1e-13),
    (Fraction(1, 64), 1e-14, 3e-12),
    (Fraction(1, 1024), 1e-14, 1e-9),
    (Fraction(1, 8192), 1e-14, 3e-8),
  ],
)
def test_rect_mass_is_exact_at_every_atom_width(
  width: Fraction, tol_rect: float, tol_diff: float
) -> None:
  """``rect_mass`` against exact rational truth, with the differencing route
  measured beside it.
  """
  from pyvinecopulib.torch._bicop_interp import InterpolationGrid2D

  m = 30
  grid_f = [Fraction(i, m - 1) for i in range(m)]
  # scaled by a power of two, so the total mass stays below one and the
  # distribution function inside its clamp
  raw = np.random.default_rng(4).integers(1, 4000, size=(m, m))
  values_f = [
    [Fraction(int(raw[i, j]), 2048) for j in range(m)] for i in range(m)
  ]

  gp = torch.tensor([float(x) for x in grid_f], dtype=torch.float64)
  vals = torch.tensor(raw, dtype=torch.float64) / 2048
  grid = InterpolationGrid2D(gp, vals, norm_maxiter=0, is_linear=True)

  rng = np.random.default_rng(5)
  lim = int((1 - width) * 512)
  rects = []
  for _ in range(40):
    a1 = Fraction(int(rng.integers(1, lim)), 512)
    a2 = Fraction(int(rng.integers(1, lim)), 512)
    rects.append((a1, a1 + width, a2, a2 + width))
  truth = np.array(
    [float(_exact_rect_prob(grid_f, values_f, r)) for r in rects]
  )

  a1t, b1t, a2t, b2t = (
    torch.tensor([float(r[k]) for r in rects], dtype=torch.float64)
    for k in range(4)
  )
  got = grid.rect_mass(a1t, b1t, a2t, b2t).numpy()

  def cdf(x1: torch.Tensor, x2: torch.Tensor) -> np.ndarray:
    return grid.integrate_2d(torch.stack([x1, x2], dim=-1)).numpy()

  diff4 = cdf(b1t, b2t) - cdf(a1t, b2t) - cdf(b1t, a2t) + cdf(a1t, a2t)
  e_rect = np.max(np.abs(got - truth) / truth)
  e_diff = np.max(np.abs(diff4 - truth) / truth)
  assert e_rect < tol_rect, f"rect_mass: {e_rect:.3e}"
  # The differencing route must stay inside its own, looser bound; if the two
  # columns ever coincided, the parametrization would be measuring nothing.
  assert e_diff < tol_diff, f"difference: {e_diff:.3e}"


def test_rect_prob_reproduces_the_cdf_on_a_corner_rectangle() -> None:
  """``rect_prob`` is the ``cdf``, not a different integral of the same grid.

  On a rectangle anchored at the origin the four-corner difference collapses to
  one ``cdf`` value, so the two must agree with no width-dependent slack.
  Pinning it keeps them from drifting into two definitions.
  """
  gauss = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.6]]))
  cop = fit_tll_bicop(gauss.sample(2000, seeds=[31, 32, 33]))
  bc = TorchTllBicop.from_bicop(cop)
  u = torch.from_numpy(eval_grid(200, seed=34))
  zero = torch.zeros_like(u[:, 0])
  torch.testing.assert_close(
    bc.rect_prob(zero, u[:, 0], zero, u[:, 1]),
    bc.cdf(u),
    rtol=1e-12,
    atol=1e-12,
  )


def test_values_must_be_nonnegative() -> None:
  """A density grid with a negative node is refused, not silently integrated.

  The exact tables and ``rect_mass`` both rely on nonnegativity for their
  no-cancellation bound, so it is a precondition rather than a nicety.
  """
  from pyvinecopulib.torch._bicop_interp import InterpolationGrid2D

  gp = torch.linspace(0.0, 1.0, 8, dtype=torch.float64)
  vals = torch.ones(8, 8, dtype=torch.float64)
  vals[3, 4] = -1e-12
  with pytest.raises(ValueError, match="nonnegative"):
    InterpolationGrid2D(gp, vals, norm_maxiter=0, is_linear=True)


def _win_reference(x: torch.Tensor, wl: int) -> torch.Tensor:
  """``tools_stats::win`` spelled out: zero-pad, convolve, clamp the edges.

  The slow O(n * wl) form, which is the definition the fast
  implementation has to reproduce, so it is written here from the C++ rather
  than shared with it.
  """
  import torch.nn.functional as F

  n = x.shape[-1]
  weight = torch.full(
    (1, 1, 2 * wl + 1), 1.0 / (2 * wl + 1), dtype=x.dtype, device=x.device
  )
  out = F.conv1d(F.pad(x.reshape(-1, 1, n), (wl, wl)), weight)
  out = out.reshape(x.shape).clone()
  if wl > 0:
    out[..., :wl] = out[..., wl : wl + 1]
    out[..., -wl:] = out[..., n - wl - 1 : n - wl]
  return out


@pytest.mark.parametrize("n", [2, 3, 7, 64, 601, 2000])
def test_win_smoother_is_a_box_mean(n: int) -> None:
  """The prefix-sum smoother computes the convolution it replaced.

  `_win_smoother` moved from an O(n * wl) convolution to an O(n) difference
  of prefix sums. Both are box means, so this pins the contract -- window
  width, zero-padding outside the data, and the two flat edges -- against a
  transcription of the C++ rather than against the end-to-end fit, which
  would not say which of the three went wrong.
  """
  from pyvinecopulib.torch._bicop_fit_tll import _win_smoother

  wl = int(np.ceil(n / 5.0))
  x = torch.from_numpy(np.random.default_rng(n).standard_normal(n))
  got, want = _win_smoother(x, wl), _win_reference(x, wl)
  # Prefix sums and a convolution round differently; the gap is bounded by
  # the partial sums' magnitude, which is O(sqrt(n)) for standardized input.
  torch.testing.assert_close(got, want, rtol=1e-13, atol=1e-14)


def test_win_smoother_batches_over_leading_dims() -> None:
  """One call over a stack equals a loop over its rows.

  The smoother is the innermost thing the batched fit stacks on, so pinning
  it here says whether a divergence upstack came from the smoother or from
  what surrounds it.
  """
  from pyvinecopulib.torch._bicop_fit_tll import _win_smoother

  n, wl = 501, 101
  x = torch.from_numpy(np.random.default_rng(7).standard_normal((4, n)))
  stacked = _win_smoother(x, wl)
  for i in range(x.shape[0]):
    torch.testing.assert_close(
      stacked[i], _win_smoother(x[i], wl), rtol=0.0, atol=0.0
    )


def _direct_kernel_sum(
  nodes: torch.Tensor, z: torch.Tensor, h2: torch.Tensor, rho: torch.Tensor
) -> torch.Tensor:
  """The kernel estimate over the normal density, one kernel per grid point."""
  s2 = h2 * (1.0 - rho**2)
  d0 = nodes[:, None, None] - z[:, 0]
  d1 = nodes[None, :, None] - z[:, 1]
  quad = (d0**2 - 2.0 * rho * d0 * d1 + d1**2) / s2
  normal = nodes[:, None, None] ** 2 + nodes[None, :, None] ** 2
  det = torch.sqrt(h2 * s2)
  return torch.exp(0.5 * (normal - quad)).mean(-1) / det


@pytest.mark.parametrize(
  ("dtype", "rtol"), [(torch.float64, 1e-12), (torch.float32, 2e-5)]
)
@pytest.mark.parametrize("grid_type", ["normal", "linear"])
def test_kernel_sum_matches_a_direct_sum(
  grid_type: str,
  dtype: torch.dtype,
  rtol: float,
  monkeypatch: pytest.MonkeyPatch,
) -> None:
  """Factorizing the kernel, blocks and segments included, moves no estimate.

  The number of blocks an axis is split into and the memory budget decide how
  the sum is organized and nothing else, so every block count is checked
  against the plain sum, on a sample that fills one segment and leaves a
  remainder.
  """
  from pyvinecopulib.torch import _bicop_fit_tll as fit
  from pyvinecopulib.torch._bicop_interp import InterpolationGrid2D

  m = 13
  points = InterpolationGrid2D.make_kde_eval_points(
    grid_type, m, dtype=torch.float64, device="cpu"
  )
  nodes = torch.special.ndtri(points)
  rng = np.random.default_rng(3)
  z = torch.from_numpy(rng.standard_normal((2, 1500, 2)))
  h2 = torch.tensor([0.3, 0.8], dtype=torch.float64)
  rho = torch.tensor([-0.6, 0.2], dtype=torch.float64)
  want = torch.stack(
    [_direct_kernel_sum(nodes, z[i], h2[i], rho[i]) for i in range(2)]
  )
  nodes, z, h2, rho = (t.to(dtype) for t in (nodes, z, h2, rho))
  for k in range(1, m + 1):
    got = fit._block_kernel_sum(nodes, z, h2, rho, k)
    torch.testing.assert_close(
      got, want.to(dtype), rtol=rtol, atol=rtol, msg=f"{k} blocks"
    )
  monkeypatch.setattr(fit, "_KDE_MEM_BUDGET_BYTES", 1 << 16)
  torch.testing.assert_close(
    fit._kernel_sum(nodes, z, h2, rho), want.to(dtype), rtol=rtol, atol=rtol
  )


@pytest.mark.parametrize("dtype", [torch.float64, torch.float32])
@pytest.mark.parametrize("h2", [1e-1, 1e-2, 1e-4])
def test_kernel_sum_never_overflows(h2: float, dtype: torch.dtype) -> None:
  """Strong dependence and a small bandwidth still leave a finite estimate.

  The factors grow with the distance from a node to its block's center over
  the bandwidth, so the number of blocks has to follow the bandwidth. Lanes
  that need different numbers are evaluated in one call.
  """
  from pyvinecopulib.torch._bicop_fit_tll import _kernel_sum

  nodes = torch.linspace(-3.25, 3.25, 30, dtype=torch.float64)
  rng = np.random.default_rng(5)
  z = rng.standard_normal((2, 2000, 2))
  z[..., 1] = 0.95 * z[..., 0] + np.sqrt(1 - 0.95**2) * z[..., 1]
  zt = torch.from_numpy(z)
  bandwidths = torch.tensor([h2, 0.5], dtype=torch.float64)
  rho = torch.tensor([0.95, 0.95], dtype=torch.float64)
  got = _kernel_sum(
    nodes.to(dtype), zt.to(dtype), bandwidths.to(dtype), rho.to(dtype)
  )
  want = torch.stack(
    [_direct_kernel_sum(nodes, zt[i], bandwidths[i], rho[i]) for i in range(2)]
  )
  assert torch.isfinite(got).all()
  tol = 1e-11 if dtype == torch.float64 else 5e-4
  torch.testing.assert_close(got, want.to(dtype), rtol=tol, atol=tol)


def test_ace_freezes_each_lane_independently() -> None:
  """A lane's ACE answer does not depend on which lanes it travelled with.

  The batched bandwidth search advances every lane together and freezes
  each as it converges. Were a freeze to leak -- a converged lane's state
  still moving while its neighbors iterate -- a pair's answer would depend
  on its companions, which is the one thing a scheduling choice must never
  do.

  Pinned at zero, and legitimately: both calls pass the same shape, dtype
  and strides, so torch dispatches the same kernels and the batch-extent
  effect that forces a tolerance elsewhere cannot arise. Only the
  companions differ.

  This assertion carries what the vine-level pdf comparisons no longer can.
  Removing the freeze moves this comparison off zero by 5.6e-16 -- far under
  the arithmetic noise the vine-level tolerances have to admit, so it is
  undetectable there and unmistakable here.

  The companions have to converge later than the probe or nothing is
  frozen and the test is vacuous. Independent uniforms give ACE no signal,
  so it grinds against its own rounding noise: 63 and 147 smoothing passes
  against the probe's 30.
  """
  from pyvinecopulib.torch._bicop_fit_tll import _ace

  rng = np.random.default_rng(4)
  probe = pv.Bicop(
    family=pv.families.gaussian, parameters=np.array([[0.3]])
  ).sample(600, seeds=[7, 8, 9])
  slow = [rng.uniform(size=(600, 2)) for _ in range(2)]
  alone = torch.special.ndtri(torch.from_numpy(np.stack([probe, probe, probe])))
  mixed = torch.special.ndtri(torch.from_numpy(np.stack([probe, *slow])))
  torch.testing.assert_close(_ace(mixed)[0], _ace(alone)[0], atol=0.0, rtol=0.0)


@pytest.mark.parametrize("n", [600, 601])
def test_ace_drops_converged_lanes_exactly(
  n: int, monkeypatch: pytest.MonkeyPatch
) -> None:
  """Dropping a batch's converged lanes on cpu moves no lane at all.

  Near-independent lanes grind on long after dependent ones converge, so the
  batched search drops the frozen lanes from its working set. That is exact
  only because the cpu kernels treat each row alike however many rows they
  run over, which is what this pins, at an aligned and an unaligned row
  length.
  """
  from pyvinecopulib.torch import _bicop_fit_tll
  from pyvinecopulib.torch._bicop_fit_tll import _ace

  rng = np.random.default_rng(0)
  slow = [rng.uniform(size=(n, 2)) for _ in range(2)]
  fast = [
    pv.Bicop(family=pv.families.gaussian, parameters=np.array([[r]])).sample(
      n, seeds=[k]
    )
    for k, r in enumerate([0.8, 0.7, 0.9, 0.85, 0.75, 0.6])
  ]
  x = torch.special.ndtri(torch.from_numpy(np.stack([slow[0], *fast, slow[1]])))
  dropped = _ace(x)
  monkeypatch.setattr(_bicop_fit_tll, "_ACE_SHRINK", 0.0)
  torch.testing.assert_close(dropped, _ace(x), atol=0.0, rtol=0.0)


@pytest.mark.parametrize("n", [500, 2000])
def test_from_data_batched_matches_the_per_pair_loop(n: int) -> None:
  """Stacking pairs into one fit does not change what any of them gets.

  The batched fitter advances every lane's bandwidth search together and
  freezes each as it converges, so on cpu *which* lanes a pair travelled with
  does not change its answer at all -- pinned exactly, on a fixed shape, by
  `test_ace_freezes_each_lane_independently`. *How many* it travelled with
  moves the last bits on every device: torch selects an elementwise kernel
  by element count, and the bandwidth search's `pow` takes a vectorized
  path past `2 * Vectorized<double>::size()` lanes -- 8 on AVX2, 4 on NEON.

  The tolerance is far tighter than the vine-level ones because these are
  raw grid values rather than a product over trees, and it has to stay
  tight: a batched fit with no per-lane freeze at all shows up here at
  ~1e-12.
  """
  # Ten lanes, so the stack crosses the 8-element boundary named above
  # rather than sitting under it and agreeing by construction.
  rhos = [-0.9, -0.7, -0.4, -0.1, 0.0, 0.2, 0.3, 0.55, 0.7, 0.95]
  us = [
    pv.Bicop(family=pv.families.gaussian, parameters=np.array([[r]])).sample(
      n, seeds=[3, 4, 5]
    )
    for r in rhos
  ]
  stack = torch.from_numpy(np.stack(us))
  batched = TorchTllBicop.from_data_batched(stack)
  assert len(batched) == len(rhos)
  for i, u in enumerate(us):
    torch.testing.assert_close(
      batched[i].interp_grid.values,
      TorchTllBicop.from_data(u).interp_grid.values,
      atol=1e-14,
      rtol=1e-13,
    )


def test_ace_step_carries_its_own_state() -> None:
  """A dead lane is left exactly where it was, state included.

  The step advances the score *and* the three loop variables that decide
  liveness, so that the whole pass is one region for the compiler to fuse.
  That only reproduces the sequential answer if every one of them is masked
  -- an unmasked trip counter would retire a frozen lane's neighbors early.
  """
  from pyvinecopulib.torch._bicop_fit_tll import _ace_step

  torch.manual_seed(0)
  n, p = 200, 3
  z = torch.randn(p, n, dtype=torch.float64)
  ind = z.argsort(dim=-1, stable=True)
  ranks = torch.empty_like(ind).scatter_(-1, ind, torch.arange(n).expand(p, n))
  state = [
    z.clone(),
    torch.ones(p, dtype=torch.float64),
    torch.ones(p, dtype=torch.float64),
    torch.ones(p, dtype=torch.long),
  ]
  dead = torch.tensor([True, False, True])
  out = _ace_step(
    z,
    state[0],
    dead,
    state[1],
    state[2],
    state[3],
    torch.ones(p, dtype=torch.bool),
    n,
    ind,
    ranks,
    40,
    10,
    1e-4,
  )
  for got, before in zip(out[:4], state, strict=False):
    torch.testing.assert_close(got[1], before[1], atol=0.0, rtol=0.0)


@pytest.mark.compile
def test_compile_fit_matches_the_eager_fit() -> None:
  """Fusing the bandwidth search does not move the fit off the C++ check.

  Fusion reorders the arithmetic, so this is not bit-identical and cannot
  be: the grid moves by ~1e-15 and, since the outer criterion sits at the
  float64 noise floor, a lane's iteration count can change with it. What has
  to hold is the check that binds every other fit -- the compiled grid
  against ``pv.Bicop.from_data`` at 1e-11 -- and agreement with the eager
  torch fit well inside it.
  """
  u = pv.Bicop(
    family=pv.families.gaussian, parameters=np.array([[0.6]])
  ).sample(500, seeds=[1, 2, 3])
  eager = TorchTllBicop.from_data(u, FitControlsTorchBicop())
  fused = TorchTllBicop.from_data(u, FitControlsTorchBicop(compile_fit=True))
  ref = fit_tll_bicop(u).parameters
  np.testing.assert_allclose(
    fused.interp_grid.values.numpy(), ref, atol=1e-11, rtol=1e-11
  )
  np.testing.assert_allclose(
    fused.interp_grid.values.numpy(),
    eager.interp_grid.values.numpy(),
    atol=1e-11,
    rtol=1e-11,
  )


@pytest.mark.compile
def test_compile_fit_batches_over_a_pair_axis() -> None:
  """The fused step takes a lane count it was not compiled for.

  A vine hands the step one width per tree level, so specializing on each
  would exceed the compiler's variant cache and drop the widest levels back
  to eager without saying so. The step is compiled with dynamic shapes for
  that reason, and this is what would notice if it stopped being.
  """
  rhos = [-0.5, 0.2, 0.8]
  us = [
    pv.Bicop(family=pv.families.gaussian, parameters=np.array([[r]])).sample(
      400, seeds=[3, 4, 5]
    )
    for r in rhos
  ]
  controls = FitControlsTorchBicop(compile_fit=True)
  # Two different widths through one compiled step, then a single pair.
  wide = TorchTllBicop.from_data_batched(
    torch.from_numpy(np.stack(us)), controls
  )
  narrow = TorchTllBicop.from_data_batched(
    torch.from_numpy(np.stack(us[:2])), controls
  )
  for i, u in enumerate(us[:2]):
    solo = TorchTllBicop.from_data(u, controls)
    for got in (wide[i], narrow[i]):
      torch.testing.assert_close(
        got.interp_grid.values,
        solo.interp_grid.values,
        atol=1e-11,
        rtol=1e-11,
      )


def test_from_data_batched_matches_cpp() -> None:
  """The batched fit clears the same C++ check the single-pair fit does.

  Not implied by agreeing with the per-pair loop: that would also hold if
  both had drifted together.
  """
  controls = pv.FitControlsBicop(family_set=[pv.families.tll], num_threads=1)
  rhos = [0.3, 0.6, 0.9]
  us = [
    pv.Bicop(family=pv.families.gaussian, parameters=np.array([[r]])).sample(
      2000, seeds=[1, 2, 3]
    )
    for r in rhos
  ]
  # One lane with ties among lanes without: the tie-break is per lane.
  us[1] = _with_ties(us[1])
  batched = TorchTllBicop.from_data_batched(torch.from_numpy(np.stack(us)))
  for got, u in zip(batched, us, strict=False):
    np.testing.assert_allclose(
      got.interp_grid.values.numpy(),
      pv.Bicop.from_data(u, controls=controls).parameters,
      atol=1e-11,
      rtol=1e-11,
    )


def test_from_data_batched_builds_each_pair_as_the_constructor_does() -> None:
  """A stacked pair is the constructor's pair, owning every buffer it holds.

  The batched fit checks and normalizes its grids as one stack and builds
  their tables in one pass, so it is pinned here against a pair constructed
  from the same normalized values: the same buffers, bit for bit. And no two
  pairs share one, since ``load_state_dict`` writes buffers in place and a
  shared one would carry a load into every sibling.
  """
  u = torch.rand(
    3, 400, 2, dtype=torch.float64, generator=torch.Generator().manual_seed(2)
  )
  pairs = TorchTllBicop.from_data_batched(u)
  for pair in pairs:
    built = TorchTllBicop(
      pair.interp_grid.grid_points, pair.interp_grid.values, norm_maxiter=0
    )
    got, want = dict(pair.named_buffers()), dict(built.named_buffers())
    assert got.keys() == want.keys()
    for name, buffer in want.items():
      torch.testing.assert_close(got[name], buffer, atol=0.0, rtol=0.0)
  before = pairs[1].interp_grid.values.clone()
  pairs[0].load_state_dict(
    TorchTllBicop.from_data(
      torch.rand(400, 2, dtype=torch.float64)
    ).state_dict()
  )
  torch.testing.assert_close(
    pairs[1].interp_grid.values, before, atol=0.0, rtol=0.0
  )
  pointers = [{b.data_ptr() for b in p.buffers()} for p in pairs]
  assert not (pointers[0] & pointers[1]) and not (pointers[1] & pointers[2])


def test_from_data_batched_rejects_a_non_stacked_input() -> None:
  u = torch.from_numpy(
    np.random.default_rng(0).uniform(0.05, 0.95, size=(64, 2))
  )
  with pytest.raises(ValueError, match=r"\(P, n, 2 or 4\)"):
    TorchTllBicop.from_data_batched(u)


def test_a_discrete_lane_fits_as_it_does_alone() -> None:
  """A discrete lane of a stack reproduces its own single-pair fit.

  ``find_latent_sample`` is a compiled per-pair draw with no batch axis, so a
  stack draws one lane at a time, each from its own lane's bandwidth, and
  every lane ranks its ties inside the kernel as a single pair does. Stacked
  beside a continuous lane, each one comes back as it would alone, up to the
  last bits stacking always moves in the bandwidth search.
  """
  from pyvinecopulib.torch._bicop_fit_tll import fit_tll_constant

  rng = np.random.default_rng(5)
  n = 300
  atoms = np.ceil(rng.uniform(0.0, 1.0, size=(n, 2)) * 4) / 4
  discrete = np.column_stack([atoms, np.maximum(atoms - 0.25, 0.0)])
  z = rng.multivariate_normal([0.0, 0.0], [[1.0, 0.5], [0.5, 1.0]], size=n)
  cont = pv.to_pseudo_obs(z)
  stack = torch.from_numpy(np.stack([discrete, np.column_stack([cont, cont])]))

  _, stacked = fit_tll_constant(
    stack[..., :2], discrete_data=stack, discrete_lanes=[0]
  )
  _, alone = fit_tll_constant(stack[0, :, :2], discrete_data=stack[0])
  _, cont_alone = fit_tll_constant(stack[1, :, :2])
  torch.testing.assert_close(stacked[0], alone, rtol=1e-12, atol=1e-13)
  torch.testing.assert_close(stacked[1], cont_alone, rtol=1e-12, atol=1e-13)


def test_from_data_batched_at_one_pair() -> None:
  """A batch of one is the single-pair fit, exactly.

  The degenerate end of the pair axis: every reduction runs over a leading
  extent of one, and the masked freeze has a single lane to freeze. Worth
  pinning because a vine's last tree level always has exactly one edge.

  This one is exact rather than toleranced, and only because P is 1: the
  bandwidth search's `pow` then has numel 1 in both modes, so no
  architecture can dispatch it two different ways. Stacking more pairs
  forfeits that -- see `test_from_data_batched_matches_the_per_pair_loop`.
  """
  u = pv.Bicop(
    family=pv.families.gaussian, parameters=np.array([[0.5]])
  ).sample(500, seeds=[1, 2, 3])
  (batched,) = TorchTllBicop.from_data_batched(torch.from_numpy(u[None, ...]))
  torch.testing.assert_close(
    batched.interp_grid.values,
    TorchTllBicop.from_data(u).interp_grid.values,
    atol=0.0,
    rtol=0.0,
  )


@pytest.mark.parametrize(
  ("grid", "match"),
  [
    ([0.5], "at least two points"),
    ([0.0, 0.7, 0.3, 1.0], "strictly increasing"),
    ([0.0, 0.5, 0.5, 1.0], "strictly increasing"),
  ],
)
def test_a_malformed_grid_is_refused_not_silently_wrong(
  grid: list[float], match: str
) -> None:
  """The cell widths divide every interpolation, so they must be positive.

  A one-point grid leaves no cell and returned NaN; a repeated or decreasing
  point divided by a zero or negative width and returned a plausible-looking
  wrong number. Neither raised.
  """
  points = torch.as_tensor(grid, dtype=torch.float64)
  values = torch.ones(len(grid), len(grid), dtype=torch.float64)
  with pytest.raises(ValueError, match=match):
    TorchTllBicop(points, values)


def test_state_dict_round_trip_preserves_the_grid_geometry() -> None:
  """``grid_type`` decides what the grid buffers mean, and is not a tensor.

  Two fits of the same size differ only in their spacing, so a load between
  them lined every buffer up and went on reading them under the wrong
  geometry -- silently, and by five orders of magnitude.
  """
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.6]]))
  u = cop.sample(400, seeds=[11])
  normal = TorchTllBicop.from_data(u, FitControlsTorchBicop(grid_type="normal"))
  linear = TorchTllBicop.from_data(u, FitControlsTorchBicop(grid_type="linear"))
  assert normal.interp_grid._is_linear is not linear.interp_grid._is_linear

  linear.load_state_dict(normal.state_dict())
  assert linear.interp_grid._is_linear is normal.interp_grid._is_linear
  ut = torch.as_tensor(u, dtype=torch.float64)
  torch.testing.assert_close(linear.pdf(ut), normal.pdf(ut), atol=0.0, rtol=0.0)


def test_state_dict_carries_the_cache_mode_and_the_independence_flag() -> None:
  """The other two non-tensor settings round-trip, and a mismatch is loud.

  Unlike ``grid_type``, these two change which buffers exist, so a mismatched
  load fails on the buffer names before it can be misread. They travel in the
  extra state anyway, so the state is complete rather than complete-by-luck.
  """
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.6]]))
  u = cop.sample(300, seeds=[12])
  cached = TorchTllBicop.from_data(u, cache_integrals=True)
  assert cached.get_extra_state()["cache_integrals"] is True
  assert cached.get_extra_state()["is_indep"] is False

  same = TorchTllBicop.from_data(u, cache_integrals=True)
  same.load_state_dict(cached.state_dict())
  assert same._cache_integrals is True
  assert same.is_indep is False

  # A different cache mode holds different buffers, so this cannot go quiet.
  uncached = TorchTllBicop.from_data(u, cache_integrals=False)
  with pytest.raises(RuntimeError, match="Unexpected key"):
    uncached.load_state_dict(cached.state_dict())


def test_set_extra_state_refuses_a_foreign_version() -> None:
  """A format change must fail loudly rather than restore a wrong model."""
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.6]]))
  pair = TorchTllBicop.from_data(cop.sample(200, seeds=[13]))
  with pytest.raises(RuntimeError, match="unsupported"):
    pair.set_extra_state({"version": 99})


def test_refitting_a_stored_pair_invalidates_the_vines_cache() -> None:
  """A vine copies each grid, so replacing one must be noticed.

  ``set_pair_copulas`` covers the vine's own ``fit`` and ``select``; refitting
  a pair the vine already holds moves no ``requires_grad`` flag, so the grad
  signature alone could not see it.
  """
  from pyvinecopulib.torch import FitControlsTorchVinecop, TorchVinecop

  rng = np.random.default_rng(0)
  d, n = 3, 400
  first = pv.to_pseudo_obs(
    rng.multivariate_normal(np.zeros(d), np.eye(d) + 0.8 * (1 - np.eye(d)), n)
  )
  second = pv.to_pseudo_obs(
    rng.multivariate_normal(np.zeros(d), np.eye(d) - 0.5 * (1 - np.eye(d)), n)
  )
  vine = TorchVinecop.from_data(first, controls=FitControlsTorchVinecop())
  points = torch.as_tensor(second, dtype=torch.float64)
  vine.pdf(points, batched=True)  # cache against the first fit

  # `get_pair_copula` is typed against the evaluation-only contract, which
  # carries no `fit`; the stored pair is the concrete class.
  stored = cast("TorchTllBicop", vine.get_pair_copula(0, 0))
  stored.fit(second[:, :2])
  torch.testing.assert_close(
    vine.pdf(points, batched=True),
    vine.pdf(points, batched=False),
    atol=1e-12,
    rtol=1e-12,
  )


def test_fitting_refuses_covariates_it_cannot_use() -> None:
  """A TLL grid is unconditional, so a conditional *fit* must be refused.

  The split is the one ``reject_covariates`` documents: evaluation accepts and
  ignores an ``x``, since one vine may host conditional and unconditional pairs
  that all see the same matrix, while fitting cannot -- estimating an
  unconditional density when a conditional one was asked for returns a
  different model than the caller believes they have.
  """
  cop = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.6]]))
  u = cop.sample(200, seeds=[7])
  covariates = torch.zeros(200, 2, dtype=torch.float64)

  for call in (
    lambda: TorchTllBicop.from_data(u, x=covariates),
    lambda: TorchTllBicop.from_data(u).fit(u, x=covariates),
  ):
    with pytest.raises(ValueError, match="does not model covariates"):
      call()

  # The message must name the class, not the metaclass a classmethod's
  # `type(cls)` would report.
  with pytest.raises(ValueError, match="TorchTllBicop"):
    TorchTllBicop.from_data(u, x=covariates)

  # Evaluation still accepts and ignores it.
  fitted = TorchTllBicop.from_data(u)
  ut = torch.as_tensor(u, dtype=torch.float64)
  torch.testing.assert_close(
    fitted.pdf(ut, x=covariates), fitted.pdf(ut), atol=0.0, rtol=0.0
  )


@pytest.mark.parametrize("cond_var", [1, 2])
def test_cond_interval_prob_partitions_the_conditional(cond_var: int) -> None:
  """The masses of a partition sum to one, which is why it is not clamped.

  ``integrate_1d`` clamps a conditional distribution value into
  ``[1e-10, 1 - 1e-10]``, so differencing two of them loses the identity at
  both ends of the line. The mass keeps it: an empty interval is exactly zero,
  and the whole line is one to within an ulp -- the interval weights and the
  line total are two quadratures of the same integral, so they agree to
  summation order rather than bit for bit.
  """
  gauss = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.7]]))
  cop = fit_tll_bicop(gauss.sample(2000, seeds=[41, 42, 43]))
  bc = TorchTllBicop.from_bicop(cop)

  edges = torch.linspace(0.0, 1.0, 17, dtype=torch.float64)
  cond = torch.full((16,), 0.42, dtype=torch.float64)
  masses = bc.cond_interval_prob(cond, edges[:-1], edges[1:], cond_var)
  torch.testing.assert_close(
    masses.sum(), torch.tensor(1.0, dtype=torch.float64), rtol=1e-12, atol=1e-12
  )
  assert float(masses.min()) >= 0.0

  one = torch.ones(1, dtype=torch.float64)
  zero = torch.zeros(1, dtype=torch.float64)
  whole = bc.cond_interval_prob(cond[:1], zero, one, cond_var)
  torch.testing.assert_close(whole, one, rtol=4e-16, atol=0.0)
  empty = bc.cond_interval_prob(cond[:1], cond[:1], cond[:1], cond_var)
  assert float(empty[0]) == 0.0


@pytest.mark.parametrize("cond_var", [1, 2])
def test_cond_interval_prob_matches_the_h_function_difference(
  cond_var: int,
) -> None:
  """Away from the clamp the two routes are the same quantity."""
  gauss = pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.5]]))
  cop = fit_tll_bicop(gauss.sample(2000, seeds=[44, 45, 46]))
  bc = TorchTllBicop.from_bicop(cop)

  rng = np.random.default_rng(47)
  cond = torch.from_numpy(rng.uniform(0.15, 0.85, size=64))
  lo = torch.from_numpy(rng.uniform(0.1, 0.5, size=64))
  hi = lo + 0.3

  def at(v: torch.Tensor) -> torch.Tensor:
    cols = [cond, v] if cond_var == 1 else [v, cond]
    pts = torch.stack(cols, dim=-1)
    return bc.hfunc1(pts) if cond_var == 1 else bc.hfunc2(pts)

  torch.testing.assert_close(
    bc.cond_interval_prob(cond, lo, hi, cond_var),
    at(hi) - at(lo),
    rtol=1e-12,
    atol=1e-12,
  )


def test_rect_prob_and_cond_interval_prob_reject_a_bad_axis() -> None:
  """``cond_var`` is 1 or 2; anything else is a caller error, not a default."""
  bc = TorchTllBicop.from_bicop(
    fit_tll_bicop(
      pv.Bicop(
        family=pv.families.gaussian, parameters=np.array([[0.3]])
      ).sample(500, seeds=[48, 49, 50])
    )
  )
  one = torch.full((1,), 0.5, dtype=torch.float64)
  with pytest.raises(ValueError, match="cond_var must be 1 or 2"):
    bc.cond_interval_prob(one, one * 0.1, one * 0.9, 3)


@pytest.mark.parametrize("var_types", [["d", "d"], ["c", "d"], ["d", "c"]])
def test_a_pair_without_mass_at_an_atom_answers_as_bicop_does(
  var_types: list[str],
) -> None:
  """Where a pair has no mass, its density is the smallest normal float.

  ``Bicop.pdf`` clamps every density to ``[DBL_MIN, DBL_MAX]``, so a vine's
  log-density stays finite at an observation whose atom one of its pairs gives
  no mass. The grid is zero over a corner block, and the first atom lies in it;
  the second, where the grid has mass, is unaffected by the clamp.
  """
  grid = np.linspace(0.0, 1.0, 30)
  values = np.exp(-40.0 * np.abs(grid[:, None] - grid[None, :]))
  values[:8, 22:] = 0.0
  values[22:, :8] = 0.0
  cop = pv.Bicop.from_family(
    pv.families.tll, parameters=values, var_types=var_types
  )
  pair = TorchTllBicop.from_bicop(cop).with_var_types(var_types)
  u = np.array([[0.03, 0.99, 0.01, 0.96], [0.5, 0.5, 0.45, 0.45]])
  got = pair.pdf(torch.from_numpy(u)).numpy()
  want = cop.pdf(u)
  tiny = np.finfo(np.float64).tiny
  assert got[0] == tiny
  assert want[0] == tiny
  np.testing.assert_allclose(got[1], want[1], rtol=1e-12)
  assert np.isfinite(pair.logpdf(torch.from_numpy(u)).numpy()).all()
