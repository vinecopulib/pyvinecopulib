"""Tests for the optional ``pyvinecopulib.torch.TorchVinecop`` class.

Skipped when PyTorch isn't installed. Compares the torch ``TorchVinecop``
against the C++ ``pv.Vinecop`` (with TLL pair copulas) for ``pdf`` /
``rosenblatt`` / ``inverse_rosenblatt``; verifies the round-trip
``inverse_rosenblatt(rosenblatt(u)) ≈ u``; spot-checks an
independent vine; and confirms the truncation and discrete paths.
"""

from __future__ import annotations

import pickle
from collections.abc import Callable
from typing import Any, cast

import numpy as np
import pytest

import pyvinecopulib as pv

from .conftest import banded_pseudo_obs, eval_grid, fit_tll_vinecop

torch = pytest.importorskip("torch")

from pyvinecopulib.torch import (
  FitControlsTorchBicop,
  FitControlsTorchVinecop,
  TorchTllBicop,
  TorchVinecop,
)

_TLL_BICOP = pv.FitControlsBicop(family_set=[pv.families.tll])
_TLL_CONTROLS = pv.FitControlsVinecop(
  family_set=[pv.families.tll], num_threads=1
)


@pytest.mark.parametrize("op", ["pdf", "rosenblatt"])
def test_evaluation_matches_pvvinecop(op: str) -> None:
  """Each cascade reproduces the compiled `Vinecop` it was lifted from.

  Parametrized over the op: the two bodies measured 0.898 textual similarity
  and differed in one identifier.

  Pinned to `cache_integrals=False`, which is vine-level parity with the C++
  on-the-fly cascade at 1e-10; the default uses the prefix tables and its
  precision floor is pinned separately below.
  """
  cop_tll = fit_tll_vinecop(banded_pseudo_obs(d=5, n=2000, seed=1))
  bc = TorchVinecop.from_vinecop(cop_tll, cache_integrals=False)
  u_eval = eval_grid(500, d=5, seed=11)

  np.testing.assert_allclose(
    getattr(bc, op)(torch.from_numpy(u_eval)).numpy(),
    getattr(cop_tll, op)(u_eval),
    atol=1e-10,
    rtol=1e-10,
  )


@pytest.mark.parametrize(
  "method,cache,max_abs,mean_abs",
  [
    # cache=False is bisection-precise at every step (forward cascades are
    # exact trapezoidal). Vine-level error stays at machine precision for
    # pdf/rosenblatt and at bisection convergence for inverse_rosenblatt.
    ("pdf", False, 1e-11, 1e-13),
    ("rosenblatt", False, 1e-10, 1e-13),
    ("inverse_rosenblatt", False, 1e-8, 1e-9),
    # cache=True reconstructs the same integrals in closed form from the
    # prefix tables, so it differs from cache=False only in summation
    # order: the same bounds hold. `inverse_rosenblatt` shares one code
    # path across both modes, so its two rows are bit-identical.
    ("pdf", True, 1e-11, 1e-13),
    ("rosenblatt", True, 1e-10, 1e-13),
    ("inverse_rosenblatt", True, 1e-8, 1e-9),
  ],
)
def test_cache_integrals_precision_floor(
  method: str, cache: bool, max_abs: float, mean_abs: float
) -> None:
  """Pin the precision floor for each cache mode at a moderately-deep vine.

  Both modes preserve precision through the cascade: ``cache_integrals=False``
  integrates and inverts per call, ``True`` reads the closed-form value off the
  prefix tables, and the two differ only in the order the same terms are
  summed. So the pins are the same in each column, and a regression in the
  cached path shows up as a bound violation rather than as a widened tolerance.
  """
  d = 10
  u_fit = banded_pseudo_obs(d=d, n=2000, seed=1)
  cop_tll = fit_tll_vinecop(u_fit)
  bc = TorchVinecop.from_vinecop(cop_tll, cache_integrals=cache)
  u_eval = eval_grid(500, d=d, seed=2)
  out_cpp = getattr(cop_tll, method)(u_eval)
  out_torch = getattr(bc, method)(torch.from_numpy(u_eval)).numpy()
  diff = np.abs(out_torch - out_cpp)
  assert diff.max() < max_abs, f"{method}/{cache}: max {diff.max():.2e}"
  assert diff.mean() < mean_abs, f"{method}/{cache}: mean {diff.mean():.2e}"


def test_inverse_rosenblatt_matches_pvvinecop() -> None:
  u_fit = banded_pseudo_obs(d=5, n=2000, seed=3)
  cop_tll = fit_tll_vinecop(u_fit)

  # Pin cache=False — C++ parity at 1e-9 via the bisection-precise
  # on-the-fly cascade. The cached path's precision floor is checked
  # by test_cache_integrals_precision_floor.
  bc = TorchVinecop.from_vinecop(cop_tll, cache_integrals=False)
  # Inverse-rosenblatt takes independent uniforms; sample fresh.
  w = eval_grid(400, d=5, seed=13)

  out_torch = bc.inverse_rosenblatt(torch.from_numpy(w)).numpy()
  out_cpp = cop_tll.inverse_rosenblatt(w)
  # Bisection at n_iter=35 gives bracket-width accuracy 0.5**35 ≈ 6e-11.
  np.testing.assert_allclose(out_torch, out_cpp, atol=1e-9, rtol=1e-9)


def test_inverse_rosenblatt_roundtrip() -> None:
  u_fit = banded_pseudo_obs(d=5, n=2000, seed=4)
  cop_tll = fit_tll_vinecop(u_fit)

  # Pin cache=False so the per-pair forward/inverse cascade is
  # bisection-precise; the round-trip identity requires the on-the-fly
  # path to hit the 99-percentile tolerance below.
  bc = TorchVinecop.from_vinecop(cop_tll, cache_integrals=False)
  rng = np.random.default_rng(14)
  u_eval = rng.uniform(0.1, 0.9, size=(400, 5))
  u_t = torch.from_numpy(u_eval)
  back = bc.inverse_rosenblatt(bc.rosenblatt(u_t)).numpy()
  diff = np.abs(back - u_eval)
  # ITP makes per-call precision ~1e-15. The cascade's irreducible noise
  # is the [TRIM_LO, TRIM_HI] = [1e-10, 1-1e-10] clamp inside hfunc /
  # hinv, which creates plateaus the solver cannot resolve at the
  # boundaries. The bulk of u_eval roundtrips at machine precision; a
  # tiny fraction (~0.1%) of points whose forward pass saturates against
  # the clamp don't, so we measure the 99th percentile rather than the
  # max.
  assert np.percentile(diff, 99) < 1e-10, (
    f"99th percentile diff = {np.percentile(diff, 99):.2e}; "
    f"max = {diff.max():.2e}"
  )


@pytest.mark.parametrize("batched", [False, True])
def test_independent_vine_short_circuits(batched: bool) -> None:
  d = 4
  structure = pv.RVineStructure.from_order([1, 2, 3, 4])
  # Build a vine with all-independent pair copulas.
  pair_copulas = [
    [pv.Bicop(family=pv.families.indep) for _ in range(d - 1 - t)]
    for t in range(d - 1)
  ]
  cop = pv.Vinecop.from_structure(
    structure=structure, pair_copulas=pair_copulas
  )

  # cache_integrals doesn't matter for the all-independence short-circuit
  # (every pair short-circuits to pdf=1, hfunc=u, etc.), but we pin
  # cache=False so the 1e-10 / 1e-12 tolerances below hold under either
  # default.
  bc = TorchVinecop.from_vinecop(cop, cache_integrals=False)
  u = eval_grid(200, d=d, seed=21)
  u_t = torch.from_numpy(u)

  np.testing.assert_allclose(
    bc.pdf(u_t, batched=batched).numpy(), np.ones(200), atol=1e-12, rtol=0
  )
  np.testing.assert_allclose(
    bc.rosenblatt(u_t, batched=batched).numpy(), u, atol=1e-10, rtol=1e-10
  )
  np.testing.assert_allclose(
    bc.inverse_rosenblatt(u_t, batched=batched).numpy(),
    u,
    atol=1e-10,
    rtol=1e-10,
  )


@pytest.mark.parametrize("batched", [False, True])
def test_truncated_vine_pdf(batched: bool) -> None:
  u_fit = banded_pseudo_obs(d=6, n=2000, seed=5)
  cop_tll = fit_tll_vinecop(u_fit, trunc_lvl=2)
  assert cop_tll.structure.trunc_lvl == 2

  # cache=False for 1e-10 C++ parity.
  bc = TorchVinecop.from_vinecop(cop_tll, cache_integrals=False)
  assert bc.trunc_lvl == 2

  u_eval = eval_grid(300, d=6, seed=15)
  np.testing.assert_allclose(
    bc.pdf(torch.from_numpy(u_eval), batched=batched).numpy(),
    cop_tll.pdf(u_eval),
    atol=1e-10,
    rtol=1e-10,
  )


def test_from_vinecop_rejects_unsupported_family() -> None:
  d = 3
  structure = pv.RVineStructure.from_order([1, 2, 3])
  pair_copulas = [
    [
      pv.Bicop(family=pv.families.gaussian, parameters=np.array([[0.5]]))
      for _ in range(d - 1 - t)
    ]
    for t in range(d - 1)
  ]
  cop = pv.Vinecop.from_structure(
    structure=structure, pair_copulas=pair_copulas
  )
  with pytest.raises(ValueError, match="tll and indep"):
    TorchVinecop.from_vinecop(cop)


def test_pdf_shape_validation() -> None:
  u_fit = banded_pseudo_obs(d=4, n=1000, seed=6)
  cop_tll = fit_tll_vinecop(u_fit)
  bc = TorchVinecop.from_vinecop(cop_tll)

  with pytest.raises(ValueError, match=r"shape \(n, 4\)"):
    bc.pdf(torch.zeros(10, 5, dtype=torch.float64))


# --------------------------------------------------------------------- #
# Batched cascade                                                        #
# --------------------------------------------------------------------- #


@pytest.mark.parametrize("cache", [False, True])
@pytest.mark.parametrize(("op", "tol"), [("pdf", 1e-12), ("rosenblatt", 1e-13)])
def test_batched_matches_unbatched(op: str, tol: float, cache: bool) -> None:
  """The stacked cascade computes what the per-tree loop computes.

  Parametrized over the op: the two bodies measured 0.910 textual similarity
  and differed in the member and the tolerance. `inverse_rosenblatt` is *not*
  here -- it is bit-identical rather than merely close, which the test below
  pins at `atol=rtol=0`.
  """
  cop_tll = fit_tll_vinecop(banded_pseudo_obs(d=10, n=800, seed=300))
  bc = TorchVinecop.from_vinecop(cop_tll, cache_integrals=cache)
  u_t = torch.from_numpy(eval_grid(500, d=10, seed=310))
  np.testing.assert_allclose(
    getattr(bc, op)(u_t, batched=True).numpy(),
    getattr(bc, op)(u_t, batched=False).numpy(),
    atol=tol,
    rtol=tol,
  )


@pytest.mark.parametrize("search", [False, True])
def test_inverse_rosenblatt_batched_matches_sequential(
  search: bool, monkeypatch: pytest.MonkeyPatch
) -> None:
  """The wave-scheduled inverse is a reordering, so it agrees bit-for-bit.

  The inverse cascade's dependency graph is actually 2-D -- a cell depends on
  one at a *different* tree level -- so the per-tree-level wavefront that works
  for pdf / rosenblatt does not apply, and the batched path groups cells by
  longest-path level of that graph instead. Every cell still consumes exactly
  the values it consumed sequentially, only sooner, so equality is exact rather
  than approximate. Many queries search a pair's prefix table for the cell that
  few read off whole lines of it, so a wave of several pairs may do the one
  where a single pair does the other.
  """
  from pyvinecopulib.torch import _vinecop_batched

  u_fit = banded_pseudo_obs(d=6, n=600, seed=302)
  cop_tll = fit_tll_vinecop(u_fit)
  bc = TorchVinecop.from_vinecop(cop_tll)
  w_t = torch.from_numpy(eval_grid(300, d=6, seed=312))
  if search:
    monkeypatch.setattr(_vinecop_batched, "_SEARCH_MIN_QUERIES", len(w_t) + 1)
  out_seq = bc.inverse_rosenblatt(w_t, batched=False)
  out_bat = bc.inverse_rosenblatt(w_t, batched=True)
  torch.testing.assert_close(out_bat, out_seq, atol=0.0, rtol=0.0)


@pytest.mark.parametrize("op", ["pdf", "rosenblatt"])
def test_batched_matches_cpp(op: str) -> None:
  """End to end: the batched cascade against `Vinecop` on the same fit.

  Parametrized over the op, which is all the two bodies differed in.
  `cache_integrals=False` for 1e-10 C++ parity.
  """
  cop_tll = fit_tll_vinecop(banded_pseudo_obs(d=8, n=1000, seed=320))
  bc = TorchVinecop.from_vinecop(cop_tll, cache_integrals=False)
  u_eval = eval_grid(400, d=8, seed=330)
  np.testing.assert_allclose(
    getattr(bc, op)(torch.from_numpy(u_eval), batched=True).numpy(),
    getattr(cop_tll, op)(u_eval),
    atol=1e-10,
    rtol=1e-10,
  )


@pytest.mark.parametrize("d", [5, 10])
def test_from_data_matches_from_vinecop(d: int) -> None:
  """``TorchVinecop.from_data(u, structure=structure)`` should agree with
  ``pv.Vinecop.from_data(u, controls=..., structure=structure)`` to machine
  precision. Note: this is the *fixed-structure* C++ path. Freely-selected
  C++ Vinecop.from_data produces a different pair-copula orientation per
  edge (the graph-traversal order during selection differs from the order
  used when the structure is passed in), so the comparison target is the
  fixed-structure refit.
  """
  u_fit = banded_pseudo_obs(d=d, n=1500, seed=400 + d)
  # First, get a structure (any TLL fit will do).
  structure = fit_tll_vinecop(u_fit).structure
  # Now refit C++ with that structure passed in.
  cop_cpp_fixed = pv.Vinecop.from_data(
    u_fit, controls=_TLL_CONTROLS, structure=structure
  )

  # Pin cache=False so the per-pair cascade is bisection-precise — needed
  # to match at 1e-9 (the cached path round-trips only to ~1e-3).
  bc_cpp = TorchVinecop.from_vinecop(cop_cpp_fixed, cache_integrals=False)
  bc_torch = TorchVinecop.from_data(
    torch.from_numpy(u_fit),
    structure=structure,
    controls=FitControlsTorchVinecop(cache_integrals=False),
  )

  u_eval = torch.from_numpy(eval_grid(400, d=d, seed=410 + d))
  np.testing.assert_allclose(
    bc_torch.pdf(u_eval).numpy(),
    bc_cpp.pdf(u_eval).numpy(),
    atol=1e-9,
    rtol=1e-9,
  )
  np.testing.assert_allclose(
    bc_torch.rosenblatt(u_eval).numpy(),
    bc_cpp.rosenblatt(u_eval).numpy(),
    atol=1e-9,
    rtol=1e-9,
  )
  np.testing.assert_allclose(
    bc_torch.inverse_rosenblatt(u_eval).numpy(),
    bc_cpp.inverse_rosenblatt(u_eval).numpy(),
    atol=1e-9,
    rtol=1e-9,
  )


def test_from_data_auto_selects_structure() -> None:
  """``from_data(structure=None)`` selects the R-vine natively in torch
  (``VinecopBase.select``, TLL, ``trunc_lvl=20``) and reuses the
  selection-time pairs — an exact port of ``pv.Vinecop.from_data``, so the
  selected structure (identical matrix encoding), the reoriented pairs, and
  the resulting density must all match."""
  u_fit = banded_pseudo_obs(d=5, n=1500, seed=777)
  cop_cpp = pv.Vinecop.from_data(
    u_fit,
    structure=None,
    var_types=[],
    controls=pv.FitControlsVinecop(
      family_set=[pv.families.tll], trunc_lvl=20, num_threads=1
    ),
  )
  got = TorchVinecop.from_data(
    torch.from_numpy(u_fit),
    controls=FitControlsTorchVinecop(cache_integrals=False),
  )
  # Identical structure, down to the matrix encoding.
  np.testing.assert_array_equal(
    np.asarray(got.structure.matrix), np.asarray(cop_cpp.structure.matrix)
  )
  # Identical density: same selection, same reused pairs (torch TLL matches
  # the ``Bicop`` TLL fit to machine precision), same flips.
  reference = TorchVinecop.from_vinecop(cop_cpp, cache_integrals=False)
  u_eval = torch.from_numpy(eval_grid(400, d=5, seed=778))
  np.testing.assert_allclose(
    got.pdf(u_eval).numpy(),
    reference.pdf(u_eval).numpy(),
    atol=1e-9,
    rtol=1e-9,
  )


def test_batched_to_device_invalidates() -> None:
  """``.to()`` should drop the lazily-built stacks so the next
  batched call rebuilds it on the new device."""
  u_fit = banded_pseudo_obs(d=5, n=500, seed=322)
  bc = TorchVinecop.from_vinecop(fit_tll_vinecop(u_fit))
  u_t = torch.from_numpy(eval_grid(50, d=5, seed=332))
  bc.pdf(u_t, batched=True)  # build the stacks
  assert bc._batched is not None
  bc.to(torch.float32)
  assert bc._batched is None
  # And the re-build on the new dtype produces a finite output.
  out = bc.pdf(u_t.to(torch.float32), batched=True)
  assert torch.isfinite(out).all()


def test_refitting_in_place_invalidates_the_batched_cache() -> None:
  """An in-place ``fit`` replaces the pairs the cache copied, so it must drop it.

  ``select`` gets this from ``_bind_vine``; ``fit`` keeps the structure, and a
  cache left behind answers from the previous fit's grids. The grad signature
  cannot notice -- a refit leaves every ``requires_grad`` flag alone.
  """
  u1 = banded_pseudo_obs(d=4, n=400, seed=901)
  u2 = banded_pseudo_obs(d=4, n=400, seed=902)
  vine = TorchVinecop.from_data(u1, controls=FitControlsTorchVinecop())
  u_t = torch.from_numpy(eval_grid(60, d=4, seed=903))

  stale = vine.pdf(u_t, batched=True).clone()  # cached under the first fit
  assert vine._batched is not None
  vine.fit(u2, FitControlsTorchVinecop())
  assert vine._batched is None

  refit_batched = vine.pdf(u_t, batched=True)
  torch.testing.assert_close(
    refit_batched, vine.pdf(u_t, batched=False), atol=1e-12, rtol=1e-12
  )
  # And it is actually the new vine, not the old one re-derived.
  assert not torch.allclose(refit_batched, stale)


def test_setting_pair_copulas_invalidates_the_batched_cache() -> None:
  """The write hook is the other way the pairs change under a cache.

  Both derived states go, and through the one ``_invalidate_batched`` the base
  declares: the compiled cascades hold copies of the grids exactly as the
  stacked state does, so a lane holding more than the base knows about
  overrides that hook rather than assigning to the slot behind it.
  """
  vine = TorchVinecop.from_data(
    banded_pseudo_obs(d=3, n=300, seed=911),
    controls=FitControlsTorchVinecop(),
  )
  u_t = torch.from_numpy(eval_grid(40, d=3, seed=912))
  vine.pdf(u_t, batched=True)
  assert vine._batched is not None
  vine._compiled["_logpdf"] = lambda u: u
  vine.set_pair_copulas(
    [
      [vine.get_pair_copula(t, e) for e in range(vine.d - t - 1)]
      for t in range(vine.trunc_lvl)
    ]
  )
  assert vine._batched is None
  assert vine._compiled == {}


@pytest.mark.parametrize("cache_integrals", [True, False])
def test_fit_and_from_data_agree_on_placement(cache_integrals: bool) -> None:
  """The two entry points to one fit must place their pairs the same way.

  ``from_data`` reads the device and dtype off ``u`` and hands them to each
  pair fit; ``fit`` and ``select`` are inherited and hand over neither, so a
  pair reads them back off the data -- which the vine has already placed on
  *itself*. That is what keeps a refit on the vine's own dtype, and it is why
  neither is a control: where a module lives is the module's property.
  """
  u = banded_pseudo_obs(d=3, n=300, seed=921)
  controls = FitControlsTorchVinecop(cache_integrals=cache_integrals)
  built = TorchVinecop.from_data(
    torch.as_tensor(u, dtype=torch.float32), controls=controls
  )
  assert built._pair_module(0, 0).interp_grid.values.dtype is torch.float32

  # Refitted from float64 data: the vine places it on itself first, so the
  # pairs stay float32 rather than following the argument.
  refitted = built.fit(torch.as_tensor(u, dtype=torch.float64), controls)
  pair = refitted._pair_module(0, 0)
  assert pair.interp_grid.values.dtype is torch.float32
  assert pair._cache_integrals is cache_integrals
  # A float32 module answering in float64 is the symptom this guards.
  assert refitted.pdf(torch.as_tensor(u, dtype=torch.float32)).dtype is (
    torch.float32
  )


# --------------------------------------------------------------------------- #
# User-facing input validation for TorchVinecop                                #
# --------------------------------------------------------------------------- #


def test_from_data_rejects_non_2d_u() -> None:
  """``TorchVinecop.from_data`` rejects 1-D / 3-D inputs."""
  structure = pv.RVineStructure.sample(5, seeds=[1])
  with pytest.raises(ValueError, match="must be 2-D"):
    TorchVinecop.from_data(
      torch.zeros(100, dtype=torch.float64), structure=structure
    )
  with pytest.raises(ValueError, match="must be 2-D"):
    TorchVinecop.from_data(
      torch.zeros(100, 5, 2, dtype=torch.float64), structure=structure
    )


def test_from_data_rejects_structure_dim_mismatch() -> None:
  """``TorchVinecop.from_data`` rejects ``structure.dim != u.shape[1]``."""
  structure = pv.RVineStructure.sample(5, seeds=[1])  # d=5
  with pytest.raises(ValueError, match="does not match"):
    TorchVinecop.from_data(
      torch.zeros(100, 7, dtype=torch.float64), structure=structure
    )


@pytest.mark.parametrize("op", ["pdf", "rosenblatt", "inverse_rosenblatt"])
def test_eval_rejects_wrong_input_shape(op: str) -> None:
  """Every eval entry point requires ``(n, d)`` and raises otherwise."""
  d = 5
  u_fit = banded_pseudo_obs(d=d, n=400, seed=520)
  bc = TorchVinecop.from_vinecop(fit_tll_vinecop(u_fit))
  fn = getattr(bc, op)
  with pytest.raises(ValueError):
    fn(torch.zeros(100, dtype=torch.float64))  # 1-D
  with pytest.raises(ValueError):
    fn(torch.zeros(100, d + 1, dtype=torch.float64))  # wrong second dim


# ---------------------------------------------------------------------------
# API alignment with pv.Vinecop (from_structure, sample, cdf, num_threads)
# ---------------------------------------------------------------------------


def test_from_structure_pair_copulas_matches_init() -> None:
  """from_structure(structure, pair_copulas) builds the same vine as
  TorchVinecop(pair_copulas, structure)."""
  rng = np.random.default_rng(0)
  U = rng.uniform(0.001, 0.999, (300, 3))
  cop = fit_tll_vinecop(U)
  pcs = [[TorchTllBicop.from_bicop(b) for b in row] for row in cop.pair_copulas]
  via_init = TorchVinecop(pair_copulas=pcs, structure=cop.structure)
  via_factory = TorchVinecop.from_structure(
    structure=cop.structure, pair_copulas=pcs
  )

  u_t = torch.from_numpy(U[:10])
  assert torch.allclose(via_init.pdf(u_t), via_factory.pdf(u_t))


def test_from_structure_empty_is_independence_vine() -> None:
  """No pair_copulas -> every edge is an independence TorchTllBicop;
  pdf is identically 1."""
  s = pv.RVineStructure.sample(4, seeds=[1, 2, 3, 4, 5])
  tv = TorchVinecop.from_structure(structure=s)
  u = torch.rand(50, 4, dtype=torch.float64)
  assert torch.allclose(
    tv.pdf(u), torch.ones(50, dtype=torch.float64), atol=1e-12
  )


def test_from_structure_matrix_path() -> None:
  """Matrix kwarg routes through RVineStructure.from_matrix."""
  s = pv.RVineStructure.sample(3, seeds=[1, 2, 3, 4, 5])
  mat = np.asarray(s.matrix, dtype=np.uint64)
  tv = TorchVinecop.from_structure(matrix=mat)
  assert tv.d == 3
  assert tv.trunc_lvl == 2


def test_from_structure_rejects_both_or_neither() -> None:
  s = pv.RVineStructure.sample(3, seeds=[1, 2, 3, 4, 5])
  with pytest.raises(ValueError, match="exactly one"):
    TorchVinecop.from_structure()
  with pytest.raises(ValueError, match="exactly one"):
    TorchVinecop.from_structure(
      structure=s, matrix=np.asarray(s.matrix, dtype=np.uint64)
    )


def test_simulate_seeded_reproducible() -> None:
  rng = np.random.default_rng(0)
  U = rng.uniform(0.001, 0.999, (300, 3))
  tv = TorchVinecop.from_vinecop(fit_tll_vinecop(U))

  a = tv.sample(n=200, seeds=[42])
  b = tv.sample(n=200, seeds=[42])
  assert torch.allclose(a, b)
  c = tv.sample(n=200, seeds=[43])
  assert not torch.allclose(a, c)


def test_simulate_qrng_runs_and_returns_uniforms() -> None:
  """qrng=True draws Halton/Sobol via pv.utils.sample_uniform, then
  pushes through inverse_rosenblatt. We check basic shape + range."""
  rng = np.random.default_rng(0)
  U = rng.uniform(0.001, 0.999, (300, 3))
  tv = TorchVinecop.from_vinecop(fit_tll_vinecop(U))

  s = tv.sample(n=500, qrng=True, seeds=[1, 2, 3])
  assert s.shape == (500, 3)
  assert (s > 0).all() and (s < 1).all()


def test_cdf_matches_cpp_within_mc_error() -> None:
  rng = np.random.default_rng(0)
  U = rng.uniform(0.001, 0.999, (300, 3))
  cop = fit_tll_vinecop(U)
  tv = TorchVinecop.from_vinecop(cop)
  query = torch.from_numpy(U[:10])

  cdf_torch = tv.cdf(query, N=20000, qrng=True, seeds=[1, 2, 3]).numpy()
  cdf_cpp = np.asarray(cop.cdf(U[:10], N=20000, seeds=[1, 2, 3]))
  # Both are MC estimates with N=20000; agree to ~3 sig figs.
  np.testing.assert_allclose(cdf_torch, cdf_cpp, atol=2e-2)


def test_pdf_accepts_num_threads_no_op() -> None:
  rng = np.random.default_rng(0)
  U = rng.uniform(0.001, 0.999, (200, 3))
  tv = TorchVinecop.from_vinecop(fit_tll_vinecop(U))
  u_t = torch.from_numpy(U[:10])
  p1 = tv.pdf(u_t, num_threads=1)
  p4 = tv.pdf(u_t, num_threads=4)
  assert torch.allclose(p1, p4)


def test_rosenblatt_inverse_rosenblatt_accept_num_threads() -> None:
  rng = np.random.default_rng(0)
  U = rng.uniform(0.001, 0.999, (200, 3))
  tv = TorchVinecop.from_vinecop(fit_tll_vinecop(U))
  u_t = torch.from_numpy(U[:5])
  # Just confirm the kwarg is accepted; behavior is identical.
  r1 = tv.rosenblatt(u_t, num_threads=1)
  r4 = tv.rosenblatt(u_t, num_threads=4)
  assert torch.allclose(r1, r4)
  ir1 = tv.inverse_rosenblatt(u_t, num_threads=1)
  ir4 = tv.inverse_rosenblatt(u_t, num_threads=4)
  assert torch.allclose(ir1, ir4)


def test_pdf_autograd_through_grid_param() -> None:
  """Grad flows through ``TorchVinecop.pdf`` to a ``TorchTllBicop`` grid value.

  Guards the Stage-2a cascade extraction onto ``VinecopBase``: ``pdf`` /
  ``rosenblatt`` must stay autograd-capable (only inverse / sample / cdf are
  wrapped in ``no_grad``), and the cascade must not detach pair outputs.
  """
  u_fit = banded_pseudo_obs(d=4, n=800, seed=700)
  cop = fit_tll_vinecop(u_fit)
  bc = TorchVinecop.from_vinecop(cop, cache_integrals=False)
  # The stored module, not what `get_pair_copula` hands the cascade: that is
  # the grid the parameters live on, and it is the same object here (this vine
  # is continuous, so nothing is wrapped).
  pair = bc._pair_module(0, 0)
  pair.interp_grid.values.requires_grad_(True)
  u = torch.from_numpy(eval_grid(64, d=4, seed=701))
  out = bc.pdf(u, batched=False)
  assert out.requires_grad
  out.sum().backward()
  grad = pair.interp_grid.values.grad
  assert grad is not None
  assert torch.isfinite(grad).all()
  assert grad.abs().sum() > 0


def test_conditional_cdf_raises() -> None:
  """``cdf`` with external covariates ``x`` is unsupported (raises)."""
  u_fit = banded_pseudo_obs(d=4, n=400, seed=710)
  bc = TorchVinecop.from_vinecop(fit_tll_vinecop(u_fit))
  u = torch.from_numpy(eval_grid(5, d=4, seed=711))
  x = torch.zeros(5, 1, dtype=torch.float64)
  with pytest.raises(NotImplementedError, match="Conditional cdf"):
    bc.cdf(u, x=x)


def test_sample_conditional_requires_row_per_sample() -> None:
  """``sample(n, x=...)`` requires exactly one covariate row per sample."""
  u_fit = banded_pseudo_obs(d=3, n=400, seed=712)
  bc = TorchVinecop.from_vinecop(fit_tll_vinecop(u_fit))
  x = torch.zeros(4, 1, dtype=torch.float64)
  with pytest.raises(ValueError, match="one row per observation"):
    bc.sample(10, x=x)


def test_batched_cache_stays_out_of_the_state_dict() -> None:
  # The batched state is a memo derived from the pair copulas, not part of
  # the model. Registering it as a child module would put derived buffers in
  # every checkpoint taken after a batched call, and `load_state_dict` on a
  # fresh model would then reject them as unexpected keys.
  rng = np.random.default_rng(0)
  d = 4
  u = pv.to_pseudo_obs(
    rng.standard_normal((400, d)) @ rng.standard_normal((d, d))
  )
  cpp = pv.Vinecop.from_data(
    u, controls=pv.FitControlsVinecop(family_set=[pv.families.tll])
  )
  vine = TorchVinecop.from_vinecop(cpp)
  data = torch.as_tensor(u)

  keys_before = set(vine.state_dict())
  vine.pdf(data, batched=True)
  vine.rosenblatt(data, batched=True)
  assert set(vine.state_dict()) == keys_before

  fresh = TorchVinecop.from_vinecop(cpp)
  fresh.load_state_dict(vine.state_dict(), strict=True)
  torch.testing.assert_close(fresh.pdf(data), vine.pdf(data))


# --- gradients ---------------------------------------------------------------- #


def _central_fd(
  fn: Callable[[torch.Tensor], torch.Tensor],
  q: torch.Tensor,
  eps: float = 1e-6,
) -> torch.Tensor:
  """Central finite differences of a scalar-per-row function in every column."""
  fd = torch.zeros_like(q)
  with torch.no_grad():
    for j in range(q.shape[1]):
      hi, lo = q.clone(), q.clone()
      hi[:, j] += eps
      lo[:, j] -= eps
      fd[:, j] = (fn(hi) - fn(lo)) / (2 * eps)
  return fd


@pytest.mark.parametrize("cache_integrals", [True, False])
@pytest.mark.parametrize("batched", [False, True])
def test_pdf_gradient_matches_finite_differences(
  cache_integrals: bool, batched: bool
) -> None:
  """`d pdf / d u` must be right on all four (cache, batched) paths.

  It was not: with `cache_integrals=True` the cached `hfunc1` / `hfunc2` were
  evaluated under `torch.no_grad()`, so the cascade's conditioning arguments were
  detached and only the final density factors contributed. The error was 111% of
  the largest finite-difference entry — and only on the non-batched path, because
  the batched level calls the interpolation primitives directly and was never
  wrapped. So
  the two paths silently disagreed on gradients while agreeing on values.

  Query points are drawn away from the grid nodes: the interpolant is piecewise
  bilinear, so a finite difference straddling a knot compares two different
  polynomials.
  """
  cop = fit_tll_vinecop(banded_pseudo_obs(d=5, n=400, seed=4))
  bc = TorchVinecop.from_vinecop(cop, cache_integrals=cache_integrals)
  q = torch.from_numpy(
    np.random.default_rng(23).uniform(0.15, 0.85, size=(8, 5))
  )

  x = q.clone().requires_grad_(True)
  (grad,) = torch.autograd.grad(bc.pdf(x, batched=batched).sum(), x)
  fd = _central_fd(lambda uu: bc.pdf(uu, batched=batched), q)

  assert grad is not None
  rel = (grad - fd).abs().max().item() / fd.abs().max().item()
  assert rel < 1e-6, f"cache={cache_integrals} batched={batched}: {rel:.3e}"


def test_cached_and_uncached_gradients_agree_in_direction() -> None:
  """Bounded, not equal: with a cache the surrogate *is* the model.

  The cached members interpolate a table of the integrals bilinearly, so their
  derivative is the surrogate's, not the exact integral's. That difference is
  the same order as the documented value gap, so pin the agreement as a
  direction rather than a value.
  """
  cop = fit_tll_vinecop(banded_pseudo_obs(d=4, n=400, seed=5))
  q = torch.from_numpy(
    np.random.default_rng(24).uniform(0.15, 0.85, size=(16, 4))
  )
  grads = []
  for cache in (True, False):
    bc = TorchVinecop.from_vinecop(cop, cache_integrals=cache)
    x = q.clone().requires_grad_(True)
    (g,) = torch.autograd.grad(bc.pdf(x, batched=False).sum(), x)
    grads.append(g.flatten())

  cosine = torch.nn.functional.cosine_similarity(grads[0], grads[1], dim=0)
  assert cosine.item() > 0.99, cosine.item()


def test_the_batched_cache_rebuilds_when_grad_tracking_changes() -> None:
  """`requires_grad_` after a batched call must not leave a stale cache.

  The cache copies each pair's grid into a stacked tensor and `requires_grad_`
  mutates a flag in place, so flipping it afterwards used to leave the copy
  behind. It did not raise where it was read: the batched cascade returned a
  value detached from the grid, and it surfaced as torch's generic "does not
  require grad" out of `backward()`. Both orderings must now give the same
  gradient, and it must equal the non-batched one.
  """
  fitted = fit_tll_vinecop(banded_pseudo_obs(d=3, n=600, seed=900))
  u = torch.from_numpy(eval_grid(48, d=3, seed=901))

  def lift() -> TorchVinecop:
    return TorchVinecop.from_vinecop(fitted, cache_integrals=False)

  cop = lift()
  # Build the cache first -- the ordering a caller hits by evaluating before
  # optimize -- then start tracking the grid.
  cached = cop.pdf(u, batched=True)
  assert not cached.requires_grad
  pair = cast("TorchTllBicop", cop.get_pair_copula(0, 0))
  values = pair.interp_grid.values
  values.requires_grad_(True)

  (g_batched,) = torch.autograd.grad(cop.pdf(u, batched=True).sum(), values)
  (g_plain,) = torch.autograd.grad(cop.pdf(u, batched=False).sum(), values)
  assert float(g_batched.abs().sum()) > 0.0
  torch.testing.assert_close(g_batched, g_plain, rtol=1e-10, atol=1e-12)

  # The other ordering agrees, so neither is the special case.
  other = lift()
  other_pair = cast("TorchTllBicop", other.get_pair_copula(0, 0))
  other_values = other_pair.interp_grid.values
  other_values.requires_grad_(True)
  (g_first,) = torch.autograd.grad(
    other.pdf(u, batched=True).sum(), other_values
  )
  torch.testing.assert_close(g_batched, g_first, rtol=1e-10, atol=1e-12)


#: Cumulative atom masses of a Binomial(4, 0.5) count variable: its top atom
#: reaches ``F(x) = 1`` and its bottom ``F(x^-) = 0``, both places where the
#: cascade's clamp and a pair copula's own trimming have to agree.
_COUNT_CDF = np.cumsum([1.0, 4.0, 6.0, 4.0, 1.0]) / 16.0


def _discrete_data(
  var_types: list[str], n: int = 1500, seed: int = 3
) -> np.ndarray:
  """An ``(n, d + k)`` sample: counts at ``"d"``, continuous ranks at ``"c"``."""
  rng = np.random.default_rng(seed)
  d = len(var_types)
  base = rng.standard_normal((n, 1))
  z = 0.7 * base + 0.7 * rng.standard_normal((n, d))
  values, limits = [], []
  for j, t in enumerate(var_types):
    p = pv.to_pseudo_obs(z[:, [j]]).ravel()
    if t == "d":
      level = np.searchsorted(_COUNT_CDF[:-1], p)
      values.append(_COUNT_CDF[level])
      limits.append(np.where(level > 0, _COUNT_CDF[level - 1], 0.0))
    else:
      values.append(p)
  return np.column_stack(values + limits)


def _discrete_vinecop(var_types: list[str], u: np.ndarray) -> pv.Vinecop:
  return pv.Vinecop.from_data(u, var_types=var_types, controls=_TLL_CONTROLS)


@pytest.mark.parametrize(
  "var_types", [["d", "c", "c"], ["c", "d", "d"], ["d", "d", "d"]]
)
def test_from_vinecop_matches_discrete_vinecop(var_types: list[str]) -> None:
  # A discrete C++ vine lifted into torch. The stored grids are continuous and
  # `DiscreteBicop` supplies the mixed-discrete surface, reading each atom's
  # probability off the same grid the reference reads it off -- so what is
  # compared is one quantity summed in two orders: measured 5.9e-14 / 2.7e-14
  # / 2.7e-15 relative across the three type patterns. Differencing four `cdf`
  # values instead amplifies by `4 / (w1 w2)` and gives 8.5e-8.
  u = _discrete_data(var_types)
  cop = _discrete_vinecop(var_types, u)
  bc = TorchVinecop.from_vinecop(cop)
  assert bc.var_types == var_types
  u_t = torch.from_numpy(u)
  np.testing.assert_allclose(
    bc.pdf(u_t).numpy(), cop.pdf(u), atol=1e-12, rtol=1e-12
  )
  np.testing.assert_allclose(
    bc.rosenblatt(u_t, randomize_discrete=False).numpy(),
    cop.rosenblatt(u, randomize_discrete=False),
    atol=1e-12,
    rtol=1e-12,
  )


def _first_discrete_edge(
  vine: TorchVinecop,
) -> tuple[int, int, tuple[str, str]]:
  """The first edge whose variable types include an atom.

  Which edge that is depends on the selected structure, so it has to be looked
  up rather than assumed: a `["d", "c", "c"]` vine may well pair its two
  continuous variables at ``(0, 0)``.
  """
  for tree in range(vine.trunc_lvl):
    for edge in range(vine.d - 1 - tree):
      types = vine.pair_var_types(tree, edge)
      if "d" in types:
        return tree, edge, types
  raise AssertionError("no discrete edge in a vine with discrete variables")


def _pair_edge(types: tuple[str, str], seed: int) -> torch.Tensor:
  """A pair-copula input for an edge with the given variable types.

  The pair contract is the expanded four-column layout `[u1, u2, u1^-, u2^-]`
  whenever either argument has atoms, and a continuous argument's left limit is
  its own value. Atoms are `0.125` wide, what eight equiprobable levels give,
  so the quotients are the ones a fitted count vine evaluates.
  """
  rng = np.random.default_rng(seed)
  width = 0.125
  vals = rng.uniform(0.2 + width, 0.95, size=(300, 2))
  limits = [
    vals[:, j] - width if ty == "d" else vals[:, j]
    for j, ty in enumerate(types)
  ]
  return torch.from_numpy(np.column_stack([vals[:, 0], vals[:, 1], *limits]))


@pytest.mark.parametrize(
  "var_types", [["d", "c", "c"], ["c", "d", "d"], ["d", "d", "d"]], ids=str
)
def test_the_integral_cache_is_allowed_on_a_discrete_vine(
  var_types: list[str],
) -> None:
  """A discrete vine takes the cache like any other, and agrees without it.

  It used to be refused: the cache was a bilinear interpolation of tabulated
  integrals, and a discrete edge reads its density from *differences* over an
  atom's width -- 38% maximum relative error on a ``("d","d")`` density. The
  tables are exact now, so both modes difference the same quantity and
  differ only in the order its terms are summed. The pin is that agreement
  rather than a refusal.
  """
  u = _discrete_data(var_types, n=400, seed=6)
  cop = _discrete_vinecop(var_types, u)
  u_t = torch.from_numpy(u)

  cached = TorchVinecop.from_vinecop(cop, cache_integrals=True)
  plain = TorchVinecop.from_vinecop(cop, cache_integrals=False)
  assert cached._pair_module(0, 0)._cache_integrals
  assert not plain._pair_module(0, 0)._cache_integrals
  # `None` no longer resolves differently for a discrete vine.
  assert TorchVinecop.from_vinecop(cop)._pair_module(0, 0)._cache_integrals

  # Tier one, and the tight one: at the pair level the two modes are the same
  # formula summed differently, so this is where a cache regression shows -- the
  # bilinear cache this replaced read 38% here.
  tree, edge_ix, types = _first_discrete_edge(cached)
  edge = _pair_edge(types, seed=61)
  for method in ("pdf", "hfunc1", "hfunc2"):
    torch.testing.assert_close(
      getattr(cached._pair_module(tree, edge_ix).with_var_types(types), method)(
        edge
      ),
      getattr(plain._pair_module(tree, edge_ix).with_var_types(types), method)(
        edge
      ),
      rtol=1e-12,
      atol=1e-13,
    )

    # Tier two: the vine. Looser than the pair's because the discrete cascade
    # amplifies -- tree 1's atom widths are themselves differences of tree 0's
    # h-functions -- but only to 1.6e-13 relative, measured, since both modes
    # difference the same exact distribution function and only the summation
    # order separates them.
    #
    # `rosenblatt` needs its randomization pinned. It jitters the discrete
    # columns by default, so two calls on the *same* vine disagree by O(10) --
    # comparing two vines without pinning it measures the draw, not the cache.
    torch.testing.assert_close(
      cached.pdf(u_t), plain.pdf(u_t), rtol=1e-11, atol=1e-10
    )
    torch.testing.assert_close(
      cached.rosenblatt(u_t, randomize_discrete=False),
      plain.rosenblatt(u_t, randomize_discrete=False),
      rtol=1e-11,
      atol=1e-10,
    )


def test_from_structure_keeps_discrete_var_types() -> None:
  s = pv.RVineStructure.sample(3, seeds=[1, 2, 3, 4, 5])
  vine = TorchVinecop.from_structure(structure=s, var_types=["c", "d", "c"])
  assert vine.var_types == ["c", "d", "c"]
  # An independence vine has density 1 whatever the variable types are, and the
  # discrete edges still consume the four-column input.
  u = _discrete_data(["c", "d", "c"], n=64, seed=5)
  np.testing.assert_allclose(
    vine.pdf(torch.from_numpy(u)).numpy(), np.ones(64), atol=1e-12
  )


@pytest.mark.parametrize("var_types", [["d", "c"], ["c", "d"], ["d", "d"]])
def test_the_discrete_pair_fit_reproduces_the_compiled_grid(
  var_types: list[str],
) -> None:
  """The fitted grid itself, not the vine that hosts it.

  ``TllBicop::fit`` selects the bandwidth from randomly-jittered ranks and then
  fits on the *latent sample* drawn with it, so a discrete fit needs both steps.
  ``TorchTllBicop.from_data`` reuses the compiled ``find_latent_sample`` for the
  second, since it is a stochastic iterative reconstruction over a spatial index
  and a reimplementation would put this parity at its mercy rather than at the
  same code's. Measured 1.5e-13 / 1.4e-13 / 5.5e-14.
  """
  u = _discrete_data(var_types, n=2000, seed=5)
  # The pair contract is the expanded four-column layout: a continuous column
  # is its own left limit.
  k, limits = 0, []
  for j, ty in enumerate(var_types):
    if ty == "d":
      limits.append(u[:, 2 + k])
      k += 1
    else:
      limits.append(u[:, j])
  u4 = np.column_stack([u[:, 0], u[:, 1], *limits])

  ref = pv.Bicop.from_data(u, controls=_TLL_BICOP, var_types=var_types)
  bc = TorchTllBicop.from_data(
    torch.from_numpy(u4), cache_integrals=False, var_types=var_types
  )
  np.testing.assert_allclose(
    bc.interp_grid.values.numpy(),
    np.asarray(ref.parameters),
    rtol=1e-12,
    atol=1e-12,
  )


def _many_level_data(n: int, seed: int) -> tuple[np.ndarray, list[str]]:
  """A mixed ``(n, d + k)`` sample shaped like the wind data set.

  Three discrete variables with 12, 31 and 10 levels, then five continuous
  ones, two of which repeat their values as rounded measurements do. From the
  second tree on, the atoms put a crowd of h-function values within rounding
  of each other, and the repeated values exact ties, which is where the two
  lanes' last bits could reorder a discrete fit's ranks or latent draw.
  """
  rng = np.random.default_rng(seed)
  d = 8
  a = rng.standard_normal((d, d))
  cov = a @ a.T + d * np.eye(d)
  sd = np.sqrt(np.diag(cov))
  z = rng.multivariate_normal(np.zeros(d), cov / np.outer(sd, sd), size=n)
  values, limits = [], []
  for j, levels in enumerate([12, 31, 10, 0, 0, 0, 0, 0]):
    p = pv.to_pseudo_obs(z[:, [j]]).ravel()
    if levels:
      k = np.floor(levels * p)
      values.append((k + 1) / levels)
      limits.append(k / levels)
    elif j in (3, 4):
      values.append((np.floor(200 * p) + 0.5) / 200)
    else:
      values.append(p)
  return np.column_stack(values + limits), ["d"] * 3 + ["c"] * 5


def test_a_mixed_vine_fits_alike_in_both_lanes_at_every_tree() -> None:
  """Selected or refitted on its structure, in either lane, a mixed vine is one.

  Within the core lane the refit equals the selection bit for bit: a pair is
  fitted in its own order and its masses are read symmetrically. Across lanes
  the first tree agrees to the parity ``test_from_data_matches_cpp`` holds a
  pair to.
  From the second tree on, each discrete edge carries such a difference on
  with the gain of its soft ranks, about ``1e5`` on this vine -- a first-tree
  difference of ``7e-14`` between the lanes reaches ``5e-9`` by the fourth
  tree on x86, and the fourth tree reaches ``2e-8`` on macOS arm64. So the
  whole vine agrees to ``1e-6``: continuously, never by the jump a redrawn
  latent sample was.
  """
  u, var_types = _many_level_data(n=2000, seed=8)
  cop = pv.Vinecop.from_data(u, var_types=var_types, controls=_TLL_CONTROLS)
  refit = pv.Vinecop.from_data(
    u, _TLL_CONTROLS, structure=cop.structure, var_types=var_types
  )
  torch_fits = {
    kind: TorchVinecop.from_data(
      torch.from_numpy(u),
      structure=structure,
      var_types=var_types,
      controls=FitControlsTorchVinecop(),
    )
    for kind, structure in [("selection", None), ("refit", cop.structure)]
  }

  def grid(fit: pv.Vinecop | TorchVinecop, tree: int, edge: int) -> np.ndarray:
    if isinstance(fit, TorchVinecop):
      return fit._pair_module(tree, edge).interp_grid.values.numpy()
    return np.asarray(fit.get_pair_copula(tree, edge).parameters)

  fits: dict[str, pv.Vinecop | TorchVinecop] = {
    "compiled refit": refit,
    **{f"torch {kind}": fit for kind, fit in torch_fits.items()},
  }
  for name, fit in fits.items():
    np.testing.assert_array_equal(fit.matrix, cop.matrix, err_msg=name)
    for tree in range(cop.trunc_lvl):
      for edge in range(cop.dim - tree - 1):
        bound = (
          0.0 if name == "compiled refit" else 1e-11 if tree == 0 else 1e-6
        )
        np.testing.assert_allclose(
          grid(fit, tree, edge),
          grid(cop, tree, edge),
          rtol=bound,
          atol=bound,
          err_msg=f"{name}: tree {tree}, edge {edge}",
        )
  np.testing.assert_allclose(
    torch_fits["selection"].pdf(torch.from_numpy(u)).numpy(),
    cop.pdf(u),
    rtol=1e-6,
  )


def test_a_discrete_pair_fit_moves_continuously_with_its_data() -> None:
  """Rounding-sized changes to a discrete pair's data move its fit as little.

  The torch mirror of vinecopulib's test: a continuous argument crowding
  below 1 with gaps around ``1e-11``, refitted after a relative error of up to
  ``1e-13`` keyed on each value, as rounding is. Any threshold on those gaps
  would be straddled, and a redrawn latent sample moved the grid by about 10.
  Both lanes move it by up to ``2e-6`` relative over eight such errors, hence
  the relative bound: the grid spans thirty orders of magnitude.
  """
  rng = np.random.default_rng(11)
  z = rng.multivariate_normal([0.0, 0.0], [[1.0, 0.7], [0.7, 1.0]], size=2000)
  u = pv.to_pseudo_obs(z)
  k = np.ceil(12 * u[:, 0])
  c = u[:, 1].copy()
  crowd = np.arange(0, len(c), 4)
  c[crowd] = 1 - 0.9e-6 - crowd * 1e-11 * (1 + 0.5 * np.sin(crowd))
  data = np.column_stack([k / 12, c, (k - 1) / 12, c])

  def fit(x: np.ndarray) -> np.ndarray:
    pair = TorchTllBicop.from_data(
      torch.from_numpy(x), var_types=["d", "c"], cache_integrals=False
    )
    return pair.interp_grid.values.numpy()

  base = fit(data)
  for rep in range(1, 4):
    bits = data.view(np.uint64) ^ np.uint64(rep)
    key = (bits * np.uint64(0xBF58476D1CE4E5B9)) ^ (bits >> np.uint64(31))
    xi = (key >> np.uint64(11)).astype(np.float64) / 2.0**53 * 2 - 1
    noisy = np.minimum(data * (1 + 1e-13 * xi), 1.0)
    noisy[:, 3] = noisy[:, 1]
    np.testing.assert_allclose(fit(noisy), base, rtol=1e-5, atol=0.0)


@pytest.mark.parametrize("seed", [7, 18, 30, 36])
@pytest.mark.parametrize("types", [["c", "c"], ["d", "c"], ["d", "d"]])
def test_a_pair_fit_does_not_depend_on_argument_order(
  seed: int, types: list[str]
) -> None:
  """A pair fitted with its arguments swapped and then flipped is the same fit.

  Bit for bit, since both lanes fit a pair in its own order and transpose the
  grid back, and near independence, where the maximal correlation behind the
  bandwidth used to depend on which argument ACE updated first. Checked
  against the compiled fit as well, which orders the pair the same way
  (vinecopulib#799).
  """
  u = np.random.default_rng(seed).uniform(size=(1000, 2))
  upper, lower = np.ceil(12 * u) / 12, np.floor(12 * u) / 12
  if types == ["c", "c"]:
    data = u
  elif types == ["d", "c"]:
    data = np.column_stack([upper[:, 0], u[:, 1], lower[:, 0], u[:, 1]])
  else:
    data = np.column_stack([upper, lower])
  swapped = data[:, [1, 0, 3, 2]] if data.shape[1] == 4 else data[:, [1, 0]]

  def fit(x: np.ndarray, var_types: list[str]) -> np.ndarray:
    pair = TorchTllBicop.from_data(
      torch.from_numpy(x), var_types=var_types, cache_integrals=False
    )
    return pair.interp_grid.values.numpy()

  direct = fit(data, types)
  reversed_ = fit(swapped, types[::-1]).T
  np.testing.assert_array_equal(reversed_, direct)
  compiled = pv.Bicop.from_data(data, controls=_TLL_BICOP, var_types=types)
  np.testing.assert_allclose(
    direct, np.asarray(compiled.parameters), rtol=1e-10, atol=1e-10
  )


@pytest.mark.parametrize("mixed", [False, True])
@pytest.mark.parametrize("batched_fit", [False, True])
def test_a_selected_vine_equals_a_refit_of_its_structure(
  batched_fit: bool, mixed: bool
) -> None:
  """Selection and a refit of the selected structure hold the same pairs.

  Selection fits each pair in the search's orientation and flips it into the
  structure's. A pair is fitted in its own order, and its masses treat the two
  arguments alike, so the two agree bit for bit when each pair is fitted alone,
  every h-function passed on included -- discrete variables too. A batched fit
  stacks a level's pairs, and the kernels a stack is reduced with are chosen by
  its size and differ between machines (AGENTS.md), so there the two agree to
  rounding, which a mixed vine's discrete edges carry on as they carry any
  rounding: up to ``1e-6``, as in
  ``test_a_mixed_vine_fits_alike_in_both_lanes_at_every_tree``.
  """
  if mixed:
    data, var_types = _many_level_data(n=600, seed=3)
    u = torch.as_tensor(data)
  else:
    rng = np.random.default_rng(3)
    mix = np.full((5, 5), 0.4)
    np.fill_diagonal(mix, 1.0)
    u = torch.as_tensor(pv.to_pseudo_obs(rng.standard_normal((500, 5)) @ mix))
    var_types = None
  controls = FitControlsTorchVinecop(batched_fit=batched_fit)
  selected = TorchVinecop.from_data(u, controls, var_types=var_types)
  refit = TorchVinecop.from_data(
    u, controls, structure=selected.structure, var_types=var_types
  )
  for t in range(selected.trunc_lvl):
    for e in range(selected.dim - t - 1):
      tolerance = (1e-6 if mixed else 1e-12) if batched_fit else 0.0
      torch.testing.assert_close(
        refit._pair_module(t, e).interp_grid.values,
        selected._pair_module(t, e).interp_grid.values,
        rtol=tolerance,
        atol=0.0,
      )


@pytest.mark.parametrize("types", [["c", "c"], ["d", "c"], ["d", "d"]])
def test_a_pair_fit_does_not_depend_on_its_data_layout(
  types: list[str],
) -> None:
  """The same data, contiguous or as a strided view, give the same fit.

  The bandwidth search reduces along the sample, and a strided column sums in
  another order, so the layout of a tensor would otherwise choose between two
  bandwidths a few ulps apart -- which a discrete edge's later trees amplify.
  """
  u = np.random.default_rng(18).uniform(size=(1000, 2))
  upper, lower = np.ceil(12 * u) / 12, np.floor(12 * u) / 12
  if types == ["c", "c"]:
    data = torch.from_numpy(u)
  elif types == ["d", "c"]:
    data = torch.from_numpy(
      np.column_stack([upper[:, 0], u[:, 1], lower[:, 0], u[:, 1]])
    )
  else:
    data = torch.from_numpy(np.column_stack([upper, lower]))
  strided = data.t().contiguous().t()
  assert not strided.is_contiguous()

  def fit(x: torch.Tensor) -> torch.Tensor:
    return TorchTllBicop.from_data(
      x, var_types=types, cache_integrals=False
    ).interp_grid.values

  torch.testing.assert_close(fit(strided), fit(data), rtol=0.0, atol=0.0)


@pytest.mark.parametrize("noisy_column", [0, 1])
def test_a_discrete_pair_fit_ignores_rounding_noise_in_its_ties(
  noisy_column: int,
) -> None:
  """Ties split by a few ulps fit the same pair as exact ones.

  The mirror of vinecopulib's own two tests: the noise splits either an
  atom's rows or the repeated values of the continuous argument. Checked
  against both the exact fit and the compiled fit of the same noisy data.
  """
  rng = np.random.default_rng(3)
  z = rng.multivariate_normal([0.0, 0.0], [[1.0, 0.6], [0.6, 1.0]], size=3000)
  u = pv.to_pseudo_obs(z)
  k = np.floor(31 * u[:, 0])
  c = (np.floor(200 * u[:, 1]) + 0.5) / 200 if noisy_column else u[:, 1]
  exact = np.column_stack([(k + 1) / 31, c, k / 31, c])
  noisy = exact.copy()
  step = (np.arange(len(u)) % 9 - 4) * np.finfo(float).eps
  if noisy_column:
    noisy[:, 1] = noisy[:, 3] = exact[:, 1] * (1 + step)
  else:
    noisy[:, 0] = np.minimum(exact[:, 0] * (1 + step), 1.0)
    noisy[:, 2] = exact[:, 2] * (1 - step)

  def fit(x: np.ndarray) -> np.ndarray:
    pair = TorchTllBicop.from_data(
      torch.from_numpy(x), var_types=["d", "c"], cache_integrals=False
    )
    return pair.interp_grid.values.numpy()

  torch_noisy = fit(noisy)
  np.testing.assert_allclose(torch_noisy, fit(exact), rtol=1e-10, atol=1e-10)
  compiled = pv.Bicop.from_data(
    noisy[:, :3], controls=_TLL_BICOP, var_types=["d", "c"]
  )
  np.testing.assert_allclose(
    torch_noisy, np.asarray(compiled.parameters), rtol=1e-10, atol=1e-10
  )


@pytest.mark.parametrize("var_types", [["d", "c", "c"], ["d", "d", "d"]])
def test_from_data_matches_discrete_vinecop(var_types: list[str]) -> None:
  # End to end: the torch TLL fit on data with atoms, against the compiled vine
  # fitted on the same data with the same structure. Measured 2.0e-14 / 5.6e-14.
  u = _discrete_data(var_types)
  cop = _discrete_vinecop(var_types, u)
  bc = TorchVinecop.from_data(
    torch.from_numpy(u),
    var_types=var_types,
    controls=FitControlsTorchVinecop(),
  )
  assert np.array_equal(
    np.asarray(bc.structure.matrix), np.asarray(cop.structure.matrix)
  )
  u_t = torch.from_numpy(u)
  np.testing.assert_allclose(
    bc.pdf(u_t).numpy(), cop.pdf(u), atol=1e-12, rtol=1e-12
  )
  np.testing.assert_allclose(
    bc.rosenblatt(u_t, randomize_discrete=False).numpy(),
    cop.rosenblatt(u, randomize_discrete=False),
    atol=1e-12,
    rtol=1e-12,
  )


@pytest.mark.parametrize("cache", [False, True])
@pytest.mark.parametrize(
  "var_types",
  [
    ["d", "c", "c"],
    ["c", "d", "d"],
    ["d", "d", "d"],
    ["c", "d", "c", "d", "d"],
  ],
  ids=str,
)
def test_discrete_vine_takes_the_batched_path(
  var_types: list[str], cache: bool
) -> None:
  """A discrete vine's stacked cascade computes what the per-edge one does.

  Each level gathers the left limits through the same wiring as the values,
  and each quotient is the pair's own expression with its per-row
  ``DELTA_MIN`` split taken as a ``where``, so the two agree to rounding --
  measured 1.8e-15 on the log-density and 8.9e-16 on the transform. The
  inverse reads no left limit and stays a reordering, so it is exact.
  """
  u = _discrete_data(var_types, n=600, seed=8)
  cop = _discrete_vinecop(var_types, u)
  bc = TorchVinecop.from_vinecop(cop, cache_integrals=cache)
  u_t = torch.from_numpy(u)
  logpdf = bc.logpdf(u_t, batched=True)
  assert bc._batched is not None
  torch.testing.assert_close(
    logpdf, bc.logpdf(u_t, batched=False), rtol=1e-13, atol=1e-13
  )
  np.testing.assert_allclose(
    bc.pdf(u_t, batched=True).numpy(), cop.pdf(u), rtol=1e-12, atol=1e-12
  )
  # The randomization draws the same uniforms on both paths, so it is pinned by
  # the seed rather than switched off.
  for randomize in (False, True):
    torch.testing.assert_close(
      bc.rosenblatt(u_t, batched=True, randomize_discrete=randomize, seeds=[4]),
      bc.rosenblatt(
        u_t, batched=False, randomize_discrete=randomize, seeds=[4]
      ),
      rtol=1e-13,
      atol=1e-13,
    )
  w = u_t[:, : len(var_types)]
  torch.testing.assert_close(
    bc.inverse_rosenblatt(w, batched=True),
    bc.inverse_rosenblatt(w, batched=False),
    atol=0.0,
    rtol=0.0,
  )


def test_discrete_batched_gradient_matches_the_per_edge_one() -> None:
  """The stacked quotients carry the gradient the per-edge ones do.

  Every branch a row does not take is still evaluated, so each division is
  guarded where its branch is not selected: an unguarded one puts ``inf`` in
  the discarded branch, and ``where`` turns that into a NaN gradient.
  """
  var_types = ["c", "d", "c", "d"]
  u = _discrete_data(var_types, n=500, seed=12)
  cop = _discrete_vinecop(var_types, u)
  u_t = torch.from_numpy(u)
  grads = []
  for batched in (True, False):
    bc = TorchVinecop.from_vinecop(cop)
    grids = [
      bc._pair_module(t, e).interp_grid.values.requires_grad_(True)
      for t in range(bc.trunc_lvl)
      for e in range(bc.d - t - 1)
    ]
    total = bc.logpdf(u_t, batched=batched).sum()
    grads.append(
      torch.cat([g.flatten() for g in torch.autograd.grad(total, grids)])
    )
  assert torch.isfinite(grads[0]).all()
  torch.testing.assert_close(grads[0], grads[1], rtol=1e-12, atol=1e-12)


def test_discrete_vine_round_trips_through_pickle() -> None:
  # `var_types` is plain Python state on the vine, and the per-edge type table
  # is derived from it at bind time — so both have to survive a round trip, or a
  # reloaded vine would evaluate a continuous density on the same data.
  var_types = ["d", "c", "c"]
  u = _discrete_data(var_types, n=400, seed=9)
  bc = TorchVinecop.from_vinecop(_discrete_vinecop(var_types, u))
  clone = pickle.loads(pickle.dumps(bc))
  assert clone.var_types == var_types
  assert clone.pair_var_types(0, 0) == bc.pair_var_types(0, 0)
  u_t = torch.from_numpy(u)
  np.testing.assert_array_equal(clone.pdf(u_t).numpy(), bc.pdf(u_t).numpy())


def test_compile_flag_defaults_off_and_survives_a_round_trip() -> None:
  """`compile_cascades` is off unless asked for, and is a cache, not state."""
  u_fit = banded_pseudo_obs(d=4, n=400, seed=71)
  cop_tll = fit_tll_vinecop(u_fit)
  bc = TorchVinecop.from_vinecop(cop_tll)
  assert bc.compile_cascades is False
  assert TorchVinecop.from_data(
    torch.from_numpy(u_fit), controls=FitControlsTorchVinecop(compile=True)
  ).compile_cascades

  bc.compile_cascades = True
  # The state is everything but the cache -- `__getstate__` cannot lean on an
  # inherited one, which `nn.Module` only grew in torch 2.1 and `object` in
  # Python 3.11, below both of this project's floors.
  state = bc.__getstate__()
  assert state["_compiled"] == {}
  assert {"_parameters", "_buffers", "_modules"} <= set(state)
  # Nothing is compiled until a cascade runs, so this round-trips either way.
  again = pickle.loads(pickle.dumps(bc))
  assert again.compile_cascades is True
  torch.testing.assert_close(
    again.pdf(torch.from_numpy(eval_grid(64, d=4, seed=72)), batched=False),
    bc.pdf(torch.from_numpy(eval_grid(64, d=4, seed=72)), batched=False),
    atol=0.0,
    rtol=0.0,
  )


@pytest.mark.compile
@pytest.mark.parametrize("op", ("pdf", "rosenblatt", "inverse_rosenblatt"))
def test_compiled_cascades_match_eager(op: str) -> None:
  """Inductor fuses the cascade; it does not change what the cascade computes."""
  u_fit = banded_pseudo_obs(d=4, n=400, seed=73)
  bc = TorchVinecop.from_vinecop(fit_tll_vinecop(u_fit))
  u_t = torch.from_numpy(eval_grid(128, d=4, seed=74))
  eager = getattr(bc, op)(u_t, batched=True)
  bc.compile_cascades = True
  torch.testing.assert_close(
    getattr(bc, op)(u_t, batched=True), eager, atol=1e-12, rtol=1e-12
  )


def test_pickles_after_an_evaluation() -> None:
  """Evaluating first must not make a vine unpicklable.

  The cascades memoize their array namespace -- a module, which no pickle can
  carry -- so the state has to drop it. Pickling before the first call cannot
  see this, which is what every other pickle test here does.
  """
  cop_tll = fit_tll_vinecop(banded_pseudo_obs(d=4, n=400, seed=81))
  bc = TorchVinecop.from_vinecop(cop_tll)
  u_t = torch.from_numpy(eval_grid(64, d=4, seed=82))
  bc.pdf(u_t)
  again = pickle.loads(pickle.dumps(bc))
  torch.testing.assert_close(again.pdf(u_t), bc.pdf(u_t), atol=0.0, rtol=0.0)


@pytest.mark.parametrize("op", ("pdf", "rosenblatt", "inverse_rosenblatt"))
def test_batched_handles_a_vine_mixing_indep_and_tll(op: str) -> None:
  """An independence pair has its own 2x2 grid; the level still stacks.

  `TorchTllBicop` gives an independence copula a two-point sentinel grid and no
  prefix tables, because none of its own methods read either. Stacking a tree
  level reads both, so the cache substitutes an independence density built on
  the shared grid -- otherwise a vine whose fit chose `indep` anywhere raises
  from `torch.stack`, which is most vines.
  """
  rng = np.random.RandomState(83)
  base = rng.normal(size=800)
  x = np.column_stack(
    [
      0.95 * base + 0.05 * rng.normal(size=800),
      0.95 * base + 0.05 * rng.normal(size=800),
      rng.normal(size=800),
      rng.normal(size=800),
    ]
  )
  u = pv.to_pseudo_obs(x)
  cop = pv.Vinecop.from_data(
    u,
    controls=pv.FitControlsVinecop(
      family_set=[pv.BicopFamily.tll, pv.BicopFamily.indep]
    ),
  )
  fams = {
    cop.get_pair_copula(t, e).family
    for t in range(cop.trunc_lvl)
    for e in range(cop.dim - 1 - t)
  }
  assert {pv.BicopFamily.tll, pv.BicopFamily.indep} <= fams

  bc = TorchVinecop.from_vinecop(cop)
  u_t = torch.from_numpy(u[:32])
  torch.testing.assert_close(
    getattr(bc, op)(u_t, batched=True),
    getattr(bc, op)(u_t, batched=False),
    atol=0.0,
    rtol=0.0,
  )


@pytest.mark.parametrize("first", ["sample", "cdf", "inverse_rosenblatt"])
def test_a_no_grad_cascade_does_not_detach_the_cache(first: str) -> None:
  """`sample` / `cdf` / the inverse evaluate under `no_grad`; `pdf` still fits.

  Those three build the stacked grids inside `torch.no_grad()`, which copies
  them detached while the grids themselves still track grad -- so the flags
  the rebuild watches do not change and the detached copy would be kept.
  """
  cop_tll = fit_tll_vinecop(banded_pseudo_obs(d=4, n=400, seed=84))
  bc = TorchVinecop.from_vinecop(cop_tll)
  values = bc._pair_module(0, 0).interp_grid.values
  values.requires_grad_(True)
  u_t = torch.from_numpy(eval_grid(32, d=4, seed=85))
  if first == "sample":
    bc.sample(8, batched=True)
  elif first == "cdf":
    bc.cdf(u_t, N=64, batched=True)
  else:
    bc.inverse_rosenblatt(u_t, batched=True)
  grad = torch.autograd.grad(bc.pdf(u_t, batched=True).sum(), values)[0]
  assert torch.isfinite(grad).all()
  assert grad.abs().sum() > 0


@pytest.mark.parametrize("value", [0.0, 1.0, None])
def test_batched_inverse_matches_at_the_unit_square_boundary(
  value: float | None,
) -> None:
  """The waves agree with the per-edge cascade at the trimmed boundary too.

  Random interior points exercise neither clamp, and the two paths trim in
  different places -- the vine trims its input, each pair trims again. A
  constant row is not enough on its own: what has to agree is a quantile an
  earlier wave produced *on* the boundary, which is then an input, so the
  ``None`` case mixes the two ends with the interior column by column.
  """
  cop_tll = fit_tll_vinecop(banded_pseudo_obs(d=5, n=600, seed=86))
  bc = TorchVinecop.from_vinecop(cop_tll)
  if value is None:
    levels = torch.tensor([0.0, 0.5, 1.0], dtype=torch.float64)
    u_t = torch.cartesian_prod(*[levels] * 5)
  else:
    u_t = torch.full((16, 5), value, dtype=torch.float64)
  torch.testing.assert_close(
    bc.inverse_rosenblatt(u_t, batched=True),
    bc.inverse_rosenblatt(u_t, batched=False),
    atol=0.0,
    rtol=0.0,
  )


@pytest.mark.parametrize("d", [5, 9])
def test_batched_fit_matches_the_per_edge_fit(d: int) -> None:
  """A level fitted in one call gives the vine a per-edge fit would.

  `batched_fit` is a scheduling choice, so it must not move the model --
  but it does move the last bits, on every device rather than only on CUDA.
  Stacking a level changes how many elements the bandwidth search's `pow`
  sees, and torch picks an elementwise kernel by element count. What a
  schedule must not touch is whether a lane's companions change its answer,
  and that is pinned exactly in `test_torch_tll_bicop`.
  """
  u_fit = banded_pseudo_obs(d=d, n=1200, seed=500 + d)
  structure = fit_tll_vinecop(u_fit).structure
  u_t = torch.from_numpy(u_fit)
  fits = {
    flag: TorchVinecop.from_data(
      u_t,
      structure=structure,
      controls=FitControlsTorchVinecop(batched_fit=flag),
    )
    for flag in (False, True)
  }
  u_eval = torch.from_numpy(eval_grid(200, d=d, seed=510 + d))
  for op in ("pdf", "rosenblatt"):
    torch.testing.assert_close(
      getattr(fits[True], op)(u_eval),
      getattr(fits[False], op)(u_eval),
      atol=1e-11,
      rtol=1e-9,
    )


@pytest.mark.parametrize("select", [False, True], ids=["fit", "select"])
@pytest.mark.parametrize(
  "var_types", [["d", "c", "c"], ["d", "d", "d", "c", "d"]], ids=str
)
def test_batched_fit_matches_the_per_edge_fit_on_a_discrete_vine(
  var_types: list[str], select: bool
) -> None:
  """A level with a discrete edge fits in one call, to the per-edge model.

  The level reaches the batched fit as one four-column stack. Each discrete
  lane ranks its ties and draws its latent sample exactly as the single-pair
  fit does, from its own lane's bandwidth. The two schedules still differ in
  the bandwidth search's last bits, and a discrete edge carries those on with
  a gain a continuous one lacks: its soft ranks move with the data at a slope
  of up to ``1 / sqrt(eps)``. One ulp of noise on every h-value these fits
  propagate moves the log-density by up to ``1.2e-11``, so the bound is
  ``1e-10``, where a continuous vine's is ``1e-11``.
  """
  u = _discrete_data(var_types, n=600, seed=4)
  u_t = torch.from_numpy(u)
  structure = None if select else _discrete_vinecop(var_types, u).structure
  fits = {
    flag: TorchVinecop.from_data(
      u_t,
      structure=structure,
      var_types=var_types,
      controls=FitControlsTorchVinecop(batched_fit=flag),
    )
    for flag in (False, True)
  }
  assert np.array_equal(
    np.asarray(fits[True].structure.matrix),
    np.asarray(fits[False].structure.matrix),
  )
  torch.testing.assert_close(
    fits[True].logpdf(u_t), fits[False].logpdf(u_t), atol=1e-10, rtol=1e-9
  )


@pytest.mark.parametrize(("own", "asked"), [(5, 2), (2, None), (2, 3), (0, 3)])
def test_a_given_structure_is_fitted_to_the_controls_truncation(
  own: int, asked: int | None
) -> None:
  # The truncation `Vinecop.from_data` fits a given structure to: fewer trees
  # truncate it, more are selected above its own level.
  d = 6
  structure = pv.RVineStructure.sample(d, seeds=[3])
  if own < d - 1:
    structure.truncate(own)
  u = banded_pseudo_obs(d=d, n=300, seed=7)
  core_settings: dict[str, Any] = {"family_set": [pv.families.tll]}
  torch_settings: dict[str, Any] = {}
  if asked is not None:
    core_settings["trunc_lvl"] = torch_settings["trunc_lvl"] = asked
  ref = pv.Vinecop.from_data(
    u, pv.FitControlsVinecop(**core_settings), structure=structure
  )
  vine = TorchVinecop.from_data(
    torch.as_tensor(u),
    FitControlsTorchVinecop(**torch_settings),
    structure=structure,
  )
  assert vine.structure.trunc_lvl == ref.structure.trunc_lvl
  np.testing.assert_array_equal(
    np.asarray(vine.structure.matrix), np.asarray(ref.structure.matrix)
  )
  np.testing.assert_allclose(
    vine.pdf(torch.as_tensor(u)).numpy(), ref.pdf(u), rtol=1e-10
  )


def test_batched_fit_defaults_to_off_on_cpu() -> None:
  """The default follows the device, as the evaluation cascade's does.

  Batching amortizes kernel launches, and cpu has none worth amortizing --
  measured slower there at one thread. Pinned because a default that
  silently flipped would change every cpu user's fit timing.
  """
  assert FitControlsTorchVinecop().batched_fit is None
  u_fit = banded_pseudo_obs(d=4, n=400, seed=61)
  structure = fit_tll_vinecop(u_fit).structure
  seen: list[int] = []
  real = TorchTllBicop.from_data_batched

  def spy(u: torch.Tensor, *args: Any, **kwargs: Any) -> Any:
    seen.append(int(u.shape[0]))
    return real(u, *args, **kwargs)

  # The resolution is only observable through whether the level fitter runs,
  # so watch that rather than the field that was left unset.
  with pytest.MonkeyPatch.context() as mp:
    mp.setattr(TorchTllBicop, "from_data_batched", spy)
    TorchVinecop.from_data(torch.from_numpy(u_fit), structure=structure)
    assert seen == [], "cpu resolved batched_fit on"
    TorchVinecop.from_data(
      torch.from_numpy(u_fit),
      structure=structure,
      controls=FitControlsTorchVinecop(batched_fit=True),
    )
    assert seen == [3, 2, 1], f"explicit batched_fit=True not honored: {seen}"


@pytest.mark.parametrize("d", [5, 9])
def test_batched_fit_selects_the_same_structure(d: int) -> None:
  """Selection is unmoved by how its pairs were scheduled.

  `structure=None` is the default path, so this is the common case rather
  than a corner.

  The matrix is compared exactly on every device even though the fit itself
  is not bit-identical anywhere, and what licenses that is rank
  quantization rather than the fit: the tree criterion is a function of
  ranks alone, so perturbing an h-value by ~1e-15 can only change a tau by
  swapping two neighbors, and their spacing at this `n` is ~1e-3. The same
  file already asserts exact matrix equality across a ~1e-11 pair-fit
  difference, four orders more perturbation than scheduling applies. Only
  the pdf comparison carries a tolerance.
  """
  u_fit = banded_pseudo_obs(d=d, n=1200, seed=700 + d)
  u_t = torch.from_numpy(u_fit)
  fits = {
    flag: TorchVinecop.from_data(
      u_t, controls=FitControlsTorchVinecop(batched_fit=flag)
    )
    for flag in (False, True)
  }
  np.testing.assert_array_equal(
    np.asarray(fits[True].structure.matrix),
    np.asarray(fits[False].structure.matrix),
  )
  # And still the structure the compiled selector picks.
  np.testing.assert_array_equal(
    np.asarray(fits[True].structure.matrix),
    np.asarray(fit_tll_vinecop(u_fit, trunc_lvl=20).structure.matrix),
  )
  u_eval = torch.from_numpy(eval_grid(200, d=d, seed=710 + d))
  torch.testing.assert_close(
    fits[True].pdf(u_eval), fits[False].pdf(u_eval), atol=1e-11, rtol=1e-9
  )


@pytest.mark.parametrize(
  ("make_structure", "label"),
  [
    (lambda d: pv.CVineStructure(list(range(1, d + 1))), "c-vine"),
    (lambda d: pv.CVineStructure(list(range(d, 0, -1))), "c-vine reversed"),
    (lambda d: pv.DVineStructure(list(range(1, d + 1))), "d-vine"),
    (lambda d: pv.RVineStructure.sample(d, seeds=[11]), "r-vine sampled"),
    (lambda d: pv.RVineStructure.sample(d, seeds=[29]), "r-vine sampled 2"),
  ],
)
def test_fit_matches_cpp_on_a_given_structure(
  make_structure: Callable[[int], Any], label: str
) -> None:
  """The gathered level indexes correctly on structures selection never picks.

  `VinecopBase.fit` gathers a whole tree level's inputs before fitting any of
  it, which is licensed by every edge of a tree reading only columns
  finalized by earlier trees. That holds -- checked over every C-vine and
  D-vine order permutation up to d = 5 and 660 sampled R-vines up to d = 12,
  19888 slots, no violation -- so what is at risk is not the claim but this
  port's indexing of it, on a structure shape the suite does not otherwise
  produce.

  Comparing `batched_fit=True` against `False` cannot catch that: both read
  the same gathered `inputs`, so a mis-gathered level is mis-gathered
  identically for both and every such test still passes. The independent
  check is C++, which traverses per node rather than per column, so the two
  implementations of the same indexing disagree where one is wrong.

  Every other fixed-structure parity test uses a Dissmann-selected structure
  from one generator. These five are chosen rather than generated, and the
  C-vine and D-vine are *complementary* rather than redundant -- measured by
  injecting three mis-indexings into the gather and seeing which cases the
  1e-9 tolerance then catches:

  =================  ==========  ==========  ==========
  case               shifted     wrong h     swapped
  =================  ==========  ==========  ==========
  c-vine (both)      caught      **missed**  caught
  d-vine             **missed**  caught      caught
  r-vine (2 seeds)   caught      caught      caught
  =================  ==========  ==========  ==========

  So a C-vine, whose tree 0 is a hub, cannot see a wrong h-function, and a
  D-vine, whose tree 0 is a path, cannot see a column shifted by one. Drop
  either as duplicative and the suite acquires a blind spot; the sampled
  R-vines catch all three but are not a substitute, being one shape each.
  """
  del label
  d = 6
  u_fit = banded_pseudo_obs(d=d, n=700, seed=920)
  structure = make_structure(d)
  cpp = pv.Vinecop.from_data(u_fit, controls=_TLL_CONTROLS, structure=structure)
  fitted = TorchVinecop.from_data(
    torch.from_numpy(u_fit),
    structure=structure,
    controls=FitControlsTorchVinecop(cache_integrals=False),
  )
  lifted = TorchVinecop.from_vinecop(cpp, cache_integrals=False)
  u_eval = torch.from_numpy(eval_grid(200, d=d, seed=921))
  np.testing.assert_allclose(
    fitted.pdf(u_eval).numpy(),
    lifted.pdf(u_eval).numpy(),
    atol=1e-9,
    rtol=1e-9,
  )


def test_mixed_grids_refuse_the_batched_path() -> None:
  """Pairs that disagree on their grid fall back rather than stack.

  Every stacked pair is read against one level's knots, so pairs must agree
  on the grid itself and not merely on its size: two grids of one size and
  different spacing interpolate to different functions. Agreeing on the
  shape alone let a level be evaluated on the wrong one, silently -- the two
  cascades disagreed by 2.0 in absolute density on the vine below.
  """
  rng = np.random.default_rng(3)
  d, n = 3, 400
  u = pv.to_pseudo_obs(
    0.6 * rng.standard_normal((n, 1)) + 0.5 * rng.standard_normal((n, d))
  )

  def pair(a: int, b: int, grid_type: str) -> TorchTllBicop:
    return TorchTllBicop.from_data(
      np.column_stack([u[:, a], u[:, b]]),
      FitControlsTorchBicop(grid_type=grid_type, grid_size=30),
    )

  # Same grid_size, so the shapes match and only the spacing differs.
  vine = TorchVinecop(
    pair_copulas=[
      [pair(0, 1, "normal"), pair(1, 2, "linear")],
      [pair(0, 2, "normal")],
    ],
    structure=pv.DVineStructure([1, 2, 3]),
  )
  u_eval = torch.from_numpy(eval_grid(64, d=d, seed=4))
  torch.testing.assert_close(
    vine.pdf(u_eval, batched=True),
    vine.pdf(u_eval, batched=False),
    atol=0.0,
    rtol=0.0,
  )


def test_load_state_dict_drops_the_stacked_cache() -> None:
  """Loading new grids must not leave the batched path on the old ones.

  The cache and the compiled cascades copy the grids rather than viewing
  them, so a load that replaces the grids leaves both answering from the
  density they were built with. Evaluating first is the point: it is what
  builds the cache that the load then has to invalidate.
  """
  d, n = 4, 400
  strong = banded_pseudo_obs(d=d, n=n, seed=5)
  weak = pv.to_pseudo_obs(np.random.default_rng(6).standard_normal((n, d)))
  structure = fit_tll_vinecop(strong).structure
  controls = FitControlsTorchVinecop(cache_integrals=False)
  vine = TorchVinecop.from_data(
    torch.from_numpy(strong), structure=structure, controls=controls
  )
  other = TorchVinecop.from_data(
    torch.from_numpy(weak), structure=structure, controls=controls
  )
  u_eval = torch.from_numpy(eval_grid(64, d=d, seed=7))
  vine.pdf(u_eval, batched=True)
  vine.load_state_dict(other.state_dict())
  torch.testing.assert_close(
    vine.pdf(u_eval, batched=True),
    other.pdf(u_eval, batched=True),
    atol=0.0,
    rtol=0.0,
  )


def test_a_discrete_edge_below_the_threshold_is_independent() -> None:
  """Thresholding reaches a discrete edge, which never sees the level fitter.

  A discrete level cannot stack, so it always fits edge at a time -- which
  is a different path through the same rule, and the one place where
  "not fitted" and "not batched" could be confused for each other.
  """
  var_types = ["d", "c", "c"]
  wide = _discrete_data(var_types, n=600, seed=17)
  structure = pv.RVineStructure.sample(3, seeds=[2])
  for threshold, want_indep in ((0.0, 0), (0.6, 3)):
    cpp = pv.Vinecop.from_data(
      wide,
      controls=pv.FitControlsVinecop(
        family_set=[pv.families.tll], num_threads=1, threshold=threshold
      ),
      structure=structure,
      var_types=var_types,
    )
    got_indep = sum(
      cpp.get_pair_copula(t, e).family == pv.families.indep
      for t in range(cpp.trunc_lvl)
      for e in range(3 - t - 1)
    )
    assert got_indep == want_indep, f"fixture drifted at {threshold}"
    fitted = TorchVinecop.from_data(
      torch.from_numpy(wide),
      structure=structure,
      controls=FitControlsTorchVinecop(
        threshold=threshold, cache_integrals=False
      ),
      var_types=var_types,
    )
    u_eval = wide[:64]
    np.testing.assert_allclose(
      fitted.pdf(torch.from_numpy(u_eval)).numpy(),
      cpp.pdf(u_eval),
      rtol=1e-9,
      atol=1e-11,
    )


def test_cxi_criterion_thresholds_nothing_at_zero() -> None:
  """A negative criterion must not fall below a threshold of zero.

  `calculate_criterion` returns `std::fabs(w)` for *every* branch, `cxi`
  included. This port applied the absolute value inside the branches and the
  `cxi` one -- `max(xi12, xi21)`, mirroring `pairwise_cxi` -- did not, so a
  criterion could be negative. Chatterjee's xi routinely is on weak
  dependence: symmetrized, it came out negative in 102 of 400 independent
  samples.

  That was harmless while the criterion only set a spanning-tree weight, and
  stopped being harmless once a criterion below the threshold also decides
  whether an edge is fitted at all. With the default `threshold=0.0`, a
  negative criterion is below it, so edges silently became independence: on
  independent uniforms this thresholded something in 16 of 18 fixtures, up to
  7 pairs in one d = 6 vine.

  This fixture is the worst of those. Independent data is the point -- it is
  where xi has no signal and sits astride zero.
  """
  rng = np.random.default_rng(1000 + 17 * 2 + 6)
  u = rng.uniform(size=(400, 6))
  controls = FitControlsTorchVinecop(
    trunc_lvl=20, tree_criterion="cxi", threshold=0.0
  )
  fitted = TorchVinecop.from_data(torch.as_tensor(u), controls=controls)
  # A thresholded edge becomes the grid that is exactly one everywhere; a
  # fitted one never is, however weak the dependence.
  # `nn.Module.__getattr__` returns a union no checker can narrow.
  rows: Any = fitted.pair_copulas
  thresholded = [
    (t, e)
    for t in range(fitted.trunc_lvl)
    for e in range(6 - t - 1)
    if bool((rows[t][e].interp_grid.values == 1.0).all())
  ]
  assert thresholded == [], f"thresholded at threshold=0.0: {thresholded}"

  cpp = pv.Vinecop.from_data(
    u,
    controls=pv.FitControlsVinecop(
      family_set=[pv.families.tll],
      num_threads=1,
      trunc_lvl=20,
      tree_criterion="cxi",
      threshold=0.0,
    ),
  )
  np.testing.assert_array_equal(
    np.asarray(fitted.structure.matrix), np.asarray(cpp.structure.matrix)
  )
  u_eval = rng.uniform(0.05, 0.95, size=(120, 6))
  np.testing.assert_allclose(
    fitted.pdf(torch.as_tensor(u_eval)).numpy(),
    cpp.pdf(u_eval),
    rtol=1e-9,
    atol=1e-11,
  )


@pytest.mark.parametrize("threshold", [0.0, 0.3, 0.5])
def test_threshold_on_a_fixed_structure_matches_pvvinecop(
  threshold: float,
) -> None:
  """A given structure thresholds too, as the compiled fit does.

  `threshold` is not a selection-only knob: `Vinecop::select` builds the same
  selector on a supplied matrix, so an edge below the threshold is left
  holding independence whether the structure was chosen or given. Fitting
  along a structure therefore has to apply it as selection does.
  """
  d = 6
  u_fit = banded_pseudo_obs(d=d, n=400, seed=7)
  structure = fit_tll_vinecop(u_fit).structure
  cpp = pv.Vinecop.from_data(
    u_fit,
    controls=pv.FitControlsVinecop(
      family_set=[pv.families.tll],
      num_threads=1,
      trunc_lvl=20,
      threshold=threshold,
    ),
    structure=structure,
  )
  fitted = TorchVinecop.from_data(
    torch.from_numpy(u_fit),
    structure=structure,
    controls=FitControlsTorchVinecop(
      trunc_lvl=20, threshold=threshold, cache_integrals=False
    ),
  )
  u_eval = torch.from_numpy(eval_grid(120, d=d, seed=8))
  np.testing.assert_allclose(
    fitted.pdf(u_eval).numpy(),
    cpp.pdf(u_eval.numpy()),
    rtol=1e-9,
    atol=1e-11,
  )


@pytest.mark.parametrize("grid_type", ["normal", "linear"])
def test_a_thresholded_pair_carries_no_grid_to_disagree_about(
  grid_type: str,
) -> None:
  """A thresholded edge holds the independence sentinel, not a fitted grid.

  Every pair of a level is interpolated on one spacing, so a substituted
  pair carrying another would be a different function rather than a nearby
  one. The sentinel sidesteps the question: it is exactly independent by
  short-circuit, with a 2x2 grid nothing reads, so it cannot disagree with
  its siblings whatever they were fitted on.
  """
  d = 6
  u_fit = banded_pseudo_obs(d=d, n=400, seed=7)
  fitted = TorchVinecop.from_data(
    torch.from_numpy(u_fit),
    controls=FitControlsTorchVinecop(
      grid_type=grid_type,
      trunc_lvl=20,
      threshold=0.3,
    ),
  )
  rows: Any = fitted.pair_copulas
  sentinels = 0
  for t in range(fitted.trunc_lvl):
    for e in range(d - t - 1):
      pair = rows[t][e]
      if pair.is_indep:
        sentinels += 1
      else:
        assert bool(pair.interp_grid._is_linear) is (grid_type == "linear")
  assert sentinels > 0, "the threshold did not bite; the test proves nothing"
  # Both cascades agree, so the sentinels stack as readily as they evaluate.
  u_eval = torch.from_numpy(eval_grid(64, d=d, seed=8))
  torch.testing.assert_close(
    fitted.pdf(u_eval, batched=True),
    fitted.pdf(u_eval, batched=False),
    atol=1e-12,
    rtol=1e-10,
  )


@pytest.mark.parametrize("threshold", [0.0, 0.3, 0.5, 0.95])
def test_threshold_matches_pvvinecop(threshold: float) -> None:
  """A thresholded edge holds independence, as the compiled selector's does.

  `threshold` decides two things upstream: which edges the spanning tree
  prefers, and which of the survivors are fitted at all -- an edge whose
  criterion falls below it keeps a default-constructed pair, which is the
  independence copula. Only the first was ported, so a threshold that bites
  used to give a different model rather than a differently-weighted one.

  The four values are chosen against this fixture's candidate taus, which
  run from 0.47 to 0.52: 0.0 thresholds nothing and is the path every other
  test takes, 0.3 and 0.5 straddle the candidates, and 0.95 is above all of
  them so every pair is independence and both vines are exactly `pdf = 1`.
  """
  u = banded_pseudo_obs(d=6, n=800, seed=81)
  cpp = pv.Vinecop.from_data(
    u,
    controls=pv.FitControlsVinecop(
      family_set=[pv.families.tll],
      num_threads=1,
      trunc_lvl=20,
      threshold=threshold,
    ),
  )
  fitted = TorchVinecop.from_data(
    torch.from_numpy(u),
    controls=FitControlsTorchVinecop(trunc_lvl=20, threshold=threshold),
  )
  np.testing.assert_array_equal(
    np.asarray(fitted.structure.matrix), np.asarray(cpp.structure.matrix)
  )
  u_eval = torch.from_numpy(eval_grid(120, d=6, seed=82))
  np.testing.assert_allclose(
    fitted.pdf(u_eval).numpy(),
    cpp.pdf(u_eval.numpy()),
    rtol=1e-9,
    atol=1e-11,
  )


def test_batched_fit_runs_one_call_per_tree(
  monkeypatch: pytest.MonkeyPatch,
) -> None:
  """The batched path is taken, once per tree level, with every edge in it.

  Every other batched-fit test compares the batched result against the
  per-edge one, which a batched path that silently fell back would pass
  too: substituting a plain per-lane loop for `from_data_batched` leaves
  all of them green at exactly zero difference. So nothing else here
  separates a working batched fit from a dead one.

  This does, and it compares no floating-point value -- so it is immune to
  the batch-extent arithmetic that put a tolerance on the others. The lane
  counts also say the levels arrive whole, which is what
  `test_batched_selection_survives_a_shortened_cascade` claims and cannot
  see.
  """
  d = 6
  u_fit = banded_pseudo_obs(d=d, n=400, seed=91)
  structure = fit_tll_vinecop(u_fit).structure
  seen: list[int] = []
  real = TorchTllBicop.from_data_batched

  def spy(u: torch.Tensor, *args: Any, **kwargs: Any) -> Any:
    seen.append(int(u.shape[0]))
    return real(u, *args, **kwargs)

  monkeypatch.setattr(TorchTllBicop, "from_data_batched", spy)
  TorchVinecop.from_data(
    torch.from_numpy(u_fit),
    structure=structure,
    controls=FitControlsTorchVinecop(batched_fit=True),
  )
  assert seen == list(range(d - 1, 0, -1))

  # `structure=None` routes through `select`, which installs the hook
  # separately -- dropping it there left every select-path test green.
  seen.clear()
  TorchVinecop.from_data(
    torch.from_numpy(u_fit),
    controls=FitControlsTorchVinecop(batched_fit=True),
  )
  assert seen == list(range(d - 1, 0, -1)), f"select did not batch: {seen}"

  # A vine that already exists reads the same setting when refitted.
  vine = TorchVinecop.from_data(torch.from_numpy(u_fit), structure=structure)
  for method in ("fit", "select"):
    seen.clear()
    getattr(vine, method)(
      torch.from_numpy(u_fit), FitControlsTorchVinecop(batched_fit=True)
    )
    assert seen == list(range(d - 1, 0, -1)), f"{method} did not batch: {seen}"


@pytest.mark.parametrize("select", [False, True], ids=["fit", "select"])
@pytest.mark.parametrize(
  "var_types", [None, ["d", "c", "d", "c", "c"]], ids=["continuous", "discrete"]
)
def test_batched_fit_keeps_a_callers_fit_edge(
  var_types: list[str] | None, select: bool
) -> None:
  """`batched_fit` batches the built-in fitter, never a caller's own.

  The engines prefer a level fitter wherever one applies, so installing the
  built-in one beside a caller's `fit_edge` would fit every level without
  calling it. What `batched_fit` does still change is how the fitted pairs'
  h-functions -- the next tree's input -- are evaluated: a level at a time,
  in stacked calls. Every pair here is fitted by the same callback either
  way, so the two vines agreeing bit for bit is what says the stacked
  evaluation is the per-edge one, on discrete edges included.
  """
  if var_types is None:
    u = banded_pseudo_obs(d=5, n=600, seed=93)
    structure = fit_tll_vinecop(u).structure
  else:
    u = _discrete_data(var_types, n=600, seed=5)
    structure = _discrete_vinecop(var_types, u).structure
  u_t = torch.from_numpy(u)
  calls: dict[bool, list[tuple[int, int]]] = {False: [], True: []}

  def fitter(flag: bool) -> Callable[..., TorchTllBicop]:
    def fit_edge(
      tree: int,
      edge: int,
      u_e: torch.Tensor,
      x_e: torch.Tensor | None,
      var_types: tuple[str, str] = ("c", "c"),
    ) -> TorchTllBicop:
      del x_e
      calls[flag].append((tree, edge))
      return TorchTllBicop.from_data(u_e, var_types=list(var_types))

    return fit_edge

  fits = {
    flag: TorchVinecop.from_data(
      u_t,
      controls=FitControlsTorchVinecop(batched_fit=flag),
      structure=None if select else structure,
      var_types=var_types,
      fit_edge=fitter(flag),
    )
    for flag in (False, True)
  }
  assert len(calls[True]) == 10
  assert calls[True] == calls[False]
  np.testing.assert_array_equal(
    np.asarray(fits[True].structure.matrix),
    np.asarray(fits[False].structure.matrix),
  )
  torch.testing.assert_close(
    fits[True].logpdf(u_t), fits[False].logpdf(u_t), atol=0.0, rtol=0.0
  )


@pytest.mark.parametrize(
  ("kwargs", "why"),
  [
    ({"threshold": 0.5}, "a threshold the candidates straddle"),
    ({"threshold": 0.95}, "a threshold above every candidate"),
    ({"trunc_lvl": 2}, "truncation shortens the cascade"),
  ],
)
def test_batched_selection_survives_a_shortened_cascade(
  kwargs: dict[str, Any], why: str
) -> None:
  """The batched selector holds where a level could come out ragged.

  Both knobs change how many trees get built, and thresholding changes the
  edge weights that decide which edges survive -- so both are places a
  level could arrive with a different number of edges than the unbatched
  path saw, or with none. That the levels line up is what
  `test_batched_fit_runs_one_call_per_tree` pins; this checks the model they
  produce.

  The three cases exercise different things, and only some of them exercise
  batching. At 0.95 no candidate tau reaches the threshold for this fixture:
  every MST weight is exactly 1.0, every surviving edge is left independent,
  and the level fitter is handed nothing at all -- so that case says the
  cascade survives a vine of pure independence, not that batching is sound.
  At 0.5 the candidates straddle the threshold, so some edges are fitted and
  the level fitter runs on the rest. `trunc_lvl` shortens without
  thresholding anything.
  """
  del why
  u_fit = banded_pseudo_obs(d=6, n=800, seed=81)
  u_t = torch.from_numpy(u_fit)
  fits = {
    flag: TorchVinecop.from_data(
      u_t, controls=FitControlsTorchVinecop(batched_fit=flag, **kwargs)
    )
    for flag in (False, True)
  }
  assert fits[True].trunc_lvl == fits[False].trunc_lvl
  np.testing.assert_array_equal(
    np.asarray(fits[True].structure.matrix),
    np.asarray(fits[False].structure.matrix),
  )
  u_eval = torch.from_numpy(eval_grid(120, d=6, seed=82))
  torch.testing.assert_close(
    fits[True].pdf(u_eval), fits[False].pdf(u_eval), atol=1e-11, rtol=1e-9
  )


def test_trunc_lvl_zero_matches_the_compiled_independence_vine() -> None:
  """A vine truncated at zero is independence, and must evaluate as one.

  `_ref_tensor` cribbed dtype/device from the first pair copula's grid, of
  which a `trunc_lvl=0` vine has none, so every public method raised
  `IndexError` where the compiled `Vinecop` returns a density of 1.
  """
  rng = np.random.default_rng(0)
  u = rng.uniform(size=(60, 4))
  cpp = pv.Vinecop.from_data(u, controls=pv.FitControlsVinecop(trunc_lvl=0))
  vine = TorchVinecop.from_vinecop(cpp)
  assert vine.trunc_lvl == 0

  t = torch.as_tensor(u[:5])
  np.testing.assert_allclose(vine.pdf(t).numpy(), cpp.pdf(u[:5]))
  np.testing.assert_allclose(
    vine.rosenblatt(t).numpy(), cpp.rosenblatt(u[:5]), atol=1e-10
  )
  # The buffer that makes it evaluable participates in `.to()`, so the module
  # still has one dtype to answer in once there is no grid to read it from.
  assert vine.pdf(t).dtype == vine._ref_tensor().dtype
  moved = vine.double()
  assert moved._ref_tensor().dtype == torch.float64
  assert moved.pdf(t).dtype == torch.float64


def test_state_dict_carries_the_model_identity() -> None:
  """A checkpoint must not load into a differently structured vine.

  The pair-copula grids are the only tensors in `state_dict`, so nothing in it
  said which vine they hang on: a cross-structure load succeeded under
  `strict=True` with no missing or unexpected keys, and the result was neither
  model.
  """
  rng = np.random.default_rng(0)
  ctl = pv.FitControlsVinecop(family_set=[pv.BicopFamily.tll])
  cpp_a = pv.Vinecop.from_data(rng.uniform(size=(400, 4)), controls=ctl)
  a = TorchVinecop.from_vinecop(cpp_a)
  b = TorchVinecop.from_vinecop(
    pv.Vinecop.from_data(rng.uniform(size=(400, 4)), controls=ctl)
  )
  t = torch.as_tensor(rng.uniform(size=(5, 4)))

  # Same structure, different data: a full round trip, values included.
  same = TorchVinecop.from_vinecop(
    pv.Vinecop.from_data(
      rng.uniform(size=(400, 4)), structure=a.structure, controls=ctl
    )
  )
  assert not np.allclose(same.pdf(t).numpy(), a.pdf(t).numpy())
  same.load_state_dict(a.state_dict(), strict=True)
  np.testing.assert_allclose(same.pdf(t).numpy(), a.pdf(t).numpy())

  if b.structure.to_json() != a.structure.to_json():
    with pytest.raises(RuntimeError, match="different structure"):
      b.load_state_dict(a.state_dict(), strict=True)

  # And a var_types mismatch is refused on an identical structure.
  discrete = TorchVinecop(
    [[TorchTllBicop.from_bicop(b) for b in row] for row in cpp_a.pair_copulas],
    cpp_a.structure,
    var_types=["d", "c", "c", "c"],
  )
  with pytest.raises(RuntimeError, match="different var_types"):
    discrete.load_state_dict(a.state_dict(), strict=True)


def test_a_pickle_does_not_carry_the_batched_cache() -> None:
  """The grid-batched state is a cache, and a copy of every pair's grid.

  Pickling it doubled the payload after a single batched call, and restored a
  cache that nothing revalidated against the pairs it was built from. It is
  rebuilt on demand, so both cascades still agree afterwards.
  """
  import pickle

  u = torch.from_numpy(banded_pseudo_obs(d=3, n=300, seed=3))
  vine = TorchVinecop.from_data(u)
  cold = len(pickle.dumps(vine))
  vine.pdf(u, batched=True)  # builds it
  warm = len(pickle.dumps(vine))
  # Was 2.9x on this vine; the cache must not be in there at all.
  assert warm < cold * 1.05, (cold, warm)

  back = pickle.loads(pickle.dumps(vine))
  assert back._batched is None
  torch.testing.assert_close(back.pdf(u), vine.pdf(u))
  torch.testing.assert_close(
    back.pdf(u, batched=True), vine.pdf(u, batched=True)
  )


@pytest.mark.parametrize("batched", [False, True])
def test_a_vine_without_mass_at_an_atom_answers_as_vinecop_does(
  batched: bool,
) -> None:
  """Where a discrete pair has no mass, the vine's density is as ``Vinecop``'s.

  Both cascades clamp a discrete pair's density to the smallest normal float,
  as ``Bicop.pdf`` does, so the vine's log-density stays finite at an
  observation whose atom the pair gives no mass. The pair's grid is zero over
  a corner block, and the first atom lies in it.
  """
  grid = np.linspace(0.0, 1.0, 30)
  values = np.exp(-40.0 * np.abs(grid[:, None] - grid[None, :]))
  values[:8, 22:] = 0.0
  values[22:, :8] = 0.0
  pair = pv.Bicop.from_family(pv.families.tll, parameters=values)
  cop = pv.Vinecop.from_structure(
    pv.DVineStructure([1, 2]), pair_copulas=[[pair]], var_types=["d", "d"]
  )
  vine = TorchVinecop.from_vinecop(cop)
  u = np.array([[0.03, 0.99, 0.01, 0.96], [0.5, 0.5, 0.45, 0.45]])
  got = vine.pdf(torch.from_numpy(u), batched=batched).numpy()
  want = cop.pdf(u)
  # the vine's density is an exp of summed logs, so the floor comes back to
  # rounding rather than exactly
  np.testing.assert_allclose(got, want, rtol=1e-12)
  np.testing.assert_allclose(got[0], np.finfo(np.float64).tiny, rtol=1e-12)
