"""Time ``rule.py`` against the bandwidth search of this branch, on CUDA."""

import statistics
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from boot import boot

boot()
import rule
import torch

from pyvinecopulib.torch import _bicop_fit_tll as fit

SIZES = (
  (1, 1000),
  (1, 20000),
  (19, 1000),
  (19, 5000),
  (19, 20000),
  (100, 1000),
  (400, 2000),
  (400, 16512),
)


def timed(f):
  """Milliseconds of one call."""
  torch.cuda.synchronize()
  start = time.perf_counter()
  f()
  torch.cuda.synchronize()
  return (time.perf_counter() - start) * 1e3


def race(f, g, repeats):
  """Median times of two functions, run in turn."""
  f(), g()
  times = [(timed(f), timed(g)) for _ in range(repeats)]
  return [statistics.median(t) for t in zip(*times, strict=True)]


def pairs(lanes, n, lowest):
  """Gaussian pairs with correlations from ``lowest`` to 0.9."""
  make = torch.Generator("cuda").manual_seed(1)
  kind = {"device": "cuda", "dtype": torch.float64}
  r = torch.linspace(lowest, 0.9, lanes, **kind)[:, None]
  e = torch.randn(lanes, n, 2, generator=make, **kind)
  second = r * e[..., 0] + (1.0 - r * r).sqrt() * e[..., 1]
  return torch.special.ndtr(torch.stack([e[..., 0], second], -1))


def new(z, u):
  """The new bandwidth, with the correlation it needs."""
  rho = fit._pearson_cor(z).nan_to_num(0.0).clamp(-0.95, 0.95)
  return rule.bandwidth(z, u, rho), rho


# a GPU at rest starts slowly
warm = torch.randn(3000, 3000, device="cuda")
start = time.perf_counter()
while time.perf_counter() - start < 4.0:
  timed(lambda: warm @ warm)

print("bandwidth step in ms, search of this branch -> new rule")
for lanes, n in SIZES:
  row = []
  for lowest in (0.4, 0.0):
    u = pairs(lanes, n, lowest)
    z = fit._qnorm(fit._to_pseudo_obs(u, None, None)).contiguous()
    old, rule_ms = race(
      lambda z=z: fit._select_bandwidth_constant(z),
      lambda z=z, u=u: new(z, u),
      3 if lanes == 400 else 7,
    )
    row.append(f"{old:.1f} -> {rule_ms:.1f}")
  print(f"{lanes} x {n}: {row[0]}; with an independent pair {row[1]}")
