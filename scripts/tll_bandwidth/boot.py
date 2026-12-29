"""Import this checkout's package with an extension built elsewhere."""

import importlib.util
import os
import sys
from pathlib import Path

NAME = "pyvinecopulib.pyvinecopulib_ext"


def boot() -> None:
  """Make ``import pyvinecopulib`` find this checkout."""
  # an editable install would rebuild its own checkout instead
  sys.meta_path[:] = [
    f for f in sys.meta_path if "ScikitBuild" not in type(f).__name__
  ]
  sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
  spec = importlib.util.spec_from_file_location(
    NAME, os.environ["PYVINECOPULIB_EXT"]
  )
  if spec is None or spec.loader is None:
    raise ImportError(NAME)
  module = importlib.util.module_from_spec(spec)
  sys.modules[NAME] = module
  spec.loader.exec_module(module)
