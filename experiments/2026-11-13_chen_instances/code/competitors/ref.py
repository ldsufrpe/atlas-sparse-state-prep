"""Shim: the report-package competitor scripts import the shared cost model and
simulator either as `ref` or as `sparse_sp_benchmark`. Both names resolve to
code/atlaslib/sparse_sp_benchmark.py (the report version, LF line endings)."""
import os, sys
_HERE = os.path.dirname(os.path.abspath(__file__))
_LIB = os.path.normpath(os.path.join(_HERE, "..", "atlaslib"))
if _LIB not in sys.path:
    sys.path.insert(0, _LIB)
from sparse_sp_benchmark import *  # noqa: F401,F403
