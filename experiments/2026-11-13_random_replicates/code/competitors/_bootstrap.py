"""Import first in every runner: puts code/atlaslib and code/competitors on sys.path."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.normpath(os.path.join(HERE, "..", "atlaslib"))
REF_PATH = os.path.join(LIB, "sparse_sp_benchmark.py")
for p in (LIB, HERE):
    if p not in sys.path:
        sys.path.insert(0, p)
