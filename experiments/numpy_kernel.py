"""Build lightweight native research kernels against this NumPy installation."""
import os
from pathlib import Path
import subprocess
import sysconfig
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT/".build"/"conventions"
DENSE = np.ctypeslib.ndpointer(np.float64, flags=("C_CONTIGUOUS", "ALIGNED"))
INT = np.ctypeslib.ndpointer(np.int64, flags=("C_CONTIGUOUS", "ALIGNED"))
ABI = f"{np.__version__}-{sysconfig.get_config_var('SOABI')}"

def build_numpy_kernel(source, name, rebuild=False, *, headers=()):
    target = OUT / f"{name}-{ABI}.so"
    OUT.mkdir(exist_ok=True, parents=True)
    modified = max(p.stat().st_mtime_ns for p in (source,*headers))
    if rebuild or not target.exists() or target.stat().st_mtime_ns < modified:
        numpy = Path(np.get_include())
        with tempfile.TemporaryDirectory(dir=OUT) as tmp:
            temp = Path(tmp)/"kernel.so"
            cmd = [os.environ.get("CXX", "c++"), "-O3", "-std=c++17", "-fPIC", "-shared",
                   "-Wall", "-Wextra", "-I"+sysconfig.get_paths()["include"], "-I"+str(numpy),
                   str(source), str(numpy.parent.parent/"random/lib/libnpyrandom.a"),
                   str(numpy.parent/"lib/libnpymath.a"), "-o", str(temp)]
            subprocess.run(cmd, check=True)
            os.replace(temp, target)
    return target
