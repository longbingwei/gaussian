"""Build and load the analytic C++ matrix-element backend."""
import ctypes
from functools import cache
import hashlib
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

import numpy as np
from numpy.ctypeslib import ndpointer


@cache
def load_kernel():
    """Return the ctypes matrix assembler, compiling it on first use if needed.

    The cache key covers the source, compiler command and build flags.
    Select CXX and FEWBODY_CG_OPENMP before the first load in a process.
    """
    compiler = shlex.split(os.environ.get("CXX","c++"))
    if not compiler:
        raise RuntimeError("CXX must name a C++ compiler")
    openmp = os.environ.get("FEWBODY_CG_OPENMP", "1" if sys.platform.startswith("linux") else "0")
    source = Path(__file__).with_name("kernels.cpp")
    suffix = ".dylib" if sys.platform=="darwin" else ".so"
    flags = ["-O3","-std=c++17","-fPIC","-dynamiclib" if suffix==".dylib" else "-shared"]
    if openmp=="1":
        flags.append("-fopenmp")
    key_material = repr((compiler,flags,sys.platform,os.uname().machine)).encode()
    key = hashlib.sha256(source.read_bytes()+key_material).hexdigest()[:20]
    cache_dir = Path(os.environ.get("XDG_CACHE_HOME",str(Path.home()/".cache")))/"fewbody_cg"
    cache_dir.mkdir(parents=True,exist_ok=True)
    library = cache_dir/f"kernels-{key}{suffix}"
    if not library.is_file():
        with tempfile.TemporaryDirectory(dir=cache_dir) as directory:
            temp = Path(directory)/library.name
            try:
                subprocess.run([*compiler,*flags,str(source),"-o",str(temp)],
                               check=True,capture_output=True,text=True)
            except (OSError,subprocess.CalledProcessError) as exc:
                details = getattr(exc,"stderr",None) or str(exc)
                raise RuntimeError(f"C++ backend build failed. Check CXX and FEWBODY_CG_OPENMP.\n{details}") from exc
            # Publish a complete library even when separate processes compile at once.
            os.replace(temp,library)
    os.environ.setdefault("OMP_NUM_THREADS",str(min(os.cpu_count() or 1,8)))
    handle = ctypes.CDLL(str(library))
    function = handle.make_matrices
    # The C++ entry point and spatial_matrices document the buffer layout.
    array = ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
    integer = ctypes.c_int
    function.argtypes = [integer,integer,integer,array,array,array,array,
                         ctypes.c_double,integer,array]
    function.restype = None
    return function
