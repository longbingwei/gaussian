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


def libomp_dirs():
    """Return the first macOS (include, lib) pair holding omp.h and libomp.dylib.

    Covers the MacPorts layout (/opt/local/include/libomp and
    /opt/local/lib/libomp), Homebrew's keg-only opt/libomp prefix, and
    linked installations.
    """
    candidates = (
        ("/opt/local/include/libomp","/opt/local/lib/libomp"),
        ("/opt/homebrew/opt/libomp/include","/opt/homebrew/opt/libomp/lib"),
        ("/usr/local/opt/libomp/include","/usr/local/opt/libomp/lib"),
        ("/opt/local/include","/opt/local/lib"),
        ("/opt/homebrew/include","/opt/homebrew/lib"),
        ("/usr/local/include","/usr/local/lib"),
    )
    for include,library in candidates:
        include_path,library_path = Path(include),Path(library)
        if (include_path/"omp.h").is_file() and (library_path/"libomp.dylib").is_file():
            return include_path,library_path
    return None


def apple_clang(compiler):
    """Return whether the compiler tokens name Apple clang or its aliases."""
    names = [Path(token).name.lower() for token in compiler if not token.startswith("-")]
    return any("clang" in name or name in ("c++","cc","g++","gcc") for name in names)


def openmp_flags(compiler):
    """Return compiler flags that enable OpenMP for the selected compiler.

    GCC-like compilers accept -fopenmp directly, including on macOS.
    Apple clang needs -Xpreprocessor together with a libomp prefix.
    """
    if sys.platform!="darwin" or not apple_clang(compiler):
        return ["-fopenmp"]
    directories = libomp_dirs()
    if directories is None:
        raise RuntimeError(
            "OpenMP on macOS requires libomp (MacPorts or Homebrew). "
            "Install libomp, select a GCC compiler with CXX, or set FEWBODY_CG_OPENMP=0.")
    include,library = directories
    return ["-Xpreprocessor","-fopenmp",f"-I{include}",f"-L{library}","-lomp"]


@cache
def load_kernel():
    """Return the ctypes matrix assembler, compiling it on first use if needed.

    The cache key covers the source, compiler command and build flags.
    Select CXX, FEWBODY_CG_OPENMP, FEWBODY_CG_FLAGS and FEWBODY_CG_NATIVE
    before the first load in a process. OpenMP is enabled by default on
    Linux and on macOS when libomp or a GCC-like compiler is available.
    FEWBODY_CG_FLAGS appends compiler flags (for example
    -march=native); FEWBODY_CG_NATIVE=1 adds -march=native itself. Both
    change only rounding-level results and are off by default.
    """
    compiler = shlex.split(os.environ.get("CXX","c++"))
    if not compiler:
        raise RuntimeError("CXX must name a C++ compiler")
    requested = os.environ.get("FEWBODY_CG_OPENMP")
    if requested is None:
        available = (sys.platform.startswith("linux")
                     or (sys.platform=="darwin"
                         and (libomp_dirs() is not None or not apple_clang(compiler))))
        requested = "1" if available else "0"
    source = Path(__file__).with_name("kernels.cpp")
    if not source.is_file():
        source = (Path(__file__).resolve().parents[2] / "cpp" / "src" /
                  "GaussianKernel.cpp")
    if not source.is_file():
        raise RuntimeError(
            "shared kernel not found: run the legacy package in-tree or as "
            "an editable install from legacy/ (expected cpp/src/GaussianKernel.cpp)")
    suffix = ".dylib" if sys.platform=="darwin" else ".so"
    flags = ["-O3","-std=c++17","-fPIC","-dynamiclib" if suffix==".dylib" else "-shared"]
    if requested=="1":
        flags.extend(openmp_flags(compiler))
    flags.extend(shlex.split(os.environ.get("FEWBODY_CG_FLAGS","")))
    if os.environ.get("FEWBODY_CG_NATIVE")=="1":
        flags.append("-march=native")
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
    # Argument contract (C-contiguous buffers; layout in the GaussianKernel.cpp
    # header): d=A-1, count=n, offsets [n+1] (int32; entries of ket j),
    # ket widths [entries,d,d] and directions [entries,d] (float64),
    # entry weights [entries], pair frames [npair,d,d], range R in fm,
    # separable flag, and out [n,n,8] (the buffer spatial_matrices fills).
    array = ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
    integers = ndpointer(dtype=np.intc,flags="C_CONTIGUOUS")
    integer = ctypes.c_int
    function.argtypes = [integer,integer,integers,array,array,array,array,
                         ctypes.c_double,integer,array]
    function.restype = None
    return function
