"""Load the compiled Blood kernels and call them from NumPy.

Each kernel is a plain C-ABI function, so ctypes releases the GIL while it runs and
Python threads give real parallelism. ``blocks`` splits a row range over threads.
"""

from __future__ import annotations

import ctypes
import json
import os
import platform
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
_SCALAR = {"i32": ctypes.c_int32, "i64": ctypes.c_int64, "f32": ctypes.c_float, "f64": ctypes.c_double}
_DTYPE = {"i32": np.int32, "i64": np.int64, "f32": np.float32, "f64": np.float64, "u8": np.uint8}


def _library():
    machine = platform.machine().lower()
    arch = {"amd64": "x86_64", "arm64": "aarch64"}.get(machine, machine)
    system = {"linux": "linux.so", "darwin": "macos.dylib", "win32": "windows.dll"}.get(sys.platform)
    prefix = "lumen" if sys.platform == "win32" else "liblumen"
    path = HERE / "lib" / f"{prefix}-{arch}-{system}"
    if system is None or not path.exists():
        raise ImportError(
            f"Lumen has no native kernels for {sys.platform} on {machine}. "
            "The browser application works on any system."
        )
    return ctypes.CDLL(str(path)), path


_lib, LIBRARY = _library()
TABLE = json.loads((HERE / "web" / "kernels.json").read_text())
_threads = int(os.environ.get("LUMEN_THREADS", os.cpu_count() or 1))


def set_threads(n):
    """Set the number of worker threads. Results do not depend on it."""
    global _threads
    if int(n) < 1:
        raise ValueError("Use at least one thread.")
    _threads = int(n)


def get_threads():
    return _threads


def _bind(name, spec):
    fn = getattr(_lib, name)
    kinds = [t for _, t in spec["args"]]
    fn.argtypes = [_SCALAR.get(t, ctypes.c_void_p) for t in kinds]
    fn.restype = _SCALAR.get(spec["result"])
    checks = [(i, k, _DTYPE[t.split()[1]], t.startswith("out")) for i, (k, t) in enumerate(spec["args"]) if " " in t]

    def call(*args):
        if len(args) != len(kinds):
            raise TypeError(f"{name} takes {len(kinds)} arguments, got {len(args)}")
        raw = list(args)  # args keeps temporary arrays alive during the call
        for i, key, dtype, written in checks:
            a = args[i]
            if not isinstance(a, np.ndarray) or a.dtype != dtype or not a.flags.c_contiguous:
                raise TypeError(f"{name}: {key} must be a contiguous {dtype.__name__} array")
            if written and not a.flags.writeable:
                raise TypeError(f"{name}: {key} is read-only")
            raw[i] = a.ctypes.data
        return fn(*raw)

    call.__name__ = name
    call.__doc__ = f"{name}({', '.join(f'{k}: {t}' for k, t in spec['args'])})"
    return call


class _Kernels:
    """Attribute access to every kernel, for example ``K.grid_knn``."""


K = _Kernels()
for _name, _spec in TABLE.items():
    setattr(K, _name, _bind(_name, _spec))


def blocks(n, task, least=2048):
    """Run ``task(lo, hi)`` over consecutive blocks of ``range(n)`` and return the results.

    More blocks than threads are used, so uneven rows still balance.
    """
    n = int(n)
    parts = min(max(1, n // max(1, least)), _threads * 4) if _threads > 1 else 1
    edges = [n * i // parts for i in range(parts + 1)]
    spans = [(a, b) for a, b in zip(edges, edges[1:]) if b > a]
    if len(spans) <= 1:
        return [task(a, b) for a, b in spans]
    with ThreadPoolExecutor(_threads) as pool:
        return list(pool.map(lambda s: task(*s), spans))


def workers(items, task):
    """Map a task over items with the configured threads."""
    items = list(items)
    if _threads == 1 or len(items) < 2:
        return [task(i) for i in items]
    with ThreadPoolExecutor(_threads) as pool:
        return list(pool.map(task, items))
