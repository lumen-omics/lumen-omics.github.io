"""Keep a record of every analysis call, so a session can be replayed as a script."""

from __future__ import annotations

import functools
import inspect
import json

KEY = "lumen_log"


def _plain(value):
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if hasattr(value, "item") and getattr(value, "ndim", 1) == 0:
        return value.item()
    return f"<{type(value).__name__}>"


def recorded(fn):
    """Append the call and its non-default arguments to ``a.uns['lumen_log']``."""
    sig = inspect.signature(fn)

    @functools.wraps(fn)
    def wrapper(a, *args, **kwargs):
        out = fn(a, *args, **kwargs)
        bound = sig.bind(a, *args, **kwargs).arguments
        first = next(iter(sig.parameters))
        given = {k: _plain(v) for k, v in bound.items() if k != first}
        log = list(a.uns.get(KEY, []))
        log.append(json.dumps([f"{fn.__module__}.{fn.__name__}", given]))
        a.uns[KEY] = log
        return out

    return wrapper


def script(a, source="sample.h5ad"):
    """Python source that repeats the recorded calls on ``source``."""
    lines = ["# Research use only. Not for clinical use.", "import anndata as ad", "import lumen as lm", "", f"a = ad.read_h5ad({source!r})"]
    for item in a.uns.get(KEY, []):
        name, given = json.loads(item)
        call = "lm." + name.removeprefix("lumen.")
        text = ", ".join(f"{k}={v!r}" for k, v in given.items())
        lines.append(f"{call}(a{', ' + text if text else ''})")
    return "\n".join(lines) + "\n"


def r_script(a, source="sample.h5ad"):
    """The same calls through reticulate, for an R session."""

    def lit(v):
        if v is None:
            return "NULL"
        if isinstance(v, bool):
            return "TRUE" if v else "FALSE"
        if isinstance(v, int):
            return f"{v}L"
        if isinstance(v, str):
            return json.dumps(v)
        if isinstance(v, list):
            return "list(" + ", ".join(map(lit, v)) + ")"
        if isinstance(v, dict):
            return "list(" + ", ".join(f"`{k}` = {lit(x)}" for k, x in v.items()) + ")"
        return repr(v)

    lines = ["library(reticulate)", 'lm <- import("lumen")', 'ad <- import("anndata")', "", f"a <- ad$read_h5ad({json.dumps(source)})"]
    for item in a.uns.get(KEY, []):
        name, given = json.loads(item)
        call = "lm$" + name.removeprefix("lumen.").replace(".", "$")
        text = "".join(f", {k} = {lit(v)}" for k, v in given.items())
        lines.append(f"invisible({call}(a{text}))")
    return "\n".join(lines) + "\n"
