"""Compile the Blood kernels to WebAssembly and to native shared libraries.

Needs x86-64 Linux (for the Blood bootstrap compiler) and ``pip install ziglang==0.14.1``.
Users of Lumen never run this. The package ships the compiled modules.

    python engine/build.py            # wasm and all native targets
    python engine/build.py --only x86_64-linux-gnu wasm
"""

import argparse
import hashlib
import json
import os
import re
import struct
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COMMIT = "3ceccbd2d0a57d43bf6d45a197fdc90d553eddf2"
ARTIFACTS = {
    "seed": "ad7067b6cb3024abcdb5f7c6b1dd121839690b82f2645e1a1051a260145ca822",
    "libblood_runtime_blood.a": "b46bfbc68f268cec4dd4fd26ea4fe9772cf435adc4cfe4d52c75d0a9ffe91ae0",
}
NATIVE = {
    "x86_64-linux-gnu": ("x86_64-linux-gnu.2.17", "liblumen-x86_64-linux.so"),
    "aarch64-linux-gnu": ("aarch64-linux-gnu.2.17", "liblumen-aarch64-linux.so"),
    "x86_64-macos": ("x86_64-macos", "liblumen-x86_64-macos.dylib"),
    "aarch64-macos": ("aarch64-macos", "liblumen-aarch64-macos.dylib"),
    "x86_64-windows": ("x86_64-windows-gnu", "lumen-x86_64-windows.dll"),
}
ALIGN = {"double": 8, "i64": 8, "ptr": 8, "float": 4, "i32": 4, "i8": 1, "i1": 1}


def compiler(work):
    for name, digest in ARTIFACTS.items():
        url = f"https://raw.githubusercontent.com/jkindrix/blood/{COMMIT}/bootstrap/{name}"
        local = os.environ.get("SEED_DIR")
        data = (
            (Path(local) / name).read_bytes()
            if local
            else urllib.request.urlopen(url).read()
        )
        if hashlib.sha256(data).hexdigest() != digest:
            raise RuntimeError("Unexpected bootstrap hash for " + name)
        (work / ("seed" if name == "seed" else "libblood_runtime.a")).write_bytes(data)
    (work / "seed").chmod(0o700)


def signatures(source):
    """Name, argument types and result of every public kernel."""
    found = {}
    for name, args, result in re.findall(
        r"pub fn (\w+)\((.*?)\)(?: -> (\w+))? \{", source, re.S
    ):
        pairs = re.findall(r"(\w+): (\*(?:const|mut) \w+|\w+)", args)
        found[name] = {
            "args": [
                [k, t.replace("*const ", "in ").replace("*mut ", "out ")]
                for k, t in pairs
            ],
            "result": result or None,
        }
    return found


def clean_ir(text, public):
    """Keep the self-contained kernels and drop the host runtime and debug records."""
    functions = re.findall(r"^define [^\n]*?@def\d+_\w+\(.*?^}", text, re.M | re.S)
    functions = [f for f in functions if not re.match(r"define \w+ @def\d+_main\(", f)]
    ir = "\n".join(functions)
    ir = re.sub(r"^.*@llvm.dbg.*$|,? !dbg !\d+", "", ir, flags=re.M)
    ir = re.sub(r"@def\d+_", "@", ir)

    # The compiler claims 8-byte alignment for every access. Use the natural one.
    def align(m):
        return f"{m[1]}, align {ALIGN[m[2]]}"

    ir = re.sub(
        r"((?:load|store) (double|i64|ptr|float|i32|i8|i1)\b[^\n]*?), align \d+",
        align,
        ir,
    )
    ir = re.sub(
        r"^define (\w+) @(\w+)\(",
        lambda m: (
            m[0] if m[2] in public else f"define internal {m[1]} @{m[2]}("
        ),
        ir,
        flags=re.M,
    )
    # A float literal must be exactly representable in single precision.
    ir = re.sub(
        r"float 0x([0-9A-F]{16})",
        lambda m: "float 0x" + struct.pack(">d", struct.unpack(">f", struct.pack(
            ">f", struct.unpack(">d", bytes.fromhex(m[1]))[0]))[0]).hex().upper(),
        ir,
    )
    ir = ir.replace("call double @sqrt(", "call double @llvm.sqrt.f64(")
    ir = ir.replace("call void @blood_panic_div_zero(", "call void @lumen_trap(")
    leftovers = set(re.findall(r"call [\w ]+ @([\w.]+)\(", ir)) - set(
        re.findall(r"^define [^@]*@(\w+)\(", ir, re.M)
    )
    allowed = {"llvm.sqrt.f64", "lumen_trap", "llvm.trap"}
    if leftovers - allowed:
        raise RuntimeError(f"Kernels call the host runtime: {leftovers - allowed}")
    return (
        "declare double @llvm.sqrt.f64(double)\n"
        "declare void @llvm.trap()\n"
        "define internal void @lumen_trap() {\n  call void @llvm.trap()\n  unreachable\n}\n"
        + ir
        + "\n"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", nargs="*", default=[*NATIVE, "wasm"])
    targets = parser.parse_args().only
    display = (ROOT / "engine/spatial.blood").read_text()
    source = display.replace("fn main() {}", "") + (
        ROOT / "engine/analysis.blood"
    ).read_text()
    table = signatures(source)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        compiler(work)
        (work / "lumen.blood").write_text(source)
        subprocess.run(
            ["./seed", "build", "--no-cache", "--emit", "llvm-ir", "lumen.blood", "-o", "all.ll"],
            cwd=tmp,
            check=True,
            stdout=subprocess.DEVNULL,
        )
        ir = clean_ir((work / "all.ll").read_text(), table)
        (work / "kernels.ll").write_text(ir)
        zig = [sys.executable, "-m", "ziglang", "cc", "-O3", "kernels.ll"]
        lib = ROOT / "lumen/lib"
        lib.mkdir(exist_ok=True)
        for key in targets:
            if key == "wasm":
                out = ROOT / "lumen/web/lumen.wasm"
                flags = ["-target", "wasm32-freestanding", "-msimd128", "-nostdlib", "-Wl,--no-entry"]
                flags += [f"-Wl,--export={k}" for k in [*table, "__heap_base"]]
            else:
                triple, name = NATIVE[key]
                out = lib / name
                flags = ["-target", triple, "-shared", "-fPIC", "-s"]
                if key == "x86_64-linux-gnu":
                    flags += ["-mcpu=x86_64_v3"] if os.environ.get("V3") else []
            subprocess.run([*zig, *flags, "-o", str(out)], cwd=tmp, check=True)
            print(out.relative_to(ROOT), out.stat().st_size)
        for stray in [*lib.glob("*.lib"), *lib.glob("*.pdb")]:
            stray.unlink()
        if "KEEP_IR" in os.environ:
            Path(os.environ["KEEP_IR"]).write_text(ir)
    (ROOT / "lumen/web/kernels.json").write_text(json.dumps(table, indent=0) + "\n")


if __name__ == "__main__":
    main()
