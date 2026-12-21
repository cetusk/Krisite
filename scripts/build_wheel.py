#!/usr/bin/env python3
"""Build and smoke-test a universal py3-none-<platform> Krisite binary wheel.

Works with either `python -m pip wheel` or `uv build --wheel`, and verifies the
resulting wheel in an isolated environment with `KRISITE_C_LIB` unset.

Usage:
    python scripts/build_wheel.py [--prebuilt /path/to/libkrisite_c.so] [--out dist]
"""

from __future__ import annotations

import argparse
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path


def _find_uv() -> str | None:
    uv = shutil.which("uv")
    if uv:
        return uv
    local_uv = Path.home() / ".local/bin/uv"
    return str(local_uv) if local_uv.is_file() else None


def main() -> int:
    ap = argparse.ArgumentParser(description="Build and verify Krisite binary wheel")
    ap.add_argument("--prebuilt", default="", help="Optional path to prebuilt libkrisite_c.{so,dylib,dll}")
    ap.add_argument("--out", default="dist", help="Output directory for built wheel")
    ap.add_argument("--skip-verify", action="store_true", help="Skip isolated smoke test")
    args = ap.parse_args()

    repo = Path(__file__).resolve().parent.parent
    out_dir = (repo / args.out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    if args.prebuilt:
        env["KRISITE_PREBUILT_C_LIB"] = str(Path(args.prebuilt).resolve())

    for old in out_dir.glob("krisite-*.whl"):
        old.unlink()

    has_pip = importlib.util.find_spec("pip") is not None
    uv_bin = _find_uv()
    if has_pip:
        cmd = [sys.executable, "-m", "pip", "wheel", "--no-deps", "--no-build-isolation", "-w", str(out_dir), str(repo)]
    elif uv_bin:
        cmd = [uv_bin, "build", "--wheel", "--out-dir", str(out_dir), str(repo)]
    else:
        raise RuntimeError("Neither `pip` nor `uv` found to build wheel.")

    print("Running:", " ".join(cmd))
    subprocess.run(cmd, env=env, check=True)

    wheels = sorted(out_dir.glob("krisite-*.whl"))
    if not wheels:
        raise RuntimeError(f"No wheel generated under {out_dir}")
    whl = wheels[-1]
    print(f"Built wheel: {whl.name} ({whl.stat().st_size:,} bytes)")
    assert "-py3-none-" in whl.name, f"Expected universal py3-none wheel tag, got {whl.name}"

    with zipfile.ZipFile(whl, "r") as zf:
        names = zf.namelist()
        lib_entries = [n for n in names if "krisite/_lib/" in n]
        assert lib_entries, f"No bundled C ABI library found inside {whl.name}: {names}"
        print(f"Bundled native library: {lib_entries}")

    if args.skip_verify:
        return 0

    # Extract wheel into a clean temporary directory and test with KRISITE_C_LIB unset
    with tempfile.TemporaryDirectory(prefix="krisite_whl_test_") as td:
        site_dir = Path(td) / "site"
        with zipfile.ZipFile(whl, "r") as zf:
            zf.extractall(site_dir)
        smoke = (
            "import os, krisite; "
            "assert 'KRISITE_C_LIB' not in os.environ; "
            "print('Wheel loaded:', krisite.__file__, 'v' + krisite.version(), f'b={krisite.coord_bits()}'); "
            "a = krisite.Mesh.from_lists("
            "[(-1,-1,-1),(1,-1,-1),(1,1,-1),(-1,1,-1),(-1,-1,1),(1,-1,1),(1,1,1),(-1,1,1)],"
            "[(0,2,1),(0,3,2),(4,5,6),(4,6,7),(0,1,5),(0,5,4),(2,3,7),(2,7,6),(0,4,7),(0,7,3),(1,2,6),(1,6,5)]); "
            "b = krisite.Mesh.from_lists("
            "[(-0.5,-0.5,-0.5),(1.5,-0.5,-0.5),(1.5,1.5,-0.5),(-0.5,1.5,-0.5),(-0.5,-0.5,1.5),(1.5,-0.5,1.5),(1.5,1.5,1.5),(-0.5,1.5,1.5)],"
            "[(0,2,1),(0,3,2),(4,5,6),(4,6,7),(0,1,5),(0,5,4),(2,3,7),(2,7,6),(0,4,7),(0,7,3),(1,2,6),(1,6,5)]); "
            "d = a.difference(b, assume_nsi=True); assert d.is_manifold() and d.volume() > 0; "
            "f = a.bevel(0.15, radius_end=0.25, segments=3); assert f.is_manifold() and f.euler_characteristic() == 2; "
            "raw = d.encode_krs(14); assert len(raw) > 16; "
            "print('WHEEL_ISOLATED_SMOKE_OK')"
        )
        clean_env = {k: v for k, v in os.environ.items() if k not in ("KRISITE_C_LIB", "PYTHONPATH")}
        clean_env["PYTHONPATH"] = str(site_dir)
        subprocess.run([sys.executable, "-c", smoke], cwd=td, env=clean_env, check=True)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
