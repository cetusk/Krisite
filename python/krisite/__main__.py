"""Zero-dependency CLI for Krisite (info / convert / seal / simplify)."""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import Optional, Sequence

import krisite


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        prog="krisite",
        description="Krisite Exact 3D Geometry & KRS Mesh Codec CLI",
    )
    parser.add_argument("--version", action="store_true", help="Print Krisite library version")
    sub = parser.add_subparsers(dest="cmd")

    p_info = sub.add_parser("info", help="Inspect mesh topology, manifoldness, volume, and Euler χ")
    p_info.add_argument("input", help="Input mesh (.krs / .glb / .stl / .ply / .obj)")

    p_conv = sub.add_parser("convert", help="Convert between .krs, .glb, .stl, .ply, and .obj")
    p_conv.add_argument("input", help="Input mesh file")
    p_conv.add_argument("output", help="Output mesh file")
    p_conv.add_argument("--qbits", type=int, default=14, help="KRS quantization bits (8..26)")

    p_seal = sub.add_parser("seal", help="Fill open boundary holes with biharmonic fairing")
    p_seal.add_argument("input", help="Input mesh file")
    p_seal.add_argument("output", help="Output sealed mesh file")
    p_seal.add_argument("--no-fair", action="store_true", help="Disable C1 biharmonic fairing")
    p_seal.add_argument("--qbits", type=int, default=14, help="KRS quantization bits (8..26)")

    p_simp = sub.add_parser("simplify", help="Certified QEM simplification (NSI-safe by default)")
    p_simp.add_argument("input", help="Input mesh file")
    p_simp.add_argument("output", help="Output simplified mesh file")
    p_simp.add_argument("--tris", type=int, required=True, help="Target triangle count")
    p_simp.add_argument(
        "--allow-self-intersect",
        action="store_true",
        help="Disable local 3D non-self-intersection guard",
    )
    p_simp.add_argument("--qbits", type=int, default=14, help="KRS quantization bits (8..26)")

    args = parser.parse_args(argv)
    if args.version:
        print(f"krisite {krisite.version()} (b={krisite.coord_bits()}, gpu={krisite.gpu_available()})")
        return 0
    if not args.cmd:
        parser.print_help()
        return 0

    if args.cmd == "info":
        in_sz = os.path.getsize(args.input)
        with krisite.Mesh.load(args.input) as m:
            print(f"File:     {args.input} ({in_sz:,} B)")
            print(f"Vertices: {m.vertex_count:,}")
            print(f"Faces:    {m.triangle_count:,}")
            print(f"Manifold: {m.is_manifold()}")
            print(f"Shells:   {m.shell_count()}")
            print(f"Euler χ:  {m.euler_characteristic()}")
            print(f"Volume:   {m.volume():.6f}")
        return 0

    if args.cmd == "convert":
        in_sz = os.path.getsize(args.input)
        with krisite.Mesh.load(args.input) as m:
            m.save(args.output, quant_bits=args.qbits)
            out_sz = os.path.getsize(args.output)
            ratio = (in_sz / out_sz) if out_sz > 0 else 0.0
            print(
                f"{Path(args.input).name} ({in_sz:,} B) -> {Path(args.output).name} "
                f"({out_sz:,} B, {ratio:.2f}x) [V={m.vertex_count}, F={m.triangle_count}]"
            )
        return 0

    if args.cmd == "seal":
        with krisite.Mesh.load(args.input) as m:
            with m.fill_holes(fair_biharmonic=not args.no_fair) as sealed:
                sealed.save(args.output, quant_bits=args.qbits)
                print(
                    f"Sealed: F {m.triangle_count} -> {sealed.triangle_count}, "
                    f"manifold={sealed.is_manifold()}, χ={sealed.euler_characteristic()}"
                )
        return 0

    if args.cmd == "simplify":
        with krisite.Mesh.load(args.input) as m:
            with m.simplify(
                args.tris, prevent_self_intersection=not args.allow_self_intersect
            ) as simp:
                simp.save(args.output, quant_bits=args.qbits)
                print(
                    f"Simplified: F {m.triangle_count} -> {simp.triangle_count}, "
                    f"manifold={simp.is_manifold()}"
                )
        return 0

    return 1


if __name__ == "__main__":
    sys.exit(main())
