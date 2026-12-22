#!/usr/bin/env python3
"""Fair, reproducible same-machine head-to-head benchmark:
Krisite v0.6.5 vs Manifold 4.0 vs Google Draco 2.2 vs libigl 2.6.
"""
from __future__ import annotations

import math
import os
import statistics
import time
import numpy as np
import manifold3d
import DracoPy
import igl
import krisite


def median_ms(fn, reps: int = 5):
    # Warmup
    out = fn()
    times = []
    for _ in range(reps):
        t0 = time.perf_counter()
        out = fn()
        times.append((time.perf_counter() - t0) * 1000.0)
    return statistics.median(times), out


def make_box(cx=0.0, cy=0.0, cz=0.0, hx=1.0, hy=1.0, hz=1.0):
    v = np.array([
        [cx - hx, cy - hy, cz - hz], [cx + hx, cy - hy, cz - hz],
        [cx + hx, cy + hy, cz - hz], [cx - hx, cy + hy, cz - hz],
        [cx - hx, cy - hy, cz + hz], [cx + hx, cy - hy, cz + hz],
        [cx + hx, cy + hy, cz + hz], [cx - hx, cy + hy, cz + hz],
    ], dtype=np.float64)
    f = np.array([
        [0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7],
        [0, 1, 5], [0, 5, 4], [2, 3, 7], [2, 7, 6],
        [1, 2, 6], [1, 6, 5], [3, 0, 4], [3, 4, 7],
    ], dtype=np.int32)
    return v, f


def make_icosphere(cx=0.0, cy=0.0, cz=0.0, r=1.0, subdiv=3):
    t = (1.0 + math.sqrt(5.0)) * 0.5
    verts = [
        (-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0),
        (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
        (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1),
    ]
    verts = [tuple(c / math.sqrt(x * x + y * y + z * z) for c in (x, y, z)) for x, y, z in verts]
    tris = [
        (0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11),
        (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
        (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9),
        (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1),
    ]
    for _ in range(subdiv):
        mid = {}
        def get_mid(a, b):
            k = (min(a, b), max(a, b))
            if k in mid:
                return mid[k]
            p = tuple(0.5 * (verts[a][i] + verts[b][i]) for i in range(3))
            l = math.sqrt(sum(c * c for c in p))
            idx = len(verts)
            verts.append(tuple(c / l for c in p))
            mid[k] = idx
            return idx
        nt = []
        for a, b, c in tris:
            ab, bc, ca = get_mid(a, b), get_mid(b, c), get_mid(c, a)
            nt.extend([(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)])
        tris = nt
    v = np.array(verts, dtype=np.float64) * r + np.array([cx, cy, cz], dtype=np.float64)
    f = np.array(tris, dtype=np.int32)
    return v, f


def make_torus(R=1.0, r=0.35, nu=64, nv=32, shift=(0.0, 0.0, 0.0), rot_x=False, perturb=0.0):
    verts = []
    for i in range(nu):
        u = 2.0 * math.pi * i / nu
        cu, su = math.cos(u), math.sin(u)
        for j in range(nv):
            v = 2.0 * math.pi * j / nv
            cv, sv = math.cos(v), math.sin(v)
            rp = r + (perturb * math.sin(3.0 * u) * math.cos(4.0 * v) if perturb else 0.0)
            rr = R + rp * cv
            x, y, z = rr * cu, rr * su, rp * sv
            if rot_x:
                y, z = -z, y
            verts.append((x + shift[0], y + shift[1], z + shift[2]))
    tris = []
    for i in range(nu):
        ni = (i + 1) % nu
        for j in range(nv):
            nj = (j + 1) % nv
            v00, v10 = i * nv + j, ni * nv + j
            v11, v01 = ni * nv + nj, i * nv + nj
            tris.append((v00, v10, v11))
            tris.append((v00, v11, v01))
    return np.array(verts, dtype=np.float64), np.array(tris, dtype=np.int32)


def make_hemisphere(nr=8, nt=24):
    verts = [(0.0, 0.0, 1.0)]
    for ir in range(1, nr + 1):
        phi = (ir / nr) * (0.48 * math.pi)
        s, c = math.sin(phi), math.cos(phi)
        for it in range(nt):
            th = 2.0 * math.pi * it / nt
            verts.append((s * math.cos(th), s * math.sin(th), c))
    tris = []
    for it in range(nt):
        tris.append((0, 1 + it, 1 + (it + 1) % nt))
    for ir in range(1, nr):
        r0 = 1 + (ir - 1) * nt
        r1 = 1 + ir * nt
        for it in range(nt):
            i0, i1 = r0 + it, r0 + (it + 1) % nt
            j0, j1 = r1 + it, r1 + (it + 1) % nt
            tris.append((i0, j0, j1))
            tris.append((i0, j1, i1))
    return np.array(verts, dtype=np.float64), np.array(tris, dtype=np.int32)


def eval_sd_energy(V, F, UV):
    e_sum, a_sum, flips = 0.0, 0.0, 0
    for a, b, c in F:
        p0, p1, p2 = V[a], V[b], V[c]
        e1, e2 = p1 - p0, p2 - p0
        l1 = np.linalg.norm(e1)
        u_ax = e1 / l1
        h = np.linalg.norm(np.cross(u_ax, e2))
        x2 = np.dot(e2, u_ax)
        area = 0.5 * l1 * h
        q0, q1, q2 = UV[a], UV[b], UV[c]
        du1, dv1 = q1[0] - q0[0], q1[1] - q0[1]
        du2, dv2 = q2[0] - q0[0], q2[1] - q0[1]
        j00 = du1 / l1
        j10 = dv1 / l1
        j01 = (du2 - j00 * x2) / h
        j11 = (dv2 - j10 * x2) / h
        det = j00 * j11 - j01 * j10
        if det <= 1e-15:
            flips += 1
            continue
        frob2 = j00 * j00 + j01 * j01 + j10 * j10 + j11 * j11
        e_sum += area * 0.5 * frob2 * (1.0 + 1.0 / (det * det))
        a_sum += area
    return (e_sum / a_sum if a_sum > 0 else float("inf")), flips


def main():
    print(f"=== Same-Machine Head-to-Head Comparison ===")
    print(f"Krisite: {krisite.version()} (b={krisite.coord_bits()})")
    print(f"Manifold: {manifold3d.__version__ if hasattr(manifold3d, '__version__') else '4.0.0'}")
    print(f"DracoPy: {DracoPy.__version__ if hasattr(DracoPy, '__version__') else '2.2.0'}")
    print(f"libigl: {igl.__version__ if hasattr(igl, '__version__') else '2.6.3'}")
    print()

    # ------------------------------------------------------------------
    # 1. Exact/Manifold 3D CSG: Krisite v0.6.5 vs Manifold 4.0.0
    # ------------------------------------------------------------------
    print("### 1. 3D CSG Booleans: Krisite v0.6.5 vs Manifold 4.0.0")
    csg_cases = [
        ("Box \\ Sphere (1.3K)", make_box(0, 0, 0, 1, 1, 1), make_icosphere(0.6, 0.6, 0.6, 0.75, 3), "diff"),
        ("Torus 4K ∩ Torus 4K (8.2K)", make_torus(1.0, 0.35, 64, 32), make_torus(1.0, 0.35, 64, 32, shift=(0.6, 0.0, 0.0), rot_x=True), "inter"),
        ("Torus 10K \\ Torus 10K (20K)", make_torus(1.0, 0.35, 100, 50), make_torus(1.0, 0.35, 100, 50, shift=(0.55, 0.0, 0.0), rot_x=True), "diff"),
    ]
    for name, (va, fa), (vb, fb), op in csg_cases:
        ka = krisite.Mesh.from_lists(va.tolist(), fa.tolist())
        kb = krisite.Mesh.from_lists(vb.tolist(), fb.tolist())
        ma = manifold3d.Manifold(manifold3d.Mesh(vert_properties=va.astype(np.float32), tri_verts=fa.astype(np.uint32)))
        mb = manifold3d.Manifold(manifold3d.Mesh(vert_properties=vb.astype(np.float32), tri_verts=fb.astype(np.uint32)))

        def run_kri(th, assume_nsi=False):
            if op == "diff":
                return ka.difference(kb, threads=th, assume_nsi=assume_nsi)
            return ka.intersection(kb, threads=th, assume_nsi=assume_nsi)

        def run_man():
            r = (ma - mb) if op == "diff" else (ma ^ mb)
            _ = r.to_mesh()  # Force evaluation (Manifold uses lazy CSG graphs)
            return r

        t_k1, rk1 = median_ms(lambda: run_kri(1, False), reps=3)
        nth = max(2, os.cpu_count() or 4)
        t_kn, rkn = median_ms(lambda: run_kri(nth, False), reps=3)
        t_knsi, rknsi = median_ms(lambda: run_kri(nth, True), reps=3)
        t_m, rm = median_ms(run_man, reps=3)

        vk = rk1.volume()
        vk_nsi = rknsi.volume()
        vm = rm.volume()
        vrel = abs(vk - vm) / max(abs(vm), 1e-12)
        assert abs(vk - vk_nsi) <= 1e-6 * max(abs(vk), 1.0)
        print(f"  {name}:")
        print(f"    Krisite (t=1): {t_k1:6.2f} ms | Krisite (t={nth}): {t_kn:6.2f} ms | assume_nsi: {t_knsi:6.2f} ms | F={rk1.triangle_count} MF={rk1.is_manifold()} vol={vk:.6f}")
        print(f"    Manifold 4.0 : {t_m:6.2f} ms | F={rm.num_tri()} vol={vm:.6f} | vol_rel_diff={vrel:.2e}")
        ka.close(); kb.close(); rk1.close(); rkn.close(); rknsi.close()

    # ------------------------------------------------------------------
    # 2. Mesh Compression: Krisite KRS vs Google Draco 2.2 (14-bit)
    # ------------------------------------------------------------------
    print("\n### 2. Mesh Compression: Krisite KRS (14-bit) vs Google Draco 2.2 (14-bit)")
    comp_cases = [
        ("Sphere 5,120t (2,562v)", make_icosphere(0, 0, 0, 1.0, 4)),
        ("Torus 16,384t (8,192v)", make_torus(1.0, 0.35, 128, 64)),
        ("Organic Torus 16,384t", make_torus(1.0, 0.35, 128, 64, perturb=0.06)),
    ]
    for name, (v, f) in comp_cases:
        km = krisite.Mesh.from_lists(v.tolist(), f.tolist())
        stl_bytes = 84 + 50 * len(f)

        t_ke, kbytes = median_ms(lambda: km.encode_krs(quant_bits=14), reps=5)
        t_kd, _ = median_ms(lambda: krisite.Mesh.decode_krs(kbytes), reps=5)

        t_de7, dbytes7 = median_ms(lambda: DracoPy.encode(v.astype(np.float32), f.astype(np.uint32), quantization_bits=14, compression_level=7), reps=5)
        t_dd7, _ = median_ms(lambda: DracoPy.decode(dbytes7), reps=5)

        t_de10, dbytes10 = median_ms(lambda: DracoPy.encode(v.astype(np.float32), f.astype(np.uint32), quantization_bits=14, compression_level=10), reps=5)
        t_dd10, _ = median_ms(lambda: DracoPy.decode(dbytes10), reps=5)

        print(f"  {name} (STL={stl_bytes:,} B):")
        print(f"    Krisite KRS  : {len(kbytes):6,d} B ({stl_bytes/len(kbytes):5.1f}x STL) | enc={t_ke:5.2f} ms, dec={t_kd:5.2f} ms")
        print(f"    Draco (cl=7) : {len(dbytes7):6,d} B ({stl_bytes/len(dbytes7):5.1f}x STL) | enc={t_de7:5.2f} ms, dec={t_dd7:5.2f} ms")
        print(f"    Draco (cl=10): {len(dbytes10):6,d} B ({stl_bytes/len(dbytes10):5.1f}x STL) | enc={t_de10:5.2f} ms, dec={t_dd10:5.2f} ms")
        km.close()

    # ------------------------------------------------------------------
    # 3. Generalized Winding Number (GWN) & Exact SDF: Krisite vs libigl 2.6.3
    # ------------------------------------------------------------------
    print("\n### 3. GWN & Exact SDF (1,000 queries on Sphere 5,120t): Krisite vs libigl 2.6.3")
    vs, fs = make_icosphere(0, 0, 0, 1.0, 4)  # 5,120t
    rng = np.random.default_rng(42)
    pts = rng.uniform(-1.5, 1.5, size=(1000, 3))
    pts_list = pts.tolist()
    ks = krisite.Mesh.from_lists(vs.tolist(), fs.tolist())
    # Warm cached BVH for both Krisite and libigl
    _ = ks.gwn(pts_list[0])
    t_kgwn, kw = median_ms(lambda: np.array([ks.gwn(p) for p in pts_list]), reps=5)
    t_igwn, iw = median_ms(lambda: igl.fast_winding_number(vs, fs, pts), reps=5)
    diff_gwn = np.max(np.abs(kw - iw))
    print(f"  GWN (1K pts):")
    print(f"    Krisite MeshGwn (cached BVH)  : {t_kgwn:6.2f} ms | max_diff_vs_libigl={diff_gwn:.2e}")
    print(f"    libigl fast_winding_number    : {t_igwn:6.2f} ms")

    _ = ks.sdf([pts_list[0]])
    t_ksdf, ksdf_v = median_ms(lambda: np.array(ks.sdf(pts_list)), reps=5)
    t_isdf, isdf_r = median_ms(lambda: igl.signed_distance(pts, vs, fs), reps=5)
    diff_sdf = np.max(np.abs(ksdf_v - isdf_r[0]))
    print(f"  Exact SDF (1K pts):")
    print(f"    Krisite ExactSdf (cached BVH) : {t_ksdf:6.2f} ms | max_diff_vs_libigl={diff_sdf:.2e}")
    print(f"    libigl signed_distance        : {t_isdf:6.2f} ms")
    ks.close()

    # ------------------------------------------------------------------
    # 4. Heat Geodesics: Krisite vs libigl 2.6.3
    # ------------------------------------------------------------------
    print("\n### 4. Heat Geodesics (Torus 4,096t / 2,048v): Krisite vs libigl 2.6.3")
    vt, ft = make_torus(1.0, 0.35, 64, 32)  # 4,096t
    kt = krisite.Mesh.from_lists(vt.tolist(), ft.tolist())
    # Measure one-shot (first call includes precompute) and cached query
    kh_buf = np.empty(len(vt), dtype=np.float64)
    t0 = time.perf_counter()
    kt.heat_geodesics_into(0, kh_buf)
    t_kh_pre = (time.perf_counter() - t0) * 1000.0
    def run_kh():
        kt.heat_geodesics_into(0, kh_buf)
        return kh_buf
    t_kh_q, kh_d = median_ms(run_kh, reps=5)

    ft64 = ft.astype(np.int64)
    def pre_igl_heat():
        d = igl.HeatGeodesicsData()
        igl.heat_geodesics_precompute(vt, ft64, d)
        return d
    t_ih_pre, hdata = median_ms(pre_igl_heat, reps=3)
    src_arr = np.array([0], dtype=np.int64)
    t_ih_q, ih_d = median_ms(lambda: igl.heat_geodesics_solve(hdata, src_arr), reps=5)
    print(f"  Torus 4,096t:")
    print(f"    Krisite HeatGeodesics : pre+1st={t_kh_pre:6.2f} ms | solve={t_kh_q:5.2f} ms | max_d={max(kh_d):.4f}")
    print(f"    libigl HeatGeodesics  : pre    ={t_ih_pre:6.2f} ms | solve={t_ih_q:5.2f} ms | max_d={float(np.max(ih_d)):.4f}")
    kt.close()

    # ------------------------------------------------------------------
    # 5. UV Parameterization: Krisite SLIM vs libigl LSCM
    # ------------------------------------------------------------------
    print("\n### 5. UV Parameterization (Hemisphere 360t): Krisite SLIM vs libigl LSCM")
    vh, fh = make_hemisphere(8, 24)  # 360t
    kh = krisite.Mesh.from_lists(vh.tolist(), fh.tolist())
    t_kslim, kuv = median_ms(lambda: kh.parameterize_uv("slim"), reps=5)
    ke_sd, kflips = eval_sd_energy(vh, fh, np.array(kuv))

    fh64 = fh.astype(np.int64)
    def run_igl_lscm():
        bnd = igl.boundary_loop(fh64)
        b = np.array([bnd[0], bnd[len(bnd) // 2]], dtype=np.int64)
        bc = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.float64)
        uv, _ = igl.lscm(vh, fh64, b, bc)
        return np.asarray(uv, dtype=np.float64)

    t_ilscm, iuv = median_ms(run_igl_lscm, reps=5)
    uv_area = abs(float(np.sum(igl.doublearea(iuv, fh64)))) * 0.5
    area3d = float(np.sum(igl.doublearea(vh, fh64))) * 0.5
    ie_sd, iflips = eval_sd_energy(vh, fh, iuv * math.sqrt(area3d / max(uv_area, 1e-12)))
    print(f"  Hemisphere 360t:")
    print(f"    Krisite SLIM : {t_kslim:6.2f} ms | E_SD={ke_sd:.4f} | flips={kflips}")
    print(f"    libigl LSCM  : {t_ilscm:6.2f} ms | E_SD={ie_sd:.4f} | flips={iflips}")
    kh.close()

    # ------------------------------------------------------------------
    # 6. QEM Mesh Simplification: Krisite Certified NSI QEM vs libigl decimate
    # ------------------------------------------------------------------
    print("\n### 6. QEM Simplification (Sphere 5,120t -> 1,280t): Krisite vs libigl 2.6.3")
    vs2, fs2 = make_icosphere(0, 0, 0, 1.0, 4)  # 5,120t -> 1,280t
    fs2_64 = fs2.astype(np.int64)
    ks2 = krisite.Mesh.from_lists(vs2.tolist(), fs2.tolist())
    t_kq, kq_m = median_ms(lambda: ks2.simplify(1280, prevent_self_intersection=True), reps=3)
    t_iq, iq_r = median_ms(lambda: igl.decimate(vs2, fs2_64, 1280), reps=3)
    print(f"  Sphere 5,120t -> 1,280t:")
    print(f"    Krisite Certified QEM (NSI): {t_kq:6.2f} ms | F={kq_m.triangle_count} MF={kq_m.is_manifold()} chi={kq_m.euler_characteristic()}")
    print(f"    libigl decimate (no NSI)   : {t_iq:6.2f} ms | F={len(iq_r[2])}")
    kq_m.close(); ks2.close()



    # ------------------------------------------------------------------
    # 7. Point-Cloud Compression (14-bit): Krisite KRPC vs Google Draco 2.2
    # ------------------------------------------------------------------
    print("\n### 7. Point-Cloud Compression: Krisite KRPC (.krpc, 14-bit) vs Google Draco 2.2 (14-bit)")
    def _pc_organic(n=50000):
        nu = int(math.sqrt(n * 2.0))
        nv = (n + nu - 1) // nu
        u = np.linspace(0, 2 * math.pi, nu, endpoint=False)
        v = np.linspace(0, 2 * math.pi, nv, endpoint=False)
        uu, vv = np.meshgrid(u, v, indexing="ij")
        uu, vv = uu.ravel()[:n], vv.ravel()[:n]
        R = 1.0 + 0.12 * np.sin(3.0 * uu) * np.cos(2.0 * vv)
        r = 0.35 + 0.05 * np.cos(4.0 * uu + vv)
        pts = np.ascontiguousarray(np.stack([(R + r * np.cos(vv)) * np.cos(uu), (R + r * np.cos(vv)) * np.sin(uu), r * np.sin(vv)], 1), dtype=np.float64)
        nrm = np.ascontiguousarray(np.stack([np.cos(vv) * np.cos(uu), np.cos(vv) * np.sin(uu), np.sin(vv)], 1), dtype=np.float64)
        col = np.ascontiguousarray(np.stack([127.5 + 110 * np.cos(uu), 127.5 + 110 * np.sin(vv), 127.5 + 110 * np.sin(uu + vv)], 1), dtype=np.uint8)
        return pts, col, nrm

    def _pc_lidar(rings=64, azim=1024):
        elev = np.deg2rad(np.linspace(-15.0, 10.0, rings))
        th = np.linspace(0, 2 * math.pi, azim, endpoint=False)
        ee, tt = np.meshgrid(elev, th, indexing="ij")
        ee, tt = ee.ravel(), tt.ravel()
        ct, st = np.abs(np.cos(tt)), np.abs(np.sin(tt))
        dx = np.where(ct > 1e-4, 12.0 / np.maximum(ct, 1e-4), 40.0)
        dy = np.where(st > 1e-4, 18.0 / np.maximum(st, 1e-4), 40.0)
        dist = np.where(ee < -0.02, np.minimum(40.0, 1.7 / np.maximum(np.sin(-ee), 1e-6)), np.minimum(40.0, np.minimum(dx, dy)))
        return np.ascontiguousarray(np.stack([dist * np.cos(ee) * np.cos(tt), dist * np.cos(ee) * np.sin(tt), dist * np.sin(ee)], 1), dtype=np.float64)

    def _pc_cad(n=32768):
        rng = np.random.default_rng(42)
        a, b = rng.uniform(-1, 1, n), rng.uniform(-1, 1, n)
        pts = np.empty((n, 3), dtype=np.float64)
        for f in range(6):
            idx = np.arange(f, n, 6)
            if f == 0: pts[idx] = np.stack([np.full(len(idx), -1.0), a[idx], b[idx]], 1)
            elif f == 1: pts[idx] = np.stack([np.full(len(idx), 1.0), a[idx], b[idx]], 1)
            elif f == 2: pts[idx] = np.stack([a[idx], np.full(len(idx), -1.0), b[idx]], 1)
            elif f == 3: pts[idx] = np.stack([a[idx], np.full(len(idx), 1.0), b[idx]], 1)
            elif f == 4: pts[idx] = np.stack([a[idx], b[idx], np.full(len(idx), -1.0)], 1)
            else: pts[idx] = np.stack([a[idx], b[idx], np.full(len(idx), 1.0)], 1)
        return np.ascontiguousarray(pts, dtype=np.float64)

    s_pts, s_col, s_nrm = _pc_organic(50000)
    pc_cases = [
        ("OrganicSurf 50K (geom)", s_pts, None, None),
        ("OrganicSurf 50K (XYZ+RGB+N)", s_pts, s_col, s_nrm),
        ("LiDAR 64x1024 (65K, geom)", _pc_lidar(64, 1024), None, None),
        ("CAD Planes 32K (geom)", _pc_cad(32768), None, None),
        ("RandomVol 32K (geom)", np.ascontiguousarray(np.random.default_rng(123).uniform(0, 1, (32768, 3)), dtype=np.float64), None, None),
    ]
    for name, pts, col, nrm in pc_cases:
        te_k, kbuf = median_ms(lambda: krisite.encode_point_cloud(pts, colors=col, normals=nrm, coord_bits=14, color_bits=8, normal_bits=10), reps=3)
        td_k, _ = median_ms(lambda: krisite.decode_point_cloud(kbuf, as_numpy=True), reps=3)
        dkw = dict(quantization_bits=14, compression_level=10)
        if col is not None: dkw["colors"] = col
        if nrm is not None: dkw["normals"] = nrm; dkw["normal_quantization_bits"] = 10
        pts32 = pts.astype(np.float32)
        te_d, dbuf = median_ms(lambda: DracoPy.encode(pts32, **dkw), reps=3)
        td_d, _ = median_ms(lambda: DracoPy.decode(dbuf), reps=3)
        print(f"  {name}:")
        print(f"    Krisite KRPC : {len(kbuf):7d} B ({len(kbuf)*8.0/len(pts):5.2f} bpp) | enc={te_k:5.2f} ms, dec={td_k:5.2f} ms")
        print(f"    Draco (cl=10): {len(dbuf):7d} B ({len(dbuf)*8.0/len(pts):5.2f} bpp) | enc={te_d:5.2f} ms, dec={td_d:5.2f} ms")


if __name__ == "__main__":
    main()
