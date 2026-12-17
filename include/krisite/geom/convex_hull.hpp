// Krisite — Phase 9A 厳密 3D 凸包（外部依存ゼロ・完全決定的・退化停止保証）
//
// 厳密 `orient3d` のみを用いる衝突リスト付き 3D Quickhull（外向き法線・閉 2-多様体 MF=1）。
// Krisite 規約: 外向き三角形 (a, b, c) に対し、内部点 p は `orient3d(a, b, c, p) > 0`、
// 外側点（可視点）は `orient3d(a, b, c, p) < 0`、共平面点は `orient3d(a, b, c, p) == 0`。
#ifndef KRISITE_GEOM_CONVEX_HULL_HPP
#define KRISITE_GEOM_CONVEX_HULL_HPP

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <tuple>
#include <utility>
#include <vector>

#include "krisite/geom/plane.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/predicates.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::geom {

struct ConvexHull3D {
    mesh::TriMesh mesh;
    /// `mesh.vertices[i]` が元入力配列のどの添字（最小添字）に由来するか
    std::vector<std::uint32_t> vertex_to_input;
    /// 点数不足・共線・共平面のため体積 0 の退化入力だった場合 true
    bool degenerate = false;
};

namespace ch_detail {

inline double dist2_d(const IPoint& a, const IPoint& b) noexcept {
    const double dx = static_cast<double>(a.x) - static_cast<double>(b.x);
    const double dy = static_cast<double>(a.y) - static_cast<double>(b.y);
    const double dz = static_cast<double>(a.z) - static_cast<double>(b.z);
    return dx * dx + dy * dy + dz * dz;
}

inline double point_line_dist2_d(const IPoint& a, const IPoint& b, const IPoint& p) noexcept {
    const double ux = static_cast<double>(b.x) - a.x;
    const double uy = static_cast<double>(b.y) - a.y;
    const double uz = static_cast<double>(b.z) - a.z;
    const double vx = static_cast<double>(p.x) - a.x;
    const double vy = static_cast<double>(p.y) - a.y;
    const double vz = static_cast<double>(p.z) - a.z;
    const double cx = uy * vz - uz * vy;
    const double cy = uz * vx - ux * vz;
    const double cz = ux * vy - uy * vx;
    return cx * cx + cy * cy + cz * cz;
}

inline double point_plane_score_d(const IPoint& a, const IPoint& b, const IPoint& c,
                                  const IPoint& p) noexcept {
    const double ux = static_cast<double>(b.x) - a.x;
    const double uy = static_cast<double>(b.y) - a.y;
    const double uz = static_cast<double>(b.z) - a.z;
    const double vx = static_cast<double>(c.x) - a.x;
    const double vy = static_cast<double>(c.y) - a.y;
    const double vz = static_cast<double>(c.z) - a.z;
    const double nx = uy * vz - uz * vy;
    const double ny = uz * vx - ux * vz;
    const double nz = ux * vy - uy * vx;
    const double wx = static_cast<double>(p.x) - a.x;
    const double wy = static_cast<double>(p.y) - a.y;
    const double wz = static_cast<double>(p.z) - a.z;
    const double v = nx * wx + ny * wy + nz * wz;
    return (v < 0.0) ? -v : v;
}

}  // namespace ch_detail

/// 厳密 3D 凸包（閉 2-多様体 `MF=1`、全入力点について `orient3d(f0, f1, f2, p) >= 0`）。
inline ConvexHull3D convex_hull_3d(const std::vector<IPoint>& input_pts) {
    ConvexHull3D res;
    const std::size_t n_in = input_pts.size();
    if (n_in < 4) {
        res.degenerate = true;
        return res;
    }

    // 1. 決定論的重複除去（座標辞書順 + 最小入力添字を保持）
    std::vector<std::uint32_t> ord(n_in);
    std::iota(ord.begin(), ord.end(), std::uint32_t{0});
    std::sort(ord.begin(), ord.end(), [&](std::uint32_t i, std::uint32_t j) {
        const IPoint& a = input_pts[i];
        const IPoint& b = input_pts[j];
        return std::tie(a.x, a.y, a.z, i) < std::tie(b.x, b.y, b.z, j);
    });
    std::vector<IPoint> pts;
    std::vector<std::uint32_t> orig_idx;
    pts.reserve(n_in);
    orig_idx.reserve(n_in);
    for (std::uint32_t idx : ord) {
        if (!pts.empty() && pts.back().x == input_pts[idx].x && pts.back().y == input_pts[idx].y &&
            pts.back().z == input_pts[idx].z) {
            continue;
        }
        pts.push_back(input_pts[idx]);
        orig_idx.push_back(idx);
    }
    const std::uint32_t n = static_cast<std::uint32_t>(pts.size());
    if (n < 4) {
        res.degenerate = true;
        return res;
    }

    // 2. 非退化な初期四面体 (p0, p1, p2, p3) を極値点から選択
    std::uint32_t p0 = 0, p1 = n - 1;  // 辞書順最小・最大（必ず別点）
    // 最も (p0, p1) 直線から遠い非共線点 p2
    std::uint32_t p2 = 0xFFFFFFFFu;
    double best_l = -1.0;
    for (std::uint32_t i = 0; i < n; ++i) {
        if (i == p0 || i == p1) continue;
        if (is_degenerate(plane_from_triangle(pts[p0], pts[p1], pts[i]))) continue;
        const double sc = ch_detail::point_line_dist2_d(pts[p0], pts[p1], pts[i]);
        if (p2 == 0xFFFFFFFFu || sc > best_l) {
            best_l = sc;
            p2 = i;
        }
    }
    if (p2 == 0xFFFFFFFFu) {
        res.degenerate = true;
        return res;
    }
    // 最も平面 (p0, p1, p2) から遠い非共平面点 p3
    std::uint32_t p3 = 0xFFFFFFFFu;
    double best_p = -1.0;
    for (std::uint32_t i = 0; i < n; ++i) {
        if (i == p0 || i == p1 || i == p2) continue;
        if (orient3d(pts[p0], pts[p1], pts[p2], pts[i]) == 0) continue;
        const double sc = ch_detail::point_plane_score_d(pts[p0], pts[p1], pts[p2], pts[i]);
        if (p3 == 0xFFFFFFFFu || sc > best_p) {
            best_p = sc;
            p3 = i;
        }
    }
    if (p3 == 0xFFFFFFFFu) {
        res.degenerate = true;
        return res;
    }
    if (orient3d(pts[p0], pts[p1], pts[p2], pts[p3]) < 0) std::swap(p2, p3);

    // 3. 半辺隣接付き面リスト（各面 (v0,v1,v2) は内部点に対し orient3d(v0,v1,v2,in) > 0）
    struct Face {
        std::uint32_t v[3];
        std::uint32_t nbr[3];  // 辺 (v[e], v[(e+1)%3]) の反対側にある隣接面
        bool alive = true;
        std::vector<std::uint32_t> outside;
    };
    constexpr std::uint32_t kNone = 0xFFFFFFFFu;
    std::vector<Face> faces;
    faces.reserve(n * 2 + 16);

    auto add_face = [&](std::uint32_t a, std::uint32_t b, std::uint32_t c) -> std::uint32_t {
        const std::uint32_t id = static_cast<std::uint32_t>(faces.size());
        Face f{};
        f.v[0] = a;
        f.v[1] = b;
        f.v[2] = c;
        f.nbr[0] = f.nbr[1] = f.nbr[2] = kNone;
        f.alive = true;
        faces.push_back(std::move(f));
        return id;
    };

    // 初期四面体の 4 面（すべて orient3d(a,b,c,opp) > 0）
    const std::uint32_t f0 = add_face(p1, p3, p2);  // opp p0
    const std::uint32_t f1 = add_face(p0, p2, p3);  // opp p1
    const std::uint32_t f2 = add_face(p0, p3, p1);  // opp p2
    const std::uint32_t f3 = add_face(p0, p1, p2);  // opp p3

    // 初期 4 面の隣接を辺一致で結ぶ
    auto link_faces = [&](const std::vector<std::uint32_t>& fids) {
        struct ERec {
            std::uint32_t u, v, f;
            std::uint8_t e;
        };
        std::vector<ERec> es;
        es.reserve(fids.size() * 3);
        for (std::uint32_t fi : fids) {
            for (int e = 0; e < 3; ++e) {
                std::uint32_t a = faces[fi].v[e];
                std::uint32_t b = faces[fi].v[(e + 1) % 3];
                if (a > b) std::swap(a, b);
                es.push_back(ERec{a, b, fi, static_cast<std::uint8_t>(e)});
            }
        }
        std::sort(es.begin(), es.end(), [](const ERec& x, const ERec& y) {
            return std::tie(x.u, x.v) < std::tie(y.u, y.v);
        });
        for (std::size_t i = 0; i + 1 < es.size(); ++i) {
            if (es[i].u == es[i + 1].u && es[i].v == es[i + 1].v) {
                faces[es[i].f].nbr[es[i].e] = es[i + 1].f;
                faces[es[i + 1].f].nbr[es[i + 1].e] = es[i].f;
            }
        }
    };
    link_faces({f0, f1, f2, f3});

    // 残りの点を最初に可視（orient3d < 0）となる面へ割り当て
    for (std::uint32_t i = 0; i < n; ++i) {
        if (i == p0 || i == p1 || i == p2 || i == p3) continue;
        for (std::uint32_t fi = 0; fi < 4; ++fi) {
            if (orient3d(pts[faces[fi].v[0]], pts[faces[fi].v[1]], pts[faces[fi].v[2]], pts[i]) <
                0) {
                faces[fi].outside.push_back(i);
                break;
            }
        }
    }

    // 4. Quickhull 主ループ（各ステップで最低 1 頂点が凸包へ追加されるため最大 n 回で必ず停止）
    std::vector<std::uint32_t> active_q = {f0, f1, f2, f3};
    std::vector<std::uint32_t> vis_mark;
    std::uint32_t epoch = 0;

    for (std::size_t qpos = 0; qpos < active_q.size(); ++qpos) {
        const std::uint32_t seed_f = active_q[qpos];
        if (!faces[seed_f].alive || faces[seed_f].outside.empty()) continue;

        // 最も面から遠い外部点 eye を選択（同距離は頂点添字で決定的タイブレーク）
        const auto& sf = faces[seed_f];
        std::uint32_t eye = sf.outside[0];
        double best_sc =
            ch_detail::point_plane_score_d(pts[sf.v[0]], pts[sf.v[1]], pts[sf.v[2]], pts[eye]);
        for (std::size_t k = 1; k < sf.outside.size(); ++k) {
            const std::uint32_t cand = sf.outside[k];
            const double sc =
                ch_detail::point_plane_score_d(pts[sf.v[0]], pts[sf.v[1]], pts[sf.v[2]], pts[cand]);
            if (sc > best_sc || (sc == best_sc && cand < eye)) {
                best_sc = sc;
                eye = cand;
            }
        }

        // BFS で eye から厳密可視（orient3d < 0）な連結面集合を探索
        ++epoch;
        if (vis_mark.size() < faces.size()) vis_mark.resize(faces.size(), 0);
        std::vector<std::uint32_t> visible;
        visible.push_back(seed_f);
        vis_mark[seed_f] = epoch;
        for (std::size_t vi = 0; vi < visible.size(); ++vi) {
            const std::uint32_t fi = visible[vi];
            for (int e = 0; e < 3; ++e) {
                const std::uint32_t nb = faces[fi].nbr[e];
                if (nb == kNone || !faces[nb].alive || vis_mark[nb] == epoch) continue;
                const auto& nf = faces[nb];
                if (orient3d(pts[nf.v[0]], pts[nf.v[1]], pts[nf.v[2]], pts[eye]) < 0) {
                    vis_mark[nb] = epoch;
                    visible.push_back(nb);
                }
            }
        }

        // 地平線（visible と非 visible の境界辺）を抽出し、同時に衝突点を回収
        struct HorizonEdge {
            std::uint32_t u, v;    // visible 側の向き (u -> v)
            std::uint32_t keep_f;  // 非 visible 側の隣接面
            std::uint8_t keep_e;   // keep_f 上での対応辺番号
        };
        std::vector<HorizonEdge> horizon;
        std::vector<std::uint32_t> orphans;
        for (std::uint32_t fi : visible) {
            faces[fi].alive = false;
            for (std::uint32_t pt : faces[fi].outside) {
                if (pt != eye) orphans.push_back(pt);
            }
            faces[fi].outside.clear();
            for (int e = 0; e < 3; ++e) {
                const std::uint32_t nb = faces[fi].nbr[e];
                if (nb != kNone && faces[nb].alive && vis_mark[nb] != epoch) {
                    const std::uint32_t u = faces[fi].v[e];
                    const std::uint32_t v = faces[fi].v[(e + 1) % 3];
                    std::uint8_t ke = 0;
                    for (std::uint8_t k = 0; k < 3; ++k) {
                        if (faces[nb].nbr[k] == fi) {
                            ke = k;
                            break;
                        }
                    }
                    horizon.push_back(HorizonEdge{u, v, nb, ke});
                }
            }
        }

        // 地平線辺 (u -> v) に eye を張って新面 (u, v, eye) を生成（外向き CCW 保持）
        std::vector<std::uint32_t> new_faces;
        new_faces.reserve(horizon.size());
        struct SideEdge {
            std::uint32_t v_other;
            std::uint32_t f;
            std::uint8_t e;
        };
        std::vector<SideEdge> side_edges;
        side_edges.reserve(horizon.size() * 2);

        for (const HorizonEdge& h : horizon) {
            const std::uint32_t nf = add_face(h.u, h.v, eye);
            faces[nf].nbr[0] = h.keep_f;
            faces[h.keep_f].nbr[h.keep_e] = nf;
            side_edges.push_back(SideEdge{h.v, nf, 1});  // 辺 (v, eye)
            side_edges.push_back(SideEdge{h.u, nf, 2});  // 辺 (eye, u)
            new_faces.push_back(nf);
        }

        // 新面同士の側面辺（eye を共有）をソートして O(H log H) で接続
        std::sort(side_edges.begin(), side_edges.end(),
                  [](const SideEdge& a, const SideEdge& b) { return a.v_other < b.v_other; });
        for (std::size_t i = 0; i + 1 < side_edges.size(); ++i) {
            if (side_edges[i].v_other == side_edges[i + 1].v_other) {
                faces[side_edges[i].f].nbr[side_edges[i].e] = side_edges[i + 1].f;
                faces[side_edges[i + 1].f].nbr[side_edges[i + 1].e] = side_edges[i].f;
            }
        }

        // 回収した孤立点を新面の衝突リストへ再配分（厳密 orient3d < 0 のみ）
        for (std::uint32_t pt : orphans) {
            for (std::uint32_t nf : new_faces) {
                if (orient3d(pts[faces[nf].v[0]], pts[faces[nf].v[1]], pts[faces[nf].v[2]],
                             pts[pt]) < 0) {
                    faces[nf].outside.push_back(pt);
                    break;
                }
            }
        }
        for (std::uint32_t nf : new_faces) {
            if (!faces[nf].outside.empty()) active_q.push_back(nf);
        }
    }

    // 5. 生存面からコンパクトな閉 2-多様体 TriMesh を抽出
    std::vector<std::uint32_t> remap(n, kNone);
    for (const Face& f : faces) {
        if (!f.alive) continue;
        mesh::Tri tr{};
        for (int k = 0; k < 3; ++k) {
            const std::uint32_t v = f.v[k];
            if (remap[v] == kNone) {
                remap[v] = static_cast<std::uint32_t>(res.mesh.vertices.size());
                res.mesh.vertices.push_back(pts[v]);
                res.vertex_to_input.push_back(orig_idx[v]);
            }
            tr[k] = remap[v];
        }
        res.mesh.triangles.push_back(tr);
    }
    return res;
}

}  // namespace krisite::geom

#endif  // KRISITE_GEOM_CONVEX_HULL_HPP
