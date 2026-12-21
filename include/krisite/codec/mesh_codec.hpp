// Krisite — Zero-Dependency Exact Manifold Mesh Compression Codec (Phase 13 / v0.6.0)
//
// Format "KRS" v1 (extension `.krs`, magic "KRS\0"):
//   - Topology: Single-pass arbitrary-genus Edgebreaker (C / R / L / E / S / M)
//     with boundary-loop zip surgery + automatic lossless indexed fallback for
//     open-boundary or non-manifold meshes.
//   - Geometry: Parallelogram Prediction on exact b-bit integer coordinates
//     (IPoint or quantized Vec3d) + separate X/Y/Z ZigZag rANS residual streams.
//   - Integrity: IEEE CRC-32 checksum over the payload.
//
// MIT License · Zero External Dependencies · C++20 · -fno-exceptions -fno-rtti safe.
#ifndef KRISITE_CODEC_MESH_CODEC_HPP
#define KRISITE_CODEC_MESH_CODEC_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <vector>

#include "krisite/codec/rans.hpp"
#include "krisite/ddg/surface_ddg.hpp"
#include "krisite/geom/point.hpp"
#include "krisite/geom/quantize.hpp"
#include "krisite/mesh/tri_mesh.hpp"

namespace krisite::codec {

// ============================================================================
// Options & Statistics
// ============================================================================

struct MeshEncodeOptions {
    /// Quantization bits for `ddg::SurfaceMesh` (double) encoding (8..26).
    /// Ignored for exact `mesh::TriMesh` (`IPoint`) encoding, which is always bit-exact lossless.
    int quant_bits = 14;
    /// Use Edgebreaker manifold mode when the input is a closed orientable edge-manifold mesh.
    bool use_edgebreaker = true;
};

struct MeshCodecStats {
    bool ok = false;
    bool used_edgebreaker = false;
    bool exact_ipoint = false;
    int quant_bits = 0;
    std::size_t vertices = 0;
    std::size_t triangles = 0;
    std::size_t components = 0;
    std::size_t encoded_bytes = 0;
    std::size_t topology_bytes = 0;
    std::size_t geometry_bytes = 0;
    double bits_per_triangle = 0.0;
    double bits_per_vertex = 0.0;
    double raw_stl_ratio = 0.0;              // (84 + 50*F) / encoded_bytes
    std::array<std::size_t, 6> op_counts{};  // C, R, L, E, S, M
};

struct EncodeResult {
    std::vector<std::uint8_t> bytes;
    MeshCodecStats stats;
};

struct DecodeSurfaceResult {
    ddg::SurfaceMesh mesh;
    MeshCodecStats stats;
    bool ok = false;
};

struct DecodeExactResult {
    mesh::TriMesh mesh;
    MeshCodecStats stats;
    bool ok = false;
};

namespace detail {

static constexpr std::uint32_t kKrsMagic = 0x0053524Bu;  // "KRS\0" LE
static constexpr std::uint8_t kKrsVersion = 1u;
static constexpr std::uint8_t kModeEdgebreaker = 1u;
static constexpr std::uint8_t kModeIndexed = 2u;
static constexpr std::uint8_t kFlagExactIPoint = 1u << 0u;
static constexpr std::uint8_t kFlagCompactV11 = 1u << 1u;

enum EbOp : std::uint8_t {
    kOpC = 0,
    kOpR = 1,
    kOpL = 2,
    kOpE = 3,
    kOpS = 4,
    kOpM = 5,
};

struct Int3 {
    std::int64_t x = 0;
    std::int64_t y = 0;
    std::int64_t z = 0;
};

inline std::uint64_t edge_key(std::uint32_t a, std::uint32_t b) noexcept {
    return (static_cast<std::uint64_t>(a) << 32u) | static_cast<std::uint64_t>(b);
}

// ============================================================================
// Manifold Half-Edge Construction (verifies closed orientable edge-manifold)
// ============================================================================

struct ManifoldHalfEdge {
    bool is_closed_orientable_manifold = false;
    std::vector<std::uint32_t> opp;  // size = 3 * F

    static ManifoldHalfEdge build(std::size_t num_verts, const std::vector<mesh::Tri>& tris) {
        ManifoldHalfEdge he;
        const std::size_t nf = tris.size();
        if (nf == 0 || num_verts == 0) return he;

        he.opp.assign(nf * 3u, std::numeric_limits<std::uint32_t>::max());
        // Flat sorted undirected edge array: zero hash-node heap churn, 3x lower memory!
        struct HalfEntry {
            std::uint64_t ukey;  // (min(u,v) << 32) | max(u,v)
            std::uint32_t h;
            bool fwd;  // u < v
        };
        std::vector<HalfEntry> entries;
        entries.reserve(nf * 3u);

        for (std::size_t t = 0; t < nf; ++t) {
            const auto& tri = tris[t];
            if (tri[0] >= num_verts || tri[1] >= num_verts || tri[2] >= num_verts) return he;
            if (tri[0] == tri[1] || tri[1] == tri[2] || tri[2] == tri[0]) return he;
            for (std::uint32_t k = 0; k < 3; ++k) {
                const std::uint32_t u = tri[k];
                const std::uint32_t v = tri[(k + 1u) % 3u];
                const std::uint32_t h = static_cast<std::uint32_t>(t * 3u + k);
                const bool fwd = (u < v);
                const std::uint64_t ukey = fwd ? edge_key(u, v) : edge_key(v, u);
                entries.push_back({ukey, h, fwd});
            }
        }
        std::sort(entries.begin(), entries.end(),
                  [](const HalfEntry& a, const HalfEntry& b) { return a.ukey < b.ukey; });

        if ((entries.size() & 1u) != 0) return he;
        for (std::size_t i = 0; i < entries.size(); i += 2) {
            const HalfEntry& a = entries[i];
            const HalfEntry& b = entries[i + 1u];
            if (a.ukey != b.ukey || a.fwd == b.fwd) return he;
            if (i + 2u < entries.size() && entries[i + 2u].ukey == a.ukey) return he;
            he.opp[a.h] = b.h;
            he.opp[b.h] = a.h;
        }

        // Also reject vertex-pinch non-manifold meshes (multiple disconnected fans at one vertex)
        // so every vertex has a single cyclic umbrella, guaranteeing clean boundary surgery.
        std::vector<std::uint32_t> vert_deg(num_verts, 0);
        std::vector<std::uint32_t> vert_he(num_verts, std::numeric_limits<std::uint32_t>::max());
        for (std::size_t t = 0; t < nf; ++t) {
            for (std::uint32_t k = 0; k < 3; ++k) {
                const std::uint32_t u = tris[t][k];
                ++vert_deg[u];
                vert_he[u] = static_cast<std::uint32_t>(t * 3u + k);
            }
        }
        for (std::size_t v = 0; v < num_verts; ++v) {
            if (vert_deg[v] == 0) continue;
            const std::uint32_t start_out = vert_he[v];
            std::uint32_t cur = start_out;
            std::uint32_t walked = 0;
            do {
                // prev(cur) enters v; opp[prev(cur)] leaves v in next triangle
                const std::uint32_t t = cur / 3u;
                const std::uint32_t k = cur % 3u;
                const std::uint32_t prev_h = t * 3u + ((k + 2u) % 3u);
                cur = he.opp[prev_h];
                ++walked;
            } while (cur != start_out && walked <= vert_deg[v]);
            if (walked != vert_deg[v]) return he;  // pinch vertex -> fallback to indexed mode
        }

        he.is_closed_orientable_manifold = true;
        return he;
    }
};

// ============================================================================
// Shared Active Boundary Loop State Machine (100% Symmetric Encoder/Decoder)
// ============================================================================

struct BEdge {
    std::uint32_t u = 0;      // encoded vertex ID (origin)
    std::uint32_t v = 0;      // encoded vertex ID (dest)
    std::uint32_t opp_v = 0;  // opposite vertex ID of visited triangle (for parallelogram pred)
    std::uint32_t prev = 0;   // circular prev boundary edge index
    std::uint32_t next = 0;   // circular next boundary edge index
    std::uint32_t he = 0;     // original mesh half-edge (encoder only; unused in decoder)
    bool alive = false;
};

struct BoundaryState {
    std::vector<BEdge> edges;
    std::vector<std::uint32_t> stack;  // representative edge per inactive active-loop

    std::uint32_t add_edge(std::uint32_t u, std::uint32_t v, std::uint32_t opp_v,
                           std::uint32_t orig_he = 0) {
        const std::uint32_t id = static_cast<std::uint32_t>(edges.size());
        BEdge e;
        e.u = u;
        e.v = v;
        e.opp_v = opp_v;
        e.prev = id;
        e.next = id;
        e.he = orig_he;
        e.alive = true;
        edges.push_back(e);
        return id;
    }

    void link(std::uint32_t a, std::uint32_t b) noexcept {
        edges[a].next = b;
        edges[b].prev = a;
    }

    /// Remove any antiparallel adjacent pair `(a, b)` where `a.next == b` and `a.u == b.v && a.v ==
    /// b.u`. Returns a surviving edge on the same loop, or `kNone` if the loop collapsed
    /// completely.
    static constexpr std::uint32_t kNone = std::numeric_limits<std::uint32_t>::max();

    std::uint32_t zip_pair_if_antiparallel(std::uint32_t a, std::uint32_t b) noexcept {
        if (!edges[a].alive || !edges[b].alive) return kNone;
        if (edges[a].next != b) return b;
        if (edges[a].u != edges[b].v || edges[a].v != edges[b].u) return b;

        const std::uint32_t ap = edges[a].prev;
        const std::uint32_t bn = edges[b].next;
        edges[a].alive = false;
        edges[b].alive = false;
        if (ap == b || bn == a) {
            return kNone;  // 2-edge loop vanished completely
        }
        link(ap, bn);
        // Recursively zip if the newly adjacent pair (ap, bn) is also antiparallel
        return zip_pair_if_antiparallel(ap, bn);
    }

    /// Iteratively cancel any antiparallel neighbor (prev or next) around edge `e`.
    std::uint32_t zip_around(std::uint32_t e) noexcept {
        std::uint32_t cur = e;
        while (cur != kNone && edges[cur].alive) {
            const std::uint32_t p = edges[cur].prev;
            const std::uint32_t n = edges[cur].next;
            if (p != cur && edges[p].alive && edges[p].u == edges[cur].v &&
                edges[p].v == edges[cur].u) {
                cur = zip_pair_if_antiparallel(p, cur);
                continue;
            }
            if (n != cur && edges[n].alive && edges[cur].u == edges[n].v &&
                edges[cur].v == edges[n].u) {
                cur = zip_pair_if_antiparallel(cur, n);
                continue;
            }
            break;
        }
        return (cur != kNone && edges[cur].alive) ? cur : kNone;
    }

    /// Pop a live edge from the stack (skipping any stale representatives whose loop closed).
    std::uint32_t pop_live_stack() noexcept {
        while (!stack.empty()) {
            const std::uint32_t s = stack.back();
            stack.pop_back();
            if (edges[s].alive) return s;
        }
        return kNone;
    }

    /// Walk loop containing `start` to find `target`; returns step count >= 1 if found, else 0.
    std::uint32_t find_on_loop(std::uint32_t start, std::uint32_t target) const noexcept {
        if (!edges[start].alive) return 0;
        std::uint32_t cur = edges[start].next;
        std::uint32_t steps = 1;
        while (cur != start) {
            if (cur == target) return steps;
            cur = edges[cur].next;
            ++steps;
        }
        return 0;
    }

    /// Step `steps` forward along the loop from `start`.
    std::uint32_t advance_on_loop(std::uint32_t start, std::uint32_t steps) const noexcept {
        std::uint32_t cur = start;
        for (std::uint32_t i = 0; i < steps; ++i) {
            cur = edges[cur].next;
        }
        return cur;
    }

    /// Ensure every entry in `stack` points to a live representative of a distinct loop
    /// NOT containing `exclude_edge`, preserving stack order deterministically.
    void prune_stack_excluding(std::uint32_t exclude_edge) {
        std::vector<std::uint32_t> clean;
        clean.reserve(stack.size());
        for (std::uint32_t rep : stack) {
            if (!edges[rep].alive) continue;
            if (exclude_edge != kNone && edges[exclude_edge].alive) {
                if (rep == exclude_edge || find_on_loop(exclude_edge, rep) != 0) continue;
            }
            bool dup = false;
            for (std::uint32_t kept : clean) {
                if (kept == rep || find_on_loop(kept, rep) != 0) {
                    dup = true;
                    break;
                }
            }
            if (!dup) clean.push_back(rep);
        }
        stack.swap(clean);
    }
};

// ============================================================================
// Core Integer Mesh Encoder (Edgebreaker Mode + Indexed Fallback Mode)
// ============================================================================

inline bool encode_integer_mesh_edgebreaker(const std::vector<Int3>& qpts,
                                            const std::vector<mesh::Tri>& tris,
                                            const ManifoldHalfEdge& mhe, ByteWriter& out,
                                            MeshCodecStats& stats, bool compact = true) {
    const std::size_t nv = qpts.size();
    const std::size_t nf = tris.size();

    std::vector<std::uint8_t> tri_vis(nf, 0);
    std::vector<std::uint32_t> orig_to_enc(nv, BoundaryState::kNone);
    std::vector<std::uint32_t> he_to_bedge(nf * 3u, BoundaryState::kNone);

    std::vector<std::uint8_t> ops;
    ops.reserve(nf);
    std::vector<std::uint64_t> extra_u;
    std::vector<std::int64_t> rx, ry, rz;
    rx.reserve(nv);
    ry.reserve(nv);
    rz.reserve(nv);
    std::vector<std::array<std::uint32_t, 3>> c_parents;
    c_parents.reserve(nv);

    std::vector<Int3> enc_pts;
    enc_pts.reserve(nv);
    std::uint32_t next_vid = 0;

    auto emit_abs_or_delta_vertex = [&](std::uint32_t orig_v, const Int3& pred,
                                        std::uint32_t pu = BoundaryState::kNone,
                                        std::uint32_t pv = BoundaryState::kNone,
                                        std::uint32_t po = BoundaryState::kNone) -> std::uint32_t {
        const std::uint32_t ev = next_vid++;
        orig_to_enc[orig_v] = ev;
        const Int3& p = qpts[orig_v];
        enc_pts.push_back(p);
        rx.push_back(p.x - pred.x);
        ry.push_back(p.y - pred.y);
        rz.push_back(p.z - pred.z);
        c_parents.push_back({pu, pv, po});
        return ev;
    };

    std::size_t num_components = 0;
    std::vector<std::uint64_t> comp_tris;
    std::vector<std::uint32_t> seed_info;

    for (std::size_t seed_t = 0; seed_t < nf; ++seed_t) {
        if (tri_vis[seed_t]) continue;
        ++num_components;
        const std::size_t ops_before = ops.size();

        tri_vis[seed_t] = 1;
        const auto& st = tris[seed_t];
        const Int3 prev_base = enc_pts.empty() ? Int3{0, 0, 0} : enc_pts.back();
        const std::uint32_t ev0 = emit_abs_or_delta_vertex(st[0], prev_base);
        const std::uint32_t ev1 = emit_abs_or_delta_vertex(st[1], enc_pts[ev0]);
        const std::uint32_t ev2 = emit_abs_or_delta_vertex(st[2], enc_pts[ev1]);
        (void)seed_info;

        BoundaryState bs;
        const std::uint32_t h0 = static_cast<std::uint32_t>(seed_t * 3u + 0u);
        const std::uint32_t h1 = static_cast<std::uint32_t>(seed_t * 3u + 1u);
        const std::uint32_t h2 = static_cast<std::uint32_t>(seed_t * 3u + 2u);
        const std::uint32_t b0 = bs.add_edge(ev0, ev1, ev2, h0);
        const std::uint32_t b1 = bs.add_edge(ev1, ev2, ev0, h1);
        const std::uint32_t b2 = bs.add_edge(ev2, ev0, ev1, h2);
        he_to_bedge[h0] = b0;
        he_to_bedge[h1] = b1;
        he_to_bedge[h2] = b2;
        bs.link(b0, b1);
        bs.link(b1, b2);
        bs.link(b2, b0);

        std::uint32_t g = b0;
        while (g != BoundaryState::kNone) {
            const std::uint32_t g_he = bs.edges[g].he;
            const std::uint32_t h_twin = mhe.opp[g_he];
            const std::uint32_t t_new = h_twin / 3u;
            const std::uint32_t k_twin = h_twin % 3u;
            const std::uint32_t h_right = t_new * 3u + ((k_twin + 1u) % 3u);  // u -> w
            const std::uint32_t h_left = t_new * 3u + ((k_twin + 2u) % 3u);   // w -> v
            const std::uint32_t orig_w = tris[t_new][(k_twin + 2u) % 3u];

            tri_vis[t_new] = 1;
            const std::uint32_t eu = bs.edges[g].u;
            const std::uint32_t ev = bs.edges[g].v;
            const std::uint32_t eopp = bs.edges[g].opp_v;
            const std::uint32_t gp = bs.edges[g].prev;
            const std::uint32_t gn = bs.edges[g].next;

            if (orig_to_enc[orig_w] == BoundaryState::kNone) {
                // Case C: new unvisited vertex w -> Parallelogram Prediction!
                ops.push_back(kOpC);
                ++stats.op_counts[kOpC];
                const Int3 pred{
                    enc_pts[eu].x + enc_pts[ev].x - enc_pts[eopp].x,
                    enc_pts[eu].y + enc_pts[ev].y - enc_pts[eopp].y,
                    enc_pts[eu].z + enc_pts[ev].z - enc_pts[eopp].z,
                };
                const std::uint32_t ew = emit_abs_or_delta_vertex(orig_w, pred, eu, ev, eopp);
                const std::uint32_t el = bs.add_edge(eu, ew, ev, h_right);
                const std::uint32_t er = bs.add_edge(ew, ev, eu, h_left);
                he_to_bedge[h_right] = el;
                he_to_bedge[h_left] = er;
                bs.edges[g].alive = false;
                bs.link(gp, el);
                bs.link(el, er);
                bs.link(er, gn);
                g = er;
                continue;
            }

            // Vertex w is already visited. Check fast local cases E / R / L first!
            const std::uint32_t twin_r = mhe.opp[h_right];
            const std::uint32_t twin_l = mhe.opp[h_left];
            const bool match_prev = (twin_r == bs.edges[gp].he);
            const bool match_next = (twin_l == bs.edges[gn].he);

            if (match_prev && match_next && bs.edges[gn].next == gp) {
                // Case E: closes 3-edge loop completely
                ops.push_back(kOpE);
                ++stats.op_counts[kOpE];
                bs.edges[g].alive = false;
                bs.edges[gp].alive = false;
                bs.edges[gn].alive = false;
                g = bs.pop_live_stack();
                continue;
            }
            if (match_next && !match_prev) {
                // Case R: closes right corner (g, gn)
                ops.push_back(kOpR);
                ++stats.op_counts[kOpR];
                const std::uint32_t ew = orig_to_enc[orig_w];
                const std::uint32_t gn2 = bs.edges[gn].next;
                const std::uint32_t enew = bs.add_edge(eu, ew, ev, h_right);
                he_to_bedge[h_right] = enew;
                bs.edges[g].alive = false;
                bs.edges[gn].alive = false;
                bs.link(gp, enew);
                bs.link(enew, gn2);
                g = enew;
                continue;
            }
            if (match_prev && !match_next) {
                // Case L: closes left corner (gp, g)
                ops.push_back(kOpL);
                ++stats.op_counts[kOpL];
                const std::uint32_t ew = orig_to_enc[orig_w];
                const std::uint32_t gp2 = bs.edges[gp].prev;
                const std::uint32_t enew = bs.add_edge(ew, ev, eu, h_left);
                he_to_bedge[h_left] = enew;
                bs.edges[g].alive = false;
                bs.edges[gp].alive = false;
                bs.link(gp2, enew);
                bs.link(enew, gn);
                g = enew;
                continue;
            }

            // General Split (S) or Handle Merge (M):
            // Walk around w from opp[h_left] through unvisited triangles to find exact `in_e`.
            std::uint32_t walk_h = twin_l;  // enters w
            while (!tri_vis[walk_h / 3u]) {
                const std::uint32_t wt = walk_h / 3u;
                const std::uint32_t wk = walk_h % 3u;
                const std::uint32_t next_out = wt * 3u + ((wk + 1u) % 3u);
                walk_h = mhe.opp[next_out];
            }
            const std::uint32_t in_e = he_to_bedge[walk_h];
            const std::uint32_t out_e = bs.edges[in_e].next;
            const std::uint32_t ew = orig_to_enc[orig_w];

            // Determine whether `in_e` lies on the current loop (S) or a stacked loop (M).
            const std::uint32_t same_off = bs.find_on_loop(g, in_e);
            if (same_off != 0) {
                ops.push_back(kOpS);
                ++stats.op_counts[kOpS];
                extra_u.push_back(same_off);
            } else {
                bs.prune_stack_excluding(g);
                std::uint32_t stack_idx = BoundaryState::kNone;
                std::uint32_t stack_off = 0;
                for (std::uint32_t si = 0; si < bs.stack.size(); ++si) {
                    const std::uint32_t rep = bs.stack[si];
                    if (rep == in_e) {
                        stack_idx = si;
                        stack_off = 0;
                        break;
                    }
                    const std::uint32_t off = bs.find_on_loop(rep, in_e);
                    if (off != 0) {
                        stack_idx = si;
                        stack_off = off;
                        break;
                    }
                }
                if (stack_idx == BoundaryState::kNone || stack_idx >= bs.stack.size()) {
                    return false;
                }
                ops.push_back(kOpM);
                ++stats.op_counts[kOpM];
                extra_u.push_back(stack_idx);
                extra_u.push_back(stack_off);
                bs.stack.erase(bs.stack.begin() + static_cast<std::ptrdiff_t>(stack_idx));
            }

            // Universal 4-pointer boundary surgery + antiparallel zip
            const std::uint32_t el = bs.add_edge(eu, ew, ev, h_right);
            const std::uint32_t er = bs.add_edge(ew, ev, eu, h_left);
            he_to_bedge[h_right] = el;
            he_to_bedge[h_left] = er;
            bs.edges[g].alive = false;
            bs.link(gp, el);
            bs.link(el, out_e);
            bs.link(in_e, er);
            bs.link(er, gn);

            const std::uint32_t left_surv = bs.zip_around(el);
            const std::uint32_t right_surv = bs.zip_around(er);

            if (same_off != 0) {
                // Split created two loops: push surviving left loop (if still alive), continue
                // right
                if (left_surv != BoundaryState::kNone && bs.edges[left_surv].alive) {
                    bs.stack.push_back(left_surv);
                }
                if (right_surv != BoundaryState::kNone && bs.edges[right_surv].alive) {
                    g = right_surv;
                } else {
                    g = bs.pop_live_stack();
                }
            } else {
                // Handle merge combined two loops into one
                if (right_surv != BoundaryState::kNone && bs.edges[right_surv].alive) {
                    g = right_surv;
                } else if (left_surv != BoundaryState::kNone && bs.edges[left_surv].alive) {
                    g = left_surv;
                } else {
                    g = bs.pop_live_stack();
                }
            }
        }
        comp_tris.push_back(ops.size() - ops_before);
    }

    stats.components = num_components;
    stats.used_edgebreaker = true;

    const std::size_t topo_start = out.buf.size();
    out.varint(num_components);
    encode_unsigned_ints(comp_tris, out);
    if (compact) {
        rans_encode_order1(ops, 6, out);
    } else {
        rans_encode_symbols(ops, 6, out);
    }
    encode_unsigned_ints(extra_u, out);
    stats.topology_bytes = out.buf.size() - topo_start;

    const std::size_t geom_start = out.buf.size();
    if (compact) {
        auto choose_and_transform = [&](std::vector<std::int64_t>& r, std::uint8_t& mode_out) {
            const std::size_t n = r.size();
            if (n <= 8) {
                mode_out = 0u;
                return;
            }
            std::uint64_t cost[4] = {0, 0, 0, 0};
            auto bcost = [](std::int64_t v) noexcept -> std::uint64_t {
                const std::uint64_t u = zigzag_encode(v);
                return (u == 0) ? 1u : static_cast<std::uint64_t>(std::bit_width(u)) + 1u;
            };
            for (std::size_t i = 4; i < n; ++i) {
                const std::int64_t ri = r[i];
                cost[0] += bcost(ri);
                cost[1] += bcost(ri - r[i - 1]);
                const auto [pu, pv, po] = c_parents[i];
                if (pu != BoundaryState::kNone && pv != BoundaryState::kNone &&
                    po != BoundaryState::kNone) {
                    const std::int64_t sp2 = (r[pu] + r[pv]) >> 1;
                    const std::int64_t sp3 = (r[pu] + r[pv] + r[po]) / 3;
                    cost[2] += bcost(ri - sp2);
                    cost[3] += bcost(ri - sp3);
                } else {
                    const std::uint64_t c0 = bcost(ri);
                    cost[2] += c0;
                    cost[3] += c0;
                }
            }
            std::uint8_t best = 0;
            for (std::uint8_t m = 1; m < 4; ++m) {
                if (cost[m] + 16u < cost[best]) best = m;
            }
            mode_out = best;
            if (best == 1u) {
                for (std::size_t i = n; i-- > 4;) r[i] -= r[i - 1];
            } else if (best == 2u) {
                for (std::size_t i = n; i-- > 4;) {
                    const auto [pu, pv, po] = c_parents[i];
                    if (pu != BoundaryState::kNone && pv != BoundaryState::kNone &&
                        po != BoundaryState::kNone) {
                        r[i] -= (r[pu] + r[pv]) >> 1;
                    }
                }
            } else if (best == 3u) {
                for (std::size_t i = n; i-- > 4;) {
                    const auto [pu, pv, po] = c_parents[i];
                    if (pu != BoundaryState::kNone && pv != BoundaryState::kNone &&
                        po != BoundaryState::kNone) {
                        r[i] -= (r[pu] + r[pv] + r[po]) / 3;
                    }
                }
            }
        };
        std::uint8_t mx = 0, my = 0, mz = 0;
        choose_and_transform(rx, mx);
        choose_and_transform(ry, my);
        choose_and_transform(rz, mz);
        const std::uint8_t dmask = static_cast<std::uint8_t>(0x80u | mx | (my << 2u) | (mz << 4u));
        out.u8(dmask);
        encode_signed_residuals_compact(rx, out, 32u);
        encode_signed_residuals_compact(ry, out, 32u);
        encode_signed_residuals_compact(rz, out, 32u);
    } else {
        encode_signed_residuals(rx, out);
        encode_signed_residuals(ry, out);
        encode_signed_residuals(rz, out);
    }
    stats.geometry_bytes = out.buf.size() - geom_start;
    return true;
}

inline bool decode_integer_mesh_edgebreaker(ByteReader& in, std::size_t expected_verts,
                                            std::size_t expected_tris, std::vector<Int3>& out_pts,
                                            std::vector<mesh::Tri>& out_tris, MeshCodecStats& stats,
                                            bool compact = false) {
    const std::uint64_t num_components = in.varint();
    if (!in.ok || num_components == 0 || num_components > expected_tris) return false;

    std::vector<std::uint64_t> comp_ops;
    std::vector<std::uint8_t> ops;
    std::vector<std::uint64_t> extra_u;
    std::vector<std::int64_t> rx, ry, rz;

    const std::size_t topo_start = in.pos;
    if (!decode_unsigned_ints(in, comp_ops) || comp_ops.size() != num_components) return false;
    if (compact) {
        if (!rans_decode_order1(in, ops)) return false;
    } else {
        if (!rans_decode_symbols(in, ops)) return false;
    }
    if (!decode_unsigned_ints(in, extra_u)) return false;
    stats.topology_bytes = in.pos - topo_start;

    const std::size_t geom_start = in.pos;
    std::uint8_t mode_x = 0, mode_y = 0, mode_z = 0;
    if (compact) {
        const std::uint8_t dmask = in.u8();
        if (!in.ok) return false;
        const std::uint32_t direct_n = 32u;
        if (!decode_signed_residuals_compact(in, rx, direct_n)) return false;
        if (!decode_signed_residuals_compact(in, ry, direct_n)) return false;
        if (!decode_signed_residuals_compact(in, rz, direct_n)) return false;
        if ((dmask & 0x80u) == 0) {
            mode_x = (dmask & 1u) ? 1u : 0u;
            mode_y = (dmask & 2u) ? 1u : 0u;
            mode_z = (dmask & 4u) ? 1u : 0u;
        } else {
            mode_x = dmask & 3u;
            mode_y = (dmask >> 2u) & 3u;
            mode_z = (dmask >> 4u) & 3u;
        }
        auto undelta = [](std::vector<std::int64_t>& r) {
            for (std::size_t i = 4; i < r.size(); ++i) r[i] += r[i - 1];
        };
        if (mode_x == 1u) undelta(rx);
        if (mode_y == 1u) undelta(ry);
        if (mode_z == 1u) undelta(rz);
    } else {
        if (!decode_signed_residuals(in, rx)) return false;
        if (!decode_signed_residuals(in, ry)) return false;
        if (!decode_signed_residuals(in, rz)) return false;
    }
    if (rx.size() != ry.size() || rx.size() != rz.size() || rx.size() != expected_verts) {
        return false;
    }
    stats.geometry_bytes = in.pos - geom_start;

    out_pts.clear();
    out_pts.reserve(expected_verts);
    out_tris.clear();
    out_tris.reserve(expected_tris);

    std::size_t v_cur = 0;
    std::size_t op_cur = 0;
    std::size_t ex_cur = 0;

    auto read_vertex = [&](const Int3& pred, std::uint32_t& out_id,
                           std::uint32_t pu = BoundaryState::kNone,
                           std::uint32_t pv = BoundaryState::kNone,
                           std::uint32_t po = BoundaryState::kNone) -> bool {
        if (v_cur >= rx.size()) return false;
        if (v_cur >= 4u && pu != BoundaryState::kNone && pv != BoundaryState::kNone &&
            po != BoundaryState::kNone) {
            if (mode_x == 2u)
                rx[v_cur] += (rx[pu] + rx[pv]) >> 1;
            else if (mode_x == 3u)
                rx[v_cur] += (rx[pu] + rx[pv] + rx[po]) / 3;
            if (mode_y == 2u)
                ry[v_cur] += (ry[pu] + ry[pv]) >> 1;
            else if (mode_y == 3u)
                ry[v_cur] += (ry[pu] + ry[pv] + ry[po]) / 3;
            if (mode_z == 2u)
                rz[v_cur] += (rz[pu] + rz[pv]) >> 1;
            else if (mode_z == 3u)
                rz[v_cur] += (rz[pu] + rz[pv] + rz[po]) / 3;
        }
        const Int3 p{pred.x + rx[v_cur], pred.y + ry[v_cur], pred.z + rz[v_cur]};
        out_id = static_cast<std::uint32_t>(out_pts.size());
        out_pts.push_back(p);
        ++v_cur;
        return true;
    };

    for (std::size_t ci = 0; ci < num_components; ++ci) {
        const Int3 prev_base = out_pts.empty() ? Int3{0, 0, 0} : out_pts.back();
        std::uint32_t ev0 = 0, ev1 = 0, ev2 = 0;
        if (!read_vertex(prev_base, ev0)) return false;
        if (!read_vertex(out_pts[ev0], ev1)) return false;
        if (!read_vertex(out_pts[ev1], ev2)) return false;
        out_tris.push_back({ev0, ev1, ev2});

        BoundaryState bs;
        const std::uint32_t b0 = bs.add_edge(ev0, ev1, ev2);
        const std::uint32_t b1 = bs.add_edge(ev1, ev2, ev0);
        const std::uint32_t b2 = bs.add_edge(ev2, ev0, ev1);
        bs.link(b0, b1);
        bs.link(b1, b2);
        bs.link(b2, b0);

        std::uint32_t g = b0;
        const std::uint64_t n_ops = comp_ops[ci];
        for (std::uint64_t step = 0; step < n_ops; ++step) {
            if (g == BoundaryState::kNone || op_cur >= ops.size()) return false;
            const std::uint8_t op = ops[op_cur++];
            if (op < 6) ++stats.op_counts[op];

            const std::uint32_t eu = bs.edges[g].u;
            const std::uint32_t ev = bs.edges[g].v;
            const std::uint32_t eopp = bs.edges[g].opp_v;
            const std::uint32_t gp = bs.edges[g].prev;
            const std::uint32_t gn = bs.edges[g].next;

            if (op == kOpC) {
                const Int3 pred{
                    out_pts[eu].x + out_pts[ev].x - out_pts[eopp].x,
                    out_pts[eu].y + out_pts[ev].y - out_pts[eopp].y,
                    out_pts[eu].z + out_pts[ev].z - out_pts[eopp].z,
                };
                std::uint32_t ew = 0;
                if (!read_vertex(pred, ew, eu, ev, eopp)) return false;
                out_tris.push_back({ev, eu, ew});
                const std::uint32_t el = bs.add_edge(eu, ew, ev);
                const std::uint32_t er = bs.add_edge(ew, ev, eu);
                bs.edges[g].alive = false;
                bs.link(gp, el);
                bs.link(el, er);
                bs.link(er, gn);
                g = er;
            } else if (op == kOpE) {
                const std::uint32_t ew = bs.edges[gn].v;
                out_tris.push_back({ev, eu, ew});
                bs.edges[g].alive = false;
                bs.edges[gp].alive = false;
                bs.edges[gn].alive = false;
                g = bs.pop_live_stack();
            } else if (op == kOpR) {
                const std::uint32_t ew = bs.edges[gn].v;
                const std::uint32_t gn2 = bs.edges[gn].next;
                out_tris.push_back({ev, eu, ew});
                const std::uint32_t enew = bs.add_edge(eu, ew, ev);
                bs.edges[g].alive = false;
                bs.edges[gn].alive = false;
                bs.link(gp, enew);
                bs.link(enew, gn2);
                g = enew;
            } else if (op == kOpL) {
                const std::uint32_t ew = bs.edges[gp].u;
                const std::uint32_t gp2 = bs.edges[gp].prev;
                out_tris.push_back({ev, eu, ew});
                const std::uint32_t enew = bs.add_edge(ew, ev, eu);
                bs.edges[g].alive = false;
                bs.edges[gp].alive = false;
                bs.link(gp2, enew);
                bs.link(enew, gn);
                g = enew;
            } else if (op == kOpS || op == kOpM) {
                std::uint32_t in_e = BoundaryState::kNone;
                if (op == kOpS) {
                    if (ex_cur >= extra_u.size()) return false;
                    const std::uint64_t off = extra_u[ex_cur++];
                    if (off == 0 || off >= bs.edges.size()) return false;
                    in_e = bs.advance_on_loop(g, static_cast<std::uint32_t>(off));
                } else {
                    if (ex_cur + 1 >= extra_u.size()) return false;
                    const std::uint64_t sidx = extra_u[ex_cur++];
                    const std::uint64_t off = extra_u[ex_cur++];
                    if (off >= bs.edges.size()) return false;
                    bs.prune_stack_excluding(g);
                    if (sidx >= bs.stack.size()) return false;
                    const std::uint32_t rep = bs.stack[static_cast<std::size_t>(sidx)];
                    bs.stack.erase(bs.stack.begin() + static_cast<std::ptrdiff_t>(sidx));
                    in_e = bs.advance_on_loop(rep, static_cast<std::uint32_t>(off));
                }
                if (in_e == BoundaryState::kNone || !bs.edges[in_e].alive) return false;
                const std::uint32_t out_e = bs.edges[in_e].next;
                const std::uint32_t ew = bs.edges[in_e].v;
                out_tris.push_back({ev, eu, ew});

                const std::uint32_t el = bs.add_edge(eu, ew, ev);
                const std::uint32_t er = bs.add_edge(ew, ev, eu);
                bs.edges[g].alive = false;
                bs.link(gp, el);
                bs.link(el, out_e);
                bs.link(in_e, er);
                bs.link(er, gn);

                const std::uint32_t left_surv = bs.zip_around(el);
                const std::uint32_t right_surv = bs.zip_around(er);

                if (op == kOpS) {
                    if (left_surv != BoundaryState::kNone && bs.edges[left_surv].alive) {
                        bs.stack.push_back(left_surv);
                    }
                    if (right_surv != BoundaryState::kNone && bs.edges[right_surv].alive) {
                        g = right_surv;
                    } else {
                        g = bs.pop_live_stack();
                    }
                } else {
                    if (right_surv != BoundaryState::kNone && bs.edges[right_surv].alive) {
                        g = right_surv;
                    } else if (left_surv != BoundaryState::kNone && bs.edges[left_surv].alive) {
                        g = left_surv;
                    } else {
                        g = bs.pop_live_stack();
                    }
                }
            } else {
                return false;
            }
        }
    }

    stats.components = static_cast<std::size_t>(num_components);
    stats.used_edgebreaker = true;
    return out_pts.size() == expected_verts && out_tris.size() == expected_tris;
}

// ============================================================================
// Lossless Indexed Fallback (for open-boundary or non-manifold meshes)
// ============================================================================

inline void encode_integer_mesh_indexed(const std::vector<Int3>& qpts,
                                        const std::vector<mesh::Tri>& tris, ByteWriter& out,
                                        MeshCodecStats& stats) {
    const std::size_t nv = qpts.size();
    const std::size_t nf = tris.size();

    // Delta-code vertex coordinates + delta-code triangle indices with rANS
    std::vector<std::int64_t> idx_deltas;
    idx_deltas.reserve(nf * 3u);
    std::int64_t prev_i = 0;
    for (const auto& t : tris) {
        for (int k = 0; k < 3; ++k) {
            const std::int64_t cur = static_cast<std::int64_t>(t[static_cast<std::size_t>(k)]);
            idx_deltas.push_back(cur - prev_i);
            prev_i = cur;
        }
    }
    const std::size_t topo_start = out.buf.size();
    encode_signed_residuals(idx_deltas, out);
    stats.topology_bytes = out.buf.size() - topo_start;

    std::vector<std::int64_t> rx(nv), ry(nv), rz(nv);
    Int3 prev{0, 0, 0};
    for (std::size_t i = 0; i < nv; ++i) {
        rx[i] = qpts[i].x - prev.x;
        ry[i] = qpts[i].y - prev.y;
        rz[i] = qpts[i].z - prev.z;
        prev = qpts[i];
    }
    const std::size_t geom_start = out.buf.size();
    encode_signed_residuals(rx, out);
    encode_signed_residuals(ry, out);
    encode_signed_residuals(rz, out);
    stats.geometry_bytes = out.buf.size() - geom_start;
    stats.used_edgebreaker = false;
    stats.components = (nf > 0) ? 1 : 0;
}

inline bool decode_integer_mesh_indexed(ByteReader& in, std::size_t expected_verts,
                                        std::size_t expected_tris, std::vector<Int3>& out_pts,
                                        std::vector<mesh::Tri>& out_tris, MeshCodecStats& stats) {
    std::vector<std::int64_t> idx_deltas;
    const std::size_t topo_start = in.pos;
    if (!decode_signed_residuals(in, idx_deltas) || idx_deltas.size() != expected_tris * 3u) {
        return false;
    }
    stats.topology_bytes = in.pos - topo_start;

    std::vector<std::int64_t> rx, ry, rz;
    const std::size_t geom_start = in.pos;
    if (!decode_signed_residuals(in, rx) || !decode_signed_residuals(in, ry) ||
        !decode_signed_residuals(in, rz)) {
        return false;
    }
    if (rx.size() != expected_verts || ry.size() != expected_verts || rz.size() != expected_verts) {
        return false;
    }
    stats.geometry_bytes = in.pos - geom_start;

    out_tris.resize(expected_tris);
    std::int64_t prev_i = 0;
    for (std::size_t t = 0; t < expected_tris; ++t) {
        for (int k = 0; k < 3; ++k) {
            prev_i += idx_deltas[t * 3u + static_cast<std::size_t>(k)];
            if (prev_i < 0 || static_cast<std::size_t>(prev_i) >= expected_verts) return false;
            out_tris[t][static_cast<std::size_t>(k)] = static_cast<std::uint32_t>(prev_i);
        }
    }

    out_pts.resize(expected_verts);
    Int3 prev{0, 0, 0};
    for (std::size_t i = 0; i < expected_verts; ++i) {
        prev.x += rx[i];
        prev.y += ry[i];
        prev.z += rz[i];
        out_pts[i] = prev;
    }
    stats.used_edgebreaker = false;
    stats.components = (expected_tris > 0) ? 1 : 0;
    return true;
}

inline void finalize_stats(MeshCodecStats& s, std::size_t total_bytes) noexcept {
    s.encoded_bytes = total_bytes;
    s.bits_per_triangle =
        (s.triangles > 0)
            ? (8.0 * static_cast<double>(total_bytes) / static_cast<double>(s.triangles))
            : 0.0;
    s.bits_per_vertex =
        (s.vertices > 0)
            ? (8.0 * static_cast<double>(total_bytes) / static_cast<double>(s.vertices))
            : 0.0;
    const double stl_bytes = 84.0 + 50.0 * static_cast<double>(s.triangles);
    s.raw_stl_ratio = (total_bytes > 0) ? (stl_bytes / static_cast<double>(total_bytes)) : 0.0;
}

}  // namespace detail

// ============================================================================
// Public API 1: Floating-Point `ddg::SurfaceMesh` Encode / Decode
// ============================================================================

inline EncodeResult encode_surface_mesh(const ddg::SurfaceMesh& mesh,
                                        const MeshEncodeOptions& opt = {}) {
    EncodeResult res;
    if (mesh.vertices.empty() || mesh.triangles.empty()) return res;

    const int qbits = std::clamp(opt.quant_bits, 8, 26);

    // Compact referenced vertices if any isolated vertices exist so Edgebreaker sees exact V.
    std::vector<std::uint32_t> vmap(mesh.vertices.size(), detail::BoundaryState::kNone);
    std::vector<geom::Vec3d> compact_v;
    compact_v.reserve(mesh.vertices.size());
    std::vector<mesh::Tri> compact_t;
    compact_t.reserve(mesh.triangles.size());

    for (const auto& t : mesh.triangles) {
        if (t[0] >= mesh.vertices.size() || t[1] >= mesh.vertices.size() ||
            t[2] >= mesh.vertices.size()) {
            return res;
        }
        mesh::Tri ct{};
        for (int k = 0; k < 3; ++k) {
            const std::uint32_t orig = t[static_cast<std::size_t>(k)];
            if (vmap[orig] == detail::BoundaryState::kNone) {
                vmap[orig] = static_cast<std::uint32_t>(compact_v.size());
                compact_v.push_back(mesh.vertices[orig]);
            }
            ct[static_cast<std::size_t>(k)] = vmap[orig];
        }
        compact_t.push_back(ct);
    }

    // Compute uniform bounding box for quantization
    geom::Vec3d bmin{1e300, 1e300, 1e300};
    geom::Vec3d bmax{-1e300, -1e300, -1e300};
    for (const auto& p : compact_v) {
        bmin.x = std::min(bmin.x, p.x);
        bmin.y = std::min(bmin.y, p.y);
        bmin.z = std::min(bmin.z, p.z);
        bmax.x = std::max(bmax.x, p.x);
        bmax.y = std::max(bmax.y, p.y);
        bmax.z = std::max(bmax.z, p.z);
    }
    const double extent = std::max({bmax.x - bmin.x, bmax.y - bmin.y, bmax.z - bmin.z, 1e-12});
    const double qmax = static_cast<double>((std::uint64_t(1) << qbits) - 1u);
    const double inv_scale = qmax / extent;
    const double step = extent / qmax;

    std::vector<detail::Int3> qpts(compact_v.size());
    for (std::size_t i = 0; i < compact_v.size(); ++i) {
        qpts[i].x = static_cast<std::int64_t>(std::llround((compact_v[i].x - bmin.x) * inv_scale));
        qpts[i].y = static_cast<std::int64_t>(std::llround((compact_v[i].y - bmin.y) * inv_scale));
        qpts[i].z = static_cast<std::int64_t>(std::llround((compact_v[i].z - bmin.z) * inv_scale));
    }

    detail::ManifoldHalfEdge mhe;
    if (opt.use_edgebreaker) {
        mhe = detail::ManifoldHalfEdge::build(compact_v.size(), compact_t);
    }
    const std::uint8_t mode =
        mhe.is_closed_orientable_manifold ? detail::kModeEdgebreaker : detail::kModeIndexed;

    ByteWriter payload;
    payload.u8(mode);
    payload.u8(mode == detail::kModeEdgebreaker ? detail::kFlagCompactV11 : 0u);
    payload.u8(static_cast<std::uint8_t>(qbits));
    payload.varint(compact_v.size());
    payload.varint(compact_t.size());
    payload.f64(bmin.x);
    payload.f64(bmin.y);
    payload.f64(bmin.z);
    payload.f64(step);

    res.stats.vertices = compact_v.size();
    res.stats.triangles = compact_t.size();
    res.stats.quant_bits = qbits;
    res.stats.exact_ipoint = false;

    if (mode == detail::kModeEdgebreaker) {
        const std::size_t snap_sz = payload.buf.size();
        if (!detail::encode_integer_mesh_edgebreaker(qpts, compact_t, mhe, payload, res.stats)) {
            payload.buf.resize(snap_sz);
            payload.buf[0] = detail::kModeIndexed;
            payload.buf[1] &= static_cast<std::uint8_t>(~detail::kFlagCompactV11);
            res.stats.op_counts = {};
            detail::encode_integer_mesh_indexed(qpts, compact_t, payload, res.stats);
        }
    } else {
        detail::encode_integer_mesh_indexed(qpts, compact_t, payload, res.stats);
    }

    const std::uint32_t crc = crc32_ieee(payload.buf.data(), payload.buf.size());

    ByteWriter container;
    container.u32(detail::kKrsMagic);
    container.u8(detail::kKrsVersion);
    container.u32(crc);
    container.bytes(payload.buf.data(), payload.buf.size());

    res.bytes = std::move(container.buf);
    res.stats.ok = true;
    detail::finalize_stats(res.stats, res.bytes.size());
    return res;
}

inline DecodeSurfaceResult decode_surface_mesh(const std::uint8_t* data, std::size_t size) {
    DecodeSurfaceResult res;
    if (!data || size < 12) return res;

    ByteReader r(data, size);
    const std::uint32_t magic = r.u32();
    const std::uint8_t ver = r.u8();
    const std::uint32_t expected_crc = r.u32();
    if (!r.ok || magic != detail::kKrsMagic || ver != detail::kKrsVersion) return res;

    const std::uint32_t actual_crc = crc32_ieee(data + r.pos, size - r.pos);
    if (actual_crc != expected_crc) return res;

    const std::uint8_t mode = r.u8();
    const std::uint8_t flags = r.u8();
    const std::uint8_t qbits = r.u8();
    const std::uint64_t nv = r.varint();
    const std::uint64_t nf = r.varint();
    if (!r.ok || nv == 0 || nf == 0 || nv > (std::uint64_t(1) << 25) ||
        nf > (std::uint64_t(1) << 26) || nv > size * 16u + 64u || nf > size * 32u + 64u ||
        (flags & detail::kFlagExactIPoint) != 0) {
        return res;
    }

    const double bx = r.f64();
    const double by = r.f64();
    const double bz = r.f64();
    const double step = r.f64();
    if (!r.ok || !std::isfinite(bx) || !std::isfinite(by) || !std::isfinite(bz) ||
        !std::isfinite(step) || step <= 0.0) {
        return res;
    }

    std::vector<detail::Int3> qpts;
    std::vector<mesh::Tri> tris;
    bool ok = false;
    if (mode == detail::kModeEdgebreaker) {
        ok = detail::decode_integer_mesh_edgebreaker(
            r, static_cast<std::size_t>(nv), static_cast<std::size_t>(nf), qpts, tris, res.stats,
            (flags & detail::kFlagCompactV11) != 0);
    } else if (mode == detail::kModeIndexed) {
        ok = detail::decode_integer_mesh_indexed(
            r, static_cast<std::size_t>(nv), static_cast<std::size_t>(nf), qpts, tris, res.stats);
    }
    if (!ok) return res;

    res.mesh.vertices.resize(qpts.size());
    for (std::size_t i = 0; i < qpts.size(); ++i) {
        res.mesh.vertices[i] = {
            bx + static_cast<double>(qpts[i].x) * step,
            by + static_cast<double>(qpts[i].y) * step,
            bz + static_cast<double>(qpts[i].z) * step,
        };
    }
    res.mesh.triangles = std::move(tris);
    res.stats.vertices = res.mesh.vertices.size();
    res.stats.triangles = res.mesh.triangles.size();
    res.stats.quant_bits = qbits;
    res.stats.exact_ipoint = false;
    res.stats.ok = true;
    detail::finalize_stats(res.stats, size);
    res.ok = true;
    return res;
}

inline DecodeSurfaceResult decode_surface_mesh(const std::vector<std::uint8_t>& bytes) {
    return decode_surface_mesh(bytes.data(), bytes.size());
}

// ============================================================================
// Public API 2: Exact Bit-Lossless `mesh::TriMesh` (`IPoint`) Encode / Decode
// ============================================================================

inline EncodeResult encode_exact_trimesh(const mesh::TriMesh& mesh, bool use_edgebreaker = true) {
    EncodeResult res;
    if (mesh.vertices.empty() || mesh.triangles.empty()) return res;

    // Compact referenced vertices
    std::vector<std::uint32_t> vmap(mesh.vertices.size(), detail::BoundaryState::kNone);
    std::vector<detail::Int3> qpts;
    qpts.reserve(mesh.vertices.size());
    std::vector<mesh::Tri> compact_t;
    compact_t.reserve(mesh.triangles.size());

    for (const auto& t : mesh.triangles) {
        if (t[0] >= mesh.vertices.size() || t[1] >= mesh.vertices.size() ||
            t[2] >= mesh.vertices.size()) {
            return res;
        }
        mesh::Tri ct{};
        for (int k = 0; k < 3; ++k) {
            const std::uint32_t orig = t[static_cast<std::size_t>(k)];
            if (vmap[orig] == detail::BoundaryState::kNone) {
                vmap[orig] = static_cast<std::uint32_t>(qpts.size());
                const auto& p = mesh.vertices[orig];
                qpts.push_back({static_cast<std::int64_t>(p.x), static_cast<std::int64_t>(p.y),
                                static_cast<std::int64_t>(p.z)});
            }
            ct[static_cast<std::size_t>(k)] = vmap[orig];
        }
        compact_t.push_back(ct);
    }

    detail::ManifoldHalfEdge mhe;
    if (use_edgebreaker) {
        mhe = detail::ManifoldHalfEdge::build(qpts.size(), compact_t);
    }
    const std::uint8_t mode =
        mhe.is_closed_orientable_manifold ? detail::kModeEdgebreaker : detail::kModeIndexed;

    ByteWriter payload;
    payload.u8(mode);
    payload.u8(static_cast<std::uint8_t>(
        detail::kFlagExactIPoint |
        (mode == detail::kModeEdgebreaker ? detail::kFlagCompactV11 : 0u)));
    payload.u8(static_cast<std::uint8_t>(KRISITE_COORD_BITS));
    payload.varint(qpts.size());
    payload.varint(compact_t.size());

    res.stats.vertices = qpts.size();
    res.stats.triangles = compact_t.size();
    res.stats.quant_bits = KRISITE_COORD_BITS;
    res.stats.exact_ipoint = true;

    if (mode == detail::kModeEdgebreaker) {
        const std::size_t snap_sz = payload.buf.size();
        if (!detail::encode_integer_mesh_edgebreaker(qpts, compact_t, mhe, payload, res.stats)) {
            payload.buf.resize(snap_sz);
            payload.buf[0] = detail::kModeIndexed;
            payload.buf[1] &= static_cast<std::uint8_t>(~detail::kFlagCompactV11);
            res.stats.op_counts = {};
            detail::encode_integer_mesh_indexed(qpts, compact_t, payload, res.stats);
        }
    } else {
        detail::encode_integer_mesh_indexed(qpts, compact_t, payload, res.stats);
    }

    const std::uint32_t crc = crc32_ieee(payload.buf.data(), payload.buf.size());

    ByteWriter container;
    container.u32(detail::kKrsMagic);
    container.u8(detail::kKrsVersion);
    container.u32(crc);
    container.bytes(payload.buf.data(), payload.buf.size());

    res.bytes = std::move(container.buf);
    res.stats.ok = true;
    detail::finalize_stats(res.stats, res.bytes.size());
    return res;
}

inline DecodeExactResult decode_exact_trimesh(const std::uint8_t* data, std::size_t size) {
    DecodeExactResult res;
    if (!data || size < 12) return res;

    ByteReader r(data, size);
    const std::uint32_t magic = r.u32();
    const std::uint8_t ver = r.u8();
    const std::uint32_t expected_crc = r.u32();
    if (!r.ok || magic != detail::kKrsMagic || ver != detail::kKrsVersion) return res;

    const std::uint32_t actual_crc = crc32_ieee(data + r.pos, size - r.pos);
    if (actual_crc != expected_crc) return res;

    const std::uint8_t mode = r.u8();
    const std::uint8_t flags = r.u8();
    const std::uint8_t cbits = r.u8();
    const std::uint64_t nv = r.varint();
    const std::uint64_t nf = r.varint();
    if (!r.ok || nv == 0 || nf == 0 || nv > (std::uint64_t(1) << 25) ||
        nf > (std::uint64_t(1) << 26) || nv > size * 16u + 64u || nf > size * 32u + 64u ||
        (flags & detail::kFlagExactIPoint) == 0) {
        return res;
    }

    std::vector<detail::Int3> qpts;
    std::vector<mesh::Tri> tris;
    bool ok = false;
    if (mode == detail::kModeEdgebreaker) {
        ok = detail::decode_integer_mesh_edgebreaker(
            r, static_cast<std::size_t>(nv), static_cast<std::size_t>(nf), qpts, tris, res.stats,
            (flags & detail::kFlagCompactV11) != 0);
    } else if (mode == detail::kModeIndexed) {
        ok = detail::decode_integer_mesh_indexed(
            r, static_cast<std::size_t>(nv), static_cast<std::size_t>(nf), qpts, tris, res.stats);
    }
    if (!ok) return res;

    using ICoord = decltype(geom::IPoint{}.x);
    res.mesh.vertices.resize(qpts.size());
    for (std::size_t i = 0; i < qpts.size(); ++i) {
        res.mesh.vertices[i] = geom::IPoint{
            static_cast<ICoord>(qpts[i].x),
            static_cast<ICoord>(qpts[i].y),
            static_cast<ICoord>(qpts[i].z),
        };
    }
    res.mesh.triangles = std::move(tris);
    res.stats.vertices = res.mesh.vertices.size();
    res.stats.triangles = res.mesh.triangles.size();
    res.stats.quant_bits = cbits;
    res.stats.exact_ipoint = true;
    res.stats.ok = true;
    detail::finalize_stats(res.stats, size);
    res.ok = true;
    return res;
}

inline DecodeExactResult decode_exact_trimesh(const std::vector<std::uint8_t>& bytes) {
    return decode_exact_trimesh(bytes.data(), bytes.size());
}

}  // namespace krisite::codec

#endif  // KRISITE_CODEC_MESH_CODEC_HPP
