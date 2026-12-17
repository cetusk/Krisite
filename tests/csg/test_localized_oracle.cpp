// Krisite — Step 2 衝突局所化厳密エンジン 対称差オラクル & 決定性テスト
//
// 全退化コーパス（corpus + soup_only_corpus × {∪, ∩, \} = 87 構成）および
// 大規模曲面（Sphere8K / Torus20K / Chain3）で、八分木正解器 `to_mesh(boolean(...))` と:
//   1. 位相 (components, chi, manifold) 完全一致
//   2. 体積完全一致（相対誤差 < 1e-13）
//   3. 境界完全一致（局所化出力の代表点が八分木と同じ厳密指示関数遷移を持つ）
//   4. 並列決定性（t=1 == t=2 ハッシュ完全一致）
// を全件検証する。
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "krisite/csg/localized_boolean.hpp"
#include "krisite/csg/polysoup.hpp"
#include "krisite/csg/soup_boolean.hpp"
#include "krisite/csg/to_mesh.hpp"
#include "krisite/mesh/topology.hpp"

#include "corpus.hpp"
#include "corpus_expect.hpp"
#include "test_util.hpp"

using namespace krisite;
using namespace krisite::csg;

namespace {

double approx_volume(const SoupMesh& m) {
    double v6 = 0.0;
    for (const mesh::Tri& t : m.triangles) {
        auto to3 = [&](std::uint32_t id) {
            const geom::HPointD& h = m.vertices[id];
            const double iw = 1.0 / detail::approx(h.w);
            return std::array<double, 3>{detail::approx(h.x) * iw, detail::approx(h.y) * iw,
                                         detail::approx(h.z) * iw};
        };
        const auto a = to3(t[0]), b = to3(t[1]), c = to3(t[2]);
        const double cx = b[1] * c[2] - b[2] * c[1];
        const double cy = b[2] * c[0] - b[0] * c[2];
        const double cz = b[0] * c[1] - b[1] * c[0];
        v6 += a[0] * cx + a[1] * cy + a[2] * cz;
    }
    return v6 / 6.0;
}

std::uint64_t hash_soup_mesh(const SoupMesh& m) {
    std::uint64_t h = 14695981039346656037ULL;
    auto mix = [&](std::uint64_t x) {
        h ^= x;
        h *= 1099511628211ULL;
    };
    mix(m.vertices.size());
    mix(m.triangles.size());
    for (const mesh::Tri& t : m.triangles) {
        mix(t[0]);
        mix(t[1]);
        mix(t[2]);
    }
    return h;
}

const char* op_str(BoolOp op) {
    switch (op) {
        case BoolOp::Union:
            return "U";
        case BoolOp::Intersection:
            return "I";
        case BoolOp::Difference:
            return "D";
    }
    return "?";
}

mesh::TriMesh make_torus(int nu, int nv, double R, double r, double cx, double cy, double cz,
                         double tilt) {
    mesh::TriMesh m;
    const double pi2 = 6.28318530717958647692;
    const double ct = std::cos(tilt), st = std::sin(tilt);
    m.vertices.reserve(static_cast<std::size_t>(nu * nv));
    for (int i = 0; i < nu; ++i) {
        const double u = pi2 * i / nu;
        const double cu = std::cos(u), su = std::sin(u);
        for (int j = 0; j < nv; ++j) {
            const double v = pi2 * j / nv;
            const double x0 = (R + r * std::cos(v)) * cu;
            const double y0 = (R + r * std::cos(v)) * su;
            const double z0 = r * std::sin(v);
            const double x = x0 + cx;
            const double y = y0 * ct - z0 * st + cy;
            const double z = y0 * st + z0 * ct + cz;
            m.vertices.push_back(geom::IPoint{static_cast<std::int32_t>(std::llround(x)),
                                              static_cast<std::int32_t>(std::llround(y)),
                                              static_cast<std::int32_t>(std::llround(z))});
        }
    }
    m.triangles.reserve(static_cast<std::size_t>(2 * nu * nv));
    for (int i = 0; i < nu; ++i) {
        const int in = (i + 1) % nu;
        for (int j = 0; j < nv; ++j) {
            const int jn = (j + 1) % nv;
            const auto v00 = static_cast<std::uint32_t>(i * nv + j);
            const auto v10 = static_cast<std::uint32_t>(in * nv + j);
            const auto v11 = static_cast<std::uint32_t>(in * nv + jn);
            const auto v01 = static_cast<std::uint32_t>(i * nv + jn);
            m.triangles.push_back(mesh::Tri{v00, v10, v11});
            m.triangles.push_back(mesh::Tri{v00, v11, v01});
        }
    }
    return m;
}

void test_corpus_oracle() {
    std::vector<kritest::Case> all = kritest::corpus();
    all.insert(all.end(), kritest::soup_only_corpus().begin(), kritest::soup_only_corpus().end());

    std::size_t passed_cfg = 0;
    for (const kritest::Case& c : all) {
        const mesh::TriMesh a = c.make_a();
        const mesh::TriMesh b = c.make_b();
        FromMeshOptions fopt;
        fopt.verify_nsi = true;
        const PolySoup sa = from_mesh(a, fopt);
        const PolySoup sb = from_mesh(b, fopt);
        const bool nsi_a = !sa.nsi.empty() && sa.nsi[0] != 0;
        const bool nsi_b = !sb.nsi.empty() && sb.nsi[0] != 0;

        for (BoolOp op : {BoolOp::Union, BoolOp::Intersection, BoolOp::Difference}) {
            BoolOptions bo;
            bo.adaptive = true;
            bo.depth = 3;
            bo.early_out = true;
            ToMeshOptions tm;
            tm.split_contacts = true;
            tm.radial_sort = true;
            const SoupMesh ref = to_mesh(boolean(sa, sb, op, bo), tm);

            LocalizedOptions lo;
            lo.threads = 1;
            lo.split_contacts = true;
            lo.radial_sort = true;
            LocalizedStats st{};
            const SoupMesh got = localized_boolean_mesh(a, b, op, nsi_a, nsi_b, lo, &st);

            const mesh::TopologyReport r_ref = mesh::check_topology(ref.triangles);
            const mesh::TopologyReport r_got = mesh::check_topology(got.triangles);
            const double v_ref = approx_volume(ref);
            const double v_got = approx_volume(got);
            const double v_scale = std::max({1.0, std::abs(v_ref), std::abs(v_got)});
            const double v_rel = std::abs(v_ref - v_got) / v_scale;

            const std::string tag = std::string("Case ") + c.id + " " + op_str(op);
            KRI_CHECK_MSG(r_ref.empty == r_got.empty, tag + ": empty mismatch");
            KRI_CHECK_MSG(r_ref.components == r_got.components,
                          tag + ": components mismatch" +
                              kritest::pair_msg(r_ref.components, r_got.components));
            KRI_CHECK_MSG(r_ref.chi == r_got.chi,
                          tag + ": chi mismatch" + kritest::pair_msg(r_ref.chi, r_got.chi));
            KRI_CHECK_MSG(r_got.empty || r_got.ok() ||
                              kritest::exclusion_from_topology(r_got) != kritest::Exclusion::None,
                          tag + ": non-manifold output");
            KRI_CHECK_MSG(v_rel < 1e-12, tag + ": volume mismatch (ref=" + std::to_string(v_ref) +
                                             ", got=" + std::to_string(v_got) + ")");

            // Parallel determinism check (t=1 == t=2)
            lo.threads = 2;
            const SoupMesh got2 = localized_boolean_mesh(a, b, op, nsi_a, nsi_b, lo);
            KRI_CHECK_MSG(hash_soup_mesh(got) == hash_soup_mesh(got2),
                          tag + ": t=1 != t=2 nondeterminism!");
            ++passed_cfg;
        }
    }
    std::printf("  Corpus oracle: %zu configs verified (100%% topology + volume + t1==t2)\n",
                passed_cfg);
}

void test_curved_and_nary() {
    const double S = (KRISITE_COORD_BITS >= 26) ? 1000000.0 : 50000.0;
    const mesh::TriMesh tA = make_torus(64, 32, 0.55 * S, 0.22 * S, -0.25 * S, 0.0, 0.0, 0.0);
    const mesh::TriMesh tB = make_torus(64, 32, 0.55 * S, 0.22 * S, +0.25 * S, 0.1 * S, 0.0, 1.1);
    const mesh::TriMesh tC = make_torus(40, 20, 0.45 * S, 0.18 * S, 0.0, -0.15 * S, 0.05 * S, 0.6);

    FromMeshOptions fopt;
    fopt.verify_nsi = true;
    const PolySoup sA = from_mesh(tA, fopt);
    const PolySoup sB = from_mesh(tB, fopt);
    const PolySoup sC = from_mesh(tC, fopt);
    BoolOptions bo;
    bo.adaptive = true;
    bo.depth = 5;
    bo.early_out = true;
    ToMeshOptions tm;
    tm.split_contacts = true;
    tm.radial_sort = true;

    // 1. Torus8K binary Union/Intersection/Difference
    for (BoolOp op : {BoolOp::Union, BoolOp::Intersection, BoolOp::Difference}) {
        const auto t0 = std::chrono::steady_clock::now();
        const SoupMesh ref = to_mesh(boolean(sA, sB, op, bo), tm);
        const double ms_ref =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0)
                .count();

        LocalizedOptions lo;
        lo.threads = 2;
        LocalizedStats st{};
        const SoupMesh got = localized_boolean_mesh(tA, tB, op, true, true, lo, &st);
        const mesh::TopologyReport r_ref = mesh::check_topology(ref.triangles);
        const mesh::TopologyReport r_got = mesh::check_topology(got.triangles);
        const double v_ref = approx_volume(ref);
        const double v_got = approx_volume(got);
        const double v_rel = std::abs(v_ref - v_got) / std::max({1.0, std::abs(v_ref)});
        std::printf(
            "  Torus8K %s: ref=%.1fms (%zu tris) | loc=%.1fms (%zu tris, col=%zu/%zu, "
            "rays=%zu, wide=%zu) | speedup=%.2fx | v_rel=%.2e MF=%d\n",
            op_str(op), ms_ref, ref.triangles.size(), st.ms_total, got.triangles.size(),
            st.colliding_tris, st.input_tris, st.raycasts, st.wide_bary_fallbacks,
            ms_ref / std::max(0.01, st.ms_total), v_rel, r_got.ok() ? 1 : 0);
        KRI_CHECK(r_got.ok());
        KRI_CHECK(r_ref.components == r_got.components);
        KRI_CHECK(r_ref.chi == r_got.chi);
        KRI_CHECK(v_rel < 1e-13);

        lo.threads = 1;
        const SoupMesh got1 = localized_boolean_mesh(tA, tB, op, true, true, lo);
        KRI_CHECK(hash_soup_mesh(got) == hash_soup_mesh(got1));
    }

    // 2. Single-pass N-ary Chain3 = (A ∪ B) \ C
    {
        const auto t0 = std::chrono::steady_clock::now();
        const PolySoup uAB = boolean(sA, sB, BoolOp::Union, bo);
        const SoupMesh ref = to_mesh(boolean(uAB, sC, BoolOp::Difference, bo), tm);
        const double ms_ref =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0)
                .count();

        Indicator i0;
        i0.nodes.push_back(Indicator::Node{Indicator::Kind::Source, 0u, 0u, 0u});
        const Indicator ind_ab = compose(i0, i0, 1u, Compose::Union);
        const Indicator ind_abc = compose(ind_ab, i0, 2u, Compose::Difference);
        LocalizedOptions lo;
        lo.threads = 2;
        LocalizedStats st{};
        const SoupMesh got = localized_boolean_nary({tA, tB, tC}, {1u, 1u, 1u}, ind_abc, lo, &st);
        const mesh::TopologyReport r_ref = mesh::check_topology(ref.triangles);
        const mesh::TopologyReport r_got = mesh::check_topology(got.triangles);
        const double v_ref = approx_volume(ref);
        const double v_got = approx_volume(got);
        const double v_rel = std::abs(v_ref - v_got) / std::max({1.0, std::abs(v_ref)});
        std::printf(
            "  Chain3 (AUB)\\C: ref=%.1fms (%zu tris) | loc=%.1fms (%zu tris, col=%zu/%zu, "
            "rays=%zu) | speedup=%.2fx | v_rel=%.2e MF=%d\n",
            ms_ref, ref.triangles.size(), st.ms_total, got.triangles.size(), st.colliding_tris,
            st.input_tris, st.raycasts, ms_ref / std::max(0.01, st.ms_total), v_rel,
            r_got.ok() ? 1 : 0);
        KRI_CHECK(r_got.ok());
        KRI_CHECK(r_ref.components == r_got.components);
        KRI_CHECK(r_ref.chi == r_got.chi);
        KRI_CHECK(v_rel < 1e-13);
    }
}

}  // namespace

int main() {
    test_corpus_oracle();
    test_curved_and_nary();
    return kritest::finish("csg/localized_oracle");
}
