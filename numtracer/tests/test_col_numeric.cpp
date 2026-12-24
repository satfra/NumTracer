// NumTracer — the build-time numeric SU(N) colour/flavour net (network/sun_net.hpp).
//
// sun_net.hpp contracts a fully-contracted SU(N) network to a number at codegen time, so a net too
// large to instantiate as a dense tensor never reaches the compiler. This test validates the
// generalized net against known analytic group factors — covering adjoint f's, fundamental
// generator traces, fundamental deltas, the large-fundamental (OOM-escape) regime, two coexisting
// groups, an arbitrary-rank (untabulated) SU(5) group, and the backward-compatible adjoint path
// used by the committed generators.
#include "numtracer/network/sun_net.hpp"
#include "engine_test_util.hpp"
#include "numtracer/sun/sun_data.hpp"

#include <cstdio>

using namespace numtracer;
using namespace numtracer::network;

int main() {
  int fail = 0;
  // One SUN per distinct group rank; every SU(N) builder routes through its rank's env.
  SUN sun2(2), sun3(3), sun5(5);
  auto rep = [&](const char *name, Cx got, Cx want) {
    const bool ok = approx(got, want);
    std::printf("  %s: %-40s = (%.6g, %.6g)\n", ok ? "ok  " : "FAIL", name, got.re, got.im);
    if (!ok) ++fail;
  };

  // a dressed value with the number D(id) for each dressing id
  auto evalPoly = [](const SUNPoly &p, auto &&D) {
    Cx s{0, 0};
    for (const auto &t : p) {
      Cx c = t.coeff;
      for (int id : t.dress) c = c * Cx{D(id), 0.0};
      s = s + c;
    }
    return s;
  };
  auto ones = [](int) { return 1.0; };

  // ---- adjoint: numeric net == analytic ----------------------------------------------------
  std::printf("[adjoint nets — numeric vs analytic]\n");
  // f^{acd} f^{acd} = N(N^2-1): SU(3) -> 24, SU(2) -> 6.
  rep("SU(3) f.f closed (=24)", sun_value({sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2})}), Cx{24, 0});
  rep("SU(2) f.f closed (=6)", sun_value({sun2.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun2.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2})}), Cx{6, 0});
  // f f f f = N^2(N^2-1): SU(2) -> 12.
  {
    SUNNet ffff = {sun2.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun2.f(AdjIndex{1}, AdjIndex{2}, AdjIndex{3}), sun2.f(AdjIndex{3}, AdjIndex{4}, AdjIndex{5}), sun2.f(AdjIndex{4}, AdjIndex{5}, AdjIndex{0})};
    rep("SU(2) f f f f (=12)", sun_value(ffff), Cx{12, 0});
  }

  // ---- fundamental generator traces -------------------------------------------------------
  std::printf("[fundamental nets — numeric vs analytic]\n");
  // f^{abc} tr(T^a T^b T^c) = i N(N^2-1)/4: SU(2) -> 1.5 i, SU(3) -> 6 i.
  {
    SUNNet fTTT2 = {sun2.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun2.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}), sun2.T(AdjIndex{1}, FundIndex{11}, FundIndex{12}), sun2.T(AdjIndex{2}, FundIndex{12}, FundIndex{10})};
    SUNNet fTTT3 = {sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}), sun3.T(AdjIndex{1}, FundIndex{11}, FundIndex{12}), sun3.T(AdjIndex{2}, FundIndex{12}, FundIndex{10})};
    rep("SU(2) f T T T (=1.5 i)", sun_value(fTTT2), Cx{0, 1.5});
    rep("SU(3) f T T T (=6 i)", sun_value(fTTT3), Cx{0, 6});
  }
  // tr(T^a T^a) = C_F * N = (N^2-1)/2 [d^{ab} closes the adjoint sum]: SU(3) -> 4, SU(2) -> 1.5.
  {
    SUNNet trTT3 = {sun3.delta(AdjIndex{0}, AdjIndex{1}), sun3.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}), sun3.T(AdjIndex{1}, FundIndex{11}, FundIndex{10})};
    SUNNet trTT2 = {sun2.delta(AdjIndex{0}, AdjIndex{1}), sun2.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}), sun2.T(AdjIndex{1}, FundIndex{11}, FundIndex{10})};
    rep("SU(3) tr(T^a T^a) (=4)", sun_value(trTT3), Cx{4, 0});
    rep("SU(2) tr(T^a T^a) (=1.5)", sun_value(trTT2), Cx{1.5, 0});
  }
  // closed fundamental delta loop d^{ij} d^{ji} = N: SU(3) -> 3, SU(2) -> 2.
  rep("SU(3) d_fund loop (=3)", sun_value({sun3.delta(FundIndex{0}, FundIndex{1}), sun3.delta(FundIndex{1}, FundIndex{0})}), Cx{3, 0});
  rep("SU(2) d_fund loop (=2)", sun_value({sun2.delta(FundIndex{0}, FundIndex{1}), sun2.delta(FundIndex{1}, FundIndex{0})}), Cx{2, 0});

  // ---- large fundamental (OOM-escape regime): analytic + small-N et cross-check -----------
  std::printf("[large fundamental — tr(T^a T^b T^a T^b) = -(N^2-1)/(4N)]\n");
  {
    // adjoint labels 0,1 each appear twice (summed densely); fundamental chain 10..13 closes.
    SUNNet n3 = {sun3.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}), sun3.T(AdjIndex{1}, FundIndex{11}, FundIndex{12}), sun3.T(AdjIndex{0}, FundIndex{12}, FundIndex{13}), sun3.T(AdjIndex{1}, FundIndex{13}, FundIndex{10})};
    SUNNet n2 = {sun2.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}), sun2.T(AdjIndex{1}, FundIndex{11}, FundIndex{12}), sun2.T(AdjIndex{0}, FundIndex{12}, FundIndex{13}), sun2.T(AdjIndex{1}, FundIndex{13}, FundIndex{10})};
    rep("SU(3) (= -2/3)", sun_value(n3), Cx{-2.0 / 3.0, 0});
    rep("SU(2) (= -0.375)", sun_value(n2), Cx{-0.375, 0});
  }

  // ---- two groups in one net factorise -----------------------------------------------------
  std::printf("[two-group numeric net = product of per-group values]\n");
  {
    // SU(3) f.f (24) x SU(2) d_fund loop (2) = 48.
    SUNNet mix = {sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun2.delta(FundIndex{50}, FundIndex{51}), sun2.delta(FundIndex{51}, FundIndex{50})};
    rep("SU(3) f.f x SU(2) d_fund (=48)", sun_value(mix), Cx{48, 0});
    const Cx c3 = sun_value({sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2})});
    const Cx c2 = sun_value({sun2.delta(FundIndex{50}, FundIndex{51}), sun2.delta(FundIndex{51}, FundIndex{50})});
    rep("  == product of singles", sun_value(mix), c3 * c2);
  }

  // ---- arbitrary rank: an untabulated SU(5) exercises the runtime generalized-Gell-Mann builder --
  std::printf("[arbitrary rank — untabulated SU(5) built on demand]\n");
  {
    // f^{abc} f^{abc} = N(N^2-1): SU(5) -> 120  (validates the runtime-built structure constants).
    SUNNet ff5 = {sun5.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun5.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2})};
    rep("SU(5) f.f closed (=120)", sun_value(ff5), Cx{120, 0});
    // tr(T^a T^a) = (N^2-1)/2: SU(5) -> 12  (validates the runtime-built generators + their traces).
    SUNNet trTT5 = {sun5.delta(AdjIndex{0}, AdjIndex{1}), sun5.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}), sun5.T(AdjIndex{1}, FundIndex{11}, FundIndex{10})};
    rep("SU(5) tr(T^a T^a) (=12)", sun_value(trTT5), Cx{12, 0});
    // closed fundamental delta loop d^{ij} d^{ji} = N: SU(5) -> 5.
    rep("SU(5) d_fund loop (=5)", sun_value({sun5.delta(FundIndex{0}, FundIndex{1}), sun5.delta(FundIndex{1}, FundIndex{0})}), Cx{5, 0});
  }

  // ---- symmetric d^{abc} = 2 tr({T^a,T^b} T^c): numeric net == analytic ----------------------
  std::printf("[symmetric d^{abc} — numeric vs analytic]\n");
  {
    // d^{abc} d^{abc} = (N^2-4)(N^2-1)/N: SU(3) -> 40/3, SU(5) -> 504/5, SU(2) -> 0 (d vanishes).
    auto dd = [](SUN &su) { return sun_value({su.d(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), su.d(AdjIndex{0}, AdjIndex{1}, AdjIndex{2})}); };
    rep("SU(3) d.d closed (=40/3)", dd(sun3), Cx{40.0 / 3.0, 0});
    rep("SU(5) d.d closed (=504/5)", dd(sun5), Cx{504.0 / 5.0, 0});
    rep("SU(2) d.d closed (=0)", dd(sun2), Cx{0, 0});
    // d is symmetric: permuting one factor's labels leaves d.d unchanged (f.f would flip sign).
    rep("SU(3) d^{abc} d^{bca} (=40/3)", sun_value({sun3.d(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.d(AdjIndex{1}, AdjIndex{2}, AdjIndex{0})}), Cx{40.0 / 3.0, 0});
    rep("SU(3) d^{abc} d^{bac} (=40/3)", sun_value({sun3.d(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.d(AdjIndex{1}, AdjIndex{0}, AdjIndex{2})}), Cx{40.0 / 3.0, 0});
    // d^{acd} d^{bcd} δ^{ab}: the δ route through the union-find gives the same 40/3.
    rep("SU(3) d^{acd} d^{bcd} δ^{ab} (=40/3)", sun_value({sun3.d(AdjIndex{0}, AdjIndex{2}, AdjIndex{3}), sun3.d(AdjIndex{1}, AdjIndex{2}, AdjIndex{3}), sun3.delta(AdjIndex{0}, AdjIndex{1})}), Cx{40.0 / 3.0, 0});
    // f^{abc} d^{abc} = 0 (antisymmetric against symmetric).
    rep("SU(3) f.d closed (=0)", sun_value({sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.d(AdjIndex{0}, AdjIndex{1}, AdjIndex{2})}), Cx{0, 0});
    // traceless: d^{aab} = 0, closed here against a second traceless d^{bcc}.
    rep("SU(3) d^{aab} d^{bcc} (=0)", sun_value({sun3.d(AdjIndex{0}, AdjIndex{0}, AdjIndex{1}), sun3.d(AdjIndex{1}, AdjIndex{2}, AdjIndex{2})}), Cx{0, 0});
    // tr(T^a T^b T^c) = (d^{abc} + i f^{abc})/4, so d^{abc} tr(T^a T^b T^c) = d.d/4: SU(3) -> 10/3.
    // This goes through the generator traces, independently of the d table it is contracted against.
    rep("SU(3) d T T T (=10/3)", sun_value({sun3.d(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}), sun3.T(AdjIndex{1}, FundIndex{11}, FundIndex{12}), sun3.T(AdjIndex{2}, FundIndex{12}, FundIndex{10})}), Cx{10.0 / 3.0, 0});
    rep("SU(5) d T T T (=126/5)", sun_value({sun5.d(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun5.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}), sun5.T(AdjIndex{1}, FundIndex{11}, FundIndex{12}), sun5.T(AdjIndex{2}, FundIndex{12}, FundIndex{10})}), Cx{126.0 / 5.0, 0});
    // f^{aij} f^{bjk} d^{cki} = -(N/2) d^{abc} [Tr(F^a F^b D^c) = (N/2) d^{abc}, (F^a)_{bc} = -i f^{abc}];
    // closed against d^{abc}: -(N^2-4)(N^2-1)/2, SU(3) -> -20.
    rep("SU(3) f f d . d (=-20)", sun_value({sun3.f(AdjIndex{0}, AdjIndex{3}, AdjIndex{4}), sun3.f(AdjIndex{1}, AdjIndex{4}, AdjIndex{5}), sun3.d(AdjIndex{2}, AdjIndex{5}, AdjIndex{3}), sun3.d(AdjIndex{0}, AdjIndex{1}, AdjIndex{2})}), Cx{-20, 0});
    // Component-sensitive: the Gell-Mann d^{118} = d^{338} = 1/√3, d^{888} = -1/√3. In NumTracer's
    // generator order λ1 is component 0, λ3 component 6, λ8 component 7 (see (g2) below). Each index
    // is pinned by a diag_adj keeping only that component, with the unit dressing id 0.
    auto dAt = [&](int a, int b, int c) {
      auto keep = [](int comp) { std::vector<int> v(8, -1); v[comp] = 0; return v; };
      const SUNPoly p = sun_value_dressed({sun3.d(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.diag(AdjIndex{0}, AdjIndex{0}, keep(a)),
                                           sun3.diag(AdjIndex{1}, AdjIndex{1}, keep(b)), sun3.diag(AdjIndex{2}, AdjIndex{2}, keep(c))});
      return p.empty() ? Cx{0, 0} : p[0].coeff;
    };
    const double invSqrt3 = 0.5773502691896258;
    rep("SU(3) d^{118} (=1/√3)", dAt(0, 0, 7), Cx{invSqrt3, 0});
    rep("SU(3) d^{338} (=1/√3)", dAt(6, 6, 7), Cx{invSqrt3, 0});
    rep("SU(3) d^{888} (=-1/√3)", dAt(7, 7, 7), Cx{-invSqrt3, 0});
    rep("SU(3) d^{123} (=0)", dAt(0, 1, 6), Cx{0, 0});
  }

  // ---- generators traversed against their row -> column order: the transposed matrix ----------
  std::printf("[transposed generators — numeric vs analytic]\n");
  {
    // From Σ_a T^a_{ij} T^a_{kl} = ½(δ_{il} δ_{jk} − δ_{ij} δ_{kl}/N).
    const AdjIndex a{0}, b{1}, c{2};
    const FundIndex i{10}, j{11}, k{12}, l{13};
    // T^a_{ij} T^a_{ij} = (N−1)/2
    rep("SU(2) T^a_{ij} T^a_{ij} (=1/2)", sun_value(sun2.T(a, i, j) * sun2.T(a, i, j)), Cx{0.5, 0});
    rep("SU(3) T^a_{ij} T^a_{ij} (=1)", sun_value(sun3.T(a, i, j) * sun3.T(a, i, j)), Cx{1, 0});
    rep("SU(5) T^a_{ij} T^a_{ij} (=2)", sun_value(sun5.T(a, i, j) * sun5.T(a, i, j)), Cx{2, 0});
    // the order of the factors and of a delta's labels does not matter
    rep("SU(3) T^a_{ij} δ_{kj} T^a_{ik} (=1)", sun_value(sun3.T(a, i, j) * sun3.delta(k, j) * sun3.T(a, i, k)), Cx{1, 0});
    // all three reversed is tr(T^a T^c T^b)
    rep("SU(3) f T T T reversed (=-6 i)",
        sun_value(sun3.f(a, b, c) * sun3.T(a, j, i) * sun3.T(b, k, j) * sun3.T(c, i, k)), Cx{0, -6});
    // T^a_{ij} T^b_{jk} T^a_{lk} T^b_{li} = ½ T^b_{ji} T^b_{ji} − T^b_{ik} T^b_{ki}/(2N)
    //   = (N−1)/4 − (N²−1)/(4N) = −(N−1)/(4N)
    rep("SU(3) T T Tᵀ T (=-1/6)",
        sun_value(sun3.T(a, i, j) * sun3.T(b, j, k) * sun3.T(a, l, k) * sun3.T(b, l, i)), Cx{-1.0 / 6.0, 0});
    // with a dressed line: T^a_{ij} D_{jk} T^a_{ik} = ½(1 − 1/N) Σ D; D = (1,2,3) -> 2
    rep("SU(3) T D Tᵀ (D=1,2,3, =2)",
        evalPoly(sun_value_dressed(sun3.T(a, i, j) * sun3.diag(j, k, {0, 1, 2}) * sun3.T(a, i, k)),
                 [](int d) { return d + 1.0; }),
        Cx{2, 0});
  }

  // ---- ε_{i1…iN} --------------------------------------------------------------------------------
  std::printf("[fundamental Levi-Civita — numeric vs analytic]\n");
  {
    const AdjIndex a{0};
    const FundIndex i{10}, j{11}, k{12}, l{13}, m{14};
    SUN sun4(4);
    rep("SU(2) ε.ε (=2)", sun_value(sun2.eps({i, j}) * sun2.eps({i, j})), Cx{2, 0});
    rep("SU(3) ε.ε (=6)", sun_value(sun3.eps({i, j, k}) * sun3.eps({i, j, k})), Cx{6, 0});
    rep("SU(4) ε.ε (=24)", sun_value(sun4.eps({i, j, k, l}) * sun4.eps({i, j, k, l})), Cx{24, 0});
    rep("SU(3) ε_{ijk} ε_{kji} (=-6)", sun_value(sun3.eps({i, j, k}) * sun3.eps({k, j, i})), Cx{-6, 0});
    // T^a_{ii} T^a_{jj} − T^a_{ij} T^a_{ji} = −4
    rep("SU(3) ε_{ijk} ε_{lmk} T^a_{il} T^a_{jm} (=-4)",
        sun_value(sun3.eps({i, j, k}) * sun3.eps({l, m, k}) * sun3.T(a, i, l) * sun3.T(a, j, m)), Cx{-4, 0});
    // pseudo-reality of SU(2): (ε T^a ε)_{il} = T^a_{li}
    rep("SU(2) ε T ε T (=3/2)",
        sun_value(sun2.eps({i, j}) * sun2.T(a, j, k) * sun2.eps({k, l}) * sun2.T(a, i, l)), Cx{1.5, 0});
    rep("SU(3) ε_{iij} ε_{jkk} (=0)", sun_value(sun3.eps({i, i, j}) * sun3.eps({j, k, k})), Cx{0, 0});
    // an odd number of them
    rep("SU(2) ε_{ii} (=0)", sun_value({sun2.eps({i, i})}), Cx{0, 0});
    rep("SU(2) ε_{ij} T^a_{ij} T^a_{kk} (=0)",
        sun_value(sun2.eps({i, j}) * sun2.T(a, i, j) * sun2.T(a, k, k)), Cx{0, 0});
    // a determinant: ε_{ijk} ε_{lmk} D_{il} D'_{jm} with both D = diag(1,2,3): 2·(2 + 3 + 6)
    rep("SU(3) ε ε D D (D=1,2,3, =22)",
        evalPoly(sun_value_dressed(sun3.eps({i, j, k}) * sun3.eps({l, m, k}) * sun3.diag(i, l, {0, 1, 2}) *
                                   sun3.diag(j, m, {0, 1, 2})),
                 [](int d) { return d + 1.0; }),
        Cx{22, 0});
  }

  // ---- indices fixed to one component ------------------------------------------------------------
  std::printf("[fixed components — numeric vs analytic]\n");
  {
    const AdjIndex a{0};
    // T^a_{pq} T^a_{rs} with numbers p, q, r, s
    auto TT = [&](int p, int q, int r, int s) {
      const FundIndex i{10}, j{11}, k{12}, l{13};
      return sun_value(sun3.T(a, i, j) * sun3.T(a, k, l) * sun3.fixed(i, p) * sun3.fixed(j, q) * sun3.fixed(k, r) *
                       sun3.fixed(l, s));
    };
    rep("SU(3) T^a_{12} T^a_{21} (=1/2)", TT(0, 1, 1, 0), Cx{0.5, 0});
    rep("SU(3) T^a_{12} T^a_{12} (=0)", TT(0, 1, 0, 1), Cx{0, 0});
    rep("SU(3) T^a_{11} T^a_{11} (=1/3)", TT(0, 0, 0, 0), Cx{1.0 / 3.0, 0});
    rep("SU(3) T^a_{11} T^a_{22} (=-1/6)", TT(0, 0, 1, 1), Cx{-1.0 / 6.0, 0});
    rep("SU(3) T^a_{12} T^a_{31} (=0)", TT(0, 1, 2, 0), Cx{0, 0});
    const FundIndex i{10}, j{11}, k{12};
    rep("δ_{11} (=1)", sun_value(sun3.delta(i, j) * sun3.fixed(i, 0) * sun3.fixed(j, 0)), Cx{1, 0});
    rep("δ_{12} (=0)", sun_value(sun3.delta(i, j) * sun3.fixed(i, 0) * sun3.fixed(j, 1)), Cx{0, 0});
    // T^a_{1i} D_{ij} T^a_{j1} = ½ Σ D − D_1/6; D = (1,2,3) -> 17/6
    rep("SU(3) (T D T)_{11} (D=1,2,3, =17/6)",
        evalPoly(sun_value_dressed(sun3.T(a, k, i) * sun3.diag(i, j, {0, 1, 2}) * sun3.T(a, j, FundIndex{13}) *
                                   sun3.fixed(k, 0) * sun3.fixed(FundIndex{13}, 0)),
                 [](int d) { return d + 1.0; }),
        Cx{17.0 / 6.0, 0});
    auto eps3 = [&](int p, int q, int r) {
      return sun_value(sun3.eps({i, j, k}) * sun3.fixed(i, p) * sun3.fixed(j, q) * sun3.fixed(k, r));
    };
    rep("ε_{123} (=1)", eps3(0, 1, 2), Cx{1, 0});
    rep("ε_{213} (=-1)", eps3(1, 0, 2), Cx{-1, 0});
    rep("ε_{112} (=0)", eps3(0, 0, 1), Cx{0, 0});
    // the other group is not affected
    rep("SU(3) ε_{123} x SU(2) f.f (=6)",
        sun_value(sun3.eps({i, j, k}) * sun3.fixed(i, 0) * sun3.fixed(j, 1) * sun3.fixed(k, 2) *
                  sun2.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}) * sun2.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2})),
        Cx{6, 0});
  }

  // ---- backward compat: cf/cdelta (g defaulted to 3) ------
  std::printf("[backward-compat — committed adjoint nets via sun3.f()/sun3.deltaAdj()]\n");
  {
    // The 5 nonzero SU(3) colour nets emitted by gen_qcd_za_inv.cpp:60. These must keep their
    // values across the refactor (byte-identical kernel regeneration is the companion gate).
    const SUNNet za[5] = {
        {sun3.delta(AdjIndex{0}, AdjIndex{1}), sun3.delta(AdjIndex{2}, AdjIndex{3}), sun3.delta(AdjIndex{4}, AdjIndex{5}), sun3.delta(AdjIndex{6}, AdjIndex{3}), sun3.delta(AdjIndex{6}, AdjIndex{7}), sun3.f(AdjIndex{0}, AdjIndex{5}, AdjIndex{2}), sun3.f(AdjIndex{1}, AdjIndex{7}, AdjIndex{4})},
        {sun3.delta(AdjIndex{0}, AdjIndex{1}), sun3.delta(AdjIndex{2}, AdjIndex{3}), sun3.delta(AdjIndex{4}, AdjIndex{3}), sun3.delta(AdjIndex{4}, AdjIndex{5}), sun3.f(AdjIndex{6}, AdjIndex{1}, AdjIndex{0}), sun3.f(AdjIndex{6}, AdjIndex{5}, AdjIndex{2})},
        {sun3.delta(AdjIndex{0}, AdjIndex{1}), sun3.delta(AdjIndex{2}, AdjIndex{3}), sun3.delta(AdjIndex{4}, AdjIndex{3}), sun3.delta(AdjIndex{4}, AdjIndex{5}), sun3.f(AdjIndex{6}, AdjIndex{0}, AdjIndex{2}), sun3.f(AdjIndex{6}, AdjIndex{1}, AdjIndex{5})},
        {sun3.delta(AdjIndex{0}, AdjIndex{1}), sun3.delta(AdjIndex{2}, AdjIndex{3}), sun3.delta(AdjIndex{4}, AdjIndex{3}), sun3.delta(AdjIndex{4}, AdjIndex{5}), sun3.f(AdjIndex{6}, AdjIndex{0}, AdjIndex{5}), sun3.f(AdjIndex{6}, AdjIndex{1}, AdjIndex{2})},
        {sun3.delta(AdjIndex{0}, AdjIndex{1}), sun3.delta(AdjIndex{2}, AdjIndex{3}), sun3.delta(AdjIndex{4}, AdjIndex{5}), sun3.delta(AdjIndex{6}, AdjIndex{7}), sun3.delta(AdjIndex{7}, AdjIndex{2}), sun3.f(AdjIndex{0}, AdjIndex{3}, AdjIndex{4}), sun3.f(AdjIndex{1}, AdjIndex{5}, AdjIndex{6})}};
    const double want[5] = {-24, 0, 24, 24, -24}; // SU(3) ZA colour factors (the refactor must preserve these)
    for (int i = 0; i < 5; ++i)
      rep("ZA colnet", Cx{sun_value(za[i]).re, 0}, Cx{want[i], 0});
  }

  // ---- group-diagonal dressings: the fold returns a SUNPoly Σ_a c_a D_a, not a single number ----
  std::printf("[group-diagonal dressings — sun_value_dressed -> SUNPoly]\n");
  {
    // A diag factor carries componentDressing: component v -> a dressing-id (-1 = drop). Here every component
    // gets its own id (0..dim-1), so a leaf id names its component; D maps an id -> real value.
    auto arr = [](int dim) { std::vector<int> v(dim); for (int i = 0; i < dim; ++i) v[i] = i; return v; };
    // evaluate a SUNPoly at a dressing-id assignment D(id) -> real value.

    // (a) all D_a == 1 reproduces the undressed delta — the δ-reduction invariant (fund + adj).
    {
      SUNPoly fp = sun_value_dressed({sun3.diag(FundIndex{10}, FundIndex{11}, arr(3)), sun3.delta(FundIndex{11}, FundIndex{10})});
      rep("SU(3) diagFund loop, all D=1 (=3)", evalPoly(fp, ones), Cx{3, 0});
      SUNPoly ap = sun_value_dressed({sun3.diag(AdjIndex{0}, AdjIndex{1}, arr(8)), sun3.delta(AdjIndex{1}, AdjIndex{0})});
      rep("SU(3) diagAdj loop, all D=1 (=8)", evalPoly(ap, ones), Cx{8, 0});
    }

    // (b) fundamental δ-loop with a diagonal dressing == Σ_i D_i (weighted trace).
    {
      SUNPoly p = sun_value_dressed({sun3.diag(FundIndex{10}, FundIndex{11}, arr(3)), sun3.delta(FundIndex{11}, FundIndex{10})});
      // id i -> i+1  ->  1+2+3 = 6
      rep("SU(3) Σ_i D_i  (D_i=i+1, =6)", evalPoly(p, [](int i) { return i + 1.0; }), Cx{6, 0});
      // a closed loop of 4 diagonal dressings on ONE flavour line (the in-group u/d structure), all
      // four sharing the same per-component ids: Σ_i D_i^4 — here SU(2), D = {2,5} -> 2^4+5^4 = 641.
      SUNPoly q = sun_value_dressed({sun2.diag(FundIndex{10}, FundIndex{11}, arr(2)), sun2.diag(FundIndex{11}, FundIndex{12}, arr(2)),
                                     sun2.diag(FundIndex{12}, FundIndex{13}, arr(2)), sun2.diag(FundIndex{13}, FundIndex{10}, arr(2))});
      auto d2 = [](int i) { return i == 0 ? 2.0 : 5.0; };
      rep("SU(2) Σ_i Π_k D_i  (=641)", evalPoly(q, d2), Cx{641, 0});
      rep("  same, all D=1 (=2=Nf)", evalPoly(q, ones), Cx{2, 0});
    }

    // (c) adjoint: Σ_c Z_c f^{acd}f^{bcd}δ^{ab}|diag.  Undressed = N(N²−1)=24; per-component c_a = N = 3.
    {
      SUNPoly p = sun_value_dressed({sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.f(AdjIndex{3}, AdjIndex{1}, AdjIndex{2}), sun3.diag(AdjIndex{0}, AdjIndex{3}, arr(8))});
      rep("SU(3) Σ_a Z_a f f, all Z=1 (=24)", evalPoly(p, ones), Cx{24, 0});
      // id a -> a+1 -> 3 * Σ_{a=0}^{7}(a+1) = 3*36 = 108
      rep("SU(3) Σ_a Z_a f f  (Z_a=a+1, =108)", evalPoly(p, [](int a) { return a + 1.0; }), Cx{108, 0});
      bool allN = !p.empty();
      for (const auto &t : p) allN = allN && approx(t.coeff, Cx{3, 0});
      std::printf("  %s: %-40s\n", allN ? "ok  " : "FAIL", "each per-colour coeff == N (=3)");
      if (!allN) ++fail;
    }

    // (d) two groups still factorise: SU(3) f.f (24) × SU(2) diagFund loop (Σ_i D_i).
    {
      SUNPoly p = sun_value_dressed({sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}),
                                     sun2.diag(FundIndex{50}, FundIndex{51}, arr(2)), sun2.delta(FundIndex{51}, FundIndex{50})});
      rep("SU(3)ff × SU(2)diag, all D=1 (=48)", evalPoly(p, ones), Cx{48, 0});
      rep("  D_i=i+1: 24*(1+2)=72", evalPoly(p, [](int i) { return i + 1.0; }), Cx{72, 0});
    }

    // (c2) d^{acd} d^{bcd} = (N^2-4)/N δ^{ab}: every adjoint component carries the same 5/3 (SU(3)), so
    //      the dressed fold is (5/3) Σ_a Z_a. Exercises the d table on the dressed path.
    {
      SUNPoly p = sun_value_dressed({sun3.d(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.d(AdjIndex{3}, AdjIndex{1}, AdjIndex{2}), sun3.diag(AdjIndex{0}, AdjIndex{3}, arr(8))});
      rep("SU(3) Σ_a Z_a d d, all Z=1 (=40/3)", evalPoly(p, ones), Cx{40.0 / 3.0, 0});
      rep("SU(3) Σ_a Z_a d d  (Z_a=a+1, =60)", evalPoly(p, [](int a) { return a + 1.0; }), Cx{60, 0});
    }

    // (e2) DROP: a component with componentDressing = -1 contributes nothing. Fund SU(3) loop dressing only
    //      components 0 and 2 (id -1 on component 1) folds to D_0 + D_2, not D_0+D_1+D_2.
    {
      SUNPoly p = sun_value_dressed({sun3.diag(FundIndex{10}, FundIndex{11}, {0, -1, 2}), sun3.delta(FundIndex{11}, FundIndex{10})});
      rep("SU(3) diagFund drop comp 1 (D_i=i+1, =4)", evalPoly(p, [](int i) { return i + 1.0; }), Cx{4, 0});
    }

    // (e) undressed nets routed through sun_value_dressed are a single term == sun_value.
    {
      SUNNet n = {sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2}), sun3.f(AdjIndex{0}, AdjIndex{1}, AdjIndex{2})};
      SUNPoly p = sun_value_dressed(n);
      const bool single = (p.size() == 1 && p[0].dress.empty());
      rep("undressed via sun_value_dressed (=24)", single ? p[0].coeff : Cx{-1, 0}, sun_value(n));
    }

    // ---- diagFund ON A GENERATOR LINE (the colour-background / quark-propagator case) ----------
    // A colour-diagonal quark propagator always sits BETWEEN two T^a vertices, so its δ lands on a
    // generator cycle. loop_poly_dressed expands the trace over that index's components instead of
    // matrix-multiplying through it. Both closed forms below follow from the Fierz identity
    //     Σ_a (T^a)_{AB}(T^a)_{BA} = ½(1 − δ_AB/N)      (no sum on A,B).
    {
      // (f) self-energy topology  tr(T^a D T^a) = C_F · Σ_B D_B.  SU(3): C_F = 4/3.
      SUNNet se = {sun3.delta(AdjIndex{0}, AdjIndex{1}), sun3.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}), sun3.diag(FundIndex{11}, FundIndex{12}, arr(3)), sun3.T(AdjIndex{1}, FundIndex{12}, FundIndex{10})};
      SUNPoly p = sun_value_dressed(se);
      // all D=1 must collapse back to the undressed tr(T^a T^a) = C_F N = 4 — the invariant that
      // makes a zero background reproduce the colour-blind flow exactly.
      rep("SU(3) tr(T^a D T^a), all D=1 (=4)", evalPoly(p, ones), Cx{4, 0});
      // D=(1,2,3): C_F · 6 = 8
      rep("SU(3) tr(T^a D T^a)  (D=1,2,3, =8)", evalPoly(p, [](int i) { return i + 1.0; }), Cx{8, 0});

      // (g) TWO dressed propagators on one fermion loop:
      //     tr(T^a D T^a D) = ½[ (Σ D)² − (1/N)·Σ D² ].
      // The second term is a genuine same-colour correlation — it is exactly what an independent
      // per-propagator average would drop, and why the gluon-polarisation quark loop needs the
      // resolved trace rather than a colour average.
      SUNNet lp = {sun3.delta(AdjIndex{0}, AdjIndex{1}), sun3.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}), sun3.diag(FundIndex{11}, FundIndex{12}, arr(3)),
                   sun3.T(AdjIndex{1}, FundIndex{12}, FundIndex{13}), sun3.diag(FundIndex{13}, FundIndex{10}, arr(3))};
      SUNPoly q = sun_value_dressed(lp);
      rep("SU(3) tr(T^a D T^a D), all D=1 (=4)", evalPoly(q, ones), Cx{4, 0});
      // D=(1,2,3): ½[36 − 14/3] = 47/3
      rep("SU(3) tr(T^a D T^a D) (D=1,2,3, =47/3)", evalPoly(q, [](int i) { return i + 1.0; }),
          Cx{47.0 / 3.0, 0});

      // (g2) COMPONENT-SENSITIVE check. Everything above sums symmetrically over components, so it
      // passes even if the per-component values are PERMUTED — tr(T^a T^a) = 1/2 for every a. This
      // one reads the generator diagonal directly: tr(T^a D) with D = diag(1,2,3).
      // NumTracer builds GENERALIZED Gell-Mann generators with the diagonal (Cartan) ones LAST, so
      // 0-based gen[6] is the standard Gell-Mann T^3 = diag(1/2,-1/2,0)  -> tr(T^3 D) = -1/2
      // and    gen[7] is             Gell-Mann T^8 = diag(1,1,-2)/(2√3) -> tr(T^8 D) = -√3/2.
      // gen[0..5] are off-diagonal and give 0 against any diagonal D. Adjoint component specs
      // (ntSUNDiagAdj, e.g. gen_gluon_condensate's λ3 -> 7, λ8 -> 8) rely on exactly this ordering,
      // so pin it down here.
      {
        auto keepId = [](int c, int id) { std::vector<int> v(8, -1); v[c] = id; return v; };
        auto D = [](int id) { return id == 9 ? 1.0 : id + 1.0; }; // id 9 = the unit (pin) dressing
        auto trAD = [&](int comp) {
          return evalPoly(sun_value_dressed({sun3.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}), sun3.diag(FundIndex{11}, FundIndex{10}, arr(3)),
                                             sun3.diag(AdjIndex{0}, AdjIndex{0}, keepId(comp, 9))}), D);
        };
        for (int c = 0; c < 6; ++c) rep("off-diagonal gen vs diagonal D (=0)", trAD(c), Cx{0, 0});
        rep("gen[6] is Gell-Mann T^3: tr(T^3 D)", trAD(6), Cx{-0.5, 0});
        rep("gen[7] is Gell-Mann T^8: tr(T^8 D)", trAD(7), Cx{-0.8660254037844386, 0});
      }

      // (h) a diagFund that KEEPS ONE component is a colour projector P_c on the quark line.
      //     tr(T^a P_c T^a) = Σ_A ½(1 − δ_Ac/N) = ½(N − 1/N) = C_F, for every choice of c.
      for (int c = 0; c < 3; ++c) {
        std::vector<int> keep(3, -1);
        keep[c] = 0; // component c carries dressing id 0, the others are dropped
        SUNPoly pc = sun_value_dressed({sun3.delta(AdjIndex{0}, AdjIndex{1}), sun3.T(AdjIndex{0}, FundIndex{10}, FundIndex{11}),
                                        sun3.diag(FundIndex{11}, FundIndex{12}, keep), sun3.T(AdjIndex{1}, FundIndex{12}, FundIndex{10})});
        rep("SU(3) tr(T^a P_c T^a) = C_F (=4/3)", evalPoly(pc, ones), Cx{4.0 / 3.0, 0});
      }
    }
  }

  std::printf("\n%s (%d failure%s)\n", fail ? "TESTS FAILED" : "ALL TESTS PASSED", fail, fail == 1 ? "" : "s");
  return fail ? 1 : 0;
}
