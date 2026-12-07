// FIXED (integer) fundamental indices through FromFunKit (kernels by gen/gen_pinned_fund.wls, FORM
// oracles by gen/gen_pinned_fund_form.wls; the flows are in gen/pinned_fund_setup.m).
//
// A colour-diagonal, colour-dependent quark propagator written as FunKit's split bases write it,
//   Σ_c deltaFundCol[A1, c] deltaFundCol[c, A2] ((-i) q-slash G_c + M_c),
// must be read as one block per colour. Read as contraction labels, every colour line would carry
// the SUM of the blocks (the one-line quark flow Nc x too large). Checks:
//   (1) colour, FunKit blocks vs the same propagator regrouped by hand into ntSUNDiagFund: two
//       different inputs to NumTracer, pointwise;
//   (2) colour, FunKit blocks vs the FORM oracle of the same FunKit expression, pointwise and
//       cos1-integrated;
//   (3) the phi flow depends on the colours separately, not only through their average;
//   (4) flavour: the u/d split of flow_flavour_split as integer flavour blocks, in the engine
//       (deltaFlavFundGen) and the blind (deltaFundFlav) spelling, vs that flow's kernel.
#include "Flavour_split_num_kernel.hh"       // separate per-flavour diagrams (gen/)
#include "Pinned_flavour_blind_num_kernel.hh" // (gen/)
#include "Pinned_flavour_num_kernel.hh"       // (gen/)
#include "Pinned_phi_form_kernel.hh"          // FORM oracle (refshim/)
#include "Pinned_quark_form_kernel.hh"        // FORM oracle (refshim/)
// The kernels below carry a real-projection verdict. tests/gen/numtrace_verdict.hh holds only the
// flow generated last, so set the verdicts their probes returned (2 = Pure, 1 = RePart) here,
// before the kernel headers include the verdict header.
#include "numtrace_verdict.hh"
#undef NT_PINNED_PHI_DIAG_NUM_VERDICT
#define NT_PINNED_PHI_DIAG_NUM_VERDICT 1
#undef NT_PINNED_QUARK_NUM_VERDICT
#define NT_PINNED_QUARK_NUM_VERDICT 2
#undef NT_PINNED_QUARK_DIAG_NUM_VERDICT
#define NT_PINNED_QUARK_DIAG_NUM_VERDICT 2
#include "Pinned_phi_diag_num_kernel.hh"
#include "Pinned_phi_num_kernel.hh"
#include "Pinned_quark_diag_num_kernel.hh"
#include "Pinned_quark_num_kernel.hh"
#include "shim.hpp"

#include <cmath>
#include <cstdio>
#include <random>

namespace {
// per-colour slash and mass dressings, markedly different between the colours
double g1(double x) { return 1.0 / (1.0 + 0.2 * x) + 0.85; }
double g2(double x) { return 1.0 / (1.0 + 0.7 * x) + 0.30; }
double g3(double x) { return 0.6 + 0.3 * std::cos(0.5 * x); }
double gAvg(double x) { return (g1(x) + g2(x) + g3(x)) / 3.0; }
double m0(double x) { return 0.3 / (1.0 + 0.1 * x) + 0.05; }
double m1(double x) { return 0.5 / (1.0 + 0.3 * x) + 0.10; }
double m2(double x) { return 0.2 + 0.1 * std::sin(0.4 * x); }
double m3(double x) { return 0.8 / (1.0 + 0.05 * x * x); }
double gp(double x) { return 1.0 / (1.0 + 0.5 * x * x) + 0.2; }
double rdq(double x) { return 0.5 + 0.1 * std::sin(0.3 * x); }
double rdp(double x) { return -0.2 / (1.0 + x * x); }
// the u/d dressings of compare_flavour_split.cpp
double gu(double x) { return 1.0 / (1.0 + 0.2 * x) + 0.85; }
double gd(double x) { return 1.0 / (1.0 + 0.6 * x) + 0.40; }
double guDot(double x) { return 0.50 + 0.10 * std::sin(0.3 * x); }
double gdDot(double x) { return 0.70 + 0.20 * std::cos(0.25 * x); }

double rel(double a, double b) { return std::fabs(a - b) / (1e-300 + std::fabs(b)); }

// cos1-integrated value at fixed (l1, p) (trapezoidal, 81 nodes)
template <class K> double ang(K k, double l1, double p)
{
  const int M = 81;
  const double h = 2.0 / (M - 1);
  double s = 0;
  for (int i = 0; i < M; ++i) s += ((i == 0 || i == M - 1) ? 0.5 : 1.0) * k(l1, -1.0 + i * h, p);
  return s * h;
}
} // namespace

int main()
{
  using namespace DiFfRG;
  const Fn G1{&g1}, G2{&g2}, G3{&g3}, GA{&gAvg}, M{&m0}, M1{&m1}, M2{&m2}, M3{&m3}, Gp{&gp}, RdQ{&rdq},
      RdP{&rdp};
  const Fn Gu{&gu}, Gd{&gd}, GuDot{&guDot}, GdDot{&gdDot};

  auto phiNum = [&](double l1, double c, double p) {
    return static_cast<double>(Pinned_phi_num_kernel::kernel(l1, c, p, G1, G2, G3, M, RdQ));
  };
  auto phiDiag = [&](double l1, double c, double p) {
    return static_cast<double>(Pinned_phi_diag_num_kernel::kernel(l1, c, p, G1, G2, G3, M, RdQ));
  };
  auto phiForm = [&](double l1, double c, double p) {
    return static_cast<double>(Pinned_phi_form_kernel<ShimRegulator>::kernel(l1, c, p, G1, G2, G3, M, RdQ));
  };
  auto phiAvg = [&](double l1, double c, double p) {
    return static_cast<double>(Pinned_phi_num_kernel::kernel(l1, c, p, GA, GA, GA, M, RdQ));
  };
  auto quarkNum = [&](double l1, double c, double p) {
    return static_cast<double>(Pinned_quark_num_kernel::kernel(l1, c, p, G1, G2, G3, M1, M2, M3, Gp, RdP));
  };
  auto quarkDiag = [&](double l1, double c, double p) {
    return static_cast<double>(Pinned_quark_diag_num_kernel::kernel(l1, c, p, G1, G2, G3, M1, M2, M3, Gp, RdP));
  };
  auto quarkForm = [&](double l1, double c, double p) {
    return static_cast<double>(
        Pinned_quark_form_kernel<ShimRegulator>::kernel(l1, c, p, G1, G2, G3, M1, M2, M3, Gp, RdP));
  };

  std::mt19937_64 rng(4711);
  std::uniform_real_distribution<double> U(0.05, 3.0), Uc(-0.999, 0.999);
  double phiDiagErr = 0, phiFormErr = 0, phiAvgDiff = 0, quarkDiagErr = 0, quarkFormErr = 0;
  double flavErr = 0, flavBlindErr = 0, maxPhi = 0, maxQuark = 0;
  const int N = 100000;
  for (int i = 0; i < N; ++i) {
    const double l1 = U(rng), c = Uc(rng), p = U(rng);
    const double phi = phiNum(l1, c, p), quark = quarkNum(l1, c, p);
    maxPhi = std::max(maxPhi, std::fabs(phi));
    maxQuark = std::max(maxQuark, std::fabs(quark));
    phiDiagErr = std::max(phiDiagErr, rel(phi, phiDiag(l1, c, p)));
    phiFormErr = std::max(phiFormErr, rel(phi, phiForm(l1, c, p)));
    phiAvgDiff = std::max(phiAvgDiff, rel(phi, phiAvg(l1, c, p)));
    quarkDiagErr = std::max(quarkDiagErr, rel(quark, quarkDiag(l1, c, p)));
    quarkFormErr = std::max(quarkFormErr, rel(quark, quarkForm(l1, c, p)));
    const double split = static_cast<double>(Flavour_split_num_kernel::kernel(l1, c, p, Gu, Gd, GuDot, GdDot));
    flavErr = std::max(
        flavErr, rel(static_cast<double>(Pinned_flavour_num_kernel::kernel(l1, c, p, Gu, Gd, GuDot, GdDot)), split));
    flavBlindErr = std::max(
        flavBlindErr,
        rel(static_cast<double>(Pinned_flavour_blind_num_kernel::kernel(l1, c, p, Gu, Gd, GuDot, GdDot)), split));
  }
  double phiFormInt = 0, quarkFormInt = 0;
  for (double l1 : {0.6, 1.3, 2.4})
    for (double p : {0.5, 1.4, 2.7}) {
      phiFormInt = std::max(phiFormInt, rel(ang(phiNum, l1, p), ang(phiForm, l1, p)));
      quarkFormInt = std::max(quarkFormInt, rel(ang(quarkNum, l1, p), ang(quarkForm, l1, p)));
    }

  std::printf("[integer colour blocks -> per-colour projectors]\n");
  std::printf("  (1) phi:   FunKit blocks vs hand ntSUNDiagFund     max rel = %.3e\n", phiDiagErr);
  std::printf("      quark: FunKit blocks vs hand ntSUNDiagFund     max rel = %.3e\n", quarkDiagErr);
  std::printf("  (2) phi:   vs FORM oracle   pointwise = %.3e   cos1-integrated = %.3e\n", phiFormErr, phiFormInt);
  std::printf("      quark: vs FORM oracle   pointwise = %.3e   cos1-integrated = %.3e\n", quarkFormErr, quarkFormInt);
  std::printf("  (3) phi:   distinct colours vs colour-averaged dressing   max rel diff = %.3e\n", phiAvgDiff);
  std::printf("  (4) flavour blocks vs flow_flavour_split   engine = %.3e   blind = %.3e\n", flavErr, flavBlindErr);
  std::printf("  max |phi| = %.3e   max |quark| = %.3e\n", maxPhi, maxQuark);

  // the phi pair is algebraically equal but reaches NumTrace in different shapes (distributed vs eager sum), so
  // only round-off agreement is expected there
  const bool ok = phiDiagErr < 1e-10 && quarkDiagErr < 1e-12 && phiFormErr < 1e-10 && quarkFormErr < 1e-10 &&
                  phiFormInt < 1e-10 && quarkFormInt < 1e-10 && phiAvgDiff > 1e-2 && flavErr < 1e-10 &&
                  flavBlindErr < 1e-10 && maxPhi > 1e-6 && maxQuark > 1e-6;
  std::printf("\n%s\n", ok ? "ALL TESTS PASSED" : "TESTS FAILED");
  return ok ? 0 : 1;
}
