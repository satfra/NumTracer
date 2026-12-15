/// @file test_coeff_merge.cpp
/// @brief Tests for @ref numtracer::merge_near_coeffs (codegen/lower_poly.hpp): coefficients of one lowering
///        that are equal up to noise get one value, 1 up to noise becomes 1, distinct values and signs survive,
///        no coefficient moves more than @ref numtracer::kCoeffMergeMaxShift, the result does not depend on the
///        order of the monomials, and the Horner lowering then shares what the noise kept apart.

#include "numtracer/codegen/interpret.hpp"
#include "numtracer/codegen/lower_poly.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

using namespace numtracer;
using namespace numtracer::network::rdetail;

namespace
{
  int failures = 0;

  void expect(bool ok, const std::string &what)
  {
    if (!ok) {
      std::printf("FAIL: %s\n", what.c_str());
      ++failures;
    }
  }

  /// One monomial `c * f[id]` per coefficient (distinct ids, so the list is a valid monomial set).
  std::vector<LMono> monos(const std::vector<double> &c)
  {
    std::vector<LMono> ms;
    for (std::size_t k = 0; k < c.size(); ++k)
      ms.push_back({c[k], {{static_cast<int>(k), 1}}});
    return ms;
  }

  std::vector<double> coeffs(const std::vector<LMono> &ms)
  {
    std::vector<double> c;
    for (const LMono &m : ms)
      c.push_back(m.c);
    return c;
  }

  /// Merge @p c (as real coefficients, no imaginary list) and return the result in input order.
  std::vector<double> merged(const std::vector<double> &c)
  {
    std::vector<LMono> re = monos(c), im;
    merge_near_coeffs(re, im);
    return coeffs(re);
  }

  /// Ops of the normalised Horner lowering of @p ms, and its value at @p f.
  std::pair<std::size_t, double> lower(const std::vector<LMono> &ms, const double *f)
  {
    RBuilder b;
    const int root = scale_into(b, horner(b, ms, true));
    return {b.ins.size(), interpret(b.ins, root, f)};
  }
} // namespace

int main()
{
  { // noise copies get the shortest decimal among them; signs and distinct values survive
    const auto c = merged({0.1, -0.099999999999999992, 1.0000001, 70.148057706539007, -70.148057706540001});
    expect(c[0] == 0.1 && c[1] == -0.1, "0.1 and a noise copy of -0.1 become +-0.1");
    expect(c[2] == 1.0000001, "a value 1e-7 from 1 is not merged with 1");
    expect(c[3] == -c[4], "a snap-grid split of 81*sqrt(3)/2 is merged");
  }
  { // 1 up to noise is exactly 1, and an exact 1 stays exact
    const auto c = merged({0.99999999999999989, -1.0000000000000002, 1.0});
    expect(c == std::vector<double>{1.0, -1.0, 1.0}, "coefficients equal to +-1 up to noise become +-1");
  }
  { // the imaginary list takes part
    std::vector<LMono> re = monos({2.5000000000000004}), im = monos({-2.5});
    merge_near_coeffs(re, im);
    expect(re[0].c == 2.5 && im[0].c == -2.5, "real and imaginary coefficients are merged together");
  }
  { // a chain of links wider than one value allows is split; nothing moves more than the cap
    std::vector<double> chain;
    for (int k = 0; k < 6; ++k)
      chain.push_back(3.0 * (1 + 0.9e-13 * k));
    const auto c = merged(chain);
    std::vector<double> distinct = c;
    std::sort(distinct.begin(), distinct.end());
    distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
    bool bounded = true;
    for (std::size_t k = 0; k < c.size(); ++k)
      bounded = bounded && std::fabs(c[k] - chain[k]) <= kCoeffMergeMaxShift * chain[k] * (1 + 1e-3);
    expect(distinct.size() >= 2, "a chain wider than twice the cap is split");
    expect(bounded, "no coefficient of a split chain moves more than the cap");
  }
  { // random noisy copies: bounded shift, close pairs merged, independent of the order
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> mant(1.0, 10.0), noise(-2e-14, 2e-14);
    std::vector<double> exact, c;
    for (int k = 0; k < 40; ++k)
      exact.push_back(mant(rng) * std::pow(10.0, k % 7 - 3) * (k % 2 ? -1 : 1));
    for (int k = 0; k < 400; ++k)
      c.push_back(exact[rng() % exact.size()] * (1 + noise(rng)));
    const auto m = merged(c);
    std::vector<std::size_t> perm(c.size());
    for (std::size_t k = 0; k < perm.size(); ++k)
      perm[k] = k;
    std::shuffle(perm.begin(), perm.end(), rng);
    std::vector<double> shuffled;
    for (std::size_t k : perm)
      shuffled.push_back(c[k]);
    const auto ms = merged(shuffled);
    bool orderFree = true, bounded = true;
    for (std::size_t k = 0; k < perm.size(); ++k)
      orderFree = orderFree && ms[k] == m[perm[k]];
    for (std::size_t k = 0; k < c.size(); ++k)
      bounded = bounded && std::fabs(m[k] - c[k]) <= kCoeffMergeMaxShift * std::fabs(c[k]) * (1 + 1e-3);
    std::vector<double> mags;
    for (double v : m)
      mags.push_back(std::fabs(v));
    std::sort(mags.begin(), mags.end());
    bool apart = true;
    for (std::size_t k = 0; k + 1 < mags.size(); ++k)
      apart = apart && (mags[k + 1] == mags[k] || mags[k + 1] - mags[k] > 2 * kCoeffMergeMaxShift * mags[k]);
    expect(orderFree, "the merge does not depend on the order of the monomials");
    expect(bounded, "every coefficient moves by at most kCoeffMergeMaxShift");
    expect(apart, "no two distinct magnitudes are left within the link tolerance");
  }
  { // y (a x + b w) + z (a' x + b' w) with a' ~ a, b' ~ b: once merged, the two branches share one shape
    const double f[4] = {0.37, -1.9, 2.6, 1.3};          // x, w, y, z
    const double a = 0.7071067811865476, b = 2.1213203435596424;
    std::vector<LMono> ms = {{a, {{0, 1}, {2, 1}}},
                             {b, {{1, 1}, {2, 1}}},
                             {a * (1 + 1.5e-15), {{0, 1}, {3, 1}}},
                             {b * (1 - 2.5e-15), {{1, 1}, {3, 1}}}};
    const auto [opsBefore, valBefore] = lower(ms, f);
    std::vector<LMono> none;
    merge_near_coeffs(ms, none);
    const auto [opsAfter, valAfter] = lower(ms, f);
    expect(opsAfter < opsBefore, "the Horner lowering shares the branch the noise kept apart");
    expect(std::fabs(valAfter - valBefore) <= 1e-13 * (std::fabs(a) + std::fabs(b)) * 10, "the value is kept");
  }

  std::printf(failures ? "TESTS FAILED (%d)\n" : "ALL TESTS PASSED\n", failures);
  return failures ? 1 : 0;
}
