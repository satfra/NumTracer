/// @file lower.hpp
/// @brief The Horner core that lowers a set of monomials (@ref LMono) to a real straight-line
///        program through the shared CSE back-end.
///
/// A contracted diagram polynomial is a set of monomials, each a real coefficient times a product
/// of `var(envId)^exp` factors (the env id names a fundamental symbol — a scalar product, an
/// inverse propagator, a dressing call, or a raw kernel argument). Evaluating that fast is the job
/// of hash-consed value-numbering (@ref numtracer::network::rdetail::RBuilder — the CSE) plus greedy
/// multivariate Horner factoring: @ref horner emits the monomial set into an `RBuilder`, sharing
/// powers / products / factors.
///
/// It returns an @ref NVal, not a bare slot: the monomial COEFFICIENT is deliberately kept out of the
/// emitted graph and handed back to the caller, because the CSE keys constants on their raw bits and a
/// shape reached under a different coefficient would otherwise intern separately and be recomputed.
/// @ref numtracer::network::gdetail::best_into in `codegen/gen.hpp` is what materialises that scalar
/// (once per trace) and hands an ordinary slot to the numeric backend
/// (@ref numtracer::network::to_genprog), which is also what builds the @ref LMono set.
#pragma once

#include "numtracer/codegen/real_cse.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <span>
#include <utility>
#include <vector>

namespace numtracer::inline network
{

  /// @brief A monomial of the lowered polynomial: `c * prod(var(envId)^exp)`, `vp` sorted by envId.
  struct LMono {
    double c = 0;
    std::vector<std::pair<int, int>> vp; ///< (envId, exponent)
  };

  /// @brief Pick the Horner pivot: the variable occurring in the most terms, and the lowest exponent
  ///        `pivotExp` it appears with (the most we can factor out). Returns `{pivot envId, pivotExp}`.
  ///
  ///        The tally is a DENSE id-indexed count (env ids are small contiguous ints), O(Σ|vp| + V).
  ///        Ties MUST resolve to the id that first appears walking the terms in order: any other
  ///        tie-break (e.g. smallest id) changes pivots and thus the emitted kernel bytes.
  ///
  ///        With @p order (the rank of each envId) the pivot is instead the first variable in that
  ///        order that occurs in at least two terms; the most frequent one is taken if there is none.
  inline std::pair<int, int> choose_pivot(std::span<const LMono> terms, const std::vector<int> *order = nullptr)
  {
    struct Tally {
      int count = 0;
      int lowest = INT_MAX; // exponent
    };
    std::vector<Tally> tally; // indexed by envId
    std::vector<int> seen;    // envIds in first-appearance order (the tie-break)
    for (const LMono &m : terms)
      for (auto [id, e] : m.vp) {
        if (id >= (int)tally.size()) tally.resize((std::size_t)id + 1);
        Tally &t = tally[(std::size_t)id];
        if (t.count++ == 0) seen.push_back(id);
        t.lowest = std::min(t.lowest, e);
      }
    const auto count = [&](int id) { return tally[(std::size_t)id].count; };
    int pivot = -1, bestCount = -1;
    for (int id : seen)
      if (count(id) > bestCount) {
        bestCount = count(id);
        pivot = id;
      }
    if (order && bestCount > 1)
      for (int id : seen)
        if (count(id) > 1 && (*order)[(std::size_t)id] < (*order)[(std::size_t)pivot]) pivot = id;
    return {pivot, pivot < 0 ? INT_MAX : tally[(std::size_t)pivot].lowest};
  }

  /// @brief Reorder @p terms: first those containing `pivot`, with `pivot^pivotExp` divided out, then the
  ///        rest, both in their old order. Returns the number of the former. @p scratch is empty before
  ///        and after; passing it in saves an allocation per recursion level.
  inline std::size_t partition_pivot(std::span<LMono> terms, int pivot, int pivotExp, std::vector<LMono> &scratch)
  {
    std::size_t with = 0;
    for (LMono &m : terms) {
      const auto it = std::find_if(m.vp.begin(), m.vp.end(), [&](const auto &vp) { return vp.first == pivot; });
      if (it == m.vp.end()) {
        scratch.push_back(std::move(m));
        continue;
      }
      // Entries stay sorted by envId, which the emitted kernel depends on.
      if (it->second > pivotExp)
        it->second -= pivotExp;
      else
        m.vp.erase(it);
      if (&terms[with] != &m) terms[with] = std::move(m);
      ++with;
    }
    std::move(scratch.begin(), scratch.end(), terms.begin() + (std::ptrdiff_t)with);
    scratch.clear();
    return with;
  }

  /// @brief A lowered value in *normalised* form: `value == g * (s < 0 ? 1.0 : slot s)`.
  ///
  /// The point of carrying the scalar separately is that the SSA value numbering
  /// (@ref numtracer::network::rdetail::RBuilder) keys constants on their raw bits, so the SAME
  /// expression shape reached with a different coefficient interns as a different node and is
  /// recomputed. Emitting `295.6*(f31 + f29*f30)` with the constant pushed into the leaves — which is
  /// what a plain Horner does — makes `(f31 + f29*f30)` unshareable with the dozens of other places
  /// that same shape occurs under a different coefficient. Keeping the scalar out of the graph and
  /// folding it into the PARENT's ratio instead lets the shape intern once.
  ///
  /// `s < 0` means "the value is exactly the scalar `g`", which subsumes the structural zero
  /// (`g == 0`), the structural one, and any pure-constant subtree — so the all-constant base case
  /// emits no instruction at all.
  ///
  /// DANGER: `rdetail::rmul` / `rdetail::radd` read a negative slot as structural ZERO. An `NVal`
  /// with `s < 0` therefore must never be handed to them directly; go through @ref scale_into or
  /// @ref mul_shape, which is why neither the type nor a raw `.s` escapes this header.
  struct NVal {
    double g = 0; ///< the scalar.
    int s = -1;   ///< slot of the constant-free shape, or < 0 when the value is just `g`.
  };

  /// @brief Materialise an @ref NVal as an ordinary slot (structural zero stays the `-1` sentinel).
  inline int scale_into(rdetail::RBuilder &builder, NVal v)
  {
    using namespace rdetail;
    if (v.s < 0) return rconst(builder, v.g); // covers g == 0 -> -1
    if (v.g == 1.0) return v.s;
    return rmul(builder, rconst(builder, v.g), v.s); // rmul folds x1 and x(-1) itself
  }

  /// @brief Wrap an already-materialised slot as an @ref NVal, mapping the structural-zero sentinel
  ///        onto the `{0.0, -1}` form the invariant requires.
  ///
  /// Needed because `-1` means two different things on the two sides of this type: to the builder it is
  /// structural ZERO, to an `NVal` shape it is the structural ONE. `{1.0, -1}` would read back as the
  /// constant 1, so a polynomial that cancelled to nothing would emit 1.0 instead of 0.0.
  inline NVal from_slot(int s) { return s < 0 ? NVal{0.0, -1} : NVal{1.0, s}; }

  /// @brief `pivotPow * shape`, where a shape of `s < 0` is the structural one.
  inline int mul_shape(rdetail::RBuilder &builder, int pivotPow, int shape)
  {
    return shape < 0 ? pivotPow : rdetail::rmul(builder, pivotPow, shape);
  }

  /// @brief Greedy multivariate Horner of a monomial set, emitted through the real value-numbering
  ///        builder (so shared powers / products / factors are CSE'd).
  ///
  /// With @p normalise the result is returned in @ref NVal form — the coefficient is kept OUT of the
  /// emitted graph and handed to the caller, which folds it into its own ratio. With it false this
  /// reproduces the classic lowering exactly, returning `{1.0, slot}`; `best_into` costs both and keeps
  /// the smaller, because on a trace with no repeated shapes normalising buys nothing and still
  /// restructures.
  ///
  /// Common-factor extraction at the combine (`A*X + A*Y*Z -> A*(X+Y*Z)`) is a measured dead end here
  /// (≤0.4% ops): the two addends can only share a factor when `W == Wo`. See
  /// docs/NUMTRACER_DESIGN_NOTES.md.
  ///
  /// @p order fixes the order in which variables are factored out, see @ref choose_pivot. @p terms is
  /// reordered and used up; @p scratch is for @ref partition_pivot.
  inline NVal horner(rdetail::RBuilder &builder, std::span<LMono> terms, bool normalise, const std::vector<int> *order,
                     std::vector<LMono> &scratch)
  {
    using namespace rdetail;
    // ---- base case: all monomials are constant → their sum, with no instruction emitted ----------
    bool allconst = true;
    for (const LMono &m : terms)
      if (!m.vp.empty()) {
        allconst = false;
        break;
      }
    if (allconst) {
      double sum = 0;
      for (const LMono &m : terms)
        sum += m.c;
      // The un-normalised arm materialises the constant HERE, at the base, rather than deferring it to
      // the parent's combine, so it emits exactly the classic (un-normalised) lowering it is costed as.
      if (!normalise) return from_slot(rconst(builder, sum));
      return {sum, -1};
    }
    const auto [pivot, pivotExp] = choose_pivot(terms, order);
    const std::size_t split = partition_pivot(terms, pivot, pivotExp, scratch);
    const std::span<LMono> with = terms.first(split), without = terms.subspan(split);
    // ---- recurse on both parts, then combine: pivot^pivotExp * horner(with) + horner(without) -----
    const NVal W = horner(builder, with, normalise, order, scratch);
    const NVal Wo = without.empty() ? NVal{0.0, -1} : horner(builder, without, normalise, order, scratch);
    const int pivotVar = rvar(builder, pivot);
    int pivotPow = pivotVar;
    for (int e = 1; e < pivotExp; ++e)
      pivotPow = rmul(builder, pivotPow, pivotVar);

    if (!normalise)
      return from_slot(radd(builder, rmul(builder, pivotPow, scale_into(builder, W)), scale_into(builder, Wo)));

    if (W.g == 0.0) return Wo;                       // the with-branch cancelled away
    const int P = mul_shape(builder, pivotPow, W.s); // the with-branch shape, coefficient stripped
    if (Wo.g == 0.0) return {W.g, P};

    // Keep the LARGER-magnitude scalar, so the emitted ratio has |ratio| <= 1. That choice is
    // scale-covariant — scaling a subtree's coefficients by k scales both branch scalars, so the same
    // branch still wins and the emitted ratio is unchanged — hence the CSE key is exactly as canonical
    // as always keeping the with-branch's scalar would be, and it costs no instruction (the fma
    // absorbs one multiply either way). It also makes a magnitude window unnecessary: such a window
    // would fall back to the un-normalised form for individual nodes, whose shapes then fail to match
    // their normalised siblings, fragmenting the sharing exactly where coefficients spread widest.
    //
    // Exception: when the without-branch is a bare constant (`Wo.s < 0`) its shape is the structural
    // one, and keeping ITS scalar would force a literal `1` into the graph. Keep the with-branch's
    // scalar there regardless of magnitude.
    const bool keepW = Wo.s < 0 || std::fabs(W.g) >= std::fabs(Wo.g);
    const double g = keepW ? W.g : Wo.g;
    // NOT rounded: rounding the ratio buys ~10% sharing but perturbs every interior node, where the
    // cancellation amplifies it (ZA3_147: 5.6e-11 -> 2.7e-08, failing the 1e-9 gate). Measured dead end;
    // see docs/NUMTRACER_DESIGN_NOTES.md.
    const double ratio = (keepW ? Wo.g : W.g) / g;
    // A ratio that underflowed to zero would delete the other branch outright (rconst(0) is the
    // structural-zero sentinel, which rmul propagates and radd then drops); one that overflowed would
    // emit an infinity. Neither is reachable once |ratio| <= 1 and the relative noise prune bounds the
    // coefficient spread, but both are silent-wrong-answer failures, so check rather than assume.
    if (!std::isfinite(ratio) || ratio == 0.0)
      return {1.0, radd(builder, rmul(builder, rconst(builder, W.g), P), scale_into(builder, Wo))};

    const int rc = rconst(builder, ratio);
    if (keepW) {
      // value == g * (P + ratio * Wo_shape); a constant without-branch degenerates to the ratio itself
      const int addend = Wo.s < 0 ? rc : rmul(builder, rc, Wo.s);
      return {g, radd(builder, P, addend)};
    }
    return {g, radd(builder, rmul(builder, rc, P), Wo.s)};
  }

  /// @brief @ref horner of a list of its own.
  inline NVal horner(rdetail::RBuilder &builder, std::vector<LMono> terms, bool normalise,
                     const std::vector<int> *order = nullptr)
  {
    std::vector<LMono> scratch;
    return horner(builder, std::span<LMono>(terms), normalise, order, scratch);
  }

} // namespace numtracer::inline network
