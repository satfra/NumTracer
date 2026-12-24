/// @file poly.hpp
/// @brief Multivariate polynomial over an arbitrary user-symbol set, carrying surviving inverse
///        (`1/k²`) atoms in the monomial key. The arithmetic core of the **numeric contraction
///        backend**: contract a diagram as 4×4 spinor matrix products whose entries are
///        these polynomials, so γ/metric/projector stay numeric and only the user's symbolic
///        momentum data enters the result — bounded by the matrix structure, not by the `(2n−1)!!`
///        terms of a symbolic trace expansion.
///
/// A `Poly` is a map from monomial → complex coefficient. A monomial is
///   (exponent vector over the `nsym` user symbols, a sorted multiset of inverse-atom ids).
/// The atom ids ride along so a transverse projector's `INV(k) = 1/k²` factor is tracked exactly, and
/// two passes cancel it against the numerator:
///   - @ref divThroughMonomialAtoms — denominator is a single **monomial** (e.g. a unit-direction loop
///     `k²=l1²`): cancels term-by-term wherever the numerator exponents dominate. The general
///     bare-loop cancellation, not a special case.
///   - @ref divThroughPolyAtoms — denominator is a genuine **polynomial** (a shifted line `k=l−q`,
///     `k²` non-monomial): terms are grouped by their atom multiset and the denominator is
///     trial-divided into the group, cancelling on a vanishing remainder. Dirac-trace numerators
///     routinely carry a factor of the very `k²` beneath them, so this fires often.
/// Only an atom that survives both is lowered to an `inv` env slot (a runtime division).
///
/// Stored as a sorted vector (see @ref Poly); the symbol *meaning* lives only in the kernel's `fill`,
/// so the engine is frame-agnostic.
///
/// This header holds the polynomial type and `zeroPolyMatrix` (a `Matrix<N, Poly>` of zeros); the
/// γ/slash builders of the 4×4 spinor matrix `Matrix<4, Poly>` live in `engine/spinor_mat.hpp`.
#pragma once

#include "numtracer/core/config.hpp" // NT_THROW (exception-optional guard for -fno-exceptions builds)
#include "numtracer/core/cx.hpp"
#include "numtracer/core/matrix.hpp" // Matrix (zeroPolyMatrix)
#include "numtracer/core/stats.hpp"
#include "numtracer/poly/tolerances.hpp" // kPolyDivRelTol
#include "numtracer/third_party/gch/small_vector.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace numtracer::inline engine
{
  class Frame; // befriended by Poly / DressedPoly below; defined in engine/frame.hpp
}

namespace numtracer::inline poly
{

  using numtracer::Cx;

  /// Inline capacities for @ref Mono. `e` is ALWAYS exactly `nsym` long and `nsym` is the flow's env
  /// size (single digits to low tens), while `atoms` is usually empty and rarely more than a few — so
  /// with these buffers a monomial holds its whole payload inline and never touches the heap.
  ///
  /// This matters because `operator*` materialises all n·m product monomials; heap-backed members
  /// would cost one allocation per product term. Larger flows overflow these buffers gracefully
  /// (small_vector falls back to the heap), so correctness never depends on the capacity.
  ///
  /// Exponents and atom ids are `int16_t`, not `int`. Both are small by construction — an exponent is
  /// a polynomial degree (single digits in practice) and an atom id indexes the flow's atom table — so
  /// 32 bits each is pure width. It matters because `std::sort` in @ref Poly::from_scratch physically
  /// shuffles `pair<Mono, Cx>` objects and the monomial is the bulk of one: halving the exponent width
  /// halves what every swap moves and doubles how many monomials fit in cache.
  using MonoExpT = std::int16_t;
  using MonoAtomT = std::int16_t;

  inline constexpr unsigned kMonoAtomInline = 8;

  /// A stateless allocator identical to `std::allocator<T>` but advertising a 32-bit `size_type`.
  /// `gch::small_vector` stores its size and capacity in the allocator's `size_type` (packed to the
  /// smallest int that fits it — see small_vector.hpp), so this halves the @ref MonoAtoms header from
  /// 24 B to 16 B. A monomial's atom count is single digits by construction, so the 2³² capacity
  /// ceiling is never approached; only the WIDTH of the bookkeeping changes, never a value. Empty
  /// (EBO) like `std::allocator`, so it adds no bytes of its own.
  template <class T> struct NarrowAlloc : std::allocator<T> {
    using size_type = std::uint32_t;
    using difference_type = std::int32_t;
    template <class U> struct rebind {
      using other = NarrowAlloc<U>;
    };
    NarrowAlloc() = default;
    template <class U> NarrowAlloc(const NarrowAlloc<U> &) noexcept {}
  };

  /// @brief Packed exponent vector: the per-symbol exponents of a monomial stored as a fixed 128-bit
  ///        key (`kExpBits` = 5 bits/symbol → degree ≤ 31, up to 24 symbols) instead of the 72-byte
  ///        `small_vector`. This is the single largest RAM lever (a stored term is 72 B, `Mono` 56 B), and
  ///        it makes `Mono::operator<`/`==` two 64-bit integer compares instead of an nsym-long walk.
  ///
  /// Packing is **big-endian within each word** (symbol 0 in the high bits, 12 symbols per 64-bit word,
  /// so no symbol straddles the word boundary). That is deliberate: the array's own ordering
  /// (`packed[0]` then `packed[1]`, integer compares) IS the element-wise lexicographic order of the
  /// exponent vector — symbol 0 dominates, then symbol 1, … — for two monomials of equal nsym (always
  /// the case in one polynomial), with unused high slots zero in both. Sort/merge order, and with it
  /// the emitted kernel, depend on that.
  ///
  /// The inline range is nsym ≤ 24 with degree ≤ 31, which covers every flow in practice (the largest
  /// committed `nsym` is 6). It is NOT a hard cap: a symbol index ≥ 24, an exponent > 31, or a negative
  /// exponent transparently falls back to a heap `std::vector<MonoExpT>` holding the full exponent
  /// list, so nsym and degree are bounded only by `MonoExpT` (`int16_t`, ≤ 32767).
  struct MonoExp {
    static constexpr unsigned kExpBits = 5;
    static constexpr unsigned kPerWord = 64u / kExpBits;               ///< 12 symbols per 64-bit word (no straddle)
    static constexpr int kInlineSyms = 2 * static_cast<int>(kPerWord); ///< 24 symbols inline
    static constexpr MonoExpT kMaxExp = static_cast<MonoExpT>((1u << kExpBits) - 1u); ///< 31

    std::array<std::uint64_t, 2> packed{};           ///< packed inline exponents (big-endian per word)
    std::unique_ptr<std::vector<MonoExpT>> overflow; ///< full exponent list; null ⇒ inline

    static unsigned wordOf(int k) { return static_cast<unsigned>(k) / kPerWord; }
    /// Big-endian slot: symbol 0 → shift 59 (high bits), symbol 11 → shift 4. Low nibble unused, so the
    /// integer compare of `packed[0]` then `packed[1]` is exactly the lexicographic order of symbols
    /// 0,1,2,….
    static unsigned shiftOf(int k) { return 64u - (static_cast<unsigned>(k) % kPerWord + 1u) * kExpBits; }
    MonoExpT unpackInline(int k) const
    {
      return static_cast<MonoExpT>((packed[wordOf(k)] >> shiftOf(k)) & static_cast<std::uint64_t>(kMaxExp));
    }
    /// Move all inline symbols into a fresh heap list (called when a set() first leaves the inline
    /// range). Afterwards `overflow` is authoritative and holds the 24 previously-inline exponents.
    void spillToHeap()
    {
      overflow = std::make_unique<std::vector<MonoExpT>>();
      overflow->reserve(static_cast<std::size_t>(kInlineSyms));
      for (int j = 0; j < kInlineSyms; ++j)
        overflow->push_back(unpackInline(j));
    }

    MonoExp() = default;
    /// The all-zero exponent, for any nsym. It stays inline: an all-zero monomial never overflows, and
    /// a heap peer with nsym > 24 compares correctly against it since get() returns 0 past 24.
    static MonoExp zero() { return MonoExp{}; }
    /// Pack from an iterator range of integer exponents (the generated component table hands a vector).
    template <class It> MonoExp(It b, It e)
    {
      int k = 0;
      for (; b != e; ++b, ++k)
        set(k, static_cast<MonoExpT>(*b));
    }

    // `overflow` owns its list, so the moves are the compiler's; only the deep COPY is hand-written.
    MonoExp(MonoExp &&) noexcept = default;
    MonoExp &operator=(MonoExp &&) noexcept = default;
    MonoExp(const MonoExp &o)
        : packed(o.packed), overflow(o.overflow ? std::make_unique<std::vector<MonoExpT>>(*o.overflow) : nullptr)
    {
    }
    MonoExp &operator=(const MonoExp &o)
    {
      if (this != &o) {
        auto copy = o.overflow ? std::make_unique<std::vector<MonoExpT>>(*o.overflow) : nullptr;
        packed = o.packed;
        overflow = std::move(copy);
      }
      return *this;
    }

    /// Number of symbol slots the slow (heap-involved) compares must walk: the heap list's length, or
    /// the inline ceiling. Symbols past a monomial's own extent read 0, so an over-long bound is
    /// harmless.
    int symbolCount() const { return overflow ? static_cast<int>(overflow->size()) : kInlineSyms; }

    MonoExpT get(int k) const
    {
      if (overflow)
        return k < static_cast<int>(overflow->size()) ? (*overflow)[static_cast<std::size_t>(k)] : MonoExpT(0);
      return k < kInlineSyms ? unpackInline(k) : MonoExpT(0);
    }
    void set(int k, MonoExpT v)
    {
      assert(k >= 0); // the intended domain; a negative exponent is still stored faithfully below
      if (overflow) {
        if (k >= static_cast<int>(overflow->size())) overflow->resize(static_cast<std::size_t>(k) + 1, 0);
        (*overflow)[static_cast<std::size_t>(k)] = v;
        return;
      }
      if (k < kInlineSyms && v >= 0 && v <= kMaxExp) { // fast inline path
        const unsigned sh = shiftOf(k);
        const std::uint64_t mask = static_cast<std::uint64_t>(kMaxExp) << sh;
        packed[wordOf(k)] = (packed[wordOf(k)] & ~mask) | ((static_cast<std::uint64_t>(v) & kMaxExp) << sh);
        return;
      }
      // A zero past the inline range is already what get() reports, so storing it changes nothing —
      // and returning here is what keeps `operator*` allocation-free on an nsym > kInlineSyms flow,
      // where its `for (k < ns) m.e[k] = …` writes a zero to every high slot of every product monomial.
      if (v == 0) return;
      // Genuine overflow: symbol index ≥ kInlineSyms, exponent > kMaxExp, or NEGATIVE. The last case
      // matters — masking a negative into 5 bits would silently store a bogus positive exponent, so it
      // takes the faithful heap representation instead. (Both subtracting call sites,
      // divThroughMonomialAtoms and divThroughPolyAtoms, guard against going negative; this is the
      // backstop for when that invariant moves.)
      spillToHeap();
      if (k >= static_cast<int>(overflow->size())) overflow->resize(static_cast<std::size_t>(k) + 1, 0);
      (*overflow)[static_cast<std::size_t>(k)] = v;
    }

    /// Mutable element proxy, so existing `e[k] = / += / -=` call sites keep working verbatim.
    struct Ref {
      MonoExp *owner;
      int slot;
      operator MonoExpT() const { return owner->get(slot); }
      Ref &operator=(MonoExpT v)
      {
        owner->set(slot, v);
        return *this;
      }
      Ref &operator+=(MonoExpT v)
      {
        owner->set(slot, static_cast<MonoExpT>(owner->get(slot) + v));
        return *this;
      }
      Ref &operator-=(MonoExpT v)
      {
        owner->set(slot, static_cast<MonoExpT>(owner->get(slot) - v));
        return *this;
      }
    };
    MonoExpT operator[](int k) const { return get(k); }
    Ref operator[](int k) { return Ref{this, k}; }

    /// Mask of every field's TOP bit (bit `shiftOf(k)+kExpBits-1`). A 64-bit add of two packed
    /// words is the exact fieldwise sum IFF no field's sum carries out of its top bit; the classic
    /// SWAR carry-out detect `(a&b) | ((a|b) & ~sum)` tested against this mask decides that. Both
    /// inputs are ≤ 31 per field, so a field sum is ≤ 62 and at most one carry bit exists.
    static constexpr std::uint64_t kFieldTop = [] {
      std::uint64_t m = 0;
      for (unsigned k = 0; k < kPerWord; ++k)
        m |= 1ULL << (64u - (k + 1u) * kExpBits + (kExpBits - 1u));
      return m;
    }();

    bool operator<(const MonoExp &o) const
    {
      // fast path: both inline (symbols ≥ kInlineSyms are 0 in both)
      if (!overflow && !o.overflow) return packed < o.packed;
      const int n = std::max(symbolCount(), o.symbolCount());
      for (int k = 0; k < n; ++k) {
        const MonoExpT a = get(k), b = o.get(k);
        if (a != b) return a < b;
      }
      return false;
    }
    bool operator==(const MonoExp &o) const
    {
      if (!overflow && !o.overflow) return packed == o.packed;
      const int n = std::max(symbolCount(), o.symbolCount());
      for (int k = 0; k < n; ++k)
        if (get(k) != o.get(k)) return false;
      return true;
    }
    bool operator!=(const MonoExp &o) const { return !(*this == o); }

    /// Whether this monomial divides `o`: no exponent is larger than in `o`.
    bool divides(const MonoExp &o) const
    {
      if (!overflow && !o.overflow) {
        for (int word = 0; word < 2; ++word) {
          const std::uint64_t a = o.packed[word], b = packed[word];
          // The borrow counterpart of the carry test at kFieldTop
          if ((((~a & b) | ((~a | b) & (a - b))) & kFieldTop) != 0) return false;
        }
        return true;
      }
      const int n = std::max(symbolCount(), o.symbolCount());
      for (int k = 0; k < n; ++k)
        if (get(k) > o.get(k)) return false;
      return true;
    }
    /// The exponents of the product of two monomials.
    friend MonoExp operator+(const MonoExp &a, const MonoExp &b)
    {
      MonoExp result;
      if (!a.overflow && !b.overflow) {
        bool carry = false;
        for (int word = 0; word < 2; ++word) {
          const std::uint64_t wa = a.packed[word], wb = b.packed[word], sum = wa + wb;
          carry |= (((wa & wb) | ((wa | wb) & ~sum)) & kFieldTop) != 0;
          result.packed[word] = sum;
        }
        if (!carry) return result;
        result.packed = {};
      }
      for (int k = std::max(a.symbolCount(), b.symbolCount()) - 1; k >= 0; --k)
        result.set(k, static_cast<MonoExpT>(a.get(k) + b.get(k)));
      return result;
    }
    /// The exponents of the quotient of two monomials, where `b` must divide `a`.
    friend MonoExp operator-(const MonoExp &a, const MonoExp &b)
    {
      MonoExp result;
      if (!a.overflow && !b.overflow) {
        for (int word = 0; word < 2; ++word)
          result.packed[word] = a.packed[word] - b.packed[word];
        return result;
      }
      for (int k = std::max(a.symbolCount(), b.symbolCount()) - 1; k >= 0; --k)
        result.set(k, static_cast<MonoExpT>(a.get(k) - b.get(k)));
      return result;
    }
  };

  using MonoAtoms = gch::small_vector<MonoAtomT, kMonoAtomInline, NarrowAlloc<MonoAtomT>>;

  struct Mono;
  /// Scratch list of (monomial, coeff) handed to @ref Poly::from_scratch. from_scratch runs tens of
  /// millions of times with a MEAN of ~4 terms, so inline storage saves an allocation per call;
  /// larger products fall back to the heap.
  inline constexpr unsigned kPolyScratchInline = 8;

  /// @brief A monomial: exponents over the user symbols plus a sorted multiset of inverse-atom ids.
  struct Mono {
    MonoExp e;       ///< length nsym, exponent of each user symbol
    MonoAtoms atoms; ///< sorted (with multiplicity) ids of surviving `1/k²` atoms
    bool operator<(const Mono &o) const
    {
      if (e != o.e) return e < o.e;
      return atoms < o.atoms;
    }
    bool operator==(const Mono &o) const { return e == o.e && atoms == o.atoms; }
  };

  using PolyScratch = gch::small_vector<std::pair<Mono, Cx>, kPolyScratchInline>;

  // The `nsym`-carrying construction API is closed behind these friends (see @ref Frame): every
  // polynomial in one trace must share an `nsym`, so the factories that bake it in are private and the
  // ONLY sanctioned way to mint one is a @ref Frame (which holds a fixed `nsym`). @ref PolyFactory
  // is a tiny internal attorney that re-exposes the same factories to the trusted cross-header engine
  // code (contraction / generator phases), which already threads a single `nsym` and must not route through a
  // user-facing Frame. Only names are needed here; the definitions live below / in `engine/frame.hpp`.
  struct PolyFactory;

  /// @brief Multivariate polynomial: monomial → complex coefficient, over `nsym` user symbols.
  ///
  /// Storage is a **sorted, like-terms-combined `std::vector`** (not a `std::map`): the per-insert
  /// red-black-tree overhead of a map dominates for the large (10⁴+ monomial) pure-gauge polynomials,
  /// so `operator*` collects all `n·m` products into a scratch vector and **sort-collects once**
  /// (O(nm log nm), no per-term tree churn) and `operator+` is a linear merge. `terms` stays sorted by
  /// @ref Mono and carries no zero coefficients, so iteration order is deterministic (reproducible
  /// kernel) and equality/lookup are binary searches.
  struct Poly {
    int nsym = 0;
    /// Heap-backed on purpose: inline storage (capacity 4) is a measured dead end — ~2% faster, but
    /// sizeof(Matrix<4, Poly>) 0.5 KB -> 8.7 KB and peak RSS +20% on the memory-bound dense flows.
    std::vector<std::pair<Mono, Cx>> terms; ///< sorted by Mono, like terms combined, no zeros

    // Sanctioned construction paths (see the note above @ref Poly). The Frame and the internal attorney
    // reach the nsym-taking ctor/factories; the in-header arithmetic operators construct result
    // polynomials directly (they already have a definite `nsym` from their operands).
    friend class engine::Frame;
    friend struct PolyFactory;
    friend Poly operator+(const Poly &a, const Poly &b);
    friend Poly operator-(const Poly &a, const Poly &b);
    friend Poly operator*(const Poly &a, const Poly &b);
    friend Poly divThroughMonomialAtoms(const Poly &p, const std::vector<Poly> &atomDen);
    friend Poly reduce_units(const Poly &p, const std::vector<std::vector<int>> &groups);
    friend Poly divThroughPolyAtoms(const Poly &p, const std::vector<Poly> &atomDen);
    // The rebuild halves of the two reductions above, split out so their `const&` and `&&` overloads
    // share one body. Same trust level as the functions they were extracted from — the `&&` overloads
    // themselves need no friendship, since they only move and read public members.
    friend Poly dmaRebuild(const Poly &p, const std::vector<Poly> &atomDen);
    friend Poly reduceUnitsRebuild(const Poly &p, const std::vector<std::vector<int>> &groups);

    Poly() = default;

  private:
    // Bare-`nsym` construction — reachable only through @ref Frame / @ref PolyFactory (friends).
    // Making these private turns "every Poly in one trace shares an nsym" into a compile-time
    // guarantee: outside a Frame you cannot mint a non-empty Poly
    // with a hand-picked nsym. The empty default ctor above stays public (an nsym==0 zero used by the
    // operator short-circuits and by std::array/std::vector default members).
    explicit Poly(int ns) : nsym(ns) {}

    /// Build from an unsorted scratch list of (monomial, coeff): sort then combine adjacent equals.
    ///
    /// The sort runs `std::sort` over 24-byte proxies (packed exponents + scratch index), not over the
    /// 72-byte terms themselves. `std::sort`'s permutation depends only on its comparison results, and
    /// the proxy comparator reproduces `Mono::operator<` exactly, so the permutation — and with it the
    /// order like terms are summed in — is identical to sorting `s` directly. A scratch that is
    /// already strictly increasing (e.g. a product by a constant) skips the sort: with distinct keys
    /// every sort is the identity.
    static Poly from_scratch(int ns, PolyScratch s)
    {
      NT_STAT_ADD(fs_calls, 1);
      NT_STAT_ADD(fs_terms_in, s.size());
      Poly p(ns);
      p.terms.reserve(s.size());
      auto absorb = [&p](std::pair<Mono, Cx> &kv) {
        if (kv.second.re == 0 && kv.second.im == 0) return;
        if (!p.terms.empty() && p.terms.back().first == kv.first) {
          p.terms.back().second = p.terms.back().second + kv.second;
          if (p.terms.back().second.re == 0 && p.terms.back().second.im == 0) p.terms.pop_back();
        } else {
          p.terms.push_back(std::move(kv));
        }
      };
      bool sorted = true;
      for (std::size_t i = 1; sorted && i < s.size(); ++i)
        sorted = s[i - 1].first < s[i].first;
      if (sorted) {
        for (auto &kv : s)
          absorb(kv);
        return p;
      }
      struct Key {
        std::uint64_t p0, p1;
        std::uint32_t idx;
        bool inlineExp; ///< false ⇒ heap exponents, compare through the full Mono
      };
      gch::small_vector<Key, 16> keys;
      keys.reserve(s.size());
      for (std::size_t i = 0; i < s.size(); ++i) {
        const MonoExp &e = s[i].first.e;
        keys.push_back({e.packed[0], e.packed[1], static_cast<std::uint32_t>(i), !e.overflow});
      }
      std::sort(keys.begin(), keys.end(), [&s](const Key &a, const Key &b) {
        const Mono &ma = s[a.idx].first, &mb = s[b.idx].first;
        if (!(a.inlineExp && b.inlineExp)) return ma < mb;
        if (a.p0 != b.p0) return a.p0 < b.p0;
        if (a.p1 != b.p1) return a.p1 < b.p1;
        return ma.atoms < mb.atoms;
      });
      for (const Key &k : keys)
        absorb(s[k.idx]);
      return p;
    }

    /// True when no term carries inverse atoms or heap-stored exponents — the case @ref operator*
    /// handles with packed keys alone.
    static bool atomFreeInline(const Poly &p)
    {
      for (const auto &kv : p.terms)
        if (kv.first.e.overflow || !kv.first.atoms.empty()) return false;
      return true;
    }

    /// True for a single constant term (inline all-zero exponents, no atoms): a factor that leaves
    /// every monomial of the other factor unchanged.
    static bool isConstant(const Poly &p)
    {
      if (p.terms.size() != 1) return false;
      const Mono &m = p.terms[0].first;
      return !m.e.overflow && m.e.packed[0] == 0 && m.e.packed[1] == 0 && m.atoms.empty();
    }

    /// One term of an atom-free product in key form: packed exponents and coefficient.
    struct KeyedTerm {
      std::uint64_t p0, p1;
      Cx c;
    };
    using KeyedTerms = gch::small_vector<KeyedTerm, 16>;

    /// Sort key of one product term: its packed exponent sum and its index into the coefficients.
    struct AtomFreeKey {
      std::uint64_t p0, p1;
      std::uint32_t idx;
    };
    using AtomFreeKeys = gch::small_vector<AtomFreeKey, 16>;
    using ProductCoeffs = gch::small_vector<Cx, 16>;

    /// The `|a|·|b|` product terms of atom-free, inline-exponent operands as keys sorted by packed
    /// exponent (the order @ref from_scratch would put them in) plus coefficients in emission order.
    /// Returns false on a field carry (an exponent > 31), which needs the heap representation.
    static bool atomFreeProductKeys(const Poly &a, const Poly &b, AtomFreeKeys &keys, ProductCoeffs &coeff)
    {
      const std::size_t na = a.terms.size(), nb = b.terms.size();
      keys.reserve(na * nb);
      coeff.reserve(na * nb);
      bool carry = false;
      for (const auto &[ma, ca] : a.terms) {
        for (const auto &[mb, cb] : b.terms) {
          std::uint64_t sum[2];
          for (int word = 0; word < 2; ++word) {
            const std::uint64_t wa = ma.e.packed[word], wb = mb.e.packed[word];
            sum[word] = wa + wb;
            carry |= (((wa & wb) | ((wa | wb) & ~sum[word])) & MonoExp::kFieldTop) != 0;
          }
          keys.push_back({sum[0], sum[1], static_cast<std::uint32_t>(keys.size())});
          coeff.push_back(ca * cb);
        }
        if (carry) return false;
      }
      NT_STAT_ADD(mul_keyed, 1);
      auto less = [](const AtomFreeKey &x, const AtomFreeKey &y) { return x.p0 != y.p0 ? x.p0 < y.p0 : x.p1 < y.p1; };
      bool sorted = true;
      for (std::size_t k = 1; sorted && k < keys.size(); ++k)
        sorted = less(keys[k - 1], keys[k]);
      if (!sorted) std::sort(keys.begin(), keys.end(), less);
      return true;
    }

    /// The product `a·b` of atom-free, inline-exponent operands as sorted, like-terms-combined
    /// @ref KeyedTerm s — exactly the terms @ref operator* returns, without building any Mono.
    /// Returns false on a field carry.
    static bool keyedAtomFreeTerms(const Poly &a, const Poly &b, KeyedTerms &out)
    {
      AtomFreeKeys keys;
      ProductCoeffs coeff;
      if (!atomFreeProductKeys(a, b, keys, coeff)) return false;
      out.clear();
      out.reserve(keys.size());
      for (const AtomFreeKey &k : keys) {
        const Cx c = coeff[k.idx];
        if (c.re == 0 && c.im == 0) continue;
        if (!out.empty() && out.back().p0 == k.p0 && out.back().p1 == k.p1) {
          out.back().c = out.back().c + c;
          if (out.back().c.re == 0 && out.back().c.im == 0) out.pop_back();
        } else {
          out.push_back({k.p0, k.p1, c});
        }
      }
      return true;
    }

    /// Build the polynomial from key-form terms (atom-free, inline exponents).
    static Poly fromKeyed(int ns, const KeyedTerm *t, std::size_t n)
    {
      Poly p(ns);
      p.terms.resize(n);
      for (std::size_t k = 0; k < n; ++k) {
        p.terms[k].first.e.packed = {t[k].p0, t[k].p1};
        p.terms[k].second = t[k].c;
      }
      return p;
    }

    /// Keyed product for atom-free operands (see @ref operator*); `nullopt` on a field carry.
    [[gnu::noinline]] static std::optional<Poly> mulKeyedAtomFree(const Poly &a, const Poly &b)
    {
      AtomFreeKeys keys;
      ProductCoeffs coeff;
      if (!atomFreeProductKeys(a, b, keys, coeff)) return std::nullopt;
      Poly p(a.nsym);
      p.terms.reserve(keys.size());
      std::uint64_t back0 = 0, back1 = 0;
      for (const AtomFreeKey &k : keys) {
        const Cx c = coeff[k.idx];
        if (c.re == 0 && c.im == 0) continue;
        if (!p.terms.empty() && back0 == k.p0 && back1 == k.p1) {
          Cx &acc = p.terms.back().second;
          acc = acc + c;
          if (acc.re == 0 && acc.im == 0) {
            p.terms.pop_back();
            if (!p.terms.empty()) {
              back0 = p.terms.back().first.e.packed[0];
              back1 = p.terms.back().first.e.packed[1];
            }
          }
        } else {
          p.terms.emplace_back();
          p.terms.back().first.e.packed = {k.p0, k.p1};
          p.terms.back().second = c;
          back0 = k.p0;
          back1 = k.p1;
        }
      }
      return p;
    }

    /// `x0·y0 + x1·y1`, bit-identical to evaluating it with @ref operator* and @ref operator+, for
    /// the Dirac fold's 2×2 block products. With atom-free operands the two products stay in key form
    /// and are merged there, so only the final terms are built as Monos.
    static Poly mulAdd(const Poly &x0, const Poly &y0, const Poly &x1, const Poly &y1); // noinline, see definition

    /// Keyed product for operands that carry atoms: the distinct merged atom lists are built once and
    /// ranked in MonoAtoms order, and the key is (packed exponent sum, atom rank), which compares exactly
    /// like the full monomial. `nullopt` ⇒ use the scratch path (heap exponents, a field carry, or more
    /// than kMaxLists distinct atom lists in one operand).
    [[gnu::noinline]] static std::optional<Poly> mulKeyed(const Poly &a, const Poly &b)
    {
      constexpr std::size_t kMaxLists = 64;
      // Distinct atom lists of one operand, and each term's index into them.
      auto atomLists = [](const Poly &p, gch::small_vector<const MonoAtoms *, 8> &lists,
                          gch::small_vector<std::uint32_t, 16> &of) {
        of.reserve(p.terms.size());
        for (const auto &kv : p.terms) {
          if (kv.first.e.overflow) return false;
          std::size_t x = 0;
          while (x < lists.size() && !(*lists[x] == kv.first.atoms))
            ++x;
          if (x == lists.size()) {
            if (lists.size() == kMaxLists) return false;
            lists.push_back(&kv.first.atoms);
          }
          of.push_back(static_cast<std::uint32_t>(x));
        }
        return true;
      };
      gch::small_vector<const MonoAtoms *, 8> la, lb;
      gch::small_vector<std::uint32_t, 16> ofA, ofB;
      if (!atomLists(a, la, ofA) || !atomLists(b, lb, ofB)) return std::nullopt;
      // Merged multiset for every list pair, ranked by MonoAtoms order (equal lists share a rank).
      const std::size_t nPairs = la.size() * lb.size();
      gch::small_vector<MonoAtoms, 1> merged(nPairs);
      for (std::size_t x = 0; x < la.size(); ++x)
        for (std::size_t y = 0; y < lb.size(); ++y) {
          const MonoAtoms &u = *la[x], &v = *lb[y];
          MonoAtoms &m = merged[x * lb.size() + y];
          std::size_t i = 0, j = 0;
          while (i < u.size() && j < v.size())
            m.push_back(u[i] <= v[j] ? u[i++] : v[j++]);
          while (i < u.size())
            m.push_back(u[i++]);
          while (j < v.size())
            m.push_back(v[j++]);
        }
      gch::small_vector<std::uint32_t, 1> rank(nPairs, 0);
      if (nPairs > 1) {
        gch::small_vector<std::uint32_t, 16> order(nPairs);
        for (std::size_t q = 0; q < nPairs; ++q)
          order[q] = static_cast<std::uint32_t>(q);
        std::sort(order.begin(), order.end(), [&](std::uint32_t x, std::uint32_t y) { return merged[x] < merged[y]; });
        std::uint32_t r = 0;
        for (std::size_t q = 0; q < nPairs; ++q) {
          if (q > 0 && merged[order[q - 1]] < merged[order[q]]) ++r;
          rank[order[q]] = r;
        }
      }
      gch::small_vector<std::uint32_t, 1> repOfRank(nPairs, 0); // one merged list per rank
      for (std::size_t q = 0; q < nPairs; ++q)
        repOfRank[rank[q]] = static_cast<std::uint32_t>(q);

      struct Key {
        std::uint64_t p0, p1;
        std::uint32_t rank, idx;
      };
      const std::size_t na = a.terms.size(), nb = b.terms.size();
      gch::small_vector<Key, 16> keys;
      gch::small_vector<Cx, 16> coeff;
      keys.reserve(na * nb);
      coeff.reserve(na * nb);
      for (std::size_t i = 0; i < na; ++i) {
        const auto &[ma, ca] = a.terms[i];
        const std::size_t rowA = ofA[i] * lb.size();
        bool carry = false;
        for (std::size_t j = 0; j < nb; ++j) {
          const auto &[mb, cb] = b.terms[j];
          std::uint64_t sum[2];
          for (int word = 0; word < 2; ++word) {
            const std::uint64_t wa = ma.e.packed[word], wb = mb.e.packed[word];
            sum[word] = wa + wb;
            carry |= (((wa & wb) | ((wa | wb) & ~sum[word])) & MonoExp::kFieldTop) != 0;
          }
          keys.push_back({sum[0], sum[1], rank[rowA + ofB[j]], static_cast<std::uint32_t>(keys.size())});
          coeff.push_back(ca * cb);
        }
        if (carry) return std::nullopt;
      }
      NT_STAT_ADD(mul_keyed, 1);
      auto less = [](const Key &x, const Key &y) {
        if (x.p0 != y.p0) return x.p0 < y.p0;
        if (x.p1 != y.p1) return x.p1 < y.p1;
        return x.rank < y.rank;
      };
      bool sorted = true;
      for (std::size_t k = 1; sorted && k < keys.size(); ++k)
        sorted = less(keys[k - 1], keys[k]);
      if (!sorted) std::sort(keys.begin(), keys.end(), less);
      Poly p(a.nsym);
      p.terms.reserve(keys.size());
      gch::small_vector<const Key *, 16> backKey; // the key of each result term, for the like-term test
      for (const Key &k : keys) {
        const Cx c = coeff[k.idx];
        if (c.re == 0 && c.im == 0) continue;
        if (!backKey.empty() && backKey.back()->p0 == k.p0 && backKey.back()->p1 == k.p1 &&
            backKey.back()->rank == k.rank) {
          Cx &acc = p.terms.back().second;
          acc = acc + c;
          if (acc.re == 0 && acc.im == 0) {
            p.terms.pop_back();
            backKey.pop_back();
          }
          continue;
        }
        p.terms.emplace_back();
        p.terms.back().first.e.packed = {k.p0, k.p1};
        p.terms.back().first.atoms = merged[repOfRank[k.rank]];
        p.terms.back().second = c;
        backKey.push_back(&k);
      }
      return p;
    }

    static Poly constant(int ns, Cx c)
    {
      Poly p(ns);
      if (!(c.re == 0 && c.im == 0)) p.terms.push_back({Mono{MonoExp::zero(), {}}, c});
      return p;
    }

    /// Scale every coefficient of `p` by the constant `c`. This is exactly `constant(p.nsym, c) * p`, but
    /// without the n·m scratch and the `std::sort` that `operator*` pays: multiplying by a constant
    /// leaves every monomial (hence `p`'s existing sort order and its distinctness) unchanged, so there
    /// is nothing to sort and no like terms to collect. `c * coeff` matches the operand order of the
    /// `constant(p.nsym, c) * p` it replaces — and `Cx` multiply is componentwise, so `c*coeff == coeff*c`
    /// bit-for-bit, making this bit-identical to BOTH the `constant * p` and `p * constant` call sites.
    /// A nonzero `c` times a stored (nonzero) coeff is nonzero, so no term can vanish; `c == 0` yields
    /// the empty (zero) polynomial, exactly as `constant(p.nsym, 0) * p` does. The result lives in `p`'s
    /// symbol space by construction; there is no way to relabel it.
    static Poly scaled(const Poly &p, Cx c)
    {
      Poly r(p.nsym);
      if (c.re == 0 && c.im == 0) return r;
      r.terms.reserve(p.terms.size());
      for (const auto &kv : p.terms)
        r.terms.push_back({kv.first, c * kv.second});
      return r;
    }
    /// The i-th user symbol (coefficient 1).
    static Poly var(int ns, int i)
    {
      Poly p(ns);
      MonoExp e = MonoExp::zero();
      e[i] = 1;
      p.terms.push_back({Mono{std::move(e), {}}, Cx{1, 0}});
      return p;
    }
    /// A single monomial `c · ∏ x_k^{e_k}` (no inverse atoms). Used by the generated component table.
    /// Takes a `std::vector` because the GENERATED component table hands one over as a braced list;
    /// it is converted into the monomial's inline storage here (once per table entry, not on any hot
    /// path).
    static Poly mono(int ns, const std::vector<int> &e, Cx c)
    {
      Poly p(ns);
      if (!(c.re == 0 && c.im == 0)) p.terms.push_back({Mono{MonoExp(e.begin(), e.end()), {}}, c});
      return p;
    }
    /// A bare inverse atom `1/D` (atom id `aid`), coefficient 1.
    ///
    /// The narrowing to @ref MonoAtomT (`int16_t`) is the ONE place an atom id enters the monomial
    /// key, hence the guard: `aid >= 32768` would wrap to a different — possibly negative — id, so
    /// the term then carries somebody else's denominator and @ref divThroughMonomialAtoms cancels
    /// against the wrong `atomDen` entry. Silent, and value-wrong. The id space is small by
    /// construction (one per projector denominator in the flow), so tripping this means the front
    /// end changed, not that the bound is too tight.
    static Poly atom(int ns, int aid)
    {
      if (aid < 0 || aid > static_cast<int>(std::numeric_limits<MonoAtomT>::max()))
        NT_THROW(std::runtime_error, "Poly::atom: atom id out of MonoAtomT (int16) range — it would "
                                     "wrap silently and alias another denominator");
      Poly p(ns);
      p.terms.push_back({Mono{MonoExp::zero(), MonoAtoms{static_cast<MonoAtomT>(aid)}}, Cx{1, 0}});
      return p;
    }

  public:
    int size() const { return terms.size(); }
    bool empty() const { return terms.empty(); }
  };

  /// @brief Internal attorney re-exposing the private @ref Poly factories to the trusted cross-header
  ///        engine code (spinor matrices, contraction, generator phases). Those functions already carry one
  ///        definite `nsym` and must not depend on the user-facing @ref Frame, but they cannot be
  ///        friended by name (templates / DiracChain-heavy signatures across headers), so the friend
  ///        surface is localised to this one struct. NOT part of the public API — call sites outside the
  ///        engine construct polynomials through @ref Frame.
  struct PolyFactory {
    static Poly zero(int ns) { return Poly(ns); }
    static Poly constant(int ns, Cx c) { return Poly::constant(ns, c); }
    static Poly scaled(const Poly &p, Cx c) { return Poly::scaled(p, c); }
    static Poly atom(int ns, int aid) { return Poly::atom(ns, aid); }
    static Poly from_scratch(int ns, PolyScratch s) { return Poly::from_scratch(ns, std::move(s)); }
    static Poly mul_add(const Poly &x0, const Poly &y0, const Poly &x1, const Poly &y1)
    {
      return Poly::mulAdd(x0, y0, x1, y1);
    }
  };

  /// @brief An N×N matrix of zero polynomials over `nsym` symbols.
  ///
  /// `Matrix<N, Poly>{}` holds *default* polynomials (`nsym == 0`); this gives every entry the
  /// frame's symbol count instead (e.g. the γ/C/slash builders of engine/spinor_mat.hpp start from it).
  template <int N> Matrix<N, Poly> zeroPolyMatrix(int nsym)
  {
    Matrix<N, Poly> m;
    for (auto &e : m.data)
      e = PolyFactory::zero(nsym);
    return m;
  }

  inline Poly operator+(const Poly &a, const Poly &b)
  {
    if (a.terms.empty()) {
      NT_STAT_ADD(add_empty, 1); // this return COPY-constructs the surviving polynomial
      return b;
    }
    if (b.terms.empty()) {
      NT_STAT_ADD(add_empty, 1);
      return a;
    }
    NT_STAT_ADD(add_calls, 1);
    // Both operands carry terms, so their symbol spaces must agree: the merge below walks the two
    // exponent vectors slot-for-slot, and a mismatch would read out of bounds (a default-constructed
    // zero with nsym == 0 is allowed — it is caught by the empty checks above). Debug-only; compiles
    // out under NDEBUG.
    assert(a.nsym == b.nsym);
    const int ns = a.nsym ? a.nsym : b.nsym;
    Poly r(ns);
    r.terms.reserve(a.terms.size() + b.terms.size());
    std::size_t i = 0, j = 0;
    while (i < a.terms.size() && j < b.terms.size()) {
      if (a.terms[i].first < b.terms[j].first)
        r.terms.push_back(a.terms[i++]);
      else if (b.terms[j].first < a.terms[i].first)
        r.terms.push_back(b.terms[j++]);
      else {
        Cx s = a.terms[i].second + b.terms[j].second;
        if (!(s.re == 0 && s.im == 0)) r.terms.push_back({a.terms[i].first, s});
        ++i;
        ++j;
      }
    }
    while (i < a.terms.size())
      r.terms.push_back(a.terms[i++]);
    while (j < b.terms.size())
      r.terms.push_back(b.terms[j++]);
    return r;
  }
  /// Rvalue overloads of operator+: the hot paths add PRVALUE products (`x[0]*y[0] + x[1]*y[2]` in
  /// the Weyl-block fold) where one side is very often the zero polynomial — a γ Weyl block is
  /// diagonal-or-antidiagonal, so half its entry products are empty. The const& overload must COPY
  /// the surviving side in that case (70-85% of ALL operator+ calls); these move it. Value- and
  /// byte-identical: the merge path and term order are the same.
  inline Poly operator+(Poly &&a, Poly &&b)
  {
    if (a.terms.empty()) {
      NT_STAT_ADD(add_moved, 1);
      return std::move(b);
    }
    if (b.terms.empty()) {
      NT_STAT_ADD(add_moved, 1);
      return std::move(a);
    }
    return static_cast<const Poly &>(a) + static_cast<const Poly &>(b);
  }
  inline Poly operator+(Poly &&a, const Poly &b)
  {
    if (b.terms.empty()) {
      NT_STAT_ADD(add_moved, 1);
      return std::move(a);
    }
    return static_cast<const Poly &>(a) + b;
  }
  inline Poly operator+(const Poly &a, Poly &&b)
  {
    if (a.terms.empty()) {
      NT_STAT_ADD(add_moved, 1);
      return std::move(b);
    }
    return a + static_cast<const Poly &>(b);
  }
  inline Poly operator-(const Poly &a, const Poly &b)
  {
    assert(a.terms.empty() || b.terms.empty() || a.nsym == b.nsym); // see operator+; debug-only
    Poly nb(b.nsym);
    nb.terms.reserve(b.terms.size());
    for (const auto &kv : b.terms)
      nb.terms.push_back({kv.first, Cx{-kv.second.re, -kv.second.im}});
    return a + std::move(nb); // rvalue overload: an empty `a` MOVES the negation instead of copying it
  }
  /// Above this many product terms (`|a|·|b|`), `operator*` materialises its scratch in CHUNKS of the
  /// outer operand and folds the chunks, so peak scratch is bounded by ~`kMulMaxScratch` instead of the
  /// full `|a|·|b|`. This is the single-contraction RAM lever: `operator*` builds every `n·m` product
  /// monomial before `from_scratch` collapses like terms, so on a "collapsing" multiply (result ≪
  /// scratch) the transient peak — not the result — is what spikes RAM. Below the threshold the
  /// unblocked path runs, so the mean-few-term hot path and every small/test flow are unaffected.
  /// Blocking only REASSOCIATES the like-term sums across chunk boundaries (≤ 1 ulp, like the phase-B
  /// tree fold); the monomial SET is identical.
  inline constexpr std::size_t kMulMaxScratch = std::size_t(1) << 20;
  /// Smallest product size (`|a|·|b|`) that takes the atom-ranked keyed multiply.
  inline constexpr std::size_t kMulKeyedMin = 32;

  inline Poly operator*(const Poly &a, const Poly &b)
  {
    const int ns = a.nsym ? a.nsym : b.nsym;
    if (a.terms.empty() || b.terms.empty()) {
      NT_STAT_ADD(mul_empty, 1);
      return Poly(ns);
    }
    assert(a.nsym == b.nsym); // both carry terms ⇒ symbol spaces must match; see operator+ (debug-only)
    const std::size_t na = a.terms.size(), nb = b.terms.size();
    NT_STAT_ADD(mul_calls, 1);
    NT_STAT_ADD(mul_prod_terms, na * nb);

    // Emit the product monomial ma·mb (coefficient ca·cb) into scratch `s`, built IN PLACE (no
    // allocation per product term).
    auto emit = [ns](PolyScratch &s, const Mono &ma, Cx ca, const Mono &mb, Cx cb) {
      auto &slot = s.emplace_back(Mono{}, ca * cb);
      Mono &m = slot.first;
      // Fieldwise exponent add. Fast path: both operands inline ⇒ `packed[w] + packed[w]` IS the
      // per-symbol sum whenever no 5-bit field carries out (SWAR carry-out test against the field
      // top-bit mask) — two 64-bit adds replace the nsym unpack/shift/mask/repack round trips of
      // the innermost loop of the innermost operation. Exact integer arithmetic: any carry (a
      // field sum > 31) falls back to the per-symbol path, which spills to the heap, so values and
      // ordering are bit-identical in every case.
      bool fast = !ma.e.overflow && !mb.e.overflow;
      if (fast) {
        // `wa`/`wb`, not `a`/`b`: those name this operator's two POLYNOMIAL operands in the enclosing
        // scope, and these are one 64-bit word of the packed exponent vectors of one monomial each.
        for (int word = 0; word < 2; ++word) {
          const std::uint64_t wa = ma.e.packed[word], wb = mb.e.packed[word], sum = wa + wb;
          if (((wa & wb) | ((wa | wb) & ~sum)) & MonoExp::kFieldTop) {
            fast = false;
            m.e.packed = {0, 0};
            break;
          }
          m.e.packed[word] = sum;
        }
      }
      if (!fast)
        for (int k = 0; k < ns; ++k)
          m.e[k] = ma.e[k] + mb.e[k]; // packed exponents: set each directly
      // Only ask for capacity when the merge would overflow the inline buffer — most monomials carry
      // NO atoms (an unconditional reserve() here cost ~7% of the run).
      const std::size_t nat = ma.atoms.size() + mb.atoms.size();
      if (nat > kMonoAtomInline) m.atoms.reserve(nat);
      std::size_t i = 0, j = 0; // merge the two sorted atom multisets
      while (i < ma.atoms.size() && j < mb.atoms.size())
        m.atoms.push_back(ma.atoms[i] <= mb.atoms[j] ? ma.atoms[i++] : mb.atoms[j++]);
      while (i < ma.atoms.size())
        m.atoms.push_back(ma.atoms[i++]);
      while (j < mb.atoms.size())
        m.atoms.push_back(mb.atoms[j++]);
    };

    // A factor that is a single constant term (a γ or C matrix entry in the Dirac fold) leaves every
    // monomial of the other factor unchanged, so the product is already sorted and distinct: copy the
    // terms, multiply the coefficients in the general path's operand order (ca·cb), and drop exact-zero
    // products as from_scratch would. Bit-identical to the scratch path, without the scratch.
    if (nb == 1 && Poly::isConstant(b)) {
      NT_STAT_ADD(mul_const, 1);
      Poly r(ns);
      r.terms.reserve(na);
      const Cx cb = b.terms[0].second;
      for (const auto &[ma, ca] : a.terms) {
        const Cx c = ca * cb;
        if (!(c.re == 0 && c.im == 0)) r.terms.push_back({ma, c});
      }
      return r;
    }
    if (na == 1 && Poly::isConstant(a)) {
      NT_STAT_ADD(mul_const, 1);
      Poly r(ns);
      r.terms.reserve(nb);
      const Cx ca = a.terms[0].second;
      for (const auto &[mb, cb] : b.terms) {
        const Cx c = ca * cb;
        if (!(c.re == 0 && c.im == 0)) r.terms.push_back({mb, c});
      }
      return r;
    }

    // Atom-free, inline-exponent operands (the Dirac fold and most contraction steps): a product
    // monomial is fully described by its packed exponent sum, so emit 24-byte keys plus a coefficient
    // array and build a Mono only for each surviving output term. The keys are emitted in the scratch
    // path's order and compared exactly as from_scratch compares atom-free inline monomials, so the
    // sort permutation and every like-term sum are identical. A field carry (an exponent > 31) needs
    // the heap representation and falls back to the scratch path below.
    // Operands carrying atoms take the same keyed product with the atom multiset ranked (see
    // mulKeyed); its setup only pays off on larger products, so small ones stay on the scratch path.
    if (na * nb <= kMulMaxScratch) {
      if (Poly::atomFreeInline(a) && Poly::atomFreeInline(b)) {
        if (auto r = Poly::mulKeyedAtomFree(a, b)) return std::move(*r);
      } else if (na * nb >= kMulKeyedMin) {
        if (auto r = Poly::mulKeyed(a, b)) return std::move(*r);
      }
    }

    if (na * nb <= kMulMaxScratch) { // unblocked path — the common case
      PolyScratch s;
      s.reserve(na * nb);
      for (const auto &[ma, ca] : a.terms)
        for (const auto &[mb, cb] : b.terms)
          emit(s, ma, ca, mb, cb);
      return Poly::from_scratch(ns, std::move(s));
    }

    // Blocked: chunk the outer operand `a` so peak scratch is ~chunk·nb ≤ kMulMaxScratch, and fold the
    // per-chunk collapsed polynomials with operator+ (a linear merge that combines like terms again).
    NT_STAT_ADD(mul_blocked, 1);
    const std::size_t chunk = std::max<std::size_t>(1, kMulMaxScratch / nb);
    Poly acc(ns);
    for (std::size_t i0 = 0; i0 < na; i0 += chunk) {
      const std::size_t i1 = std::min(na, i0 + chunk);
      PolyScratch s;
      s.reserve((i1 - i0) * nb);
      for (std::size_t i = i0; i < i1; ++i) {
        const auto &[ma, ca] = a.terms[i];
        for (const auto &[mb, cb] : b.terms)
          emit(s, ma, ca, mb, cb);
      }
      Poly part = Poly::from_scratch(ns, std::move(s));
      acc = acc.terms.empty() ? std::move(part) : acc + part;
    }
    return acc;
  }

  [[gnu::noinline]] inline Poly Poly::mulAdd(const Poly &x0, const Poly &y0, const Poly &x1, const Poly &y1)
  {
    // Only a sum of two non-trivial products gains: an empty or constant factor already has a
    // scratch-free path in operator*, and operator+ moves an empty side.
    auto keyable = [](const Poly &x, const Poly &y) {
      auto trivial = [](const Poly &p) { return p.terms.empty() || isConstant(p); };
      return !trivial(x) && !trivial(y) && x.terms.size() * y.terms.size() <= kMulMaxScratch && atomFreeInline(x) &&
             atomFreeInline(y);
    };
    KeyedTerms t0, t1;
    if (!(keyable(x0, y0) && keyable(x1, y1) && keyedAtomFreeTerms(x0, y0, t0) && keyedAtomFreeTerms(x1, y1, t1)))
      return x0 * y0 + x1 * y1;
    const int ns = x0.nsym ? x0.nsym : (y0.nsym ? y0.nsym : (x1.nsym ? x1.nsym : y1.nsym));
    if (t0.empty()) return fromKeyed(ns, t1.data(), t1.size());
    if (t1.empty()) return fromKeyed(ns, t0.data(), t0.size());
    NT_STAT_ADD(add_calls, 1);
    KeyedTerms m; // operator+'s merge, in key form
    m.reserve(t0.size() + t1.size());
    std::size_t i = 0, j = 0;
    while (i < t0.size() && j < t1.size()) {
      const KeyedTerm &u = t0[i], &v = t1[j];
      if (u.p0 != v.p0 ? u.p0 < v.p0 : u.p1 < v.p1)
        m.push_back(t0[i++]);
      else if (v.p0 != u.p0 ? v.p0 < u.p0 : v.p1 < u.p1)
        m.push_back(t1[j++]);
      else {
        const Cx s = u.c + v.c;
        if (!(s.re == 0 && s.im == 0)) m.push_back({u.p0, u.p1, s});
        ++i;
        ++j;
      }
    }
    while (i < t0.size())
      m.push_back(t0[i++]);
    while (j < t1.size())
      m.push_back(t1[j++]);
    return fromKeyed(ns, m.data(), m.size());
  }

  /// @brief The @ref divThroughMonomialAtoms pass-through test. True ⇒ the rebuild is the identity.
  inline bool dmaIsNoop(const Poly &p, const std::vector<Poly> &atomDen)
  {
    if (atomDen.empty()) return true;
    for (const auto &kv : p.terms)
      if (!kv.first.atoms.empty()) return false;
    return true; // no atom on any term (the common state after cancellation) ⇒ nothing can cancel
  }

  inline Poly dmaRebuild(const Poly &p, const std::vector<Poly> &atomDen)
  {
    PolyScratch out;
    out.reserve(p.terms.size());
    for (const auto &[m, c] : p.terms) {
      MonoExp e = m.e;
      Cx coeff = c;
      MonoAtoms keep;
      keep.reserve(m.atoms.size());
      for (const auto &aid : m.atoms) {
        bool cancelled = false;
        if (aid >= 0 && aid < (int)atomDen.size()) {
          const Poly &D = atomDen[aid];
          if (D.terms.size() == 1) { // monomial denominator → may cancel
            const auto &dm = *D.terms.begin();
            const MonoExp &d = dm.first.e;
            const Cx dc = dm.second;
            bool dominates = dm.first.atoms.empty();
            for (int k = 0; dominates && k < p.nsym; ++k)
              if (e[k] < d[k]) dominates = false;
            if (dominates) {
              for (int k = 0; k < p.nsym; ++k)
                e[k] -= d[k];
              // a stored monomial denominator never has a zero coefficient
              assert(dc.re * dc.re + dc.im * dc.im != 0.0);
              coeff = coeff / dc;
              cancelled = true;
            }
          }
        }
        if (!cancelled) keep.push_back(aid);
      }
      // keep stays sorted because m.atoms was sorted and we only dropped elements
      if (!(coeff.re == 0 && coeff.im == 0)) out.push_back({Mono{std::move(e), std::move(keep)}, coeff});
    }
    return Poly::from_scratch(p.nsym, std::move(out));
  }

  /// @brief Cancel each numerator monomial against any atom whose denominator is a single monomial.
  ///
  /// `atomDen[aid]` is the atom's denominator polynomial `k²`. If it is a single monomial
  /// `c·∏ x^d`, then one power of the atom `1/D` cancels whenever the numerator exponents dominate
  /// `d` componentwise: subtract `d`, divide the coefficient by `c`, drop one atom instance. Repeat
  /// per atom occurrence. Atoms with a non-monomial denominator (shifted lines) are left intact here
  /// and handed to @ref divThroughPolyAtoms, which trial-divides them into the numerator; only an atom
  /// surviving both passes reaches the lowering as an `inv` env slot. Value-preserving, frame-agnostic.
  ///
  /// Split into a no-op TEST + a REBUILD so the `const Poly&` and `Poly&&` overloads share both and
  /// cannot drift apart. The `&&` overload exists because the pass-through fires on ~95% of calls, and
  /// `return p` on a `const&` deep-copies — once per output index of every `eliminate` step.
  inline Poly divThroughMonomialAtoms(const Poly &p, const std::vector<Poly> &atomDen)
  {
    NT_STAT_ADD(dma_calls, 1);
    if (dmaIsNoop(p, atomDen)) {
      NT_STAT_ADD(dma_noop, 1);
      return p;
    }
    return dmaRebuild(p, atomDen);
  }

  /// Rvalue overload: identical decision, but the pass-through case MOVES instead of deep-copying.
  inline Poly divThroughMonomialAtoms(Poly &&p, const std::vector<Poly> &atomDen)
  {
    NT_STAT_ADD(dma_calls, 1);
    if (dmaIsNoop(p, atomDen)) {
      NT_STAT_ADD(dma_noop, 1);
      return std::move(p);
    }
    return dmaRebuild(p, atomDen);
  }

  /// @brief The @ref reduce_units pass-through test: no term carries any group's LAST component at
  ///        power >= 2, so the work-stack rebuild would be the identity (`p` is already sorted and
  ///        combined). Fires constantly — `eliminate`'s in-step reduction calls this on every
  ///        intermediate, most of which are already reduced.
  inline bool reduceUnitsIsNoop(const Poly &p, const std::vector<std::vector<int>> &groups)
  {
    for (const auto &kv : p.terms)
      for (const auto &g : groups)
        if (!g.empty() && kv.first.e[g.back()] >= 2) return false;
    return true;
  }

  /// Keyed form of @ref reduceUnitsRebuild for inline exponents. The rewrite never touches a term's
  /// atoms, so a work item is its packed exponents plus the index of the source term whose atoms it
  /// carries, and a Mono is built only per output term. Pushes, pops, the output emission order, the
  /// sort comparator and the like-term sums are exactly those of the generic rebuild, so the result is
  /// bit-identical. Returns false (with `r` untouched: it is written only on success) when an exponent
  /// would leave the inline range; the caller then runs the generic rebuild from scratch.
  inline bool reduceUnitsRebuildKeyed(const Poly &p, const std::vector<std::vector<int>> &groups, Poly &r)
  {
    for (const auto &g : groups)
      for (int k : g)
        if (k >= MonoExp::kInlineSyms) return false;
    for (const auto &kv : p.terms)
      if (kv.first.e.overflow) return false;
    auto field = [](const std::array<std::uint64_t, 2> &w, int k) {
      return static_cast<int>((w[MonoExp::wordOf(k)] >> MonoExp::shiftOf(k)) & MonoExp::kMaxExp);
    };
    auto unit = [](int k) { return std::uint64_t(1) << MonoExp::shiftOf(k); };
    struct Item {
      std::array<std::uint64_t, 2> e;
      std::uint32_t src;
      Cx c;
    };
    struct Key {
      std::uint64_t p0, p1;
      std::uint32_t idx;
    };
    std::vector<Item> work;
    work.reserve(p.terms.size());
    for (std::size_t t = 0; t < p.terms.size(); ++t)
      work.push_back({p.terms[t].first.e.packed, static_cast<std::uint32_t>(t), p.terms[t].second});
    std::vector<Key> keys;
    std::vector<std::uint32_t> outSrc;
    std::vector<Cx> outC;
    while (!work.empty()) {
      NT_STAT_ADD(ru_work, 1);
      const Item it = work.back();
      work.pop_back();
      int groupIdx = -1;
      for (int gIdx = 0; gIdx < (int)groups.size(); ++gIdx)
        if (!groups[gIdx].empty() && field(it.e, groups[gIdx].back()) >= 2) {
          groupIdx = gIdx;
          break;
        }
      if (groupIdx < 0) {
        keys.push_back({it.e[0], it.e[1], static_cast<std::uint32_t>(keys.size())});
        outSrc.push_back(it.src);
        outC.push_back(it.c);
        continue;
      }
      const std::vector<int> &group = groups[groupIdx];
      const int last = group.back();
      std::array<std::uint64_t, 2> base = it.e;
      base[MonoExp::wordOf(last)] -= 2 * unit(last);       // U_last^2 -> 1 - Σ_{μ<last} Uμ^2
      work.push_back({base, it.src, it.c});                // the "+1" branch
      for (std::size_t i = 0; i + 1 < group.size(); ++i) { // the "-Uμ^2" branches
        if (field(base, group[i]) + 2 > MonoExp::kMaxExp) return false;
        std::array<std::uint64_t, 2> shifted = base;
        shifted[MonoExp::wordOf(group[i])] += 2 * unit(group[i]);
        work.push_back({shifted, it.src, Cx{-it.c.re, -it.c.im}});
      }
    }
    auto atomsOf = [&](const Key &k) -> const MonoAtoms & { return p.terms[outSrc[k.idx]].first.atoms; };
    auto less = [&](const Key &x, const Key &y) {
      if (x.p0 != y.p0) return x.p0 < y.p0;
      if (x.p1 != y.p1) return x.p1 < y.p1;
      return atomsOf(x) < atomsOf(y);
    };
    bool sorted = true;
    for (std::size_t k = 1; sorted && k < keys.size(); ++k)
      sorted = less(keys[k - 1], keys[k]);
    if (!sorted) std::sort(keys.begin(), keys.end(), less);
    NT_STAT_ADD(fs_calls, 1);
    NT_STAT_ADD(fs_terms_in, keys.size());
    r = PolyFactory::zero(p.nsym);
    r.terms.reserve(keys.size());
    for (const Key &k : keys) {
      const Cx c = outC[k.idx];
      if (c.re == 0 && c.im == 0) continue;
      if (!r.terms.empty()) {
        const Mono &back = r.terms.back().first;
        if (back.e.packed[0] == k.p0 && back.e.packed[1] == k.p1 && back.atoms == atomsOf(k)) {
          Cx &acc = r.terms.back().second;
          acc = acc + c;
          if (acc.re == 0 && acc.im == 0) r.terms.pop_back();
          continue;
        }
      }
      r.terms.emplace_back();
      r.terms.back().first.e.packed = {k.p0, k.p1};
      r.terms.back().first.atoms = atomsOf(k);
      r.terms.back().second = c;
    }
    return true;
  }

  inline Poly reduceUnitsRebuild(const Poly &p, const std::vector<std::vector<int>> &groups)
  {
    {
      Poly r;
      if (reduceUnitsRebuildKeyed(p, groups, r)) return r;
    }
    PolyScratch out;
    std::vector<std::tuple<MonoExp, MonoAtoms, Cx>> work;
    for (const auto &[m, c] : p.terms)
      work.push_back({m.e, m.atoms, c});
    while (!work.empty()) {
      NT_STAT_ADD(ru_work, 1);
      auto [e, atoms, c] = std::move(work.back());
      work.pop_back();
      // find a unit group whose LAST component still has power >= 2 (the rewrite target)
      int groupIdx = -1;
      for (int gIdx = 0; gIdx < (int)groups.size(); ++gIdx)
        if (!groups[gIdx].empty() && e[groups[gIdx].back()] >= 2) {
          groupIdx = gIdx;
          break;
        }
      if (groupIdx < 0) {
        out.push_back({Mono{std::move(e), std::move(atoms)}, c});
        continue;
      }
      const std::vector<int> &group = groups[groupIdx];
      const int last = group.back();
      MonoExp base = e;
      base[last] -= 2;                                     // U_last^2 -> 1 - Σ_{μ<last} Uμ^2
      work.push_back({base, atoms, c});                    // the "+1" branch
      for (std::size_t i = 0; i + 1 < group.size(); ++i) { // the "-Uμ^2" branches
        MonoExp shifted = base;
        shifted[group[i]] += 2;
        work.push_back({std::move(shifted), atoms, Cx{-c.re, -c.im}});
      }
    }
    return Poly::from_scratch(p.nsym, std::move(out));
  }

  /// Shared preamble of both @ref reduce_units overloads: the debug-only index validation. Kept as a
  /// separate function so the assert loop is written once; compiles away in release builds.
  inline void reduceUnitsCheckGroups([[maybe_unused]] const Poly &p,
                                     [[maybe_unused]] const std::vector<std::vector<int>> &groups)
  {
    // every group entry is a symbol index, so it must address a valid component slot `e[idx]`
    for (const auto &g : groups)
      for ([[maybe_unused]] int idx : g)
        assert(idx >= 0 && idx < p.nsym);
  }

  /// @brief Apply unit-vector constraints `Σ_μ Uμ² = 1` to reduce each unit group's LAST component to
  ///        power ≤ 1: `U_last² → 1 − Σ_{μ<last} Uμ²`. A `group` is the list of symbol indices of one
  ///        unit direction's components (e.g. the loop direction `{U0,U1,U2}` with `U0²+U1²+U2²=1`, or a
  ///        `{cos,sin}` pair). This is the general form of `sin²→1−cos²` and is the crux of the numeric
  ///        backend's compactness: it (a) collapses the bare-loop denominator `Σ(l1·Uμ)² = l1²·ΣUμ²` to
  ///        the **monomial `l1²`** so @ref divThroughMonomialAtoms cancels it, and
  ///        (b) collapses the `U·U` factors transverse projectors generate. Value-preserving;
  ///        terminates because each rewrite strictly lowers the last component's exponent.
  ///
  /// Split into a no-op TEST + a REBUILD so the `const Poly&` and `Poly&&` overloads below share
  /// both. The `&&` overload matters because the pass-through fires on ~88% of calls and `return p`
  /// on a `const&` deep-copies the whole polynomial; see @ref divThroughMonomialAtoms.
  inline Poly reduce_units(const Poly &p, const std::vector<std::vector<int>> &groups)
  {
    if (groups.empty()) return p; // NOT counted as a call
    NT_STAT_ADD(ru_calls, 1);
    reduceUnitsCheckGroups(p, groups);
    if (reduceUnitsIsNoop(p, groups)) {
      NT_STAT_ADD(ru_noop, 1);
      return p;
    }
    return reduceUnitsRebuild(p, groups);
  }

  /// Rvalue overload: identical decision, but both pass-through cases MOVE instead of deep-copying.
  inline Poly reduce_units(Poly &&p, const std::vector<std::vector<int>> &groups)
  {
    if (groups.empty()) return std::move(p); // NOT counted as a call
    NT_STAT_ADD(ru_calls, 1);
    reduceUnitsCheckGroups(p, groups);
    if (reduceUnitsIsNoop(p, groups)) {
      NT_STAT_ADD(ru_noop, 1);
      return std::move(p);
    }
    return reduceUnitsRebuild(p, groups);
  }

  /// The @ref divThroughPolyAtoms pass-through test: no term carries an atom whose denominator is
  /// multi-term with an atom-free leading term, so no trial division can run. The full pass then only
  /// regroups and re-sorts the (already canonical) terms and rebuilds each coefficient as `0 + c`.
  inline bool dpaIsNoop(const Poly &p, const std::vector<Poly> &atomDen)
  {
    for (const auto &kv : p.terms)
      for (const auto aid : kv.first.atoms)
        if (aid >= 0 && aid < (int)atomDen.size()) {
          const Poly &D = atomDen[(std::size_t)aid];
          if (D.terms.size() >= 2 && D.terms.back().first.atoms.empty()) return false;
        }
    return true;
  }

  /// Rvalue overload: on a pass-through, normalise the coefficients in place (`0 + c` turns a −0.0
  /// component into +0.0, exactly as the full pass does) instead of regrouping and re-sorting.
  inline Poly divThroughPolyAtoms(Poly &&p, const std::vector<Poly> &atomDen)
  {
    if (!dpaIsNoop(p, atomDen)) return divThroughPolyAtoms(static_cast<const Poly &>(p), atomDen);
    NT_STAT_ADD(dpa_calls, 1);
    NT_STAT_ADD(dpa_noop, 1);
    for (auto &kv : p.terms)
      kv.second = Cx{0, 0} + kv.second;
    return std::move(p);
  }

  /// Terms without inverse atoms: distinct exponents in increasing order, with their coefficients.
  using ExpTerms = std::vector<std::pair<MonoExp, Cx>>;

  /// The larger of |re| and |im|, the size of a coefficient in the tolerance tests.
  inline double maxPart(const Cx &c) { return std::max(std::fabs(c.re), std::fabs(c.im)); }

  /// The number that @ref mayDivide puts in for symbol `k`, to a power: generic, but close to 1, so that all monomials
  /// have about the same size.
  inline double genericPower(int k, int power)
  {
    static const auto value = [](int symbol) { return 0.9 + 0.2 * std::fmod((symbol + 1) * 0.6180339887498949, 1.0); };
    static const auto table = [] {
      std::array<std::array<double, MonoExp::kMaxExp + 1>, MonoExp::kInlineSyms> powers{};
      for (int symbol = 0; symbol < MonoExp::kInlineSyms; ++symbol)
        for (int n = 0; n <= MonoExp::kMaxExp; ++n)
          powers[(std::size_t)symbol][(std::size_t)n] = std::pow(value(symbol), n);
      return powers;
    }();
    if (k < MonoExp::kInlineSyms && power >= 0 && power <= MonoExp::kMaxExp)
      return table[(std::size_t)k][(std::size_t)power];
    return std::pow(value(k), power);
  }

  /// @brief A quick test for a division: false if D does not divide G, true if it may.
  ///
  /// If D divides G, this stays true with numbers for all symbols but one. The remainder of the division in that
  /// symbol costs a few operations per term of G, whereas @ref exactQuotient notices one only at its end.
  /// @param G the dividend
  /// @param D the denominator, without atoms
  /// @param nsym the number of symbols
  inline bool mayDivide(const ExpTerms &G, const Poly &D, int nsym)
  {
    // The first symbol of D. The lex-largest term has its highest power.
    const MonoExp &lead = D.terms.back().first.e;
    int x = 0;
    while (x < nsym && lead.get(x) == 0)
      ++x;
    if (x == nsym) return true;
    const int degree = lead.get(x);

    // The coefficients of the powers of x, and the sums of the absolute values that go into them
    struct Coefficient {
      Cx value{0, 0};
      double size = 0;
    };
    const auto coefficients = [&](const auto &terms, const auto &exponents) {
      std::vector<Coefficient> result;
      for (const auto &[monomial, c] : terms) {
        const MonoExp &e = exponents(monomial);
        double number = 1;
        for (int k = 0; k < nsym; ++k)
          if (k != x) number *= genericPower(k, e.get(k));
        const auto power = (std::size_t)e.get(x);
        if (power >= result.size()) result.resize(power + 1);
        result[power].value = result[power].value + Cx{c.re * number, c.im * number};
        result[power].size += (std::fabs(c.re) + std::fabs(c.im)) * number;
      }
      return result;
    };
    const auto d = coefficients(D.terms, [](const Mono &m) -> const MonoExp & { return m.e; });
    auto g = coefficients(G, [](const MonoExp &e) -> const MonoExp & { return e; });
    const Coefficient &leading = d[(std::size_t)degree];
    const double leadingSize = maxPart(leading.value);
    if (leadingSize == 0) return true;
    for (int power = (int)g.size() - 1; power >= degree; --power) {
      const Cx quotient = g[(std::size_t)power].value / leading.value;
      const double size = g[(std::size_t)power].size / leadingSize;
      for (int k = 0; k < degree; ++k) {
        Coefficient &rest = g[(std::size_t)(power - degree + k)];
        rest.value = rest.value - quotient * d[(std::size_t)k].value;
        rest.size += size * d[(std::size_t)k].size;
      }
    }
    for (int k = 0; k < degree && k < (int)g.size(); ++k)
      if (maxPart(g[(std::size_t)k].value) > kDivisionRejectRelTol * g[(std::size_t)k].size) return false;
    return true;
  }

  /// @brief Exact division G / D in lex order, a valid monomial order.
  ///
  /// The remainder is never stored: it is G minus the products of the quotient so far with the terms of D. For each
  /// term of D these products come in decreasing order, as the terms of the quotient do, so the next term of the
  /// remainder is the largest of what is next in G and in these sequences.
  /// @param G the dividend
  /// @param D the denominator, without atoms and with at least two terms
  /// @param tol coefficients of the remainder below this are zero
  /// @return the quotient; none as soon as a term of the remainder is not divisible by the leading one of D
  inline std::optional<ExpTerms> exactQuotient(const ExpTerms &G, const Poly &D, double tol)
  {
    const auto &[leadMono, leadCoeff] = D.terms.back(); // sorted by Mono, so the lex-largest
    struct Products {
      const std::pair<Mono, Cx> *term; // of D
      std::size_t next = 0;            // in the quotient
      MonoExp e{};                     // of the product with that one, if it exists
    };
    std::vector<Products> products;
    for (std::size_t i = 0; i + 1 < D.terms.size(); ++i)
      products.push_back({&D.terms[i]});
    ExpTerms Q; // decreasing until the end
    for (auto g = G.rbegin();;) {
      const MonoExp *largest = g != G.rend() ? &g->first : nullptr;
      for (const Products &p : products)
        if (p.next < Q.size() && (!largest || *largest < p.e)) largest = &p.e;
      if (!largest) break;
      const MonoExp e = *largest;
      Cx c{0, 0};
      if (g != G.rend() && g->first == e) c = (g++)->second;
      for (Products &p : products) {
        if (p.next == Q.size() || p.e != e) continue;
        c = c - Q[p.next].second * p.term->second;
        if (++p.next < Q.size()) p.e = Q[p.next].first + p.term->first.e;
      }
      if (maxPart(c) < tol) continue;
      if (!leadMono.e.divides(e)) return std::nullopt;
      Q.push_back({e - leadMono.e, c / leadCoeff});
      for (Products &p : products)
        if (p.next + 1 == Q.size()) p.e = Q.back().first + p.term->first.e;
    }
    std::reverse(Q.begin(), Q.end());
    return Q;
  }

  /// @brief Cancel a MULTI-TERM inverse atom `1/D` against the numerator by exact polynomial division.
  ///
  /// @ref divThroughMonomialAtoms only cancels an atom whose denominator is a single **monomial**, and
  /// only term-by-term. A shifted line `k = l − q` has `k² = l² − 2 l·q + q²`, which is multi-term, yet
  /// Dirac-trace numerators routinely carry a factor of that very `k²`; this pass cancels it.
  ///
  /// Terms are grouped by their FULL atom multiset (so within a group every term carries the same
  /// atoms and the group is `G(x)·∏1/D_a`); each multi-term `D_a` is then divided out of `G` as often as
  /// its atom occurs. One that does not divide `G` does not divide a quotient of `G` either, so none has
  /// to be tried again.
  ///
  /// Exact and value-preserving: a division is only accepted when the remainder vanishes. "Vanishes"
  /// uses @ref kPolyDivRelTol, on the scale of the surrounding noise prune, against the dividend's
  /// largest coefficient — a numeric frame makes exact cancellations land at ~1e-16 relative, far
  /// inside it, and the polynomial already carries round-off at that scale.
  inline Poly divThroughPolyAtoms(const Poly &p, const std::vector<Poly> &atomDen)
  {
    NT_STAT_ADD(dpa_calls, 1);
    std::map<MonoAtoms, ExpTerms> byAtoms;
    for (const auto &[m, c] : p.terms) // sorted by exponents first, so each group is sorted
      byAtoms[m.atoms].push_back({m.e, Cx{0, 0} + c});

    const auto quotient = [&](const ExpTerms &G, const Poly &D) -> std::optional<ExpTerms> {
      if (G.empty() || D.terms.size() < 2 || !D.terms.back().first.atoms.empty()) return std::nullopt;
      double largest = 0;
      for (const auto &term : G)
        largest = std::max(largest, maxPart(term.second));
      const double tol = kPolyDivRelTol * largest;
      // Most divisions fail at the first term, and most others can be ruled out without doing them
      const auto lead = std::find_if(G.rbegin(), G.rend(), [&](const auto &term) { return maxPart(term.second) >= tol; });
      if ((lead != G.rend() && !D.terms.back().first.e.divides(lead->first)) || !mayDivide(G, D, p.nsym)) {
        NT_STAT_ADD(dpa_pref, 1);
        return std::nullopt;
      }
      NT_STAT_ADD(dpa_trials, 1);
      std::optional<ExpTerms> result = exactQuotient(G, D, tol);
      if (result) NT_STAT_ADD(dpa_exact, 1);
      return result;
    };

    PolyScratch out;
    for (auto &[atoms, G] : byAtoms) {
      MonoAtoms left;
      for (const MonoAtomT aid : atoms) { // equal ones are next to each other
        const bool tried = !left.empty() && left.back() == aid;
        std::optional<ExpTerms> result;
        if (!tried && aid >= 0 && aid < (int)atomDen.size()) result = quotient(G, atomDen[(std::size_t)aid]);
        if (result)
          G = std::move(*result);
        else
          left.push_back(aid);
      }
      for (auto &[e, c] : G)
        if (c.re != 0.0 || c.im != 0.0) out.push_back({Mono{std::move(e), left}, c});
    }
    return Poly::from_scratch(p.nsym, std::move(out));
  }

  // Polynomials with numbers.
  inline Poly operator*(double c, const Poly &p) { return PolyFactory::scaled(p, Cx{c, 0}); }
  inline Poly operator*(const Poly &p, double c) { return c * p; }
  inline Poly operator+(const Poly &p, double c) { return p + PolyFactory::constant(p.nsym, Cx{c, 0}); }
  inline Poly operator+(double c, const Poly &p) { return p + c; }
  inline Poly operator-(const Poly &p, double c) { return p + (-c); }
  inline Poly operator-(double c, const Poly &p) { return PolyFactory::constant(p.nsym, Cx{c, 0}) - p; }
  inline Poly operator-(const Poly &p) { return PolyFactory::zero(p.nsym) - p; }

  namespace pdetail
  {
    /// @brief Raw numeric evaluation: `x[i]` = user symbol i; `atomVal[aid]` = value of `1/D_aid`
    ///        (the caller supplies the reciprocal already evaluated). Prefer @ref Frame::eval, which
    ///        computes the atom values itself.
    inline Cx eval(const Poly &p, const std::vector<double> &x, const std::vector<double> &atomVal)
    {
      if (!p.terms.empty() && x.size() != static_cast<std::size_t>(p.nsym))
        NT_THROW(std::invalid_argument, ("eval: " + std::to_string(x.size()) + " symbol values for a polynomial in " +
                                         std::to_string(p.nsym) + " symbols")
                                            .c_str());
      Cx s{0, 0};
      for (const auto &[m, c] : p.terms) {
        double mon = 1.0;
        for (int k = 0; k < p.nsym; ++k)
          for (int j = 0; j < m.e[k]; ++j)
            mon *= x[k];
        for (int aid : m.atoms) {
          if (aid < 0 || static_cast<std::size_t>(aid) >= atomVal.size())
            NT_THROW(std::invalid_argument,
                     ("eval: the polynomial carries atom " + std::to_string(aid) + " (a projector's 1/k^2) but only " +
                      std::to_string(atomVal.size()) + " atom values were given")
                         .c_str());
          mon *= atomVal[aid];
        }
        s = s + Cx{c.re * mon, c.im * mon};
      }
      return s;
    }
  } // namespace pdetail

  /// @brief Does every monomial of @p p carry an EVEN power of fundamental symbol @p sym?
  ///
  /// Used to certify a finite-T kernel as Matsubara-even, which lets DiFfRG's
  /// `QuadratureIntegrator_fT` replace `kernel(+ω) + kernel(−ω)` with `2·kernel(ω)` — halving both
  /// the emitted device code and the Matsubara-sum work at runtime.
  ///
  /// A monomial is `c · ∏ x_k^{e_k} · ∏ 1/atomDen_a`, so evenness of the whole polynomial in `sym`
  /// needs BOTH this predicate and the same predicate on every `atomDen` the polynomial references
  /// — an odd denominator would flip sign just as an odd numerator power does. The caller owns that
  /// second half (it is the one holding the atom table); this function deliberately does not guess
  /// at it.
  ///
  /// The condition is SUFFICIENT, not necessary: odd terms that cancel between monomials would be
  /// reported as odd. That is the safe direction — a false "even" silently drops the odd half of
  /// the Matsubara sum and gives wrong physics with no diagnostic, whereas a false "odd" only
  /// forgoes an optimisation.
  inline bool poly_even_in(const Poly &p, int sym)
  {
    if (sym < 0) return false;
    for (const auto &[m, c] : p.terms) {
      (void)c;
      if (m.e.get(sym) % 2 != 0) return false;
    }
    return true;
  }

} // namespace numtracer::inline poly
