/// @file sun_net.hpp
/// @brief Numeric SU(N) factor contraction (any SU(N): colour, flavour, …) —
///        contracts a fully-contracted network of structure constants `f^{abc}`, symmetric tensors
///        `d^{abc}`, adjoint deltas `δ^{ab}`, fundamental generators `T^a` and fundamental deltas
///        `δ^{ij}` to a single (complex) number, at codegen time, so the kernel never instantiates an SU(N) tensor.
///
/// The group factor is just a number, so the generator computes it here (sparse contraction over
/// the SU(N) generators and structure constants) and emits a literal; only the result reaches the
/// kernel. (Generator-only — cold path: not part of any consumer kernel.)
///
/// This is a **general** SU(N) contraction: the group rank `N` is a *runtime* value, not a template
/// parameter. The contraction is generator-only (cold), so templating over `N` would buy no runtime
/// speed and would force a fixed enumeration of supported `N`; instead `N` is carried at run time and
/// the SU(N) data (generators + nonzero `f^{abc}`, `d^{abc}`) is built once per `N` and cached (@ref
/// sun_net_detail::sun_data_for). For the tabulated ranks `N ∈ {2,3}` the data is copied verbatim
/// from the validated typed-out @ref numtracer::sun::SUNData tables, so the folded values are byte-identical
/// to the typed path; for any other `N` it is built from the generalized-Gell-Mann construction
/// (@ref sun_net_detail::build_oracle, also the oracle the tables are tested against).
///
/// A network may carry several independent groups at once (e.g. colour SU(3) ⊗ flavour SU(2)).
/// Each @ref SUNFac is tagged with its group's rank `g` and the @ref SUN object that built it; groups
/// have disjoint label spaces, so the value factorises — @ref sun_value contracts each group
/// separately and multiplies.
#pragma once

#include "numtracer/core/config.hpp"     // NT_THROW (exception-optional guard for -fno-exceptions builds)
#include "numtracer/core/export.hpp"     // NUMTRACER_FUNC / NUMTRACER_DEFINE_BODIES (compiled vs header-only)
#include "numtracer/poly/tolerances.hpp" // kZeroSnapTol
#include "numtracer/sun/sun_data.hpp"    // SUNData<N> tables, Matrix<N>, Cx, sun_detail::FEntry

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <complex>
#include <map>
#include <mutex>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string> // the open-leg guard's diagnostic (assert_no_open_labels)
#include <utility>
#include <vector>

namespace numtracer::inline network
{

  /// @brief The structure a @ref SUNFac selects. The explicit 0–6 values are only for self-documentation;
  ///        no code outside this header depends on the specific numbers.
  enum class SUNFacKind : int {
    DeltaAdj = 0,  ///< `δ^{ab}` (adjoint Kronecker)
    F = 1,         ///< `f^{abc}` (structure constant)
    T = 2,         ///< `(T^a)_{ij}` (fundamental generator)
    DeltaFund = 3, ///< `δ^{ij}` (fundamental Kronecker)
    DiagFund = 4,  ///< `diag_fund(i,j;dr)` (fundamental group-diagonal dressing)
    DiagAdj = 5,   ///< `diag_adj(a,b;dr)` (adjoint group-diagonal dressing)
    D = 6,         ///< `d^{abc}` (totally symmetric tensor)
    EpsFund = 7,   ///< `ε_{i_1…i_N}` (fundamental Levi-Civita)
    FixedFund = 8, ///< `δ_{i c}` with a number `c` (a fundamental index fixed to one component)
  };

  /// @brief One factor of an SU(N) network.
  ///
  /// `kind` selects the structure; `g` is the group rank (e.g. 3 = SU(3) colour, 2 = SU(2) flavour),
  /// so one network can mix groups. The index fields carry adjoint (extent `N²−1`) or fundamental
  /// (extent `N`) labels depending on `kind`:
  ///   - `DeltaAdj`  `δ^{ab}`         : `a,b` adjoint
  ///   - `F`         `f^{abc}`        : `a,b,c` adjoint
  ///   - `D`         `d^{abc}`        : `a,b,c` adjoint
  ///   - `T`         `(T^a)_{ij}`     : `a` adjoint, `b = i` fund (row), `c = j` fund (col)
  ///   - `DeltaFund` `δ^{ij}`         : `a = i`, `b = j` fundamental
  ///   - `DiagFund`  `diag_fund(i,j)` : `a = i`, `b = j` fundamental — a δ^{ij} carrying a
  ///                                    *per-component* dressing, i.e. `diag(D_0..D_{N-1})`
  ///   - `DiagAdj`   `diag_adj(a,b)`  : `a,b` adjoint — a δ^{ab} carrying a per-component adjoint
  ///                                    dressing, i.e. `diag(D_0..D_{N²−2})`
  ///   - `EpsFund`   `ε_{i_1…i_N}`    : all `N` fundamental labels in `epsIndices`, with `ε_{12…N} = 1`
  ///   - `FixedFund` `δ_{i c}`        : `a = i` fundamental, `b = c` a component `0..N−1`, not a label
  ///
  /// `DiagFund`/`DiagAdj` are the *group-diagonal dressing* insertions: instead of folding to a
  /// constant, a net carrying them folds (via @ref sun_value_dressed) to a polynomial `Σ_a c_a D_a` over
  /// named runtime dressing symbols. The per-component dressing is carried by @ref SUNFac::componentDressing:
  /// entry `v` is the dressing-id for component `v`, or `-1` to *drop* that component (it contributes
  /// nothing). This lets the front-end dress only selected components (e.g. the Cartan directions of a
  /// condensate) and drop the rest — no dead terms. `componentDressing` is empty for every other kind.
  struct SUNFac {
    SUNFacKind kind;                    ///< which structure (see @ref SUNFacKind and the table above)
    int g;                              ///< group rank `N` (3 colour, 2 flavour, …)
    int a, b, c;                        ///< index labels (see the kind table above; `c` only for `F`, `D`, `T`)
    std::vector<int> componentDressing; ///< `DiagFund`/`DiagAdj` only: dressing-id per component (`-1` = drop)
    int group = 0;                      ///< the @ref SUN that made it: factors of different groups never contract

    std::vector<int> epsIndices = {}; ///< `EpsFund` only: its `N` labels

    /// Whether `c` is a label: only `f^{abc}`, `d^{abc}` and `T^a_{ij}` carry a third one; every other kind leaves it
    /// at -1.
    bool has_c() const { return kind == SUNFacKind::F || kind == SUNFacKind::D || kind == SUNFacKind::T; }
  };

  /// @brief A fully-contracted SU(N) network (every label appears exactly twice).
  ///
  /// Fundamental lines need no consistent direction: `T^a_{ij} T^b_{kj}` multiplies `T^a` by the transpose of `T^b`.
  using SUNNet = std::vector<SUNFac>;

  /// @brief One monomial of a dressed SU(N) value: a constant times a product of named dressing symbols.
  ///
  /// `dress` is a sorted list of dressing-ids — each names one runtime dressing `D^{dr}` (a
  /// `DiagFund`/`DiagAdj` component that survived the fold). A repeated id is a power. An empty
  /// `dress` is a plain constant.
  /// The codegen maps each id to a scalar dressing symbol and emits the standard `name(scale)` token.
  struct SUNTerm {
    Cx coeff{1.0, 0.0};
    std::vector<int> dress; ///< sorted dressing-ids (repetition = power)
  };

  /// @brief A dressed SU(N) value: `Σ_t coeff_t · Π D^{dr}` (a small polynomial over the named runtime
  ///        dressing symbols). With no `DiagFund`/`DiagAdj` factor it is a single constant term.
  using SUNPoly = std::vector<SUNTerm>;

  /// @brief An adjoint SU(N) index label (`a` in `f^{abc}`, `T^a`). Get fresh ones from
  ///        @ref SUN::adjoint; the `explicit` integer constructor is for generated code.
  struct AdjIndex {
    int id;
    int group = 0; ///< the @ref SUN that issued it (0: unchecked)
    constexpr explicit AdjIndex(int i, int grp = 0) : id(i), group(grp) {}
  };

  /// @brief A fundamental SU(N) index label (`i`, `j` in `T^a_{ij}`). Get fresh ones from
  ///        @ref SUN::fundamental. A distinct type from @ref AdjIndex, so the two cannot be swapped.
  struct FundIndex {
    int id;
    int group = 0; ///< the @ref SUN that issued it (0: unchecked)
    constexpr explicit FundIndex(int i, int grp = 0) : id(i), group(grp) {}
  };

  /// @brief An SU(N) group — colour, flavour, or any other — that hands out its index labels and
  ///        builds its factors. Functions similarly to a Frame as a factory of everything SU(N) (labels, factors,
  ///        networks, values).
  ///
  /// ```cpp
  /// nt::SUN su3(3);
  /// auto [a, b, c] = su3.adjoint<3>();
  /// auto [i, j]    = su3.fundamental<2>();
  /// Cx CFN = su3.value(su3.T(a, i, j) * su3.T(a, j, i));   // tr(T^a T^a) = (N^2 - 1)/2 = 4
  /// ```
  ///
  /// Labels are typed: an adjoint label in a fundamental slot does not compile. Each `SUN` object is
  /// its own group, so a net may mix several (colour SU(3) ⊗ flavour SU(2), or even two SU(3)s); their
  /// labels never contract with each other, and using one group's label in another's factor throws.
  /// The value of such a net is the product of the per-group values (@ref sun_value).
  class SUN
  {
  public:
    explicit SUN(int rank) : g_(rank), uid_(next_uid())
    {
      if (rank < 1) NT_THROW(std::invalid_argument, "SUN: the rank N must be at least 1");
    }
    SUN(const SUN &) = delete; // a copy would hand out the same labels twice
    SUN &operator=(const SUN &) = delete;

    int rank() const { return g_; }

    /// @p N fresh adjoint labels: `auto [a, b] = su3.adjoint<2>();`.
    template <int N> std::array<AdjIndex, N> adjoint() { return fresh<AdjIndex, N>(); }
    /// @p N fresh fundamental labels: `auto [i, j] = su3.fundamental<2>();`.
    template <int N> std::array<FundIndex, N> fundamental() { return fresh<FundIndex, N>(); }

    /// The structure constant `f^{abc}`.
    SUNFac f(AdjIndex a, AdjIndex b, AdjIndex c) const { return make(SUNFacKind::F, own(a), own(b), own(c)); }

    /// The totally symmetric tensor `d^{abc} = 2 tr({T^a, T^b} T^c)`, i.e. `{T^a, T^b} = δ^{ab}/N + d^{abc} T^c`.
    /// Vanishes identically for SU(2).
    SUNFac d(AdjIndex a, AdjIndex b, AdjIndex c) const { return make(SUNFacKind::D, own(a), own(b), own(c)); }

    /// The generator `(T^a)_{ij}` (normalised `tr(T^a T^b) = δ^{ab}/2`).
    SUNFac T(AdjIndex a, FundIndex i, FundIndex j) const { return make(SUNFacKind::T, own(a), own(i), own(j)); }

    /// The adjoint Kronecker `δ^{ab}`.
    SUNFac delta(AdjIndex a, AdjIndex b) const { return make(SUNFacKind::DeltaAdj, own(a), own(b), -1); }
    /// The fundamental Kronecker `δ_{ij}`.
    SUNFac delta(FundIndex i, FundIndex j) const { return make(SUNFacKind::DeltaFund, own(i), own(j), -1); }

    /// The fundamental Levi-Civita tensor `ε_{i_1…i_N}`, with `ε_{12…N} = 1`; it takes `N` labels.
    SUNFac eps(const std::vector<FundIndex> &indices) const
    {
      if (indices.size() != static_cast<std::size_t>(g_))
        NT_THROW(std::invalid_argument, ("SUN::eps: " + std::to_string(indices.size()) + " indices, but SU(" +
                                         std::to_string(g_) + ") needs " + std::to_string(g_))
                                            .c_str());
      SUNFac r = make(SUNFacKind::EpsFund, -1, -1, -1);
      for (const FundIndex i : indices)
        r.epsIndices.push_back(own(i));
      return r;
    }

    /// Fixes the index `i` of another factor to the component `component` (0-based): `T(a, i, j) * fixed(i, 0)` is
    /// the first row of `T^a`.
    SUNFac fixed(FundIndex i, int component) const
    {
      if (component < 0 || component >= g_)
        NT_THROW(std::invalid_argument, ("SUN::fixed: there is no component " + std::to_string(component) +
                                         " in the fundamental representation of SU(" + std::to_string(g_) + ")")
                                            .c_str());
      return make(SUNFacKind::FixedFund, own(i), component, -1);
    }

    /// A fundamental `δ_{ij}` carrying a per-component dressing (component → dressing id, `-1` = drop).
    SUNFac diag(FundIndex i, FundIndex j, std::vector<int> componentDressing) const
    {
      check_components(componentDressing.size(), static_cast<std::size_t>(g_));
      SUNFac r = make(SUNFacKind::DiagFund, own(i), own(j), -1);
      r.componentDressing = std::move(componentDressing);
      return r;
    }

    /// An adjoint `δ^{ab}` carrying a per-component dressing (component → dressing id, `-1` = drop).
    SUNFac diag(AdjIndex a, AdjIndex b, std::vector<int> componentDressing) const
    {
      check_components(componentDressing.size(), static_cast<std::size_t>(g_ * g_ - 1));
      SUNFac r = make(SUNFacKind::DiagAdj, own(a), own(b), -1);
      r.componentDressing = std::move(componentDressing);
      return r;
    }

    /// The value of a closed network of THIS group's factors (exact; complex in general).
    Cx value(const SUNNet &net) const;

  private:
    const int g_;   ///< group rank `N`
    const int uid_; ///< this group's identity, carried by its factors and labels
    int next_ = 0;  ///< next fresh label

    /// @brief Creates a unique id for each SUN object, so factors of different groups never contract.
    static int next_uid()
    {
      static std::atomic<int> n{0};
      return ++n;
    }

    /// @brief Fresh labels: `fresh<L, N>()` returns `N` distinct labels of type `L` (AdjIndex or FundIndex),
    /// each carrying this SUN's uid. These are guaranteed distinct from all previous labels of this SUN, and from all
    /// labels of any other SUN.
    template <class L, int N> std::array<L, N> fresh()
    {
      std::array<L, N> r = make_fresh<L, N>(std::make_integer_sequence<int, N>{});
      next_ += N;
      return r;
    }
    template <class L, int N, int... I> std::array<L, N> make_fresh(std::integer_sequence<int, I...>) const
    {
      return {L{next_ + I, uid_}...};
    }

    /// @brief Checks that the label @p x was issued by this SUN object and returns its integer id.
    template <class L> int own(L x) const
    {
      if (x.group != 0 && x.group != uid_)
        NT_THROW(std::invalid_argument, ("SUN: SU(" + std::to_string(g_) + ") factor built with a label (" +
                                         std::to_string(x.id) + ") issued by a different SU(N) group")
                                            .c_str());
      return x.id;
    }

    /// @brief Builds a factor of this SUN group with the given kind and labels.
    SUNFac make(SUNFacKind k, int a, int b, int c) const { return {k, g_, a, b, c, {}, uid_}; }

    /// @brief Checks that the per-component dressing vector has the right size for this SUN group (`N` for fundamental,
    /// `N²−1` for adjoint).
    void check_components(std::size_t got, std::size_t want) const
    {
      if (got != want)
        NT_THROW(std::invalid_argument, ("SUN::diag: componentDressing has " + std::to_string(got) +
                                         " entries, the representation has " + std::to_string(want) + " components")
                                            .c_str());
    }
  };

  /// @brief `x * y`: the product of SU(N) factors / networks (concatenation).
  inline SUNNet operator*(const SUNFac &x, const SUNFac &y) { return {x, y}; }
  inline SUNNet operator*(SUNNet x, const SUNFac &y)
  {
    x.push_back(y);
    return x;
  }
  inline SUNNet operator*(SUNNet x, const SUNNet &y)
  {
    x.insert(x.end(), y.begin(), y.end());
    return x;
  }

// The whole SU(N) contraction machinery (dynamic matrices, generator/f-table build+cache, group
// contraction) is internal to the generator: its bodies compile only in the library TU (or a
// header-only build). A normal consumer sees just the SUNFac/SUNNet types + SUN builders above and
// links the sun_value* entry points declared below. See core/export.hpp.
#if NUMTRACER_DEFINE_BODIES
  namespace sun_net_detail
  {

    /// @brief A runtime-sized N×N complex matrix (row-major) for the cold generator path.
    ///
    /// The typed-out tables (`sun/sun_data.hpp`) use the stack-allocated, compile-time-sized
    /// @ref numtracer::Matrix; here `N` is a runtime value, so a heap-backed dynamic matrix is used instead.
    /// Generator-only, so the heap allocation and lack of unrolling are irrelevant.
    struct DynMat {
      int n = 0;                              ///< Dimension `N`.
      std::vector<std::complex<double>> data; ///< Row-major element storage (`n*n`).
      DynMat() = default;
      explicit DynMat(int N) : n(N), data(N * N) {}
      std::complex<double> &operator()(int i, int j) { return data[i * n + j]; }
      std::complex<double> operator()(int i, int j) const { return data[i * n + j]; }
    };

    /// @brief Matrix product, skipping structurally zero entries of the left operand (generators are sparse).
    inline DynMat dmatmul(const DynMat &x, const DynMat &y)
    {
      DynMat r(x.n);
      for (int i = 0; i < x.n; ++i)
        for (int k = 0; k < x.n; ++k) {
          const std::complex<double> xik = x(i, k);
          if (xik == std::complex<double>{0, 0}) continue;
          for (int j = 0; j < x.n; ++j)
            r(i, j) += xik * y(k, j);
        }
      return r;
    }

    /// @brief Matrix trace.
    inline std::complex<double> dtrace(const DynMat &x)
    {
      std::complex<double> t{0, 0};
      for (int i = 0; i < x.n; ++i)
        t += x(i, i);
      return t;
    }

    /// @brief Transpose.
    inline DynMat transpose(const DynMat &x)
    {
      DynMat r(x.n);
      for (int i = 0; i < x.n; ++i)
        for (int j = 0; j < x.n; ++j)
          r(j, i) = x(i, j);
      return r;
    }

    /// @brief The trace of `x` times each of the matrices @p factors, from their nonzero entries only.
    ///
    /// A generator has at most `N` of its `N²` entries, so the `f` and `d` tables of a large `N` take far less time
    /// than with full products. The terms are added in the order of `dtrace(dmatmul(x, factor))`.
    class SparseTraces
    {
    public:
      explicit SparseTraces(const std::vector<DynMat> &factors)
      {
        for (const DynMat &m : factors) {
          std::vector<Entry> &nonzero = entries_.emplace_back();
          for (int i = 0; i < m.n; ++i)
            for (int k = 0; k < m.n; ++k)
              if (m(k, i) != std::complex<double>{0, 0}) nonzero.push_back({i, k, m(k, i)});
        }
      }
      /// @brief `tr(x · factors[n])`.
      std::complex<double> operator()(const DynMat &x, std::size_t n) const
      {
        std::complex<double> trace{0, 0}, diagonal{0, 0}; // `diagonal`: the element (i, i) of the product
        int i = 0;
        for (const Entry &e : entries_[n]) {
          if (e.i != i) {
            trace += diagonal;
            diagonal = {0, 0};
            i = e.i;
          }
          diagonal += x(e.i, e.k) * e.value;
        }
        return trace + diagonal;
      }

    private:
      struct Entry {
        int i, k; ///< `factor(k, i)`
        std::complex<double> value;
      };
      std::vector<std::vector<Entry>> entries_;
    };

    /// @brief Disjoint-set (union-find) over index labels, with path-halving on `find`.
    ///
    /// A δ (or a diagonal-dressing δ) identifies its two indices; `find` returns a label's class
    /// representative, so every SU(N) label sharing a class is one contracted index. Adjoint and
    /// fundamental labels are disjoint integers, so they never merge across sectors. Shared by both
    /// @ref contract_group and @ref contract_group_dressed (identical index-identification step).
    struct UnionFind {
      std::vector<int> par; ///< parent pointers; a root is its own parent
      explicit UnionFind(int maxLabel) : par(maxLabel + 1)
      {
        for (int i = 0; i <= maxLabel; ++i)
          par[i] = i;
      }
      int find(int x)
      {
        while (par[x] != x) {
          par[x] = par[par[x]];
          x = par[x];
        }
        return x;
      }
      void unite(int x, int y) { par[find(x)] = find(y); }
    };

    /// @brief The nonzero entries of one rank-3 adjoint tensor, grouped by the components that are already fixed.
    ///
    /// For each set of at most two fixed slots, the entries are grouped by the values in these slots. Within a
    /// group they keep the order of the table, so a sum over a group adds its terms in the same order as a sum
    /// over the whole table that skips the entries which do not match.
    class StructIndex
    {
    public:
      StructIndex() = default;
      StructIndex(const std::vector<sun::sun_detail::FEntry> &table, int adim) : adim_(adim)
      {
        for (int fixed = 0; fixed < 7; ++fixed) {
          Groups &g = groups_[fixed];
          g.start.assign(static_cast<std::size_t>(adim) * adim + 1, 0);
          for (const auto &e : table)
            ++g.start[key(fixed, e.a, e.b, e.c) + 1];
          for (std::size_t k = 1; k < g.start.size(); ++k)
            g.start[k] += g.start[k - 1];
          std::vector<std::size_t> next(g.start.begin(), g.start.end() - 1);
          g.entries.resize(table.size());
          for (const auto &e : table)
            g.entries[next[key(fixed, e.a, e.b, e.c)]++] = e;
        }
      }

      /// @brief The entries that agree with @p a, @p b, @p c in the slots set in the bit mask @p fixed (1: a, 2: b,
      ///        4: c), as a pointer range. With all three fixed, the third slot is not compared.
      std::pair<const sun::sun_detail::FEntry *, const sun::sun_detail::FEntry *> matching(int fixed, int a, int b,
                                                                                         int c) const
      {
        if (fixed == 7) fixed = 3;
        const Groups &g = groups_[fixed];
        const std::size_t k = key(fixed, a, b, c);
        return {g.entries.data() + g.start[k], g.entries.data() + g.start[k + 1]};
      }

    private:
      struct Groups {
        std::vector<std::size_t> start;                ///< group `k` is `entries[start[k]] … entries[start[k+1]-1]`
        std::vector<sun::sun_detail::FEntry> entries;
      };
      std::size_t key(int fixed, int a, int b, int c) const
      {
        std::size_t k = 0;
        if (fixed & 1) k = static_cast<std::size_t>(a);
        if (fixed & 2) k = k * adim_ + static_cast<std::size_t>(b);
        if (fixed & 4) k = k * adim_ + static_cast<std::size_t>(c);
        return k;
      }
      int adim_ = 0;
      std::array<Groups, 7> groups_;
    };

    /// @brief The SU(N) data the contraction reads: the fundamental generators and the nonzero `f^{abc}`, `d^{abc}`.
    struct SUNDyn {
      int N = 0;                                 ///< Group rank.
      std::vector<DynMat> gens;                  ///< The `N²−1` fundamental generators `T^a`.
      std::vector<DynMat> gensTransposed;        ///< Their transposes (@ref sun_data_for).
      std::vector<sun::sun_detail::FEntry> f_nz; ///< The nonzero structure constants `f^{abc}`.
      std::vector<sun::sun_detail::FEntry> d_nz; ///< The nonzero symmetric tensor entries `d^{abc}`.
      StructIndex f_index, d_index;              ///< `f_nz`, `d_nz` grouped by fixed components (@ref sun_data_for).
    };

    /// Entries of `f^{abc}` / `d^{abc}` below this magnitude are floating-point round-off in the
    /// generator traces, not genuine nonzero entries, so they are dropped.
    inline constexpr double kStructConstTol = 1e-12;

    /// @brief Fill @p d's `d_nz` from its generators: `d^{abc} = 2 tr({T^a, T^b} T^c)`.
    ///
    /// Computed for every rank, the tabulated ones included: there is no typed-out `d` table.
    inline void fill_d_nz(SUNDyn &d)
    {
      const int adj = static_cast<int>(d.gens.size());
      const SparseTraces trace(d.gens);
      for (int a = 0; a < adj; ++a)
        for (int b = 0; b < adj; ++b) {
          const DynMat ab = dmatmul(d.gens[a], d.gens[b]);
          const DynMat ba = dmatmul(d.gens[b], d.gens[a]);
          DynMat acomm(d.N);
          for (std::size_t i = 0; i < acomm.data.size(); ++i)
            acomm.data[i] = ab.data[i] + ba.data[i];
          for (int c = 0; c < adj; ++c) {
            const double val = 2.0 * trace(acomm, static_cast<std::size_t>(c)).real();
            if (std::fabs(val) > kStructConstTol) d.d_nz.push_back({a, b, c, val});
          }
        }
    }

    /// @brief Copy the validated typed-out @ref numtracer::sun::SUNData<N> tables into a runtime @ref SUNDyn.
    ///
    /// Used for the tabulated ranks so the folded values are byte-identical to the typed path.
    template <int N> SUNDyn seed_from_table()
    {
      static_assert(sun::kHasSUNData<N>, "seed_from_table needs a typed-out SUNData<N>");
      SUNDyn d;
      d.N = N;
      constexpr int adj = N * N - 1;
      d.gens.assign(adj, DynMat(N));
      for (int a = 0; a < adj; ++a)
        for (int i = 0; i < N; ++i)
          for (int j = 0; j < N; ++j)
            d.gens[a](i, j) = sun::SUNData<N>::generators[a](i, j);
      for (const auto &e : sun::SUNData<N>::f_nonzeros)
        d.f_nz.push_back(e);
      fill_d_nz(d);
      return d;
    }

    /// @brief Build SU(N) data for an arbitrary rank from the generalized-Gell-Mann construction.
    ///
    /// `f^{abc} = -2 i\,\mathrm{tr}([T^a,T^b]T^c)`, using the dynamic matrix. This is the construction
    /// the typed-out SU(2)/SU(3) tables were generated from (`tests/test_sun_tables.cpp` checks them).
    inline SUNDyn build_oracle(int N)
    {
      if (N < 1) NT_THROW(std::runtime_error, "sun_net: build_oracle requires group rank N >= 1");
      SUNDyn d;
      d.N = N;
      const int adj = N * N - 1; // ≥ 0 for N ≥ 1 (guarded above)
      d.gens.assign(adj, DynMat(N));
      const std::complex<double> I{0, 1};
      int idx = 0;
      for (int k = 0; k < N; ++k)
        for (int l = k + 1; l < N; ++l) {
          DynMat m(N);
          m(k, l) = {0.5, 0};
          m(l, k) = {0.5, 0};
          d.gens[idx++] = m;
          DynMat n(N);
          n(k, l) = -I * 0.5;
          n(l, k) = I * 0.5;
          d.gens[idx++] = n;
        }
      for (int l = 1; l <= N - 1; ++l) {
        DynMat m(N);
        const double norm = std::sqrt(1.0 / (2.0 * l * (l + 1)));
        for (int j = 0; j < l; ++j)
          m(j, j) = {norm, 0};
        m(l, l) = {-norm * l, 0};
        d.gens[idx++] = m;
      }
      if (idx != adj) NT_THROW(std::logic_error, "sun_net: wrong generator count");
      const SparseTraces trace(d.gens);
      for (int a = 0; a < adj; ++a)
        for (int b = 0; b < adj; ++b) {
          const DynMat ab = dmatmul(d.gens[a], d.gens[b]);
          const DynMat ba = dmatmul(d.gens[b], d.gens[a]);
          DynMat comm(N);
          for (std::size_t i = 0; i < comm.data.size(); ++i)
            comm.data[i] = ab.data[i] - ba.data[i];
          for (int c = 0; c < adj; ++c) {
            const std::complex<double> tr = trace(comm, static_cast<std::size_t>(c));
            const double val = (std::complex<double>{0, -2} * tr).real();
            if (std::fabs(val) > kStructConstTol) d.f_nz.push_back({a, b, c, val});
          }
        }
      fill_d_nz(d);
      return d;
    }

    /// @brief The SU(N) data for rank `N`, built once and cached.
    ///
    /// Tabulated ranks (`N ∈ {2,3}`) are seeded byte-identically from the typed-out tables; any other
    /// `N` is built from the generalized-Gell-Mann oracle. Thread-safe, although current callers are
    /// serial: `std::map` node addresses are stable across inserts and a built @ref SUNDyn is never
    /// mutated, so the returned reference stays valid for concurrent read-only use.
    inline const SUNDyn &sun_data_for(int N)
    {
      static std::mutex cacheMutex;
      static std::map<int, SUNDyn> cache;
      std::lock_guard<std::mutex> lock(cacheMutex);
      auto it = cache.find(N);
      if (it == cache.end()) {
        if (N < 1) NT_THROW(std::runtime_error, "sun_net: group rank N must be >= 1");
        SUNDyn d = (N == 2) ? seed_from_table<2>() : (N == 3) ? seed_from_table<3>() : build_oracle(N);
        for (const DynMat &generator : d.gens)
          d.gensTransposed.push_back(transpose(generator));
        d.f_index = StructIndex(d.f_nz, N * N - 1);
        d.d_index = StructIndex(d.d_nz, N * N - 1);
        it = cache.emplace(N, std::move(d)).first;
      }
      return it->second;
    }

    /// @brief Reject an OPEN (once-occurring) SU(N) label, or one used in both sectors, before it is
    ///        silently closed away.
    ///
    /// The adjoint sector has the same hazard as the Lorentz one (see
    /// @ref numtracer::engine::ndetail::assert_no_open_ids), by two different mechanisms:
    ///   * an open adjoint index on an `f` or a generator is DENSE-SUMMED over `0..N²−2` — `f^{abc}f^{abd}`
    ///     with `c`,`d` open would give 24 instead of the rank-2 `N δ^{cd}`;
    ///   * an open index on a `δ` is worse: union-find identifies the δ's two labels, the class is then
    ///     "touched only by δ" and is counted as a CLOSED LOOP — a lone `δ^{ab}` would give `N²−1 = 8`.
    /// @ref extract_cycles catches an open FUNDAMENTAL chain only when a generator sits on it; a
    /// fundamental `δ` line with a free end would close to `N` just like the adjoint case.
    ///
    /// Counting occurrences here — before the union-find, which is what destroys the evidence — catches all
    /// of them uniformly. Labels are counted per group (@ref sun_value already partitions by rank, and
    /// each group owns a disjoint label space), a label used twice within one factor (`δ^{aa}`, a legal
    /// closed loop) counts 2 and passes, and counts ≥ 3 are left alone so no valid net changes value.
    inline void assert_no_open_labels(int N, const std::vector<const SUNFac *> &net)
    {
      std::map<int, int> cnt; // label -> occurrences (nets are small; the map keeps the report ordered)
      // label -> the sector its slots put it in: 1 adjoint, 2 fundamental, 3 both (an error)
      std::map<int, int> sector;
      const auto use = [&](int lbl, bool adjoint) {
        if (lbl < 0)
          NT_THROW(std::runtime_error, ("sun_net: SU(" + std::to_string(N) + ") index label " + std::to_string(lbl) +
                                        " is negative; labels are non-negative integers")
                                           .c_str());
        ++cnt[lbl];
        sector[lbl] |= adjoint ? 1 : 2;
      };
      for (const SUNFac *f : net) {
        switch (f->kind) {
        case SUNFacKind::T:
          use(f->a, true);
          use(f->b, false);
          use(f->c, false);
          break;
        case SUNFacKind::F:
        case SUNFacKind::D:
          use(f->a, true);
          use(f->b, true);
          use(f->c, true);
          break;
        case SUNFacKind::DeltaAdj:
        case SUNFacKind::DiagAdj:
          use(f->a, true);
          use(f->b, true);
          break;
        case SUNFacKind::DeltaFund:
        case SUNFacKind::DiagFund:
          use(f->a, false);
          use(f->b, false);
          break;
        case SUNFacKind::EpsFund:
          for (const int lbl : f->epsIndices)
            use(lbl, false);
          break;
        case SUNFacKind::FixedFund:
          use(f->a, false);
          break;
        }
      }
      for (const auto &[lbl, sec] : sector)
        if (sec == 3)
          NT_THROW(std::runtime_error,
                   ("sun_net: SU(" + std::to_string(N) + ") index label " + std::to_string(lbl) +
                    " is used both as an ADJOINT index (extent N^2-1) and as a FUNDAMENTAL index (extent N). "
                    "Every label belongs to one of the two.")
                       .c_str());
      for (const auto &[lbl, n] : cnt)
        if (n == 1) {
          const std::string msg = "sun_net: SU(" + std::to_string(N) + ") index label " + std::to_string(lbl) +
                                  " is OPEN (occurs once) — the SU(N) net does not close to a scalar. Tie the leg off "
                                  "(a δ, an f, a generator trace, or a projector). (Contracting an open leg would "
                                  "silently sum or δ-close it and return a meaningless number.)";
          NT_THROW(std::runtime_error, msg.c_str());
        }
    }

    /// @brief The generator chain split into its disjoint cycles, aligned views of each.
    ///
    /// Each generator `T^a_{ij}` is an edge between rowClass(i) and colClass(j); a closed contraction
    /// makes these edges disjoint cycles, one `tr(T^{a_1}…T^{a_m})` per cycle. `adj[k][n]`, `fund[k][n]` and
    /// `transposed[k][n]` describe the same generator (n-th on cycle k):
    ///   - `adj`        : its ADJOINT class. All the undressed trace needs; a dense matrix product sums the
    ///                    fundamental indices implicitly. Used by @ref contract_group.
    ///   - `fund`       : the FUNDAMENTAL class sitting immediately AFTER it, so the last entry is the one
    ///                    closing the trace. A `diagFund` weights one such index per component, so the
    ///                    dressed contraction has to know which class sits where. Used by
    ///                    @ref contract_group_dressed.
    ///   - `transposed` : whether the cycle enters it at its column and leaves at its row, so that its
    ///                    transpose stands in the trace.
    struct Cycles {
      std::vector<std::vector<int>> adj, fund;
      std::vector<std::vector<char>> transposed;
    };

    /// @brief Walk the generator chain into its disjoint @ref Cycles (one walk, so all views align).
    ///
    /// A cycle starts along its first generator. Where it can go on along the arrow it does, so a consistently
    /// oriented net has no transposed generator.
    inline Cycles extract_cycles(const std::vector<std::array<int, 3>> &gens)
    {
      std::map<int, std::vector<std::size_t>> byRow, byCol; // fundamental class -> generators with it there
      for (std::size_t gi = 0; gi < gens.size(); ++gi) {
        byRow[gens[gi][1]].push_back(gi);
        byCol[gens[gi][2]].push_back(gi);
      }
      std::vector<char> seen(gens.size(), 0);
      const auto unseen = [&](const std::map<int, std::vector<std::size_t>> &by, int cls) {
        if (const auto it = by.find(cls); it != by.end())
          for (const std::size_t gi : it->second)
            if (!seen[gi]) return gi;
        return gens.size();
      };
      Cycles cycles;
      for (std::size_t start = 0; start < gens.size(); ++start) {
        if (seen[start]) continue;
        std::vector<int> adj, fund;
        std::vector<char> transposed;
        std::size_t cur = start;
        bool backwards = false;
        while (true) {
          seen[cur] = 1;
          const int end = gens[cur][backwards ? 1 : 2]; // the class it leaves at
          adj.push_back(gens[cur][0]);
          fund.push_back(end);
          transposed.push_back(backwards);
          backwards = false;
          cur = unseen(byRow, end);
          if (cur == gens.size()) {
            backwards = true;
            cur = unseen(byCol, end);
          }
          if (cur != gens.size()) continue;
          if (end != gens[start][1])
            NT_THROW(std::runtime_error, "sun_net: open fundamental chain (only closed traces supported)");
          break;
        }
        cycles.adj.push_back(std::move(adj));
        cycles.fund.push_back(std::move(fund));
        cycles.transposed.push_back(std::move(transposed));
      }
      return cycles;
    }

    /// @brief The matrix of the @p n-th generator on cycle @p k for an adjoint assignment @p classVal (class →
    ///        component `0..Adim-1`).
    inline const DynMat &cycle_matrix(const SUNDyn &dat, const Cycles &cycles, std::size_t k, std::size_t n,
                                      const std::vector<int> &classVal)
    {
      const int component = classVal.at(cycles.adj[k][n]);
      return (cycles.transposed[k][n] ? dat.gensTransposed : dat.gens)[component];
    }

    /// @brief The product of generator traces `∏_cycles tr(T^{a_1}…T^{a_m})` for a fully-pinned adjoint
    ///        assignment @p classVal (class → component `0..Adim-1`). Shared by both contractions.
    inline Cx loop_prod(const SUNDyn &dat, const Cycles &cycles, const std::vector<int> &classVal)
    {
      Cx prod{1.0, 0.0};
      for (std::size_t c = 0; c < cycles.adj.size(); ++c) {
        DynMat m = cycle_matrix(dat, cycles, c, 0, classVal);
        for (std::size_t k = 1; k < cycles.adj[c].size(); ++k)
          m = dmatmul(m, cycle_matrix(dat, cycles, c, k, classVal));
        const std::complex<double> tr = dtrace(m);
        prod = prod * Cx{tr.real(), tr.imag()};
      }
      return prod;
    }

    /// @brief The index classes of one `f^{abc}` or `d^{abc}` factor, and which of the two it is.
    struct StructTriple {
      std::array<int, 3> cls; ///< the three adjoint classes
      bool symmetric;         ///< `d^{abc}` (true) or `f^{abc}` (false)
    };

    /// @brief The index classes of one single-group net, after the δ union-find.
    ///
    /// Every label is replaced by its union-find class representative. The `std::set` members are
    /// iterated in ascending class order by both contractions, which fixes the multiply order of the
    /// closed-loop factors.
    struct GroupClasses {
      bool empty = false;                                     ///< No factor at all (the net is the identity).
      int nLabels = 0;                                        ///< every class is a label in `0..nLabels-1`
      std::set<int> adjClasses, structClasses, genAdjClasses; ///< adjoint: all / on an `f` or `d` / on a generator
      std::set<int> fundClasses, genFundClasses;              ///< fundamental: all / on a generator
      std::vector<StructTriple> structTriples;                ///< the `f`/`d` factors, in net order
      std::vector<std::array<int, 3>> gens;                   ///< {adjClass, rowClass(i), colClass(j)} per generator
      std::vector<int> genOnly;                               ///< generator adjoint classes not pinned by an `f`/`d`
      /// class -> the per-component dressing maps of every diag factor sitting on it (component →
      /// dressing-id, `-1` = drop). Filled only when classifying with diagonal dressings.
      std::map<int, std::vector<const std::vector<int> *>> adjDiag, fundDiag;
    };

    /// @brief Union-find the labels of @p net and classify the resulting index classes by sector and by
    ///        what touches them.
    ///
    /// A δ identifies its two indices; with @p withDiag a diagonal-dressing factor does too and records
    /// its dressing map on its class. Without @p withDiag a diagonal-dressing factor is rejected.
    inline GroupClasses classify(const std::vector<const SUNFac *> &net, bool withDiag)
    {
      GroupClasses g;
      int maxlbl = -1;
      for (const SUNFac *f : net) {
        maxlbl = std::max({maxlbl, f->a, f->b});
        if (f->has_c()) maxlbl = std::max(maxlbl, f->c);
      }
      if (maxlbl < 0) {
        g.empty = true;
        return g;
      } // avoids UnionFind(-1)
      g.nLabels = maxlbl + 1;
      UnionFind uf(maxlbl);
      auto find = [&](int x) { return uf.find(x); };
      for (const SUNFac *f : net)
        if (f->kind == SUNFacKind::DeltaAdj || f->kind == SUNFacKind::DeltaFund ||
            (withDiag && (f->kind == SUNFacKind::DiagFund || f->kind == SUNFacKind::DiagAdj)))
          uf.unite(f->a, f->b);

      for (const SUNFac *f : net) {
        switch (f->kind) {
        case SUNFacKind::DeltaAdj:
          g.adjClasses.insert(find(f->a));
          g.adjClasses.insert(find(f->b));
          break;
        case SUNFacKind::F:   // f^{abc}
        case SUNFacKind::D: { // d^{abc}
          const int a = find(f->a), b = find(f->b), c = find(f->c);
          g.adjClasses.insert(a);
          g.adjClasses.insert(b);
          g.adjClasses.insert(c);
          g.structClasses.insert(a);
          g.structClasses.insert(b);
          g.structClasses.insert(c);
          g.structTriples.push_back({{a, b, c}, f->kind == SUNFacKind::D});
          break;
        }
        case SUNFacKind::T: { // T^a_{ij}
          const int a = find(f->a), i = find(f->b), j = find(f->c);
          g.adjClasses.insert(a);
          g.genAdjClasses.insert(a);
          g.fundClasses.insert(i);
          g.fundClasses.insert(j);
          g.genFundClasses.insert(i);
          g.genFundClasses.insert(j);
          g.gens.push_back({a, i, j});
          break;
        }
        case SUNFacKind::DeltaFund:
          g.fundClasses.insert(find(f->a));
          g.fundClasses.insert(find(f->b));
          break;
        case SUNFacKind::DiagFund: { // diag_fund: δ^{ij} with a per-component fundamental dressing
          if (!withDiag) NT_THROW(std::runtime_error, "sun_net: unknown SUNFac kind");
          const int i = find(f->a);
          g.fundClasses.insert(i);
          g.fundClasses.insert(find(f->b));
          g.fundDiag[i].push_back(&f->componentDressing);
          break;
        }
        case SUNFacKind::DiagAdj: { // diag_adj: δ^{ab} with a per-component adjoint dressing
          if (!withDiag) NT_THROW(std::runtime_error, "sun_net: unknown SUNFac kind");
          const int a = find(f->a);
          g.adjClasses.insert(a);
          g.adjClasses.insert(find(f->b));
          g.adjDiag[a].push_back(&f->componentDressing);
          break;
        }
        default:
          NT_THROW(std::runtime_error, "sun_net: unknown SUNFac kind");
        }
      }
      for (int c : g.genAdjClasses)
        if (!g.structClasses.count(c)) g.genOnly.push_back(c);
      return g;
    }

    /// @brief Sum over all consistent adjoint assignments: backtrack over the nonzero `f^{abc}` / `d^{abc}`
    ///        entries to pin the classes on an `f` or `d`, then dense-sum the generator-only classes.
    ///
    /// For every complete assignment, `leaf(fProd, classVal)` is called with the product of the pinned
    /// `f`/`d` values and the component `0..Adim-1` of each adjoint class. The call order is fixed (table
    /// order, then ascending component), so a leaf that accumulates sums in a reproducible order.
    template <class Leaf>
    void for_each_assignment(const SUNDyn &dat, const GroupClasses &g, int Adim, Leaf &&leaf)
    {
      const std::vector<StructTriple> &triples = g.structTriples;
      // Which classes of a factor earlier factors have pinned does not depend on their values: one slot mask each.
      std::vector<int> fixed;
      std::vector<char> pinned(static_cast<std::size_t>(g.nLabels), 0);
      for (const StructTriple &t : triples) {
        int mask = 0;
        for (int k = 0; k < 3; ++k)
          if (pinned[t.cls[k]]) mask |= 1 << k;
        fixed.push_back(mask);
        for (int cls : t.cls)
          pinned[cls] = 1;
      }

      std::vector<int> classVal(static_cast<std::size_t>(g.nLabels), 0);
      auto sumGen = [&](auto &&self, std::size_t gi, Cx fProd) -> void {
        if (gi == g.genOnly.size()) {
          leaf(fProd, std::as_const(classVal));
          return;
        }
        for (int v = 0; v < Adim; ++v) {
          classVal[g.genOnly[gi]] = v;
          self(self, gi + 1, fProd);
        }
      };
      auto sumF = [&](auto &&self, std::size_t fi, Cx fProd) -> void {
        if (fi == triples.size()) {
          sumGen(sumGen, 0, fProd);
          return;
        }
        const auto [ca, cb, cc] = triples[fi].cls;
        const int va = classVal[ca], vb = classVal[cb], vc = classVal[cc];
        const auto [begin, end] = (triples[fi].symmetric ? dat.d_index : dat.f_index).matching(fixed[fi], va, vb, vc);
        for (const auto *e = begin; e != end; ++e) {
          if (fixed[fi] == 7 && e->c != vc) continue;
          // one factor can carry a class twice (`d^{aab}`, or `f^{abc} δ^{ab}` after the union-find)
          if ((ca == cb && e->a != e->b) || (ca == cc && e->a != e->c) || (cb == cc && e->b != e->c)) continue;
          classVal[ca] = e->a;
          classVal[cb] = e->b;
          classVal[cc] = e->c;
          self(self, fi + 1, fProd * Cx{e->v, 0.0});
        }
      };
      sumF(sumF, 0, Cx{1.0, 0.0});
    }

    /// @brief Snap the √3-residual zeros that the generator-table arithmetic leaves just above 0.
    ///
    /// Colour/flavour factors are exact rationals (× generator traces), so anything below the tolerance
    /// is round-off, well below any genuine rational magnitude.
    inline void snap_zero(Cx &c)
    {
      using poly::kZeroSnapTol;
      if (std::fabs(c.re) < kZeroSnapTol) c.re = 0.0;
      if (std::fabs(c.im) < kZeroSnapTol) c.im = 0.0;
    }

    /// @brief Contract a single-group network (all factors share rank `N`) to its scalar value.
    ///
    /// Generalises the adjoint-only union-find + sparse-`f`-backtracking to also handle fundamental
    /// generator traces: the fundamental indices form closed cycles (one per quark loop), each cycle a
    /// `tr(T^{a_1}…T^{a_m})`; the adjoint indices on those generators are pinned by the backtracking
    /// over the `f`/`d` tables when they sit on one, else summed densely. Adjoint indices touched only by `δ^{ab}`
    /// close an adjoint loop (`δ^{aa} = N²−1`); fundamental indices touched only by `δ^{ij}` close a fundamental loop
    /// (`δ^{ii} = N`).
    inline Cx contract_group(int N, const std::vector<const SUNFac *> &net)
    {
      // Algorithm:
      //   1. union-find: each δ identifies its two indices, so every label collapses to an index CLASS.
      //   2. classify classes by sector (adjoint / fundamental) and by what touches them (δ only, an `f`/`d`,
      //      a generator). A class touched only by δ is a CLOSED LOOP: δ^{aa}=N²−1 adjoint / δ^{ii}=N fund.
      //   3. the generators' fundamental indices form closed cycles → one tr(T^{a_1}…T^{a_m}) each.
      //   4. sum the value over all consistent adjoint assignments (@ref for_each_assignment), folding in
      //      the product of generator traces for each. × the closed-loop scalar, then snap residual zeros.
      // Step 1 (union-find) destroys the evidence an open leg leaves, so the closure check comes first.
      assert_no_open_labels(N, net);
      const SUNDyn &dat = sun_data_for(N);
      const int Adim = N * N - 1; // adjoint dimension

      const GroupClasses g = classify(net, /*withDiag=*/false);
      if (g.empty) return Cx{1.0, 0.0}; // empty colour net: no factor ⇒ identity

      // ---- closed-loop scalar factors ----
      // closed adjoint loops (δ^{aa} = N²−1): classes touched only by delta_adj (not by f, not a generator).
      double factorScalar = 1.0;
      for (int c : g.adjClasses)
        if (!g.structClasses.count(c) && !g.genAdjClasses.count(c)) factorScalar *= static_cast<double>(Adim);
      // closed fundamental loops (δ^{ii} = N): fundamental classes touched only by delta_fund.
      for (int c : g.fundClasses)
        if (!g.genFundClasses.count(c)) factorScalar *= static_cast<double>(N);

      const Cycles cycles = extract_cycles(g.gens);
      Cx total{0.0, 0.0};
      for_each_assignment(dat, g, Adim, [&](Cx fProd, const std::vector<int> &classVal) {
        total = total + fProd * loop_prod(dat, cycles, classVal);
      });

      Cx r = total * Cx{factorScalar, 0.0};
      snap_zero(r);
      return r;
    }

    /// The entries of @ref SUNFac::componentDressing that are not dressing ids.
    inline constexpr int kDropped = -1; ///< the component does not contribute
    inline constexpr int kUndressed =
        -2; ///< it contributes with the factor 1 (only made by @ref without_eps_and_fixed)

    // ---- SUNPoly helpers (dressed contraction) --------------------------------------------------
    /// @brief Add `c · Π D_{dress}` into `p`, merging into an existing term with the same dress key.
    inline void poly_add_term(SUNPoly &p, Cx c, std::vector<int> key)
    {
      if (c.re == 0.0 && c.im == 0.0) return; // adding 0 changes nothing
      std::sort(key.begin(), key.end());
      for (auto &t : p)
        if (t.dress == key) {
          t.coeff = t.coeff + c;
          return;
        }
      p.push_back(SUNTerm{c, std::move(key)});
    }
    /// @brief Polynomial product: distribute over terms, concatenating (then sorting) the dress keys.
    inline SUNPoly poly_mul(const SUNPoly &a, const SUNPoly &b)
    {
      SUNPoly r;
      for (const auto &s : a)
        for (const auto &t : b) {
          std::vector<int> key;
          key.reserve(s.dress.size() + t.dress.size());
          key.insert(key.end(), s.dress.begin(), s.dress.end());
          key.insert(key.end(), t.dress.begin(), t.dress.end());
          poly_add_term(r, s.coeff * t.coeff, std::move(key));
        }
      return r;
    }

    /// @brief Generator-trace product for a pinned adjoint assignment, with per-component FUNDAMENTAL
    ///        dressings inserted on the cycles. The dressed analogue of @ref loop_prod.
    ///
    /// A `diagFund` sitting on a generator cycle weights one summed fundamental index per component, so
    /// the trace is no longer a plain matrix product: its value depends on which component that index
    /// takes. Pinning a position to a value `v` turns the diagonal factor into `D_v · e_v e_vᵀ`, which
    /// splits the cyclic product into runs between consecutive pinned positions:
    ///
    ///     tr(M_0 … M_{m-1} with pins at p_1…p_r)
    ///        = Σ_{v_1…v_r} ∏_j (M_{p_j+1} … M_{p_{j+1}})_{v_j v_{j+1}} · ∏_j D^{(c_{p_j})}_{v_j}
    ///
    /// so a cycle carrying `r` distinct dressed classes costs `N^r` terms — N=3 and r≤2 in the quark
    /// flows this exists for. Positions whose classes were united by the union-find share one value, so
    /// the enumeration runs over DISTINCT classes, not positions. Cycles with no dressed class take the
    /// dense path and reproduce @ref loop_prod exactly.
    inline SUNPoly loop_poly_dressed(const SUNDyn &dat, int N, const Cycles &cycles, const std::vector<int> &classVal,
                                     const std::map<int, std::vector<const std::vector<int> *>> &fundDiag)
    {
      SUNPoly prod{SUNTerm{Cx{1.0, 0.0}, {}}};
      for (std::size_t ci = 0; ci < cycles.adj.size(); ++ci) {
        const std::vector<int> &fnd = cycles.fund[ci];
        const std::size_t m = fnd.size();
        std::vector<std::size_t> pinned; // positions carrying a fundamental dressing
        for (std::size_t k = 0; k < m; ++k)
          if (fundDiag.count(fnd[k])) pinned.push_back(k);

        if (pinned.empty()) { // undressed cycle: dense trace, identical to loop_prod
          DynMat mm = cycle_matrix(dat, cycles, ci, 0, classVal);
          for (std::size_t k = 1; k < m; ++k)
            mm = dmatmul(mm, cycle_matrix(dat, cycles, ci, k, classVal));
          const std::complex<double> tr = dtrace(mm);
          prod = poly_mul(prod, SUNPoly{SUNTerm{Cx{tr.real(), tr.imag()}, {}}});
          continue;
        }

        // run j = M_{p_j+1} … M_{p_{j+1}} (cyclic; a single matrix when the pins are adjacent, and the
        // whole cycle when there is only one pin).
        const std::size_t r = pinned.size();
        std::vector<DynMat> runs;
        runs.reserve(r);
        for (std::size_t j = 0; j < r; ++j) {
          const std::size_t from = (pinned[j] + 1) % m, to = pinned[(j + 1) % r];
          DynMat mm(N);
          for (int i = 0; i < N; ++i)
            mm(i, i) = {1.0, 0.0};
          for (std::size_t s = 0; s < m; ++s) {
            const std::size_t idx = (from + s) % m;
            mm = dmatmul(mm, cycle_matrix(dat, cycles, ci, idx, classVal));
            if (idx == to) break;
          }
          runs.push_back(std::move(mm));
        }

        // distinct dressed classes on this cycle; positions sharing a class share a value
        std::vector<int> dclasses;
        for (std::size_t j = 0; j < r; ++j)
          if (std::find(dclasses.begin(), dclasses.end(), fnd[pinned[j]]) == dclasses.end())
            dclasses.push_back(fnd[pinned[j]]);
        const std::size_t nd = dclasses.size();
        auto slotOf = [&](std::size_t j) {
          for (std::size_t d = 0; d < nd; ++d)
            if (dclasses[d] == fnd[pinned[j]]) return d;
          return nd; // unreachable: every pinned position's class is in dclasses
        };

        long long tot = 1;
        for (std::size_t d = 0; d < nd; ++d)
          tot *= N;
        SUNPoly cyclePoly;
        std::vector<int> val(nd, 0);
        for (long long t = 0; t < tot; ++t) {
          long long x = t;
          for (std::size_t d = 0; d < nd; ++d) {
            val[d] = static_cast<int>(x % N);
            x /= N;
          }
          std::vector<int> key; // every diag factor on every dressed class of this cycle
          bool drop = false;
          for (std::size_t d = 0; d < nd && !drop; ++d)
            for (const std::vector<int> *mp : fundDiag.at(dclasses[d])) {
              const int dr = (*mp)[val[d]];
              if (dr == kDropped) {
                drop = true;
                break;
              } // a dropped component kills this assignment
              if (dr != kUndressed) key.push_back(dr);
            }
          if (drop) continue;
          Cx c{1.0, 0.0};
          for (std::size_t j = 0; j < r; ++j) {
            const std::complex<double> e = runs[j](val[slotOf(j)], val[slotOf((j + 1) % r)]);
            c = c * Cx{e.real(), e.imag()};
          }
          if (c.re == 0.0 && c.im == 0.0) continue;
          poly_add_term(cyclePoly, c, std::move(key));
        }
        prod = poly_mul(prod, cyclePoly);
      }
      return prod;
    }

    /// @brief Dressed single-group contraction: like @ref contract_group but folds **group-diagonal
    ///        dressing** factors (`DiagFund`/`DiagAdj`) into a @ref SUNPoly `Σ_a c_a D_a` instead of one number.
    ///
    /// A `diag_adj`/`diag_fund` factor is a δ that also pins a per-component dressing map (@ref
    /// SUNFac::componentDressing, component → dressing-id, `-1` = drop) on its (closed) index class: a diag-dressed
    /// *closed loop* becomes `Σ_a Π D_a` over the components its factors keep (replacing `δ^{aa}=N²−1` /
    /// `δ^{ii}=N`); a diag-dressed *adjoint index that is summed/pinned* by the `f`/generator algebra
    /// attaches each factor's `componentDressing[value]` to that assignment's contribution (and drops the assignment
    /// when any factor drops that value). The plain-factor algebra is identical to @ref contract_group,
    /// so a net with no diag factor yields a single constant term equal to `contract_group` (the @ref
    /// sun_value_dressed gate routes such nets to the fast path).
    ///
    /// A per-component *fundamental* dressing on a **generator** line (a `diag_fund` whose index is also
    /// a generator row/col) is handled by @ref loop_poly_dressed, which expands the affected generator
    /// trace over that index's components instead of matrix-multiplying through it. This is the quark
    /// use case: a colour-diagonal propagator always sits between two `T^a` vertices.
    inline SUNPoly contract_group_dressed(int N, const std::vector<const SUNFac *> &net)
    {
      assert_no_open_labels(N, net); // before the union-find, as in contract_group
      const SUNDyn &dat = sun_data_for(N);
      const int Adim = N * N - 1;

      // a δ OR a diagonal-dressing identifies its two indices; the dressings are recorded per class
      const GroupClasses g = classify(net, /*withDiag=*/true);
      // empty net: no factor ⇒ constant-1 polynomial. In practice unreachable — sun_value_dressed routes
      // non-diagonal nets to sun_value — but kept symmetric with contract_group.
      if (g.empty) return SUNPoly{SUNTerm{Cx{1.0, 0.0}, {}}};
      // A per-component fundamental dressing on a generator line is NOT handled here: it stays on the
      // cycle and is folded by loop_poly_dressed below. The closed-loop pass just has to leave it alone
      // (it already does — it skips genFundClasses), so there is nothing to reject.

      // ---- closed-loop factors: plain loops fold to a scalar; diag-dressed loops to a Σ_a SUNPoly ----
      double factorScalar = 1.0;
      SUNPoly closedPoly{SUNTerm{Cx{1.0, 0.0}, {}}};
      // A diag-dressed closed loop `Σ_v Π_factor D^{factor}_v`. Component `v` contributes only if *every*
      // factor on the loop keeps it (`componentDressing[v] != -1`); a component any factor drops vanishes entirely.
      auto diagLoop = [](int dim, const std::vector<const std::vector<int> *> &factors) {
        SUNPoly fac;
        for (int v = 0; v < dim; ++v) {
          std::vector<int> key;
          bool drop = false;
          for (const std::vector<int> *m : factors) {
            const int dr = (*m)[v];
            if (dr == kDropped) {
              drop = true;
              break;
            }
            if (dr != kUndressed) key.push_back(dr);
          }
          if (drop) continue;
          poly_add_term(fac, Cx{1.0, 0.0}, std::move(key));
        }
        return fac;
      };
      for (int c : g.adjClasses)
        if (!g.structClasses.count(c) && !g.genAdjClasses.count(c)) {
          auto it = g.adjDiag.find(c);
          if (it == g.adjDiag.end())
            factorScalar *= static_cast<double>(Adim);
          else
            closedPoly = poly_mul(closedPoly, diagLoop(Adim, it->second));
        }
      for (int c : g.fundClasses)
        if (!g.genFundClasses.count(c)) {
          auto it = g.fundDiag.find(c);
          if (it == g.fundDiag.end())
            factorScalar *= static_cast<double>(N);
          else
            closedPoly = poly_mul(closedPoly, diagLoop(N, it->second));
        }

      // diag-dressed adjoint classes pinned (on an f/d) or summed (generator-only) in the assignment
      std::map<int, std::vector<const std::vector<int> *>> asgDiag;
      for (const auto &kv : g.adjDiag)
        if (g.structClasses.count(kv.first) || g.genAdjClasses.count(kv.first)) asgDiag[kv.first] = kv.second;

      // ---- fundamental-cycle extraction (generator traces) — shared with contract_group ----
      const Cycles cycles = extract_cycles(g.gens);

      // ---- assignment sum, tagging diag-dressed values ----
      SUNPoly total; // 0
      for_each_assignment(dat, g, Adim, [&](Cx fProd, const std::vector<int> &classVal) {
        std::vector<int> key;
        for (const auto &kv : asgDiag) {
          const int val = classVal.at(kv.first);
          for (const std::vector<int> *m : kv.second) {
            const int dr = (*m)[val];
            if (dr == kDropped) return; // this assignment lands on a dropped component ⇒ contributes 0
            if (dr != kUndressed) key.push_back(dr);
          }
        }
        // The generator traces are a POLYNOMIAL now, not a scalar: a diagFund on a cycle tags each
        // fundamental component with its own dressing id. Every cycle term multiplies the adjoint-side
        // key built above.
        const SUNPoly lp = loop_poly_dressed(dat, N, cycles, classVal, g.fundDiag);
        for (const auto &t : lp) {
          std::vector<int> k2 = key;
          k2.insert(k2.end(), t.dress.begin(), t.dress.end());
          poly_add_term(total, fProd * t.coeff, std::move(k2));
        }
      });

      // ---- combine: (assignment sum) × (closed-loop diag polys) × factorScalar; snap residual zeros ----
      SUNPoly r = poly_mul(total, closedPoly);
      for (auto &t : r) {
        t.coeff = t.coeff * Cx{factorScalar, 0.0};
        snap_zero(t.coeff);
      }
      r.erase(
          std::remove_if(r.begin(), r.end(), [](const SUNTerm &t) { return t.coeff.re == 0.0 && t.coeff.im == 0.0; }),
          r.end());
      return r;
    }

    /// @brief A net times a sign.
    struct SignedNet {
      double sign;
      SUNNet net;
    };

    /// @brief Whether @p net has an `EpsFund` or `FixedFund` factor.
    inline bool has_eps_or_fixed(const std::vector<const SUNFac *> &net)
    {
      return std::any_of(net.begin(), net.end(), [](const SUNFac *f) {
        return f->kind == SUNFacKind::EpsFund || f->kind == SUNFacKind::FixedFund;
      });
    }

    /// The most nets @ref without_eps_and_fixed makes; each `ε` pair multiplies their number by `N!`.
    inline constexpr double kMaxEpsNets = 1e5;

    /// @brief The single-group @p net as a sum of nets with deltas and projectors instead of `ε` and fixed indices.
    ///
    /// Two `ε` are the determinant `Σ_π sign(π) ∏_k δ(i_k, j_π(k))`, i.e. `N!` nets; an odd one out is paired with
    /// `ε_{12…N} = 1`. Two indices fixed to the same component are the projector `δ_{ic} δ_{jc} = (P_c)_{ij}`; it does
    /// not matter which ones are paired. Without `ε`, a net where a component is fixed an odd number of times is 0:
    /// flipping the sign of this component leaves `f`, `d` and every `δ` as they are and maps each generator to ±
    /// itself, so it changes only the sign of the net.
    inline std::vector<SignedNet> without_eps_and_fixed(int N, const std::vector<const SUNFac *> &net)
    {
      SUNNet rest;
      std::vector<std::vector<int>> eps, fixed(static_cast<std::size_t>(N)); // labels; `fixed` per component
      int fresh = 0;
      for (const SUNFac *f : net) {
        fresh = std::max({fresh, f->a + 1, f->b + 1, f->c + 1});
        for (const int lbl : f->epsIndices)
          fresh = std::max(fresh, lbl + 1);
        if (f->kind == SUNFacKind::EpsFund)
          eps.push_back(f->epsIndices);
        else if (f->kind == SUNFacKind::FixedFund)
          fixed.at(static_cast<std::size_t>(f->b)).push_back(f->a);
        else
          rest.push_back(*f);
      }
      if (eps.size() % 2 == 1) {
        std::vector<int> &unit = eps.emplace_back();
        for (int c = 0; c < N; ++c) {
          unit.push_back(fresh);
          fixed[static_cast<std::size_t>(c)].push_back(fresh++);
        }
      }
      for (std::size_t c = 0; c < fixed.size(); ++c) {
        if (fixed[c].size() % 2 == 1) return {};
        std::vector<int> projector(static_cast<std::size_t>(N), kDropped);
        projector[c] = kUndressed;
        for (std::size_t k = 0; k < fixed[c].size(); k += 2)
          rest.push_back({SUNFacKind::DiagFund, N, fixed[c][k], fixed[c][k + 1], -1, projector});
      }

      double nets = 1.0;
      for (std::size_t e = 0; e < eps.size(); e += 2)
        for (int n = 2; n <= N; ++n)
          nets *= n;
      if (nets > kMaxEpsNets)
        NT_THROW(std::runtime_error, ("sun_net: " + std::to_string(eps.size()) + " epsilon tensors of SU(" +
                                      std::to_string(N) + ") expand into too many products of deltas")
                                         .c_str());

      std::vector<SignedNet> sum{{1.0, std::move(rest)}};
      for (std::size_t e = 0; e < eps.size(); e += 2) {
        std::vector<SignedNet> next;
        std::vector<std::size_t> permutation(static_cast<std::size_t>(N));
        std::iota(permutation.begin(), permutation.end(), std::size_t{0});
        do {
          double sign = 1.0;
          for (std::size_t k = 0; k < permutation.size(); ++k)
            for (std::size_t l = 0; l < k; ++l)
              if (permutation[l] > permutation[k]) sign = -sign;
          for (const SignedNet &term : sum) {
            SignedNet &product = next.emplace_back(sign * term.sign, term.net);
            for (std::size_t k = 0; k < permutation.size(); ++k)
              product.net.push_back({SUNFacKind::DeltaFund, N, eps[e][k], eps[e + 1][permutation[k]], -1, {}});
          }
        } while (std::next_permutation(permutation.begin(), permutation.end()));
        sum = std::move(next);
      }
      return sum;
    }

    /// @brief Contract a single-group network with `ε` or fixed indices, with or without dressings.
    inline SUNPoly contract_group_eps_fixed(int N, const std::vector<const SUNFac *> &net)
    {
      assert_no_open_labels(N, net); // before the rewriting, which can return 0 without looking at the labels
      SUNPoly total;
      for (const SignedNet &term : without_eps_and_fixed(N, net)) {
        std::vector<const SUNFac *> factors;
        for (const SUNFac &f : term.net)
          factors.push_back(&f);
        for (const SUNTerm &t : contract_group_dressed(N, factors))
          poly_add_term(total, t.coeff * Cx{term.sign, 0.0}, t.dress);
      }
      for (SUNTerm &t : total)
        snap_zero(t.coeff);
      std::erase_if(total, [](const SUNTerm &t) { return t.coeff.re == 0.0 && t.coeff.im == 0.0; });
      return total;
    }

  } // namespace sun_net_detail
#endif // NUMTRACER_DEFINE_BODIES

  // Public SU(N) entry points: declared always, defined once (library TU / header-only build).
  NUMTRACER_FUNC Cx sun_value(const SUNNet &net);
  NUMTRACER_FUNC SUNPoly sun_value_dressed(const SUNNet &net);

  /// @brief The value of @p net, which must consist of this group's factors only.
  inline Cx SUN::value(const SUNNet &net) const
  {
    for (const SUNFac &f : net) {
      if (f.group != uid_)
        NT_THROW(std::invalid_argument, "SUN::value: the network contains a factor of another SU(N) group; "
                                        "use sun_value(net) for a network mixing groups");
      if (f.kind == SUNFacKind::DiagFund || f.kind == SUNFacKind::DiagAdj)
        NT_THROW(std::invalid_argument, "SUN::value: a diag(...) factor folds to a polynomial in its dressings; "
                                        "use sun_value_dressed(net)");
    }
    return sun_value(net);
  }

#if NUMTRACER_DEFINE_BODIES
  namespace sun_net_detail
  {
    /// The factors of @p net split by group (rank, then issuing @ref SUN), ascending: the per-group
    /// values are multiplied in a fixed order, so the folded number is reproducible.
    inline std::vector<std::pair<int, std::vector<const SUNFac *>>> split_groups(const SUNNet &net)
    {
      std::map<std::pair<int, int>, std::vector<const SUNFac *>> byGroup;
      for (const SUNFac &f : net)
        byGroup[{f.g, f.group}].push_back(&f);
      std::vector<std::pair<int, std::vector<const SUNFac *>>> out;
      out.reserve(byGroup.size());
      for (auto &[key, facs] : byGroup)
        out.push_back({key.first, std::move(facs)});
      return out;
    }
  } // namespace sun_net_detail

  /// @brief Contract an SU(N) network to its complex scalar value.
  ///
  /// The factors are partitioned by group (rank and the issuing @ref SUN); groups have disjoint label
  /// spaces, so the value is the product of the per-group contractions. An empty network is the
  /// identity (value 1). Works for any rank `N ≥ 1` (@ref sun_net_detail::contract_group builds the
  /// SU(N) data on demand).
  NUMTRACER_FUNC Cx sun_value(const SUNNet &net)
  {
    Cx r{1.0, 0.0};
    for (const auto &[g, sub] : sun_net_detail::split_groups(net)) {
      if (!sun_net_detail::has_eps_or_fixed(sub)) {
        r = r * sun_net_detail::contract_group(g, sub);
        continue;
      }
      for (const SUNFac *f : sub)
        if (f->kind == SUNFacKind::DiagFund || f->kind == SUNFacKind::DiagAdj)
          NT_THROW(std::invalid_argument, "sun_value: a diag(...) factor folds to a polynomial in its dressings; "
                                          "use sun_value_dressed(net)");
      const SUNPoly value = sun_net_detail::contract_group_eps_fixed(g, sub); // a number: one term or none
      r = r * (value.empty() ? Cx{0.0, 0.0} : value.front().coeff);
    }
    return r;
  }

  /// @brief Contract an SU(N) network carrying **group-diagonal dressings** to a
  ///        @ref SUNPoly — `Σ_t coeff_t · Π D^{dr}`.
  ///
  /// If the net carries no `DiagFund`/`DiagAdj` (diagonal-dressing) factor this returns the single
  /// constant term `{sun_value(net), {}}` — *byte-identical* to the undressed fold. Otherwise each group
  /// is contracted with @ref sun_net_detail::contract_group_dressed and the per-group polynomials are
  /// multiplied (disjoint label spaces, so the value factorises).
  NUMTRACER_FUNC SUNPoly sun_value_dressed(const SUNNet &net)
  {
    bool hasDiag = false;
    for (const SUNFac &f : net)
      if (f.kind == SUNFacKind::DiagFund || f.kind == SUNFacKind::DiagAdj) {
        hasDiag = true;
        break;
      }
    if (!hasDiag) return SUNPoly{SUNTerm{sun_value(net), {}}};

    SUNPoly r{SUNTerm{Cx{1.0, 0.0}, {}}};
    for (const auto &[g, sub] : sun_net_detail::split_groups(net))
      r = sun_net_detail::poly_mul(r, sun_net_detail::has_eps_or_fixed(sub)
                                          ? sun_net_detail::contract_group_eps_fixed(g, sub)
                                          : sun_net_detail::contract_group_dressed(g, sub));
    return r;
  }
#endif // NUMTRACER_DEFINE_BODIES

} // namespace numtracer::inline network
