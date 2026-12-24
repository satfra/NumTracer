/// @file contract.hpp
/// @brief The contraction engine: reduce one diagram (Dirac chain ⊗ Lorentz network) to a
///        scalar @ref Poly.
///
/// Pipeline (@ref ndetail::contract_net):
///   1. Dirac trace: each spinor loop (a chain may hold several, split at `LoopSep`; it may also
///      be empty) is multiplied out as 4×4 matrices over @ref Poly entries — γ numeric, momenta
///      symbolic — once per assignment of its free γ indices, giving a dense tensor over them.
///   2. Lorentz contraction: projectors are first fused algebraically (@ref ndetail::fuse_projectors);
///      every network factor (metric, vector, projector, Levi-Civita) then becomes a dense 4^rank
///      tensor, and all shared indices — between loops and network, or within the network — are
///      summed one at a time (@ref ndetail::contract_factors).
///   3. Cancellation of projector denominators `1/k²` against the numerator.
/// No step expands symbolically, so neither the `(2n−1)!!` Wick blowup nor the `2^np` projector
/// blowup occurs that would plague a symbolic approach.
///
///
/// Inputs: the chain and network, plus a component table `comp[vid]` (the 4 @ref Poly components of
/// each frame momentum) and the projector denominators `atomDen[aid] = k²`. A @ref Frame owns the
/// latter two and is the normal way to call this.
///
/// Related headers: engine/contract_dressed.hpp runs this pipeline over dressed numerators;
/// codegen/lower_poly.hpp turns the resulting polynomial into kernel instructions.
///
/// Layout: declarations first (always visible), then the bodies, which compile only in the library
/// TU or a header-only build (see core/export.hpp).
#pragma once

#include "numtracer/core/config.hpp"           // NT_THROW (exception-optional guard for -fno-exceptions builds)
#include "numtracer/core/envvar.hpp"           // env_flag / env_int — the single truth test for NT_* switches
#include "numtracer/core/export.hpp"           // NUMTRACER_FUNC / NUMTRACER_DEFINE_BODIES (compiled vs header-only)
#include "numtracer/engine/lorentz_tensor.hpp" // LorentzTensor and the contraction of products of them
#include "numtracer/engine/space.hpp"          // Space (the spatial context)
#include "numtracer/engine/spinor_mat.hpp"     // Matrix<4, Poly> / gammaC / cmatC / slashC
#include "numtracer/network/dirac.hpp"         // DiracChain / DFac
#include "numtracer/network/network.hpp"       // LorentzNet / LorentzFactor
#include "numtracer/poly/poly.hpp"             // Poly (the polynomial type)

#include <algorithm>
#include <array>
#include <memory>
#include <stdexcept>
#include <string> // the open-index guard's diagnostic (assert_no_open_ids)
#include <vector>

namespace numtracer::inline engine
{

  // ================================================================================================
  // Declarations
  // ================================================================================================

  namespace ndetail
  {

    /// @brief A dense Lorentz factor: a tensor over `ids` (each extent 4), row-major flat `v` of Poly.
    struct Factor {
      std::vector<int> ids;
      std::vector<Poly> entries; ///< the dense tensor, flattened: size 4^ids.size()
      /// When set, the tensor is borrowed from here and `entries` is unused. The Dirac loop tensors
      /// enter every Lorentz term's contraction unchanged, so they are borrowed rather than copied.
      const std::vector<Poly> *borrowed = nullptr;
      const std::vector<Poly> &data() const { return borrowed ? *borrowed : entries; }
    };

    /// @brief Trace one closed spinor loop into a dense tensor over its free Lorentz indices (the
    ///        open indices of its `gamma(μ)` and commutator tokens). For each assignment of those f
    ///        indices to 0..3, multiply the chain out as 4×4 @ref Poly matrices and take the trace.
    ///        Returns the free index ids and the row-major tensor of traces (one entry per `4^f`
    ///        assignment).
    ///
    /// @p chain is ONE closed loop (no `LoopSep`; @ref dirac_loop_factors splits first): the
    /// walk may start anywhere in it because the trace is cyclic.
    NUMTRACER_FUNC Factor trace_dirac_loop(int nsym, const network::DiracChain &chain,
                                           const std::vector<std::array<Poly, 4>> &comp);

    /// @brief Contract a diagram (Dirac chain ⊗ Lorentz network) to its scalar trace polynomial. The
    ///        engine behind @ref Frame::trace; see there.
    /// @param nsym     number of user symbols (Poly variable count)
    /// @param dirac    the closed Dirac chain (may be empty for a pure-Lorentz diagram)
    /// @param lor      the Lorentz network (an empty one is the scalar 1)
    /// @param comp     component table `comp[vid]` = 4 Poly components of frame momentum `vid`
    /// @param atomDen  projector denominators `atomDen[atom] = k²` (for atom cancellation)
    /// @param units    unit-constraint groups (`Σ U² = 1`); empty when the frame has none
    /// @param tensors  more factors, given by their components
    NUMTRACER_FUNC Poly contract(int nsym, const DiracChain &dirac, const LorentzNet &lor,
                                 const std::vector<std::array<Poly, 4>> &comp, const std::vector<Poly> &atomDen,
                                 const std::vector<std::vector<int>> &units, const Space &space,
                                 const std::vector<LorentzTensor> &tensors = {});

    /// @brief The components of the sum of products @p net over the indices that it leaves open. The engine
    ///        behind @ref Frame::tensor; see there.
    NUMTRACER_FUNC LorentzTensor components(int nsym, const LorentzNet &net,
                                            const std::vector<std::array<Poly, 4>> &comp,
                                            const std::vector<Poly> &atomDen,
                                            const std::vector<std::vector<int>> &units);

    /// @brief Projector-algebra fusion on one term's element list, applied BEFORE the projectors are
    ///        expanded into `δ − kk/k²`. Two projectors on the **same momentum** contracting over a
    ///        shared dummy Lorentz index collapse by the projector algebra:
    ///          - idempotency `P·P → P` (one shared index) / `tr P` (both shared: T→3,L→1,E→1,M→2);
    ///          - orthogonality `L⟂{T,E,M}`, `E⟂M` ⇒ the contraction is the zero tensor ⇒ the term dies;
    ///          - absorption `T·E → E`, `T·M → M` (`tr` → 1, 2): E and M live inside the transverse
    ///            subspace (`P_M k = 0`, `P_E = P_T − P_M`), where P_T is the identity.
    ///        Value-preserving and a strict **no-op unless such a pair exists**, so non-redundant nets
    ///        (≤ one projector per line) are unchanged. This is what keeps a transverse-vertex
    ///        (`…ClassTrans`) derivation as compact as the bare one: the backend cannot otherwise
    ///        re-cancel the redundant `kk/k²` of shifted lines (their multi-term `k²` denominator is not a
    ///        single monomial — see @ref divThroughMonomialAtoms). Mutates @p e (rebuilt) and @p coeff.
    NUMTRACER_FUNC void fuse_projectors(std::vector<LorentzFactor> &e, Cx &coeff);

    /// @brief The projector denominators of @p lors: `atomDen[atom] = k²` and `atomDen[atomS] = |k⃗|²`.
    NUMTRACER_FUNC std::vector<Poly> collect_atom_denoms(int nsym, const std::vector<LorentzNet> &lors,
                                                         const std::vector<std::array<Poly, 4>> &comp,
                                                         const Space &space);

    /// @brief The 4 components of momentum `Σ coeff·comp(vid)` over the terms `[first, last)`.
    inline std::array<Poly, 4> mom_components(int nsym, const std::pair<double, int> *first,
                                              const std::pair<double, int> *last,
                                              const std::vector<std::array<Poly, 4>> &comp)
    {
      std::array<Poly, 4> r = {PolyFactory::zero(nsym), PolyFactory::zero(nsym), PolyFactory::zero(nsym),
                               PolyFactory::zero(nsym)};
      // `scaled`, not `constant(coeff) * cv[mu]`: bit-identical (same operand and monomial order)
      // without the scratch sort — one of the hottest sites in the engine. The accumulate moves, so
      // the empty first `r[mu]` is not deep-copied.
      for (; first != last; ++first) {
        const auto &cv = comp[first->second];
        for (int mu = 0; mu < 4; ++mu)
          r[mu] = std::move(r[mu]) + PolyFactory::scaled(cv[mu], Cx{first->first, 0});
      }
      return r;
    }
    inline std::array<Poly, 4> mom_components(int nsym, const Vlc &vlc, const std::vector<std::array<Poly, 4>> &comp)
    {
      return mom_components(nsym, vlc.data(), vlc.data() + vlc.size(), comp);
    }

    /// @brief The 4 components of a factor's momentum: the single frame momentum `vid` when `vlc` is empty
    /// (a projector's common case), else the linear combination `vlc`.
    inline std::array<Poly, 4> factor_momentum(int nsym, const LorentzFactor &el,
                                               const std::vector<std::array<Poly, 4>> &comp)
    {
      if (!el.vlc.empty() || el.vid < 0) return mom_components(nsym, el.vlc, comp);
      const std::pair<double, int> one{1.0, el.vid};
      return mom_components(nsym, &one, &one + 1, comp);
    }

  } // namespace ndetail

#if NUMTRACER_DEFINE_BODIES

  // ================================================================================================
  // 1. Dirac trace: one spinor loop → dense tensor over its free γ indices
  // ================================================================================================

  namespace ndetail
  {
    /// The start token for walking a closed Dirac trace. The DFS in @ref trace_dirac_loop multiplies a
    /// token that follows k free legs 4^k times, and only slash/C/commutator tokens cost a polynomial
    /// multiply (a γ is a signed permutation), so the walk starts where Σ 4^k over those tokens is
    /// smallest. The trace is cyclic, so every start gives the same value. Ties keep start 0.
    inline std::size_t best_trace_start(const network::DiracChain &chain)
    {
      const std::size_t n = chain.size();
      auto cost = [&](std::size_t start) {
        double c = 0, w = 1;
        for (std::size_t q = 0; q < n; ++q) {
          const network::DFac &d = chain[(start + q) % n];
          if (d.kind == network::DFac::Gamma) {
            w *= 4;
          } else if (d.kind == network::DFac::Comm) {
            c += w;
            if (d.mu >= 0) w *= 4;
            if (d.nu >= 0) w *= 4;
          } else if (d.kind == network::DFac::Slash || d.kind == network::DFac::C) {
            c += w;
          }
        }
        return c;
      };
      std::size_t best = 0;
      double bestCost = cost(0);
      for (std::size_t s = 1; s < n; ++s)
        if (const double c = cost(s); c < bestCost) {
          bestCost = c;
          best = s;
        }
      return best;
    }
  } // namespace ndetail

  NUMTRACER_FUNC ndetail::Factor ndetail::trace_dirac_loop(int nsym, const network::DiracChain &chainIn,
                                                           const std::vector<std::array<Poly, 4>> &comp)
  {
    // Walk the trace from its cheapest start (see ndetail::best_trace_start). The free legs are then
    // met in rotated order; `legsBefore` of them precede the start in the original chain, and the
    // result tensor keeps the ORIGINAL leg order (F.ids and the flat index) by rotating them back.
    const std::size_t start = ndetail::best_trace_start(chainIn);
    network::DiracChain rotated;
    int legsBefore = 0;
    if (start != 0) {
      rotated.reserve(chainIn.size());
      rotated.insert(rotated.end(), chainIn.begin() + static_cast<long>(start), chainIn.end());
      rotated.insert(rotated.end(), chainIn.begin(), chainIn.begin() + static_cast<long>(start));
      for (std::size_t i = 0; i < start; ++i) {
        const network::DFac &d = chainIn[i];
        if (d.kind == network::DFac::Gamma) ++legsBefore;
        if (d.kind == network::DFac::Comm) legsBefore += (d.mu >= 0) + (d.nu >= 0);
      }
    }
    const network::DiracChain &chain = start == 0 ? chainIn : rotated;
    // Algorithm:
    //   1. Walk the chain once: record which tokens are FREE γ legs (open ids, summed below), build the
    //      fixed slash matrices, and split the commutator legs into free/slash. Precompute every factor's
    //      two Weyl 2×2 blocks (P = upper-right, Q = lower-left); each γ^μ and slash is block-antidiagonal.
    //   2. If the count of block-antidiagonal factors (γ + slash) is odd, the product is antidiagonal and
    //      the trace vanishes — return an all-zero tensor.
    //   3. For each of the 4^f assignments of the free legs to concrete indices (`legComp`), multiply the
    //      running product as two 2×2 blocks (`m0`/`m1`) whose upper/lower roles alternate with each
    //      antidiagonal factor (`antidiag` flag). γ5 and bare commutators are block-DIAGONAL: they never
    //      flip the parity and cost no full multiply (γ5 just negates one block). The trace of the (even)
    //      block-diagonal product is tr(m0)+tr(m1).
    // collect free-leg ids (in chain order) and precompute the per-token matrices that don't vary.
    std::vector<int> freeLegs;
    std::vector<Matrix<4, Poly>> slashMat; // precomputed Slash matrices, indexed by token (others: empty placeholders)
    slashMat.reserve(chain.size());
    // Comm commutator [A,B]: each leg is FREE (a looped component) or SLASH (a fixed momentum matrix).
    // For a slashed leg we stash its slash matrix here and turn it into 2×2 blocks below (next to sP/sQ).
    // Sized only when the chain has a commutator — almost none do.
    const bool hasComm =
        std::any_of(chain.begin(), chain.end(), [](const network::DFac &d) { return d.kind == network::DFac::Comm; });
    const std::size_t nComm = hasComm ? chain.size() : 0;
    std::vector<Matrix<4, Poly>> commA(nComm), commB(nComm); // set (and read) only for a slashed leg
    std::vector<char> commAslash(nComm, 0), commBslash(nComm, 0);
    for (std::size_t i = 0; i < chain.size(); ++i) {
      const network::DFac &d = chain[i];
      if (d.kind == network::DFac::Gamma) {
        freeLegs.push_back(d.mu);
        slashMat.emplace_back();
      } else if (d.kind == network::DFac::Slash) {
        slashMat.push_back(slashC(nsym, ndetail::mom_components(nsym, d.vlc, comp)));
      } else if (d.kind ==
                 network::DFac::Comm) { // commutator [A,B]: leg-A then leg-B, each free (open id) or slash (momentum)
        if (d.mu >= 0) {
          freeLegs.push_back(d.mu);
        } else {
          commAslash[i] = 1;
          commA[i] = slashC(nsym, ndetail::mom_components(nsym, d.vlc, comp));
        }
        if (d.nu >= 0) {
          freeLegs.push_back(d.nu);
        } else {
          commBslash[i] = 1;
          commB[i] = slashC(nsym, ndetail::mom_components(nsym, d.vlc2, comp));
        }
        slashMat.emplace_back();
      } else { // γ5 and C — block-diagonal in the Weyl basis, folded in below
        slashMat.emplace_back();
      }
    }
    const int f = freeLegs.size();
    // back to the original leg order: the walk met legs legsBefore..f-1, then 0..legsBefore-1
    std::rotate(freeLegs.begin(), freeLegs.begin() + (f - legsBefore), freeLegs.end());
    NT_STAT_ADD(nd_calls, 1);
    NT_STAT_ADD(nd_tokens, chain.size());
    // Trace parity is set by the BLOCK-ANTIDIAGONAL factors only — Gamma and Slash. Gamma5, Comm
    // (σ) and C are block-DIAGONAL, so they do not flip it: a Comm is two gammas, a C is two
    // (C = γ²γ⁴) and a LoopSep is none, all 0 mod 2. An odd antidiagonal count ⇒ the final product
    // is antidiagonal ⇒ tr = 0.
    // Keep this count in step with the test oracle (tests/oracle/wick_trace.hpp): the two must agree.
    std::size_t nAntidiag = 0;
    // `hasC` / `hasTr` piggyback on this pass: a separate scan would cost a full traversal per call
    // inside the phase-A Dirac fold, for tokens almost no chain carries.
    bool hasC = false, hasTr = false;
    for (const network::DFac &d : chain) {
      if (d.kind == network::DFac::Gamma || d.kind == network::DFac::Slash)
        ++nAntidiag;
      else if (d.kind == network::DFac::C)
        hasC = true;
      if (d.transposed) hasTr = true;
    }
    ndetail::Factor F;
    F.ids = freeLegs;
    // The free-leg tensor has 4^f entries; `total` is a 32-bit int, so f >= 16 (4^16 = 2^32)
    // would silently overflow and under-size F.entries, corrupting the later index writes. Such a chain
    // is astronomically large anyway — refuse it loudly rather than miscompute.
    if (f > 15)
      NT_THROW(std::runtime_error, "trace_dirac_loop: Dirac chain has too many free Lorentz legs "
                                   "(4^f index space overflows a 32-bit int at f>=16)");
    int total = 1;
    for (int k = 0; k < f; ++k)
      total *= 4;
    F.entries.assign(total, PolyFactory::zero(nsym));
    int lowDigits = 1; // 4^legsBefore
    for (int k = 0; k < legsBefore; ++k)
      lowDigits *= 4;
    const int highDigits = total / lowDigits; // 4^(f-legsBefore)
    if (nAntidiag % 2 == 1) {
      NT_STAT_ADD(nd_odd_skip, 1);
      return F; // odd → all zero
    }
    NT_STAT_ADD(nd_assign, total);

    // Precompute each factor's Weyl 2×2 blocks (P = upper-right, Q = lower-left) once. The fold carries
    // only these two blocks rather than the full 4×4 (4× fewer Poly multiplies); see the algorithm note.
    using B2 = Matrix<2, Poly>;
    auto blocksOf = [&](const Matrix<4, Poly> &M, B2 &P, B2 &Q) {
      for (int rr = 0; rr < 2; ++rr)
        for (int cc = 0; cc < 2; ++cc) {
          P(rr, cc) = M(rr, cc + 2);
          Q(rr, cc) = M(rr + 2, cc);
        }
    };
    auto mul2 = [&](const B2 &x, const B2 &y) {
      NT_STAT_ADD(mul2_calls, 1);
      return B2{{PolyFactory::mul_add(x(0, 0), y(0, 0), x(0, 1), y(1, 0)),
                 PolyFactory::mul_add(x(0, 0), y(0, 1), x(0, 1), y(1, 1)),
                 PolyFactory::mul_add(x(1, 0), y(0, 0), x(1, 1), y(1, 0)),
                 PolyFactory::mul_add(x(1, 0), y(0, 1), x(1, 1), y(1, 1))}};
    };
    auto t2 = [](const B2 &b) { return B2{{b(0, 0), b(1, 0), b(0, 1), b(1, 1)}}; }; // transpose
    std::array<B2, 4> gP, gQ;
    for (int mu = 0; mu < 4; ++mu) {
      const Matrix<4, Poly> g = gammaC(nsym, mu);
      blocksOf(g, gP[mu], gQ[mu]);
    }
    // TRANSPOSED tokens. A block-ANTIdiagonal factor M = [[0,P],[Q,0]] has M^T = [[0,Q^T],[P^T,0]],
    // i.e. swap P and Q and transpose each 2x2; a block-DIAGONAL factor diag(U,L) has
    // M^T = diag(U^T, L^T). Both are precompute-time, so the DFS below is untouched. The gamma and C
    // blocks are shared constants rather than per-token, so a transposed occurrence needs its own
    // copy; slash blocks are already per-token and are transposed at their fill site. Built only when
    // the chain actually carries a transposed token — almost none do.
    // Held behind a pointer, not by value: by value it would default-construct ~40 Poly on EVERY
    // trace_dirac_loop call for a feature almost no chain uses (+1.4% instructions on the fold).
    struct TrBlocks {
      std::array<B2, 4> gP, gQ; ///< transposed gamma blocks (C's ride sP/sQ, see below)
    };
    std::unique_ptr<TrBlocks> tb;
    if (hasTr) {
      tb = std::make_unique<TrBlocks>();
      for (int mu = 0; mu < 4; ++mu) {
        tb->gP[mu] = t2(gQ[mu]);
        tb->gQ[mu] = t2(gP[mu]);
      }
    }
    // C is block-DIAGONAL, so it needs the other two blocks: upper-LEFT and lower-RIGHT. Built only
    // when the chain actually carries a C — the vast majority of chains do not, and cmatC would
    // otherwise allocate 16 Poly per call inside the phase-A Dirac fold.
    auto diagBlocksOf = [&](const Matrix<4, Poly> &M, B2 &U, B2 &L) {
      for (int rr = 0; rr < 2; ++rr)
        for (int cc = 0; cc < 2; ++cc) {
          U(rr, cc) = M(rr, cc);
          L(rr, cc) = M(rr + 2, cc + 2);
        }
    };

    std::vector<B2> sP(chain.size()), sQ(chain.size());
    // C's two DIAGONAL blocks ride the same per-token sP/sQ arrays as the slashes (a C token never
    // uses them otherwise). That keeps them out of the recursive `walk` lambda's capture set: extra
    // captured state costs registers in the hottest loop in the fold, which is worth more than the
    // handful of Poly this saves.
    B2 cU0, cL0;
    if (hasC) diagBlocksOf(cmatC(nsym), cU0, cL0);
    for (std::size_t i = 0; i < chain.size(); ++i)
      if (chain[i].kind == network::DFac::Slash) {
        blocksOf(slashMat[i], sP[i], sQ[i]);
        if (chain[i].transposed) {
          B2 p = t2(sQ[i]), q = t2(sP[i]);
          sP[i] = std::move(p);
          sQ[i] = std::move(q);
        }
      } else if (chain[i].kind == network::DFac::C) {
        sP[i] = chain[i].transposed ? t2(cU0) : cU0;
        sQ[i] = chain[i].transposed ? t2(cL0) : cL0;
      }
    // Comm commutator: 2×2 blocks of any SLASHED leg (the FREE legs index gP/gQ per assignment below).
    std::vector<B2> cAP(nComm), cAQ(nComm), cBP(nComm), cBQ(nComm);
    for (std::size_t i = 0; i < chain.size(); ++i)
      if (chain[i].kind == network::DFac::Comm) {
        if (commAslash[i]) blocksOf(commA[i], cAP[i], cAQ[i]);
        if (commBslash[i]) blocksOf(commB[i], cBP[i], cBQ[i]);
      }
    // γ5 = diag(+I,−I) (Weyl): block-diagonal, so it costs no multiply and never flips the parity — it just
    // negates one running block (upper when the product is antidiagonal, lower when diagonal). A leading γ5
    // seeds the product as diag(+I,−I).
    const B2 id2 = {{PolyFactory::constant(nsym, Cx{1, 0}), PolyFactory::zero(nsym), PolyFactory::zero(nsym),
                     PolyFactory::constant(nsym, Cx{1, 0})}};
    auto neg2 = [&](const B2 &x) {
      B2 r;
      for (int k = 0; k < 4; ++k)
        r.data[k] = PolyFactory::zero(nsym) - x.data[k];
      return r;
    };
    // BARE commutator [A,B] = A·B − B·A is block-diagonal (A,B antidiagonal ⇒ A·B diagonal), like γ5 so it
    // never flips the parity: upper = P_a Q_b − P_b Q_a, lower = Q_a P_b − Q_b P_a, from the (upper-right,
    // lower-left) blocks of legs A,B. (The σ^{μν}=(i/2)[γ^μ,γ^ν] normalization is applied in the scalar.)
    auto subB2 = [&](const B2 &x, const B2 &y) {
      B2 r;
      for (int k = 0; k < 4; ++k)
        r.data[k] = x.data[k] - y.data[k];
      return r;
    };
    auto commBlocks = [&](const B2 &Pa, const B2 &Qa, const B2 &Pb, const B2 &Qb, B2 &Su, B2 &Sl) {
      Su = subB2(mul2(Pa, Qb), mul2(Pb, Qa));
      Sl = subB2(mul2(Qa, Pb), mul2(Qb, Pa));
    };
    // DFS over the free legs IN CHAIN ORDER, carrying the partial two-block product down the tree.
    // The running product is two Weyl blocks (m0,m1) with alternating roles (`antidiag`); the
    // antidiagonal-factor count is even, so the product is block-diagonal and each leaf's trace is
    // tr(m0)+tr(m1).
    //
    // Assignments sharing a free-leg prefix share the identical prefix product, so the mul2 count is
    // ~4/3·4^f rather than the ~4^f·L of re-folding each assignment from scratch (3.64 B vs 522 M
    // mul2 on a production flow). The token→mul2 sequence per leaf is the same either way, so every
    // tensor entry is bit-identical to the flat fold. Leaf visit order is ascending flat index: the first
    // free leg in chain order is the most significant digit, matching the `idx = idx*4 + val` read
    // convention. Live memory is one (m0,m1) pair per recursion level — chain-depth bounded, no
    // cache, no eviction.
    auto walk = [&](auto &&self, std::size_t i, int flat, const B2 &m0, const B2 &m1, bool started,
                    bool antidiag) -> void {
      if (i == chain.size()) {
        // `flat` has the walk's leg order (legs legsBefore..f-1 most significant); rotate its digits
        // back to the original order.
        const int orig = (flat % lowDigits) * highDigits + flat / lowDigits;
        F.entries[static_cast<std::size_t>(orig)] = m0(0, 0) + m0(1, 1) + m1(0, 0) + m1(1, 1);
        return;
      }
      const network::DFac &d = chain[i];
      // γ5 = diag(+I,-I) is SYMMETRIC, so `d.transposed` is a no-op here by construction.
      if (d.kind == network::DFac::Gamma5) { // block-diagonal: negate one block, parity unchanged
        if (!started) {
          self(self, i + 1, flat, id2, neg2(id2), true, false);
          return;
        }
        if (antidiag)
          self(self, i + 1, flat, neg2(m0), m1, started, antidiag);
        else
          self(self, i + 1, flat, m0, neg2(m1), started, antidiag);
        return;
      }
      if (d.kind == network::DFac::C) { // block-diagonal; blocks (transposed or not) in sP[i]/sQ[i]
        if (!started) {
          self(self, i + 1, flat, sP[i], sQ[i], true, false);
          return;
        }
        if (antidiag)
          self(self, i + 1, flat, mul2(m0, sQ[i]), mul2(m1, sP[i]), started, antidiag);
        else
          self(self, i + 1, flat, mul2(m0, sP[i]), mul2(m1, sQ[i]), started, antidiag);
        return;
      }
      if (d.kind == network::DFac::Comm) { // block-diagonal diag(Su,Sl); free legs branch 4-way each
        const bool aFree = !commAslash[i], bFree = !commBslash[i];
        for (int muA = 0; muA < (aFree ? 4 : 1); ++muA)
          for (int muB = 0; muB < (bFree ? 4 : 1); ++muB) {
            const B2 &Pa = aFree ? gP[muA] : cAP[i];
            const B2 &Qa = aFree ? gQ[muA] : cAQ[i];
            const B2 &Pb = bFree ? gP[muB] : cBP[i];
            const B2 &Qb = bFree ? gQ[muB] : cBQ[i];
            B2 Su, Sl;
            commBlocks(Pa, Qa, Pb, Qb, Su, Sl);
            // sigma is block-DIAGONAL, so its transpose is its two blocks transposed. Unlike gamma
            // and C these depend on the free-leg assignment, so this is the one transpose that
            // cannot be hoisted out of the DFS — it is still only two 2x2 swaps, and only for a
            // transposed Comm token.
            if (d.transposed) {
              Su = t2(Su);
              Sl = t2(Sl);
            }
            int nf = flat;
            if (aFree) nf = nf * 4 + muA;
            if (bFree) nf = nf * 4 + muB;
            if (!started)
              self(self, i + 1, nf, Su, Sl, true, false);
            else if (antidiag)
              self(self, i + 1, nf, mul2(m0, Sl), mul2(m1, Su), started, antidiag);
            else
              self(self, i + 1, nf, mul2(m0, Su), mul2(m1, Sl), started, antidiag);
          }
        return;
      }
      if (d.kind == network::DFac::Gamma) { // free leg: 4-way branch on the concrete component
        // The two arms are DUPLICATED rather than selected by a reference to one of two arrays, so
        // the common path's gP[mu] stays a direct access (measured neutral; kept as the shape that
        // cannot pessimise the hot path).
        if (d.transposed) {
          for (int mu = 0; mu < 4; ++mu) {
            const int nf = flat * 4 + mu;
            if (!started)
              self(self, i + 1, nf, tb->gP[mu], tb->gQ[mu], true, true);
            else if (antidiag)
              self(self, i + 1, nf, mul2(m0, tb->gQ[mu]), mul2(m1, tb->gP[mu]), started, !antidiag);
            else
              self(self, i + 1, nf, mul2(m0, tb->gP[mu]), mul2(m1, tb->gQ[mu]), started, !antidiag);
          }
          return;
        }
        for (int mu = 0; mu < 4; ++mu) {
          const int nf = flat * 4 + mu;
          if (!started)
            self(self, i + 1, nf, gP[mu], gQ[mu], true, true);
          else if (antidiag)
            self(self, i + 1, nf, mul2(m0, gQ[mu]), mul2(m1, gP[mu]), started, !antidiag);
          else
            self(self, i + 1, nf, mul2(m0, gP[mu]), mul2(m1, gQ[mu]), started, !antidiag);
        }
        return;
      }
      // Slash: fixed antidiagonal factor
      if (!started) {
        self(self, i + 1, flat, sP[i], sQ[i], true, true);
        return;
      }
      if (antidiag)
        self(self, i + 1, flat, mul2(m0, sQ[i]), mul2(m1, sP[i]), started, !antidiag);
      else
        self(self, i + 1, flat, mul2(m0, sP[i]), mul2(m1, sQ[i]), started, !antidiag);
    };
    const B2 seed0{}, seed1{}; // pre-start state: empty blocks (the fold's `started` flag seeds them)
    walk(walk, 0, 0, seed0, seed1, false, true);
    return F;
  }

  // ================================================================================================
  // 2. Lorentz contraction: dense factor tensors and index elimination
  // ================================================================================================

  namespace ndetail
  {
    /// Totally antisymmetric ε_{abcd}, ε_{0123}=+1.
    inline double levi(int a, int b, int c, int d)
    {
      int idx[4] = {a, b, c, d};
      double sgn = 1.0;
      for (int i = 0; i < 4; ++i)
        for (int j = i + 1; j < 4; ++j) {
          if (idx[i] == idx[j]) return 0.0;
          if (idx[i] > idx[j]) sgn = -sgn;
        }
      return sgn;
    }

    /// @brief Build the dense `4^rank` tensor for one @ref LorentzFactor, entry by entry.
    ///
    /// One branch per variant; the formula each writes, with `k` = the element's momentum resolved
    /// through the component table and `at`/`atS` the inverse atoms `1/k²` and `1/|k⃗|²`:
    ///
    ///   Metric    δ_{ab}                                     rank 2
    ///   Vector    k_a                                        rank 1
    ///   ProjT     δ_{ab} − k_a k_b · at                       rank 2  (transverse)
    ///   ProjL     k_a k_b · at                                rank 2  (longitudinal)
    ///   ProjM     δ_{ab}(spatial) − k_a k_b · atS             rank 2  (magnetic; row/col 0 vanish)
    ///   ProjE     P_T − P_M, written out                      rank 2  (electric)
    ///   Epsilon   ε_{abcd}                                    rank 4
    ///
    /// This is the DENSE form. Callers go through @ref push_elem_factors, which splits an electric
    /// projector into two rank-1 factors where it can — that is what lets the elimination cut the
    /// network there — and falls back to this builder for everything else.
    inline Factor elem_factor(int nsym, const LorentzFactor &el, const std::vector<std::array<Poly, 4>> &comp)
    {
      Factor F;
      if (el.kind == LorentzFactor::Metric) { // metric δ_{a,b}
        F.ids = {el.a, el.b};
        F.entries.assign(16, PolyFactory::zero(nsym));
        for (int i = 0; i < 4; ++i)
          F.entries[i * 4 + i] = PolyFactory::constant(nsym, Cx{1, 0});
      } else if (el.kind == LorentzFactor::Vector) { // vector on id a
        F.ids = {el.a};
        auto cc = factor_momentum(nsym, el, comp);
        F.entries = {cc[0], cc[1], cc[2], cc[3]};
      } else if (el.kind == LorentzFactor::ProjT) { // transverse projector P_T(k)_{a,b} = δ − k_a k_b INV(k)
        F.ids = {el.a, el.b};
        F.entries.assign(16, PolyFactory::zero(nsym));
        auto k = factor_momentum(nsym, el, comp);
        const Poly at = PolyFactory::atom(nsym, el.atom);
        for (int i = 0; i < 4; ++i)
          for (int j = 0; j < 4; ++j) {
            Poly e = (i == j) ? PolyFactory::constant(nsym, Cx{1, 0}) : PolyFactory::zero(nsym);
            e = e - (k[i] * k[j]) * at;
            F.entries[i * 4 + j] = std::move(e);
          }
      } else if (el.kind == LorentzFactor::ProjL) { // longitudinal projector P_L(k)_{a,b} = k_a k_b INV(k)
        F.ids = {el.a, el.b};
        F.entries.assign(16, PolyFactory::zero(nsym));
        auto k = factor_momentum(nsym, el, comp);
        const Poly at = PolyFactory::atom(nsym, el.atom);
        for (int i = 0; i < 4; ++i)
          for (int j = 0; j < 4; ++j)
            F.entries[i * 4 + j] = (k[i] * k[j]) * at;
      } else if (el.kind == LorentzFactor::ProjM) { // magnetic projector P_M_{i,j}=δ_{ij}−k_i k_j INVS(k) (spatial)
        F.ids = {el.a, el.b};
        F.entries.assign(16, PolyFactory::zero(nsym));
        auto k = factor_momentum(nsym, el, comp); // spatial part: zero the temporal (slot 0) component
        const Poly atS = PolyFactory::atom(nsym, el.atomS);
        for (int i = 0; i < 4; ++i)
          for (int j = 0; j < 4; ++j) {
            Poly e = (i == j && i > 0) ? PolyFactory::constant(nsym, Cx{1, 0}) : PolyFactory::zero(nsym);
            if (i > 0 && j > 0) e = e - (k[i] * k[j]) * atS;
            F.entries[i * 4 + j] = std::move(e);
          }
      } else if (el.kind == LorentzFactor::ProjE) { // electric projector P_E = P_T − P_M
        F.ids = {el.a, el.b};
        F.entries.assign(16, PolyFactory::zero(nsym));
        auto k = factor_momentum(nsym, el, comp);
        const Poly at = PolyFactory::atom(nsym, el.atom);
        const Poly atS = PolyFactory::atom(nsym, el.atomS);
        for (int i = 0; i < 4; ++i)
          for (int j = 0; j < 4; ++j) {
            const Poly kk = k[i] * k[j];
            Poly full = (i == j) ? PolyFactory::constant(nsym, Cx{1, 0}) : PolyFactory::zero(nsym);
            full = full - kk * at; // P_T entry
            Poly mag = (i == j && i > 0) ? PolyFactory::constant(nsym, Cx{1, 0}) : PolyFactory::zero(nsym);
            if (i > 0 && j > 0) mag = mag - kk * atS; // P_M entry
            F.entries[i * 4 + j] = full - mag;
          }
      } else { // Levi-Civita ε_{a,b,c,d}
        F.ids = {el.a, el.b, el.c, el.d};
        F.entries.assign(256, PolyFactory::zero(nsym));
        for (int i = 0; i < 4; ++i)
          for (int j = 0; j < 4; ++j)
            for (int p = 0; p < 4; ++p)
              for (int q = 0; q < 4; ++q) {
                const double s = levi(i, j, p, q);
                if (s != 0.0) F.entries[((i * 4 + j) * 4 + p) * 4 + q] = PolyFactory::constant(nsym, Cx{s, 0});
              }
      }
      return F;
    }

    /// @brief Push the dense factor(s) for one @ref LorentzFactor onto @p out.
    ///
    /// Everything except the finite-T ELECTRIC projector contributes exactly one factor, i.e. this is
    /// `out.push_back(elem_factor(...))`. `ProjE` is the exception, and the reason this wrapper
    /// exists: it has RANK 1 (the engine already knows — `projTrace4D` returns 1 for it), so instead
    /// of one dense 4x4 factor carrying BOTH Lorentz indices it can be emitted as an outer product of
    /// two 4-vectors, one per index:
    ///
    ///     P_E = v ⊗ v · INV(k) · INVS(k),   v_0 = |k⃗|²,   v_i = −k_0 k_i  (i = 1,2,3)
    ///
    /// Check the two corners against `P_E = P_T − P_M`: at (0,0) it gives `|k⃗|⁴/(k²|k⃗|²) = |k⃗|²/k²`,
    /// which is `1 − k_0²/k²`; at (i,j) it gives `k_0² k_i k_j/(k²|k⃗|²)`, which is
    /// `k_i k_j (1/|k⃗|² − 1/k²)`. Exact, not an approximation.
    ///
    /// WHY IT PAYS. `contract_factors` is greedy min-width variable elimination: its cost is
    /// exponential in the size of the id-union of each factor group. A dense `{a,b}` factor forces
    /// those two indices into a common group forever; two rank-1 factors `{a}` and `{b}` do not, so
    /// the elimination can cut the network there. That is the classic tensor-network separator win,
    /// and it is worth far more than halving one factor. Nothing in the elimination itself changes —
    /// it simply finds cheaper orderings once the artificial coupling is gone.
    ///
    /// `v_0` is `atomDen[el.atomS]`: the SPATIAL denominator |k⃗|², which the caller already holds, so
    /// no `k²` polynomial is needed anywhere (`k² − k_0² = |k⃗|²` is what makes that work).
    ///
    /// The split is unconditional; `test_rank1_proje` grades the two forms by calling both builders
    /// directly. The dense builder is still reached, by every element the guard below rejects.
    inline void push_elem_factors(std::vector<Factor> &out, int nsym, const LorentzFactor &el,
                                  const std::vector<std::array<Poly, 4>> &comp, const std::vector<Poly> &atomDen)
    {
      // atomS must be a real id with a filled denominator; a malformed net falls back to dense
      // rather than silently building a wrong factor. A self-contracted P_E (a == b) is a trace,
      // not a separable pair, so it goes dense too.
      const bool canSplit = el.kind == LorentzFactor::ProjE && el.a != el.b && el.atom >= 0 && el.atomS >= 0 &&
                            static_cast<std::size_t>(el.atomS) < atomDen.size();
      if (!canSplit) {
        out.push_back(elem_factor(nsym, el, comp));
        return;
      }
      const auto k = factor_momentum(nsym, el, comp);
      const Poly at = PolyFactory::atom(nsym, el.atom);   // 1/k²
      const Poly atS = PolyFactory::atom(nsym, el.atomS); // 1/|k⃗|²
      std::array<Poly, 4> v{atomDen[static_cast<std::size_t>(el.atomS)], PolyFactory::zero(nsym),
                            PolyFactory::zero(nsym), PolyFactory::zero(nsym)};
      for (int i = 1; i < 4; ++i)
        v[static_cast<std::size_t>(i)] = PolyFactory::zero(nsym) - k[0] * k[static_cast<std::size_t>(i)];
      // The two scalar atoms ride on ONE leg, so the product over the pair is v_a v_b · at · atS.
      Factor A, B;
      A.ids = {el.a};
      B.ids = {el.b};
      A.entries.reserve(4);
      B.entries.reserve(4);
      for (int i = 0; i < 4; ++i) {
        A.entries.push_back(v[static_cast<std::size_t>(i)] * at * atS);
        B.entries.push_back(v[static_cast<std::size_t>(i)]);
      }
      out.push_back(std::move(A));
      out.push_back(std::move(B));
    }

    /// First-seen-ordered union of all Lorentz ids carried by a factor group (duplicates dropped). The
    /// order matters: it fixes the union-index layout the elimination decodes against.
    inline std::vector<int> first_seen_union(const std::vector<Factor> &group)
    {
      std::vector<int> ids;
      for (const Factor &F : group)
        for (int id : F.ids)
          if (std::find(ids.begin(), ids.end(), id) == ids.end()) ids.push_back(id);
      return ids;
    }

    /// Merge the factors @p group (all sharing the Lorentz id @p elim) into one, then SUM over @p elim
    /// (0..3) — one step of variable elimination. The result carries the union of the group's ids minus
    /// @p elim. Each factor maps its own slots onto the union positions, so an id repeated within a
    /// factor (a self-trace) is handled by sharing the same union slot.
    inline Factor eliminate(int nsym, const std::vector<Factor> &group, int elim, const std::vector<Poly> &atomDen,
                            const std::vector<std::vector<int>> &units)
    {
      // Algorithm (one variable-elimination step):
      //   1. `unionIds` = all Lorentz ids carried by the group, first-seen order; `elim` is one of them.
      //   2. For each output assignment of the surviving ids (= union minus `elim`), sum over the 4
      //      values of `elim`: at each value, multiply every group factor's entry at the matching slot.
      //   3. Both the output index `outFlat` and each factor's read index are decoded/encoded MSB-first
      //      (id[0] most significant) so a rank>=2 asymmetric result is not transposed.
      //   4. Reduce the result tensor in place (unit-constraint + monomial cancellation) so projector
      //      `k⊗k·INV` factors don't bloat the running tensor across a long chain.
      // union of ids (in first-seen order), and `elim`'s position within it.
      const std::vector<int> unionIds = first_seen_union(group);
      int elimPos = -1;
      for (int p = 0; p < (int)unionIds.size(); ++p)
        if (unionIds[p] == elim) {
          elimPos = p;
          break;
        }
      const int unionRank = unionIds.size();
      // per factor, the union-position of each of its slots.
      std::vector<std::vector<int>> slotPos(group.size());
      for (std::size_t fIdx = 0; fIdx < group.size(); ++fIdx)
        for (int id : group[fIdx].ids)
          for (int p = 0; p < unionRank; ++p)
            if (unionIds[p] == id) {
              slotPos[fIdx].push_back(p);
              break;
            }
      // output ids = union minus elim.
      Factor out;
      for (int id : unionIds)
        if (id != elim) out.ids.push_back(id);
      const int outRank = out.ids.size();
      int outTotal = 1;
      for (int k = 0; k < outRank; ++k)
        outTotal *= 4;
      out.entries.assign(outTotal, PolyFactory::zero(nsym));
      // map output position -> union position (output is union with elimPos removed).
      std::vector<int> outToUnion;
      for (int p = 0; p < unionRank; ++p)
        if (p != elimPos) outToUnion.push_back(p);
      std::vector<int> idxVal(unionRank, 0); // current value at each union position
      for (int outFlat = 0; outFlat < outTotal; ++outFlat) {
        // decode MSB-first (out.ids[0] most significant) to match the read convention
        // `idx = idx*4 + idxVal[pos]` used everywhere — else a rank>=2 asymmetric output is transposed.
        int r = outFlat;
        for (int k = outRank - 1; k >= 0; --k) {
          idxVal[outToUnion[k]] = r % 4;
          r /= 4;
        }
        Poly acc = PolyFactory::zero(nsym);
        for (int elimVal = 0; elimVal < 4; ++elimVal) {
          idxVal[elimPos] = elimVal;
          // Seeded from the first factor: `scaled(e, 1)` is bit-identical to `constant(1) * e` and
          // avoids a scratch + sort (that identity multiply was 1/4-1/2 of all elimination multiplies).
          Poly prod = PolyFactory::zero(nsym);
          bool seeded = false;
          bool zero = false;
          for (std::size_t fIdx = 0; fIdx < group.size() && !zero; ++fIdx) {
            int idx = 0;
            for (int p : slotPos[fIdx])
              idx = idx * 4 + idxVal[p];
            const Poly &e = group[fIdx].data()[idx];
            if (e.empty()) {
              zero = true;
              break;
            }
            if (!seeded) {
              prod = PolyFactory::scaled(e, Cx{1, 0});
              seeded = true;
            } else
              prod = prod * e;
          }
          // an EMPTY group is the empty product = 1
          if (!zero && !seeded) prod = PolyFactory::constant(nsym, Cx{1, 0});
          if (!zero) acc = std::move(acc) + std::move(prod); // rvalue +: first iteration MOVES prod
        }
        // Reduce the intermediate IN PLACE: cancel bare-loop atoms (sin²→1-cos² makes k²=l1² a monomial)
        // and collapse sin² powers, so projector `k⊗k·INV` factors don't bloat the running tensor across
        // a long pure-gauge chain (the ZA4 monster nets) — only cleaning at the end is too late.
        if (!units.empty()) {
          NT_STAT_TIMER(t_cf_reduce);
          // Both reductions usually pass through; moving picks the rvalue overloads, which then move
          // instead of deep-copying. `acc` is overwritten by the assignment whose RHS moves from it.
          acc = divThroughMonomialAtoms(reduce_units(std::move(acc), units), atomDen);
        }
        out.entries[outFlat] = std::move(acc);
      }
      return out;
    }

    /// @brief Reject an OPEN (uncontracted) Lorentz index before it is silently summed away.
    ///
    /// `eliminate` sums EVERY live id over 0..3, whether or not a second slot carries it. An id
    /// appearing exactly once across the factor list is therefore not "left free": it is contracted
    /// against `(1,1,1,1)`, which is not a tensor operation at all. The result is a plausible-looking
    /// but meaningless scalar, with no diagnostic anywhere — the worst failure mode the engine can
    /// have. A finished network is a scalar (see documentation/getting_started/scope-and-conventions.md),
    /// so a once-occurring id is always a caller error: an unclosed hand-built net, a mis-split
    /// diagram, or a projector/basis element left off.
    ///
    /// Only count 1 is rejected. Count 2 is the ordinary contraction (including a self-trace whose two
    /// slots sit on the SAME factor, e.g. `g^{μμ}`); counts ≥ 3 are caught upstream by the front-end
    /// (`NumTrace::badlabel`) and are left alone here so this guard cannot change what a valid net does.
    inline void assert_no_open_ids(const std::vector<Factor> &facs)
    {
      // Flat parallel arrays, not a map: id lists are tiny (≤ ~14 distinct) and this runs per Lorentz
      // term of every diagram, so a linear scan beats any allocation.
      gch::small_vector<int, 16> ids, cnt;
      for (const Factor &F : facs)
        for (int id : F.ids) {
          std::size_t p = 0;
          for (; p < ids.size(); ++p)
            if (ids[p] == id) break;
          if (p == ids.size()) {
            ids.push_back(id);
            cnt.push_back(1);
          } else
            ++cnt[p];
        }
      for (std::size_t p = 0; p < ids.size(); ++p)
        if (cnt[p] == 1) {
          const std::string msg = "numtracer: Lorentz index id " + std::to_string(ids[p]) +
                                  " is OPEN (occurs once) — the network does not close to a scalar. "
                                  "Every Lorentz index must be contracted: tie the leg off with a "
                                  "metric/vector/projector, or pin it to a fixed component. (Contracting "
                                  "an open index would silently sum it over 0..3 and return a "
                                  "meaningless number.)";
          NT_THROW(std::runtime_error, msg.c_str());
        }
    }

    /// @brief Size of the union of the Lorentz ids carried by every factor incident to @p cand.
    ///
    /// This is the min-width score: eliminating `cand` merges exactly those factors into one
    /// intermediate, whose rank is this union's size. Linear scans (not a set) on purpose — a factor
    /// carries a handful of ids and the union is bounded by the network's treewidth, so the constant
    /// factor of a hash set costs more than it saves.
    inline std::size_t incident_union_size(const std::vector<Factor> &facs, int cand)
    {
      gch::small_vector<int, 16> unionIds;
      for (const Factor &F : facs) {
        const bool incident = std::find(F.ids.begin(), F.ids.end(), cand) != F.ids.end();
        if (!incident) continue;
        for (int id : F.ids)
          if (std::find(unionIds.begin(), unionIds.end(), id) == unionIds.end()) unionIds.push_back(id);
      }
      return unionIds.size();
    }

    /// Contract a set of dense factors over all their Lorentz ids except those in @p open, by GREEDY
    /// VARIABLE ELIMINATION: repeatedly pick the id whose incident factors have the smallest combined
    /// id-set (the MIN-WIDTH heuristic — the score is the size of the incident-id UNION, i.e. the rank
    /// of the intermediate the elimination would create, NOT the number of incident factors, which is
    /// what min-degree would count), merge those factors, and sum that id out. This keeps every
    /// intermediate tensor treewidth-bounded — a single global 4^G sum (G = all ids) is exponential and
    /// blows up for the quark triangle (G≈14); elimination stays at 4^(few) per step.
    ///
    /// The factors that remain carry only ids of @p open.
    inline std::vector<Factor> eliminate_ids(int nsym, std::vector<Factor> facs, const std::vector<int> &open,
                                             const std::vector<Poly> &atomDen,
                                             const std::vector<std::vector<int>> &units)
    {
      // Algorithm (greedy min-width elimination), repeated until no shared ids remain:
      //   1. collect the distinct live Lorentz ids;
      //   2. score each id by the size of the combined id-set of its incident factors (the rank of
      //      the intermediate that eliminating it would create) and pick the smallest;
      //   3. partition factors into those touching that id (`group`) and the rest, merge+sum the group
      //      over that id via `eliminate`, push the result back, repeat;
      for (;;) {
        int bestId = -1;
        {
          NT_STAT_TIMER(t_cf_score);
          // distinct ids still live, and which factors carry each.
          std::vector<int> ids;
          for (const Factor &F : facs)
            for (int id : F.ids) {
              bool seen = false;
              for (int u : ids)
                if (u == id) {
                  seen = true;
                  break;
                }
              if (!seen && std::find(open.begin(), open.end(), id) == open.end()) ids.push_back(id);
            }
          if (ids.empty()) break;
          // choose the id with the smallest incident-factor union (min width).
          std::size_t bestUnionSize = SIZE_MAX;
          for (int cand : ids) {
            const std::size_t width = incident_union_size(facs, cand);
            if (width < bestUnionSize) {
              bestUnionSize = width;
              bestId = cand;
            }
          }
        }
        NT_STAT_ADD(cf_steps, 1);
        // partition: factors incident to bestId vs the rest.
        std::vector<Factor> group, rest;
        for (Factor &F : facs) {
          bool has = false;
          for (int id : F.ids)
            if (id == bestId) {
              has = true;
              break;
            }
          (has ? group : rest).push_back(std::move(F));
        }
        rest.push_back(eliminate(nsym, group, bestId, atomDen, units));
        facs = std::move(rest);
      }
      return facs;
    }

    /// Contract a set of dense factors into one scalar Poly (@ref eliminate_ids).
    ///
    /// Throws (via @ref assert_no_open_ids) if the factor list does not close — see there for why an
    /// open index cannot simply be left free.
    inline Poly contract_factors(int nsym, std::vector<Factor> facs, const std::vector<Poly> &atomDen,
                                 const std::vector<std::vector<int>> &units)
    {
      assert_no_open_ids(facs);
      facs = eliminate_ids(nsym, std::move(facs), {}, atomDen, units);
      // remaining factors are scalars (no ids): multiply their single entries. Seeded from the first
      // factor, as in `eliminate` above. A zero factor absorbs, so stop there.
      Poly prod = PolyFactory::zero(nsym);
      bool seeded = false;
      for (const Factor &F : facs) {
        if (F.data().empty()) {
          prod = PolyFactory::zero(nsym);
          seeded = true;
          break;
        }
        if (!seeded) {
          prod = PolyFactory::scaled(F.data()[0], Cx{1, 0});
          seeded = true;
        } else
          prod = prod * F.data()[0];
      }
      if (!seeded) prod = PolyFactory::constant(nsym, Cx{1, 0}); // empty product = 1
      return prod;
    }

    /// @brief Reduce a Dirac-trace @ref Factor to a scalar @ref Poly when there is NO surrounding
    ///        Lorentz net. Three cases: (a) no free legs → the scalar entry; (b) the trace is
    ///        structurally zero (odd antidiagonal count — `trace_dirac_loop` zeroed every entry) → 0; (c)
    ///        every free-leg id is PAIRED (a γ^μ…γ^μ self-contraction, e.g. a dressed numerator whose
    ///        IDENT/SLASH choice left two free legs on the same id) → sum those ids via
    ///        @ref contract_factors. An UNPAIRED free leg with no Lorentz partner is a genuinely
    ///        uncontracted Lorentz index (an ill-formed/mis-split diagram) and still throws.
    ///        This is what lets the dressed-collection combination loop produce odd / self-paired
    ///        chains (which the front-end odd-trace filter never sees) without a spurious abort.
    inline Poly close_free_legs(int nsym, const Factor &T, const std::vector<Poly> &atomDen,
                                const std::vector<std::vector<int>> &units)
    {
      const std::vector<Poly> &entries = T.data();
      if (T.ids.empty()) return entries.empty() ? PolyFactory::constant(nsym, Cx{1, 0}) : entries[0];
      bool allZero = true;
      for (const Poly &v : entries)
        if (!v.empty()) {
          allZero = false;
          break;
        }
      if (allZero) return PolyFactory::zero(nsym); // odd antidiagonal count: trace ≡ 0
      std::vector<int> s = T.ids;
      std::sort(s.begin(), s.end());
      bool paired = true;
      for (std::size_t i = 0; i < s.size();) {
        std::size_t j = i;
        while (j < s.size() && s[j] == s[i])
          ++j;
        if ((j - i) % 2 != 0) {
          paired = false;
          break;
        }
        i = j;
      }
      if (paired) return contract_factors(nsym, {T}, atomDen, units); // self-contract paired legs
      assert_no_open_ids({T});                                        // names the open index
      NT_THROW(std::runtime_error, "numtracer: the Dirac chain has an open gamma index and there is no "
                                   "Lorentz network to contract it");
    }

    /// @brief Split a Dirac chain at @ref network::DFac::LoopSep markers into its independent closed
    ///        spinor loops. A chain with no separator yields one segment (the whole chain) — so
    ///        single-loop diagrams are unaffected. Each segment is traced separately and the resulting
    ///        Lorentz tensors are multiplied / contracted by @ref contract_factors.
    inline std::vector<network::DiracChain> split_loops(const network::DiracChain &chain)
    {
      std::vector<network::DiracChain> segs;
      network::DiracChain cur;
      for (const network::DFac &d : chain) {
        if (d.kind == network::DFac::LoopSep) {
          if (!cur.empty()) segs.push_back(std::move(cur));
          cur.clear();
        } else
          cur.push_back(d);
      }
      if (!cur.empty()) segs.push_back(std::move(cur));
      return segs;
    }

    /// @brief Trace each spinor loop of @p dirac into a Lorentz @ref Factor (one per loop). Each loop is
    ///        an independent γ-trace; the Lorentz indices they share are contracted later via the Lorentz net
    ///        (or, with no Lorentz net, among themselves). Empty segments are skipped.
    inline std::vector<Factor> dirac_loop_factors(int nsym, const network::DiracChain &dirac,
                                                  const std::vector<std::array<Poly, 4>> &comp)
    {
      std::vector<Factor> fs;
      for (const network::DiracChain &seg : split_loops(dirac))
        fs.push_back(trace_dirac_loop(nsym, seg, comp));
      return fs;
    }

    /// @brief Close a set of Dirac-loop Factors with NO surrounding Lorentz net: contract them together
    ///        (indices shared between loops, or a loop's self-paired indices, are summed). One loop with
    ///        no free legs is its scalar; one loop with free legs defers to @ref close_free_legs (odd→0 /
    ///        paired self-contract / unpaired→throw).
    inline Poly close_loops(int nsym, const std::vector<Factor> &fs, const std::vector<Poly> &atomDen,
                            const std::vector<std::vector<int>> &units)
    {
      if (fs.empty()) return PolyFactory::constant(nsym, Cx{1, 0});
      if (fs.size() == 1) return close_free_legs(nsym, fs[0], atomDen, units);
      return contract_factors(nsym, fs, atomDen, units); // multiple loops: contract their shared legs
    }
  } // namespace ndetail

  // ================================================================================================
  // 3. Projector-algebra fusion (T/L/E/M), applied before the projectors are expanded
  // ================================================================================================

  namespace ndetail
  {
    /// Whether two projector factors carry the same momentum.
    inline bool same_momentum(const LorentzFactor &x, const LorentzFactor &y)
    {
      return x.vid == y.vid && x.vlc == y.vlc;
    }

    /// `tr P` in 4D: `tr P_T=3, tr P_L=1, tr P_E=1, tr P_M=2` (cf. test_projector_identity).
    inline int projTrace4D(LorentzFactor::Kind k)
    {
      switch (k) {
      case LorentzFactor::ProjT:
        return 3;
      case LorentzFactor::ProjL:
        return 1;
      case LorentzFactor::ProjE:
        return 1;
      case LorentzFactor::ProjM:
        return 2;
      default:
        return 0;
      }
    }
    /// `P_T·P_E = P_E` and `P_T·P_M = P_M` (on the same momentum): returns which of the pair survives
    /// (0 = @p A, 1 = @p B), or -1 when the pair is not of this form.
    inline int projAbsorbedByT(LorentzFactor::Kind A, LorentzFactor::Kind B)
    {
      auto em = [](LorentzFactor::Kind x) { return x == LorentzFactor::ProjE || x == LorentzFactor::ProjM; };
      if (A == LorentzFactor::ProjT && em(B)) return 1;
      if (B == LorentzFactor::ProjT && em(A)) return 0;
      return -1;
    }
    /// The projector of kind @p k on the outer indices @p a, @p b, keeping @p src's momentum and atoms.
    inline LorentzFactor makeProj(LorentzFactor::Kind k, int a, int b, const LorentzFactor &src)
    {
      LorentzFactor f = src;
      f.kind = k;
      f.a = a;
      f.b = b;
      return f;
    }

    NUMTRACER_FUNC void fuse_projectors(std::vector<LorentzFactor> &e, Cx &coeff)
    {
      // cheap early-exit: nothing to fuse without ≥2 projector elements.
      int nproj = 0, maxIdx = -1;
      for (const LorentzFactor &el : e) {
        if (el.is_projector()) ++nproj;
        maxIdx = std::max(maxIdx, std::max(std::max(el.a, el.b), std::max(el.c, el.d)));
      }
      if (nproj < 2) return;

      bool changed = true;
      while (changed) {
        changed = false;
        if (coeff.re == 0 && coeff.im == 0) return;

        // Lorentz-index multiplicity over the whole element list (a shared index is a dummy iff == 2).
        std::vector<int> mult(maxIdx + 1, 0);
        auto bump = [&](int idx) {
          if (idx >= 0 && idx <= maxIdx) ++mult[idx];
        };
        for (const LorentzFactor &el : e) {
          if (el.kind == LorentzFactor::Epsilon) {
            bump(el.a);
            bump(el.b);
            bump(el.c);
            bump(el.d);
          } else if (el.kind == LorentzFactor::Vector) {
            bump(el.a);
          } else { // Metric / ProjT / ProjL / ProjE / ProjM
            bump(el.a);
            bump(el.b);
          }
        }

        for (std::size_t i = 0; i < e.size() && !changed; ++i) {
          if (!e[i].is_projector() || e[i].a == e[i].b) continue;
          for (std::size_t j = i + 1; j < e.size(); ++j) {
            if (!e[j].is_projector() || e[j].a == e[j].b) continue;
            if (!same_momentum(e[i], e[j])) continue; // same momentum only
            const LorentzFactor::Kind kA = e[i].kind, kB = e[j].kind;
            // same projector (full field identity) ⇒ idempotent; T·E / T·M ⇒ the E/M factor survives;
            // orthogonal pair ⇒ vanishes. `keep` is the factor whose kind, momentum and atoms survive.
            const bool same = (kA == kB) && e[i].atom == e[j].atom && e[i].atomS == e[j].atomS;
            const int absorbed = projAbsorbedByT(kA, kB);
            const bool ortho = network::mdetail::orthogonal_kinds(kA, kB);
            if (!same && absorbed < 0 && !ortho) continue;
            const LorentzFactor &keep = (absorbed == 1) ? e[j] : e[i];
            const bool survives = same || absorbed >= 0;

            // shared indices among {a,b} that are CLEAN dummies (multiplicity exactly 2).
            int sharedCount = 0, sharedIdx = -1;
            for (int x : {e[i].a, e[i].b})
              if ((x == e[j].a || x == e[j].b) && mult[x] == 2) {
                ++sharedCount;
                sharedIdx = x;
              }
            if (sharedCount == 0) continue;

            std::vector<LorentzFactor> out;
            out.reserve(e.size());
            for (std::size_t t = 0; t < e.size(); ++t)
              if (t != i && t != j) out.push_back(e[t]);
            if (sharedCount == 2) { // full contraction → scalar trace (orthogonal ⇒ 0)
              const int tr = survives ? projTrace4D(keep.kind) : 0;
              coeff = Cx{coeff.re * tr, coeff.im * tr};
            } else if (survives) { // single shared index → fused projector on the outer indices
              const int outA = (e[i].a == sharedIdx) ? e[i].b : e[i].a;
              const int outB = (e[j].a == sharedIdx) ? e[j].b : e[j].a;
              out.push_back(makeProj(keep.kind, outA, outB, keep));
            } else { // orthogonal single contraction → zero tensor → whole term vanishes
              coeff = Cx{0, 0};
            }
            e.swap(out);
            changed = true;
            break;
          }
        }
      }
    }

  } // namespace ndetail

  // ================================================================================================
  // 4. The pipeline: input checks, contract_net, contract
  // ================================================================================================

  /// Multi-term denominator cancellation (@ref divThroughPolyAtoms) — on by default; `NT_GEN_NO_POLYDIV=1`
  /// disables it (the A/B control).
  inline bool polydiv_enabled()
  {
    static const bool on = !env_flag("NT_GEN_NO_POLYDIV");
    return on;
  }

  namespace ndetail
  {
    /// @brief Refuse a diagram that references a momentum the component table does not hold, or a
    ///        projector whose `1/k²` has no denominator — before any polynomial is built.
    ///
    /// Without it an out-of-range momentum id reads past `comp` (a crash, or `std::bad_alloc` from a
    /// garbage vector), and a projector without a registered atom contracts to a polynomial whose
    /// `1/k²` nothing can evaluate. Collects the extreme ids over everything `add`ed in one
    /// branch-light pass; the message is only built on failure.
    struct InputScan {
      int vidLo = 0, vidHi = -1, atomLo = 0, atomHi = -1;

      void vid(int v)
      {
        vidLo = std::min(vidLo, v);
        vidHi = std::max(vidHi, v);
      }
      void atom(int a)
      {
        atomLo = std::min(atomLo, a);
        atomHi = std::max(atomHi, a);
      }
      void add(const DFac &d)
      {
        for (const auto &t : d.vlc)
          vid(t.second);
        for (const auto &t : d.vlc2)
          vid(t.second);
      }
      void add(const LorentzFactor &f)
      {
        for (const auto &c : f.vlc)
          vid(c.second);
        if (!f.is_projector()) return;
        if (f.vlc.empty()) vid(f.vid);
        if (f.kind != LorentzFactor::ProjM) atom(f.atom);
        if (f.kind == LorentzFactor::ProjE || f.kind == LorentzFactor::ProjM) atom(f.atomS);
      }
      void add(const DiracChain &chain)
      {
        for (const DFac &d : chain)
          add(d);
      }
      void add(const LorentzNet &lor)
      {
        for (const LorentzTerm &t : lor)
          for (const LorentzFactor &f : t.e)
            add(f);
      }
      void verify(std::size_t nMom, std::size_t nAtom) const
      {
        if (vidLo < 0 || (vidHi >= 0 && static_cast<std::size_t>(vidHi) >= nMom))
          NT_THROW(std::out_of_range, ("numtracer: momentum id " + std::to_string(vidLo < 0 ? vidLo : vidHi) +
                                       " is not in the frame (it has " + std::to_string(nMom) + " momenta)")
                                          .c_str());
        if (atomLo < 0 || (atomHi >= 0 && static_cast<std::size_t>(atomHi) >= nAtom))
          NT_THROW(std::invalid_argument,
                   ("numtracer: a projector's 1/k^2 atom id " + std::to_string(atomLo < 0 ? atomLo : atomHi) +
                    " has no registered denominator. Contract through a non-const Frame (which assigns "
                    "atoms), or register the net's denominators first (Frame::add_denominators).")
                       .c_str());
      }
    };

    /// The product of @p facs and @p tensors, contracted to a scalar.
    inline Poly contract_tensors(int nsym, const std::vector<Factor> &facs, std::vector<LorentzTensor> tensors,
                                 const std::vector<Poly> &atomDen, const std::vector<std::vector<int>> &units)
    {
      std::vector<Factor> all = facs;
      for (const LorentzTensor &tensor : tensors)
        all.push_back({tensor.ids, {}, &tensor.entries});
      assert_no_open_ids(all);
      for (const Factor &F : facs)
        tensors.push_back({F.ids, F.data()});
      return TensorContraction(nsym, atomDen, units)(std::move(tensors));
    }

    /// @brief The contraction pipeline: trace the Dirac loops, contract each Lorentz term against
    ///        them (with per-step unit and atom reductions when @p units is non-empty), then
    ///        reduce_units, monomial-atom and multi-term-atom (polydiv) cancellation.
    inline Poly contract_net(int nsym, const DiracChain &dirac, const LorentzNet &lor,
                             const std::vector<std::array<Poly, 4>> &comp, const std::vector<Poly> &atomDen,
                             const std::vector<std::vector<int>> &units, const std::vector<LorentzTensor> &tensors)
    {
      NT_STAT_ADD(traces, 1);
      // a component may hold SEVERAL independent spinor loops (e.g. a quark loop + the projection-closed
      // external line, tied only by gluon propagators) — trace each into its own Lorentz tensor; the
      // Lorentz indices they share contract via the Lorentz net below. tr(1)=4 rides each loop's trace.
      std::vector<Factor> loops;
      {
        NT_STAT_TIMER(t_dirac);
        loops = dirac_loop_factors(nsym, dirac, comp);
      }
      // pre-reduce the atom denominators (idempotent if the caller already did) so monomial-cancellation
      // detection works during the per-step intermediate reduction inside contract_factors.
      //
      // The generated driver already reduces the table once at setup, so this is normally a no-op:
      // test the pass-through predicate and alias the caller's table unless an entry needs rewriting
      // (value-identical, and no per-trace deep copy of the table).
      std::vector<Poly> adenOwned;
      bool needReduce = false;
      for (const Poly &a : atomDen)
        if (!reduceUnitsIsNoop(a, units)) {
          needReduce = true;
          break;
        }
      if (needReduce) {
        adenOwned = atomDen;
        for (Poly &a : adenOwned)
          a = reduce_units(std::move(a), units);
      }
      const std::vector<Poly> &aden = needReduce ? adenOwned : atomDen;
      Poly result = PolyFactory::zero(nsym);
      std::vector<LorentzFactor> fused;
      for (const LorentzTerm &lt : lor) {
        // fold same-momentum projector chains (P·P→P, orthogonal→0) before expansion. Fusion needs
        // two projectors, so a term with fewer is read in place rather than copied.
        Cx co = lt.coeff;
        // An exact zero term (e.g. the one `mul` leaves when it prunes every product) contributes
        // nothing; contracting it could also trip the open-index guard on legs its factors closed.
        if (co.re == 0 && co.im == 0) continue;
        std::vector<Factor> facs;
        {
          NT_STAT_TIMER(t_elem);
          const std::vector<LorentzFactor> *elems = &lt.e;
          if (std::count_if(lt.e.begin(), lt.e.end(), [](const LorentzFactor &f) { return f.is_projector(); }) >= 2) {
            fused = lt.e;
            fuse_projectors(fused, co);
            if (co.re == 0 && co.im == 0) continue;
            elems = &fused;
          }
          facs.reserve(loops.size() + elems->size());
          for (const Factor &L : loops)
            facs.push_back({L.ids, {}, &L.data()});
          for (const LorentzFactor &el : *elems)
            push_elem_factors(facs, nsym, el, comp, aden);
        }
        // move the per-term factor list into contract_factors (consumed by value) — avoids
        // a redundant deep copy of every Factor's Poly entries.
        Poly term;
        {
          NT_STAT_TIMER(t_contract);
          term = tensors.empty() ? contract_factors(nsym, std::move(facs), aden, units)
                                 : contract_tensors(nsym, facs, tensors, aden, units);
        }
        // `scaled` instead of `* constant(co)`: bit-identical (see PolyFactory::scaled) without the
        // scratch + sort. Once per Lorentz term per trace, on the FULLY CONTRACTED term.
        term = PolyFactory::scaled(term, co);
        result = std::move(result) + std::move(term);
      }
      if (lor.empty()) result = close_loops(nsym, loops, aden, units);
      // sin^2 -> 1 - cos^2 BEFORE cancellation: collapses bare-loop k²=l1²(cos²+sin²) to the monomial l1²
      // (so its atom cancels) and shrinks the polynomial to the FORM angular basis.
      {
        NT_STAT_TIMER(t_reduce);
        result = reduce_units(std::move(result), units); // pass-through MOVES the whole trace polynomial
      }
      {
        NT_STAT_TIMER(t_divmono);
        result = divThroughMonomialAtoms(std::move(result), aden);
      }
      // Then cancel the MULTI-TERM (shifted-line) denominators by exact polynomial division — the case
      // divThroughMonomialAtoms structurally cannot reach. Off via NT_GEN_NO_POLYDIV=1 for A/B.
      // NOTE `aden`, not `atomDen`: the trial division must see the SAME unit-reduced denominators the
      // intermediate reductions used, or a numerator reduced mod ΣU²=1 will not divide by an unreduced D.
      if (!polydiv_enabled()) return result;
      NT_STAT_TIMER(t_divpoly);
      return divThroughPolyAtoms(std::move(result), aden);
    }

    NUMTRACER_FUNC Poly contract(int nsym, const DiracChain &dirac, const LorentzNet &lor,
                                 const std::vector<std::array<Poly, 4>> &comp, const std::vector<Poly> &atomDen,
                                 const std::vector<std::vector<int>> &units, const Space &space,
                                 const std::vector<LorentzTensor> &tensors)
    {
      InputScan scan;
      scan.add(dirac);
      scan.add(lor);
      scan.verify(comp.size(), atomDen.size());
      return contract_net(nsym, dirac, lor, comp, atomDen, units, tensors);
    }

    /// The labels that occur once in a product, ascending: the indices it leaves open.
    inline std::vector<int> open_ids(const std::vector<Factor> &facs)
    {
      std::vector<int> ids;
      for (const Factor &F : facs)
        ids.insert(ids.end(), F.ids.begin(), F.ids.end());
      std::sort(ids.begin(), ids.end());
      std::vector<int> open;
      for (std::size_t i = 0; i < ids.size(); ++i)
        if ((i == 0 || ids[i - 1] != ids[i]) && (i + 1 == ids.size() || ids[i + 1] != ids[i])) open.push_back(ids[i]);
      return open;
    }

    NUMTRACER_FUNC LorentzTensor components(int nsym, const LorentzNet &net,
                                            const std::vector<std::array<Poly, 4>> &comp,
                                            const std::vector<Poly> &atomDen,
                                            const std::vector<std::vector<int>> &units)
    {
      InputScan scan;
      scan.add(net);
      scan.verify(comp.size(), atomDen.size());
      LorentzTensor sum;
      bool first = true;
      for (const LorentzTerm &term : net) {
        std::vector<LorentzFactor> elements = term.e;
        Cx coefficient = term.coeff;
        fuse_projectors(elements, coefficient);
        if (coefficient.re == 0 && coefficient.im == 0) continue;
        std::vector<Factor> facs;
        for (const LorentzFactor &element : elements)
          push_elem_factors(facs, nsym, element, comp, atomDen);
        const std::vector<int> open = open_ids(facs);
        if (first) {
          sum.ids = open;
          sum.entries.assign(std::size_t(1) << (2 * open.size()), PolyFactory::zero(nsym));
          first = false;
        } else if (open != sum.ids)
          NT_THROW(std::invalid_argument, "numtracer: the terms of a tensor leave different Lorentz indices open");
        facs = eliminate_ids(nsym, std::move(facs), open, atomDen, units);
        for (std::size_t flat = 0; flat < sum.entries.size(); ++flat) {
          const auto value = [&](int id) {
            const auto place = std::lower_bound(open.begin(), open.end(), id) - open.begin();
            return (flat >> (2 * (open.size() - 1 - static_cast<std::size_t>(place)))) & 3;
          };
          Poly product = PolyFactory::constant(nsym, coefficient);
          for (const Factor &F : facs) {
            std::size_t position = 0;
            for (const int id : F.ids)
              position = position * 4 + value(id);
            const Poly &entry = F.data()[position];
            product = entry.empty() ? PolyFactory::zero(nsym) : product * entry;
            if (product.empty()) break;
          }
          if (!product.empty()) sum.entries[flat] = std::move(sum.entries[flat]) + std::move(product);
        }
      }
      if (first) sum.entries = {PolyFactory::zero(nsym)};
      for (Poly &entry : sum.entries)
        entry = divThroughMonomialAtoms(reduce_units(std::move(entry), units), atomDen);
      return sum;
    }
  } // namespace ndetail

  // ================================================================================================
  // 5. Projector denominators k² for the frame
  // ================================================================================================

  /// @brief Build the projector inverse-atom denominators by scanning the Lorentz nets for every
  ///        projector kind. Each carries its momentum `k` (a frame momentum `vid`, or a linear
  ///        combination `vlc`); a transverse / longitudinal / electric projector fills its full atom
  ///        `atomDen[atom] = k² = Σ_μ k_μ²`, and an electric / magnetic projector fills its spatial
  ///        atom `atomDen[atomS] = |k⃗|² = Σ_{μ=1..3} k_μ²` (component 0 = temporal). The result is
  ///        sized to hold every id seen (others are unused all-zero polynomials).
  NUMTRACER_FUNC std::vector<Poly> ndetail::collect_atom_denoms(int nsym, const std::vector<LorentzNet> &lors,
                                                                const std::vector<std::array<Poly, 4>> &comp,
                                                                const Space &space)
  {
    const auto isProj = [](const LorentzFactor &e) { return e.is_projector(); };
    int maxId = -1;
    for (const LorentzNet &nv : lors)
      for (const LorentzTerm &pt : nv)
        for (const LorentzFactor &e : pt.e)
          if (isProj(e)) {
            if (e.atom > maxId) maxId = e.atom;   // full 1/k² atom (ProjT/ProjL/ProjE)
            if (e.atomS > maxId) maxId = e.atomS; // spatial 1/|k⃗|² atom (ProjE/ProjM)
          }
    std::vector<Poly> atomDen(maxId + 1, PolyFactory::zero(nsym));
    // An atom id names ONE denominator. The front end is supposed to guarantee that; if two projectors
    // shared an id while carrying different momenta, every cancellation against that id would divide
    // by the wrong polynomial. Record which ids have been written so a genuine rewrite (same id,
    // DIFFERENT denominator) is caught; a repeat of the identical denominator is the normal case (the
    // same projector appearing in many terms) and must stay silent.
    std::vector<char> written(static_cast<std::size_t>(maxId + 1), 0);
    // Exact term-wise equality is the right test here (there is no Poly::operator==): both sides
    // are built by the same deterministic Σ_μ comp[μ]² over the same component table, so equal
    // momenta give bit-equal polynomials and any difference means genuinely different momenta.
    const auto sameDen = [](const Poly &x, const Poly &y) {
      if (x.terms.size() != y.terms.size()) return false;
      for (std::size_t i = 0; i < x.terms.size(); ++i)
        if (!(x.terms[i].first == y.terms[i].first) || x.terms[i].second.re != y.terms[i].second.re ||
            x.terms[i].second.im != y.terms[i].second.im)
          return false;
      return true;
    };
    const auto claim = [&](int id, Poly &&den, const char *what) {
      auto &slot = atomDen[static_cast<std::size_t>(id)];
      if (written[static_cast<std::size_t>(id)]) {
        if (!sameDen(slot, den)) NT_THROW(std::runtime_error, what);
        return;
      }
      written[static_cast<std::size_t>(id)] = 1;
      slot = std::move(den);
    };
    for (const LorentzNet &nv : lors)
      for (const LorentzTerm &pt : nv)
        for (const LorentzFactor &e : pt.e)
          if (isProj(e)) {
            // A single frame momentum reads its table row directly (the generator's case, and
            // bit-identical to what it always was); a linear combination is summed first.
            if (e.vlc.empty() && (e.vid < 0 || static_cast<std::size_t>(e.vid) >= comp.size()))
              NT_THROW(std::out_of_range, "collect_atom_denoms: a projector's momentum id is not in the frame");
            const std::array<Poly, 4> kc =
                e.vlc.empty() ? std::array<Poly, 4>{} : ndetail::mom_components(nsym, e.vlc, comp);
            const auto &cv = e.vlc.empty() ? comp[e.vid] : kc;
            if (e.atom >= 0) { // full k² = Σ_μ comp[μ]²
              Poly k2 = PolyFactory::zero(nsym);
              for (int mu = 0; mu < 4; ++mu)
                k2 = k2 + cv[mu] * cv[mu];
              claim(e.atom, std::move(k2),
                    "collect_atom_denoms: two projectors share an `atom` id but carry different "
                    "momenta — one denominator would silently overwrite the other");
            }
            if (e.atomS >= 0) { // spatial |k⃗|² = Σ_{μ=1..3} comp[μ]² (component 0 = temporal)
              Poly ks2 = PolyFactory::zero(nsym);
              for (int mu = 1; mu < 4; ++mu)
                ks2 = ks2 + cv[mu] * cv[mu];
              claim(e.atomS, std::move(ks2),
                    "collect_atom_denoms: two projectors share an `atomS` spatial atom id but carry "
                    "different momenta — one denominator would silently overwrite the other");
            }
          }
    return atomDen;
  }

#endif // NUMTRACER_DEFINE_BODIES

} // namespace numtracer::inline engine
