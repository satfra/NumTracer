(* ::Package:: *)

(* FunKit adapter: rewrite a traced flow expression (FunKit's FormTracer head
   vocabulary) into the NumTracer DSL. A pure, local rewrite over a small closed
   set of heads — it does NOT touch the TensorBases internals.

   Expected input is a flow AFTER `// dressingRules // PropParam` (or SPParam): the
   dressings are ZA/Zc/RB expressions and the scalar dot products are already
   reduced to the runtime scalars (l1, p, cos1, ...). So only the TENSOR heads are
   rewritten here; their momenta are resolved by the frame in MakeKernel. (`sps`,
   the finite-T spatial scalar product, maps to ntSPS.)

       flow = traceExprcbc // dressingRules // PropParam;
       net  = FromFunKit[flow];

   Structure:  FEx[...] = sum of terms,  FTerm[...] = product of factors.

   We dispatch on the head's *name* (SymbolName), not the symbol itself: the FunKit
   heads live in TensorBases`/FunKit` contexts not necessarily on $ContextPath when
   this file loads, so a literal `transProj` pattern would be a different symbol. *)

(* The FunKit-token -> NumTracer-head map, EXCEPT the SU(N) group tokens: those carry no rank
   of their own, so FromFunKit injects the rank N (a bound integer) into the new N-parameterized
   heads — see $sunMap below. This part is rank-independent. *)
$ffMap = <|
  "FEx" -> Plus, "FTerm" -> Times, "NonCommutativeMultiply" -> Times,
  "transProj" -> ntTransProj, "longProj" -> ntLongProj, "vec" -> ntVec,
  (* finite-T transverse split. TensorBases and NumTracer agree on both the argument order
     (momentum, mu, nu) and the conventions: P_E = P_T - P_M = delta_{mu 0} delta_{nu 0}
     + qs_mu qs_nu/|q_vec|^2 - q_mu q_nu/q^2, P_M = delta_{ij} - q_i q_j/|q_vec|^2 with vanishing
     temporal rows. *)
  "transProjElectric" -> ntElectricProj, "transProjMagnetic" -> ntMagneticProj,
  "deltaLorentz" -> ntMetric,
  (* Dirac (spinor) sector. FunKit emits a slashed momentum as gamma[mu,..] * vec[q,mu]
     (the gamma carries the Lorentz axis), so ntGamma -> Dirac::gamma_axis. *)
  "gamma" -> ntGamma, "gamma5" -> ntGamma5, "deltaDirac" -> ntDeltaDirac,
  (* Charge conjugation. FormTracer's Dirac vocabulary is closed, so FunKit/TensorBases never
     trace C. A model supplies it as an INERT head on a hand-written vertex rule (or on a basis
     built with "Reduce"->False and "BuildProjectors"->False, which reaches no FORM call), and
     NumTracer gives it algebra. *)
  "ChargeConj" -> ntC,
  (* flavour-TRIVIAL Kronecker delta -> a private head, contracted to a power of Nf below (its
     dimension Nf is symbolic). Correct ONLY for a flavour-blind closed loop (delta^{ii} = Nf,
     e.g. Zq/ZA quark loops). A fundamental flavour delta sitting INSIDE a τ-trace must instead
     be emitted as deltaFlavFundGen (-> ntSUNT/ntSUNDeltaFund via $sunMap) so it stays in the
     engine and does not break the trace by collapsing. *)
  "deltaFundFlav" -> flavDelta,
  (* any scalar product the notebook's reduction leaves (e.g. external-external SP
     constants sp[p_i,p_j] that SPParam does not touch) -> ntSP, resolved by the frame
     as the Euclidean dot of the components. For Zc/ZA nothing survives PropParam, so
     this is a no-op there. *)
  "sp" -> ntSP,
  (* finite-T spatial scalar product, resolved by the frame as the SPATIAL dot (components 1..3).
     FunKit's component access vec[q, 0] (literal integer index) needs no rule here: it rides the
     "vec" -> ntVec map and DSL.m's integer-index classification routes it to q_0. *)
  "sps" -> ntSPS,
  (* finite-T spatial VECTOR vecs[q, mu] = {0, q_1, q_2, q_3}. Unlike sps this is a tensor LEG, so
     it gets a momentum of its own, ntSpatialVec[q] (DSL.m expandSpatialVecs / spatialVecFrame).
     Downstream a spatial slash vecs[q,mu] gamma[mu,d1,d2] is then an ordinary slash. *)
  "vecs" -> (ntVec[ntSpatialVec[#1], #2] &)
|>;

(* The SU(N) group tokens, mapped to the N-parameterized heads with the group rank `n` injected
   as the leading argument. `nc` is the colour rank Global`Nc; `nf` the isospin rank (FromFunKit's
   "FlavourGroup" option). Colour structure (FCol/deltaAdjCol/TCol/deltaFundCol) builds against
   nc; the hand-rolled QM-model isospin tokens (the τ Yukawa generator, the pion f^{abc}
   self-coupling, the adjoint/fundamental isospin deltas) build against nf. Both go through the
   SAME four heads — the engine separates the groups by their disjoint contraction ids. *)
(* A generator with a FIXED (numeric) adjoint index, e.g. the Cartan direction TCol[3, i, j] of a
   Polyakov / A_0 background. Passing the literal through would make it an ordinary contraction
   LABEL that gets summed (tr(T^3 T^3) -> 4 instead of 1/2, silently). A Cartan generator is
   colour-DIAGONAL, so it is written as the fundamental diagonal it is, ntSUNDiagFund with its
   diagonal entries. FormTracer's Gell-Mann diagonal a = k^2-1 (k = 2..N) is
   diag(1, .., 1, -(k-1), 0, .., 0)/Sqrt[2k(k-1)] with k-1 leading ones (SU(3): T^3 = λ_3/2,
   T^8 = λ_8/2). An off-diagonal generator has no such form and is refused. *)
FromFunKit::cartan = "a generator with FIXED adjoint index `1` for SU(`2`): only the Cartan (diagonal) generators a = `3` can be pinned; an off-diagonal generator is not colour-diagonal and has no faithful NumTracer head.";

ntCartanDiagonal[n_, a_] := Module[{k = Sqrt[a + 1]},
  If[! (IntegerQ[n] && IntegerQ[k] && 2 <= k <= n),
    Message[FromFunKit::cartan, a, n, If[IntegerQ[n], Table[m^2 - 1, {m, 2, n}], "k^2-1, k = 2..N"]];
    Abort[]];
  Append[Table[c -> 1/Sqrt[2 k (k - 1)], {c, 1, k - 1}], k -> -(k - 1)/Sqrt[2 k (k - 1)]]];

ntSUNTPinnable[n_][a_, i_, j_] :=
  If[IntegerQ[a], ntSUNDiagFund[n, i, j, ntCartanDiagonal[n, a]], ntSUNT[n, a, i, j]];

sunMap[nc_, nf_] := <|
  "FCol" -> (ntSUNf[nc, ##] &), "deltaAdjCol" -> (ntSUNDeltaAdj[nc, ##] &),
  "TCol" -> (ntSUNTPinnable[nc][##] &), "deltaFundCol" -> (ntSUNDeltaFund[nc, ##] &),
  "fFlav" -> (ntSUNf[nf, ##] &), "deltaAdjFlav" -> (ntSUNDeltaAdj[nf, ##] &),
  "tauFlav" -> (ntSUNTPinnable[nf][##] &), "deltaFlavFundGen" -> (ntSUNDeltaFund[nf, ##] &),
  (* FUNDAMENTAL Levi-Civita: N indices (colour SU(3) -> 3, isospin SU(2) -> 2). Contracted into
     Kronecker deltas by expandFundEps in DSL.m — no engine token. *)
  "epsFundCol" -> (ntEpsFund[nc, ##] &), "epsFundFlav" -> (ntEpsFund[nf, ##] &),
  (* ADJOINT Levi-Civita, SU(2) ONLY — see adjEps. *)
  "epsAdjCol" -> (adjEps[nc, ##] &), "epsAdjFlav" -> (adjEps[nf, ##] &)
|>;

(* FunKit's DECLARED head vocabulary (ShowFormTracerDefinitions[]): the closed-world list the guard
   in FromFunKit checks against. Every declared token must appear here, MAPPED OR NOT: a token
   absent from this list is invisible to the guard and leaks into the C++ as an opaque scalar. *)
$funKitHeads = {"FEx", "FTerm", "deltaLorentz", "vec", "vecs", "sp", "sps",
  "deltaDirac", "gamma", "gamma5", "ChargeConj", "sigma", "transProj", "longProj",
  "transProjElectric", "transProjMagnetic",
  "deltaAdjCol", "deltaFundCol", "FCol", "TCol", "epsAdjCol", "epsFundCol",
  "deltaAdjFlav", "deltaFundFlav", "fFlav", "tauFlav", "TFlav",
  "epsAdjFlav", "epsFundFlav", "deltaFlavFundGen", "epsLorentz"};
(* Handled outside `map`: TFlav by the hasIso rewrite in FromFunKit. *)
$ffHandledElsewhere = {"TFlav"};
FromFunKit::untranslated = "the FunKit head(s) `1` appear in the input but have no entry in \
$ffMap / sunMap. An untranslated head does NOT fail loudly downstream: DSL.m's scalarQ is a FreeQ \
over the KNOWN nt* heads, so an unknown head is classified as a SCALAR COEFFICIENT — its indices \
become invisible to labelsOf/freeIdx, the diagram reports spurious free (open) legs, checkLabels \
accepts it (open legs are legal), and the raw head is CForm'd into the generated C++. This is how \
epsFundCol/epsFundFlav went undetected. Add a $ffMap/sunMap entry, or refuse the input explicitly.";
(* epsLorentz is REFUSED on purpose (it falls through to FromFunKit::untranslated): it is the 3D
   SPATIAL epsilon, whereas ntEpsilon is 4D (DSL.m labelsOf, CodegenNets.m lorentzNetStr), so
   mapping one onto the other is a silent dimension error. Supporting it needs a spatial-delta head;
   ntMetric would wrongly include the temporal component. *)

FromFunKit::flavcount = "the fundamental-flavour sector would be closed against TWO different \
flavour counts in the same expression: the SU(N) engine uses rank `1` (the \"FlavourGroup\" option, \
defaulting to Nf when that is a bound integer and to 2 otherwise), while the blind \
contractFlavour folds a closed flavour loop to Nf = `2`. A single diagram can use both — a \
chain that closes cheaply beside a delta web the engine has to finish — so the coefficient would \
silently mix the two conventions rather than fail. Call SetNf[n] so Nf is the integer you \
mean, or pass \"FlavourGroup\" -> Nf explicitly.";

(* ---- adjoint Levi-Civita: SU(2) ONLY ----
   Only at rank 2 does the adjoint epsilon coincide with the structure constant, eps^{abc} = +f^{abc}
   (from NumTracer's T^a = sigma^a/2 and f^{abc} = -2i tr([T^a,T^b] T^c), sun_net.hpp; pinned by a
   test linear in the coefficient). Rewriting to ntSUNf also accepts an UNPAIRED epsilon. At rank N
   it carries N^2-1 indices; ShowFormTracerDefinitions[]' generic 3-index signature makes a 3-index
   epsAdjCol at Nc=3 look legal, so the refusal names that mistake. *)
FromFunKit::epsadj ="Adjoint Levi-Civita at SU(`1`) with `2` indices. NumTracer supports the \
adjoint epsilon ONLY at rank 2, where eps^abc coincides exactly with the structure constant f^abc \
(T^a = sigma^a/2, f = -2i tr([T^a,T^b]T^c); see build_oracle in sun_net.hpp) and is rewritten to ntSUNf[2,...]. \
That identification is SU(2)-SPECIFIC and does NOT generalise. At SU(`1`) the adjoint epsilon \
carries `3` indices, not `2` — ShowFormTracerDefinitions[] shows epsAdjCol[a,b,c] only as a generic \
three-index illustration, and taking that arity literally at rank > 2 is the likely mistake here. \
Aborting rather than guessing: a rank/arity mismatch would silently contract against the wrong \
group.";
adjEps[n_, idx__] := If[n === 2 && Length[{idx}] === 3, ntSUNf[2, idx],
  Message[FromFunKit::epsadj, n, Length[{idx}], n^2 - 1]; Abort[]];

(* ---- the ONE-ARGUMENT slash shorthand ----
   gamma[..., vec[p], ...] / gamma[..., vecs[p], ...] (no Lorentz index) is normally expanded by
   FormTracer itself, but can survive (finiteTenabled gating, FunKit's TRACY back-translation). Left
   alone it would put a nested head into ntGamma's Lorentz slot, failing far away, so expand it here
   first. Dispatch on head NAMES, as in the main map. *)
expandSlashShorthand[e_] := e //. (g_Symbol)[a___, (v_Symbol)[p_], b___] /;
    SymbolName[g] === "gamma" && MemberQ[{"vec", "vecs"}, SymbolName[v]] :>
  With[{mu = ntFreshLabel["ffslash"]}, v[p, mu] g[a, mu, b]];

(* ---- FIXED (integer) fundamental indices ----
   FormTracer reads an integer group index as a fixed COMPONENT, not a label. FunKit's colour-split
   quark propagators (one block per colour, e.g. under a Polyakov-loop background) write block c as
   coeff_c δ[A1, c] δ[c, A2] (Dirac structure). As labels, the two c's would be contracted and
   "block c" read as "sum over c". So every integer fundamental slot becomes a pin δ_{L c} on a
   label L, and two pins of the same component in one product become the projector
   (P_c)_{L1 L2} = ntSUNDiagFund[N, L1, L2, {c -> 1}]. Any pairing is exact:
   δ_{L1 c} δ_{L2 c} δ_{L3 c} δ_{L4 c} = (P_c)_{L1 L2} (P_c)_{L3 L4} = (P_c)_{L1 L3} (P_c)_{L2 L4}.
   A pin left unpaired (an off-diagonal element T^a_{12}, a leg fixed to one colour) has no faithful
   NumTracer head and aborts. Components are 1-based, as in FormTracer. The blind flavour delta is
   pinned against the flavour rank nf, so its projectors join the SU(nf) engine.

   mergePins then folds the blocks of one sum: Σ_c x_c P_c ⊗ Γ = diag(x) ⊗ Γ, one ntSUNDiagFund per
   tensor structure Γ carrying the per-component scalars (a plain δ when all N are equal). *)
FromFunKit::pinunpaired = "fixed (integer) fundamental component(s) `1` (as {rank N, component}) \
could not be paired. Two occurrences of a component c in one product are mapped to the projector \
delta[L1, c] delta[c, L2] -> ntSUNDiagFund[N, L1, L2, {c -> 1}]; a lone one (an off-diagonal \
generator element, a leg fixed to one colour) has no faithful NumTracer head, and reading the \
integer as a contraction label would sum over it.";
FromFunKit::pinrange = "fixed fundamental component `1` of SU(`2`): N must be numeric and the component an integer in 1..N \
(components are 1-based, as in FormTracer).";
FromFunKit::pinadj = "fixed (integer) ADJOINT index in `1`. Only a generator (TCol, tauFlav, TFlav) \
with a Cartan index can be pinned (see FromFunKit::cartan); reading the integer as a contraction \
label would sum over it.";

$ntPinnedFundPat = ntSUNDeltaFund[_, _Integer, _] | ntSUNDeltaFund[_, _, _Integer] |
  ntSUNT[_, _, _Integer, _] | ntSUNT[_, _, _, _Integer] |
  ntSUNDiagFund[_, _Integer, _, _] | ntSUNDiagFund[_, _, _Integer, _] |
  ntEpsFund[_, ___, _Integer, ___] | flavDelta[_Integer, _] | flavDelta[_, _Integer];
$ntPinnedAdjPat = ntSUNf[_, ___, _Integer, ___] | ntSUNd[_, ___, _Integer, ___] |
  ntSUNDeltaAdj[_, ___, _Integer, ___] | ntSUNDiagAdj[_, _Integer, _, _] |
  ntSUNDiagAdj[_, _, _Integer, _] | ntSUNT[_, _Integer, _, _];
(* the heads that make a sum a tensor-structure sum worth expanding before the merge; Lorentz
   vectors are left out, so a slashed momentum difference stays one structure *)
$ntPinExpandPat = _ntPinProj | _ntGamma | _ntGamma5 | _ntC | _ntSigma | _ntDeltaDirac | $ntSUNHeadPat;
(* a summand whose expansion would exceed this many monomials keeps its projectors unmerged (exact) *)
$ntPinMergeMaxTerms = 64;

ntPinComp[n_, c_] := If[IntegerQ[n] && IntegerQ[c] && 1 <= c <= n, c,
  Message[FromFunKit::pinrange, c, n]; Abort[]];

(* h with every integer in `slots` replaced by a fresh label, times its pin *)
pinSlots[h_, n_, slots_List] := Module[{new = h, pins = {}},
  Do[If[IntegerQ[h[[s]]],
       With[{lbl = ntFreshLabel["ntpin"]},
         new = ReplacePart[new, s -> lbl];
         AppendTo[pins, ntPin[n, ntPinComp[n, h[[s]]], lbl]]]], {s, slots}];
  new * Times @@ pins];

pinFundSlots[e_, nf_] := e /. {
  ntSUNDeltaFund[n_, i_Integer, j_Integer] :> KroneckerDelta[ntPinComp[n, i], ntPinComp[n, j]],
  ntSUNDeltaFund[n_, i_, c_Integer] :> ntPin[n, ntPinComp[n, c], i],
  ntSUNDeltaFund[n_, c_Integer, j_] :> ntPin[n, ntPinComp[n, c], j],
  flavDelta[i_Integer, j_Integer] :> KroneckerDelta[ntPinComp[nf, i], ntPinComp[nf, j]],
  flavDelta[i_, c_Integer] :> ntPin[nf, ntPinComp[nf, c], i],
  flavDelta[c_Integer, j_] :> ntPin[nf, ntPinComp[nf, c], j],
  h : (ntSUNT[_, _, _Integer, _] | ntSUNT[_, _, _, _Integer]) :> pinSlots[h, h[[1]], {3, 4}],
  h : (ntSUNDiagFund[_, _Integer, _, _] | ntSUNDiagFund[_, _, _Integer, _]) :> pinSlots[h, h[[1]], {2, 3}],
  h : ntEpsFund[_, ___, _Integer, ___] :> pinSlots[h, h[[1]], Range[2, Length[h]]]};

(* {projectors, leftover pins} of a list of pins: pairs of the same {rank, component} *)
pairUp[pins_List] := With[{groups = GatherBy[pins, Most]},
  {Join @@ (Function[g, ntPinProj[#[[1, 1]], #[[1, 3]], #[[2, 3]], #[[1, 2]]] & /@ Partition[g, 2]] /@ groups),
   Join @@ (If[OddQ[Length[#]], {Last[#]}, {}] &) /@ groups}];

(* Pair the pins of every product. A pin left over in a product meets its partner by distributing a
   sum factor that holds an unpaired pin of the same component. *)
pairPins[e_Plus] := pairPins /@ e;
pairPins[e_Times] := Module[{fs, projs, left, pl},
  fs = Join @@ Replace[pairPins /@ (List @@ e),
    {Power[p_ntPin, k_Integer?Positive] :> ConstantArray[p, k], f_ :> {f}}, {1}];
  {projs, left} = pairUp[Cases[fs, _ntPin]];
  fs = DeleteCases[fs, _ntPin];
  pl = FirstCase[fs, p_Plus /; AnyTrue[left, ! FreeQ[p, ntPin[#[[1]], #[[2]], _]] &], Missing[]];
  If[MissingQ[pl],
    Times @@ Join[fs, projs, left],
    pairPins[Plus @@ (Times @@ Join[DeleteCases[fs, pl, {1}, 1], projs, left, {#}] & /@ (List @@ pl))]]];
(* δ_{Lc} δ_{Lc}, a self-trace of the projector (Times has folded the two pins into a square) *)
pairPins[Power[p_ntPin, 2]] := ntPinProj[p[[1]], p[[3]], p[[3]], p[[2]]];
pairPins[e_] := e;

(* a factor that may ride inside a diagonal dressing: a scalar, and no label carrier *)
pinScalarQ[f_] := scalarQ[f] && FreeQ[f, _flavDelta | _ntPin | _ntPinProj];

pinLabelsOf[f_] := Which[
  MatchQ[f, _ntPinProj], {f[[2]], f[[3]]},
  MatchQ[f, _flavDelta], List @@ f,
  True, freeIdx[f]];

(* The structure part of a monomial, as a key that is blind to the names of its private dummies
   (labels it contracts internally), so the same structure written by two colour blocks with
   different dummies is recognised. *)
pinStructureKey[fs_List] := Module[{dummies, sorted},
  dummies = Cases[Tally[Flatten[pinLabelsOf /@ fs]], {l_, 2} :> l];
  If[dummies === {}, Return[Sort[fs]]];
  sorted = SortBy[fs, (# /. Thread[dummies -> ntPinDummy]) &];
  sorted /. Thread[DeleteDuplicates[Cases[sorted, Alternatives @@ dummies, {0, Infinity}]] ->
    (ntPinDummy /@ Range[Length[dummies]])]];

(* a summand split into monomials over its tensor structure, unless that would exceed the bound *)
pinMonomials[t_] := If[FreeQ[t, _ntPinProj], {t},
  With[{size = Times @@ (Length /@ Cases[If[Head[t] === Times, List @@ t, {t}],
                 p_Plus /; ! FreeQ[p, $ntPinExpandPat]])},
    If[size > $ntPinMergeMaxTerms, {t},
      With[{x = Expand[t, $ntPinExpandPat]}, If[Head[x] === Plus, List @@ x, {x}]]]]];

(* {key, projector, scalar, structure} of a monomial with a projector factor, else {None, monomial}.
   With several projectors the merge runs over the first in label order; the rest are structure. *)
pinRow[m_] := Module[{fs = If[Head[m] === Times, List @@ m, {m}], proj, rest},
  proj = Cases[fs, _ntPinProj];
  If[proj === {}, Return[{None, m}]];
  proj = First[SortBy[proj, {#[[1]], Sort[{#[[2]], #[[3]]}]} &]];
  rest = DeleteCases[fs, proj, {1}, 1];
  {{proj[[1]], Sort[{proj[[2]], proj[[3]]}], pinStructureKey[Select[rest, ! pinScalarQ[#] &]]},
   proj, Times @@ Select[rest, pinScalarQ], Times @@ Select[rest, ! pinScalarQ[#] &]}];

(* One group of monomials differing only in the component c of their projector:
   Σ_c x_c P_c ⊗ Γ -> (common factor) diag(x') ⊗ Γ, or a plain δ when all N components agree. *)
mergePinGroup[rows_] := Module[{n = rows[[1, 2, 1]], l1 = rows[[1, 2, 2]], l2 = rows[[1, 2, 3]],
    comps, facs, common, vals},
  comps = Select[GroupBy[rows, (#[[2, 4]] &) -> (#[[3]] &), Total], # =!= 0 &];
  If[comps === <||>, Return[0]];
  facs = (If[Head[#] === Times, List @@ #, {#}] &) /@ Values[comps];
  common = commonFactorMultiset[facs];
  vals = (Times @@ Fold[DeleteCases[#1, #2, {1}, 1] &, #, common]) & /@ facs;
  (Times @@ common) * rows[[1, 4]] *
    If[Sort[Keys[comps]] === Range[n] && SameQ @@ vals,
      First[vals] ntSUNDeltaFund[n, l1, l2],
      ntSUNDiagFund[n, l1, l2, Normal @ KeySort @ AssociationThread[Keys[comps], vals]]]];

mergePinBlocks[terms_List] := Module[{rows = pinRow /@ (Join @@ (pinMonomials /@ terms))},
  Plus @@ Join[mergePinGroup /@ GatherBy[DeleteCases[rows, {None, _}], First],
               Cases[rows, {None, m_} :> m]]];

(* bottom-up, so a sum nested in a summand is merged before the summand is split *)
mergePins[e_Plus] := mergePinBlocks[mergePins /@ (List @@ e)];
mergePins[e_Times] := mergePins /@ e;
mergePins[Power[b_, k_]] := Power[mergePins[b], k];
mergePins[e_] := e;

(* The fixed-index stage of FromFunKit, on the rewritten heads. Free of fixed fundamental indices,
   the expression is returned unchanged. *)
resolveFixedIndices[e_, nf_] := (
  If[! FreeQ[e, $ntPinnedAdjPat],
    Message[FromFunKit::pinadj, Short[DeleteDuplicates @ Cases[e, $ntPinnedAdjPat, {0, Infinity}], 4]];
    Abort[]];
  If[FreeQ[e, $ntPinnedFundPat], e,
    Module[{r = pairPins[pinFundSlots[e, nf]]},
      With[{left = DeleteDuplicates @ Cases[r, ntPin[n_, c_, _] :> {n, c}, {0, Infinity}]},
        If[left =!= {}, Message[FromFunKit::pinunpaired, left]; Abort[]]];
      mergePins[r] /. ntPinProj[n_, a_, b_, c_] :> ntSUNDiagFund[n, a, b, {c -> 1}]]]);

(* Contract the flavour Kronecker deltas: their indices are disjoint from every tensor
   sector, so a chain collapses (delta[x,y] delta[y,z] -> delta[x,z]) and a closed loop
   delta[x,x] -> Nf. The result is a scalar power of Nf that the per-diagram coefficient
   carries (cancelling the projector's 1/Nf for a flavour-trivial flow like Zq).

   A Kronecker delta is SYMMETRIC, so all index orientations are matched explicitly; Orderless
   would say this in one rule but makes the //. matcher try permutations on a diagram-sized Times.

   The rules are SOUND but INCOMPLETE by design: each rewrite is an exact identity, and whatever
   is left (e.g. a delta WEB, not a chain) is handed to the SU(N) engine by promoteFlavResidue. *)
contractFlavour[e_] := e //. {
  flavDelta[x_, y_] flavDelta[y_, z_] :> flavDelta[x, z],
  flavDelta[y_, x_] flavDelta[y_, z_] :> flavDelta[x, z],
  flavDelta[x_, y_] flavDelta[z_, y_] :> flavDelta[x, z],
  flavDelta[x_, x_] :> Global`Nf,
  (* delta_{xy}^n = delta_{xy} for EVERY n >= 1, so summed over both indices it is Nf. *)
  Power[flavDelta[x_, y_], n_Integer /; n >= 2] :> Global`Nf
};

(* The SU(nf) rank FromFunKit routed the fundamental-flavour sector against, published for
   promoteFlavResidue (which runs later, from DSL.m's analyseDiagram). Automatic = no FunKit
   input in this session, i.e. a hand-built DSL net, which cannot contain flavDelta at all. *)
$ntFlavRank = Automatic;

NumTrace::flavrank = "a fundamental-flavour Kronecker delta survived the blind contraction and \
must be handed to the SU(N) engine, but no flavour rank is available (FromFunKit was never run, \
so $ntFlavRank is unset). This should be unreachable: flavDelta is produced by exactly one \
$ffMap entry. Offending delta(s):\n`1`";

NumTrace::flavrankstale = "the flavour rank `1` handed over by the most recent FromFunKit call differs \
from Nf = `2`. A net that carries a fundamental-flavour delta always has rank Nf (FromFunKit::flavcount \
enforces it), so this net was built by an EARLIER FromFunKit call and a later one replaced the rank. \
Call NumTrace on a net right after the FromFunKit that built it.";

(* Hand the SU(N) engine whatever contractFlavour could not close.
   It runs from analyseDiagram, not FromFunKit, because contractFlavour runs TWICE: a chain that
   straddles an eager dressed numerator's Plus only closes after rewriteDressedNums lifts the common
   delta out. Promoting earlier would turn scalar Nf powers into SU(N) nets on every dressed quark flow.
   The no-residue path returns `factors` UNTOUCHED: analyseDiagram numbers axis ids by factor ORDER,
   so re-splicing would change the emitted code of unaffected flows. *)
promoteFlavResidue[factors_List] := Module[{flav, rest, closed, resid},
  If[FreeQ[factors, flavDelta], Return[factors]];
  flav   = Select[factors, ! FreeQ[#, flavDelta] &];
  closed = contractFlavour[Times @@ flav];
  resid  = DeleteDuplicates @ Cases[closed, flavDelta[__], {0, Infinity}];
  If[resid === {}, Return[factors]];
  If[! (IntegerQ[$ntFlavRank] && $ntFlavRank >= 1),
    Message[NumTrace::flavrank, Short[resid, 6]]; Abort[]];
  (* $ntFlavRank is a hand-off from the LAST FromFunKit call, not from the one that built this net *)
  If[IntegerQ[Global`Nf] && $ntFlavRank =!= Global`Nf,
    Message[NumTrace::flavrankstale, $ntFlavRank, Global`Nf]; Abort[]];
  (* A residue nested inside an eager Plus is promoted in place; the enclosing factor then fails
     scalarQ and correctly joins the tensor factors as an SU(N) Plus-vertex (compileColourSum). *)
  closed = closed /. flavDelta[i_, j_] :> ntSUNDeltaFund[$ntFlavRank, i, j];
  rest   = Select[factors, FreeQ[#, flavDelta] &];
  Join[rest, If[Head[closed] === Times, List @@ closed, {closed}]]];

(* "FlavourGroup" -> Automatic resolves the isospin SU(N) rank to Global`Nf when that is a defined
   integer, else defaults to 2; an explicit integer overrides it. The colour rank is Global`Nc. *)
Options[FromFunKit] = {"FlavourGroup" -> Automatic, "DressingCollection" -> True};

(* Rewrite heads (injecting each SU(N) group's rank N into the new heads), then DISTRIBUTE
   (expandBridges turns the propagator-numerator structure sums into separate flat-product
   diagrams), THEN contract the flavour deltas — only once each diagram is a flat product do a
   flavour chain's links sit in one Times so they can collapse to a power of Nf (before
   distribution they straddle a Plus and cannot).
   "DressingCollection" -> True sets the gate BEFORE expandBridges (FromFunKit runs it before
   NumTrace), so dressed Dirac numerators are kept eager here too; pass the SAME value to NumTrace. *)
FromFunKit[expr_, OptionsPattern[]] := Block[{$ntPlusMemo = <||>, $ntFreshLabels = 0}, Module[{nf, map, hasIso, isoRewritten, res},
  nf  = OptionValue["FlavourGroup"] /. Automatic :> If[IntegerQ[Global`Nf], Global`Nf, 2];
  map = Join[$ffMap, sunMap[Global`Nc, nf]];
  (* ONE FLAVOUR COUNT: the blind contractFlavour closes a flavour loop to Global`Nf, the engine
     to `nf`. Both can contribute to one diagram, so a mismatch would silently mix conventions. *)
  If[! FreeQ[expr, (h_Symbol)[___] /; SymbolName[h] === "deltaFundFlav"] && nf =!= Global`Nf,
    Message[FromFunKit::flavcount, nf, Global`Nf]; Abort[]];
  (* ISOSPIN GENERATORS (quark-meson flows). The notebook symbol `TFlav` is the SU(nf) fundamental
     generator, TFlav[a,f1,f2] = (T^a)_{f1 f2}, with the singlet TFlav[0,f1,f2] = delta/Sqrt[2 Nf].
     When present, route the WHOLE fundamental-flavour sector into the SU(nf) engine (TFlav and the
     connecting deltas), so tr(T^a ... T^a) contracts; otherwise TFlav would leak as an opaque
     scalar. Gated on TFlav, so flavour-blind flows are byte-identical. *)
  hasIso = ! FreeQ[expr, Global`TFlav];
  If[hasIso, map["deltaFundFlav"] = (ntSUNDeltaFund[nf, ##] &)];
  isoRewritten = expandSlashShorthand @ If[hasIso,
    expr //. {Global`TFlav[0, f1_, f2_] :> ntSUNDeltaFund[nf, f1, f2]/Sqrt[2 Global`Nf],
              Global`TFlav[a_, f1_, f2_]  :> ntSUNTPinnable[nf][a, f1, f2]},
    expr];
  (* UNTRANSLATED-HEAD GUARD: an unknown head is classified downstream as a scalar coefficient and
     CForm'd into the C++ without any error (see FromFunKit::untranslated), so refuse any declared
     FunKit head with no map entry. Read `map`, never $ffMap: the hasIso branch above amends it. *)
  With[{present = DeleteDuplicates @ Cases[isoRewritten, (h_Symbol)[___] :> SymbolName[h], {0, Infinity}]},
    With[{leftover = Complement[Intersection[present, $funKitHeads], Keys[map], $ffHandledElsewhere]},
      If[leftover =!= {}, Message[FromFunKit::untranslated, leftover]; Abort[]]]];
  $ntDressCollect = TrueQ[OptionValue["DressingCollection"]];
  $ntFromFunKitDressCollect = $ntDressCollect;   (* NumTrace warns if it is called with the other value *)
  $ntFlavRank     = nf;   (* consumed by promoteFlavResidue, from DSL.m's analyseDiagram *)
  (* Name the labels canonically (canonicalizeLabels) before the pin pairing, expandBridges and
     contractFlavour order them. Resolve fixed group indices (resolveFixedIndices) before anything
     else reads labels. Normalize fixed Lorentz components before expandBridges tests whether a
     finite-T spatial slash is a collectible dressed Dirac numerator. A squared sum becomes two copies
     (splitSquaredSums) before expandBridges distributes them. The work is bound to `res`
     outside ntLog's arguments (see ntExportCpp in CodegenCommon.m). *)
  With[{ntT = First@AbsoluteTiming[res = contractFlavour @ expandBridges @ splitSquaredSums @ expandFixedComponents @
      resolveFixedIndices[canonicalizeLabels[
        isoRewritten //. (h_Symbol)[a___] /; KeyExistsQ[map, SymbolName[h]] :> map[SymbolName[h]][a]], nf]]},
    ntLog["[prof] FromFunKit (head rewrite + expandBridges): ", ntT, " s"]];
  res]];
