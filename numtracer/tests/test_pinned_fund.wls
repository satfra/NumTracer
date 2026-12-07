#!/usr/bin/env wolframscript
(* Unit gate for FIXED (integer) group indices in FromFunKit (resolveFixedIndices in
   mathematica/FunKitAdapter.m).

   FunKit writes a colour-split quark propagator as Σ_c deltaFundCol[A1, c] deltaFundCol[c, A2] Γ_c with
   integer c: block c lives on colour c only. Read as contraction labels, the two c's would be summed
   over. FromFunKit pins each integer slot, pairs the pins into projectors and merges the blocks into
   one ntSUNDiagFund per tensor structure. flow_pinned_fund grades the emitted kernels (behind
   NT_RUN_CODEGEN); this is the fast symbolic gate.

   Group factors are checked by VALUE: colourValue writes the result out with explicit matrices and
   sums the contracted labels, so a block that became a colour sum shows up as a wrong number,
   whatever its spelling. It refuses an integer label slot, since NumTrace would read one as a
   contraction label.

   Run standalone:  math -noprompt -script numtracer/tests/test_pinned_fund.wls  *)

$repo = AbsoluteFileName @ FileNameJoin[{DirectoryName[$InputFileName], "..", ".."}];
Get[FileNameJoin[{$repo, "numtracer", "mathematica", "NumTracer.m"}]];

Begin["NumTracer`Private`"];

(* Total number of check[] calls below; an Abort escaping mid-file would otherwise pass silently. *)
$nExpected = 22;
$fail = 0; nRan = 0;
check[label_, cond_] := (
  nRan++;
  Print[If[TrueQ[cond], "  PASS  ", "  FAIL  "], label];
  If[! TrueQ[cond], $fail++]);

SetAttributes[abortsQ, HoldRest];
(* True if expr aborts after issuing msg. Not under Quiet, which keeps msg out of $MessageList. *)
abortsQ[expr_Hold, msg_] :=
  Block[{$MessageList = {}}, CheckAbort[ReleaseHold[expr]; False, MemberQ[$MessageList, HoldForm[msg]]]];

(* FunKit's group heads live in Global`; FromFunKit dispatches on the head name. *)
fk[e_] := FromFunKit[Global`FTerm[e]];

(* generators T^a = λ^a/2: Pauli for SU(2), Gell-Mann for SU(3) *)
generators[2] = {{{0, 1}, {1, 0}}, {{0, -I}, {I, 0}}, {{1, 0}, {0, -1}}}/2;
generators[3] = {
  {{0, 1, 0}, {1, 0, 0}, {0, 0, 0}}, {{0, -I, 0}, {I, 0, 0}, {0, 0, 0}},
  {{1, 0, 0}, {0, -1, 0}, {0, 0, 0}}, {{0, 0, 1}, {0, 0, 0}, {1, 0, 0}},
  {{0, 0, -I}, {0, 0, 0}, {I, 0, 0}}, {{0, 0, 0}, {0, 0, 1}, {0, 1, 0}},
  {{0, 0, 0}, {0, 0, -I}, {0, I, 0}}, {{1, 0, 0}, {0, 1, 0}, {0, 0, -2}}/Sqrt[3]}/2;

(* Value of an SU(n) expression with the labels in `fixed` set: every other fundamental label is
   summed over 1..n, every adjoint label over 1..n^2-1. $Failed if any label slot holds an integer. *)
$intLabelSlot = ntSUNDeltaFund[_, ___, _Integer, ___] | ntSUNT[_, ___, _Integer, ___] |
  ntSUNDiagFund[_, _Integer, _, _] | ntSUNDiagFund[_, _, _Integer, _];
colourValue[e_, n_, _] /; ! FreeQ[e, $intLabelSlot] := $Failed;
colourValue[e_, n_, fixed_List] := Module[{x = e /. fixed, fund, adj, eval},
  fund = DeleteDuplicates @ Select[Cases[x,
    (ntSUNDeltaFund[_, i_, j_] | ntSUNDiagFund[_, i_, j_, _] | ntSUNT[_, _, i_, j_]) :> Sequence[i, j],
    {0, Infinity}], ! IntegerQ[#] &];
  adj = DeleteDuplicates @ Select[Cases[x, ntSUNT[_, a_, _, _] :> a, {0, Infinity}], ! IntegerQ[#] &];
  eval[f_, a_] := x /. Thread[fund -> f] /. Thread[adj -> a] /. {
    ntSUNDeltaFund[_, i_Integer, j_Integer] :> KroneckerDelta[i, j],
    ntSUNDiagFund[_, i_Integer, j_Integer, spec_] :> KroneckerDelta[i, j] Replace[i, Append[spec, _ -> 0]],
    ntSUNT[_, b_Integer, i_Integer, j_Integer] :> generators[n][[b, i, j]]};
  Simplify @ Total @ Flatten @ Outer[eval, Tuples[Range[n], Length[fund]],
    Tuples[Range[n^2 - 1], Length[adj]], 1]];
colourMatrix[e_, n_, {i_, j_}] := Table[colourValue[e, n, {i -> r, j -> s}], {r, n}, {s, n}];

Block[{Global`Nc = 3, Global`Nf = 2},

Print["=== 1. a colour-split propagator: block c stays on colour c ==="];
(* per-colour coefficients on gamma, a colour-blind mass, a different Lorentz dummy per block *)
split = fk @ Sum[Global`deltaFundCol[A1, c] Global`deltaFundCol[c, A2] *
  (x[c] Global`gamma[mu[c], d1, d2] Global`vec[q, mu[c]] + m Global`deltaDirac[d1, d2]), {c, 1, 3}];
check["gamma structure: colour matrix diag(x1, x2, x3)",
  colourMatrix[split /. {ntDeltaDirac[__] -> 0, ntGamma[__] -> 1, ntVec[__] -> 1}, 3, {A1, A2}] ===
    DiagonalMatrix[{x[1], x[2], x[3]}]];
check["mass structure: colour matrix m 1",
  colourMatrix[split /. {ntGamma[__] -> 0, ntDeltaDirac[__] -> 1}, 3, {A1, A2}] === m IdentityMatrix[3]];
check["blocks merged: one ntSUNDiagFund for the gamma blocks, a plain delta for the equal mass",
  Count[split, _ntSUNDiagFund, {0, Infinity}] === 1 && ! FreeQ[split, m ntDeltaDirac[d1, d2] ntSUNDeltaFund[3, A1, A2]]];
check["one block distributed over a sum: d[A,1] (d[1,B] g1 + d[1,B] g2 gamma) = (g1 + g2 gamma) P_1",
  colourMatrix[fk[Global`deltaFundCol[A, 1] (Global`deltaFundCol[1, B] g1 +
      Global`deltaFundCol[1, B] g2 Global`gamma[mu, d1, d2])] /. ntGamma[__] -> gam, 3, {A, B}] ===
    (g1 + g2 gam) DiagonalMatrix[{1, 0, 0}]];

Print[""];
Print["=== 2. fixed slots on deltas and generators, by value ==="];
check["d[1,1] z (d[1,2] + w) = w z", fk[Global`deltaFundCol[1, 1] z (Global`deltaFundCol[1, 2] + w)] === w z];
check["sum_A d[A,1] d[A,1] = 1", colourValue[fk[Global`deltaFundCol[A, 1]^2], 3, {}] === 1];
check["T^3_11 = 1/2", colourValue[fk[Global`TCol[3, 1, 1]], 3, {}] === 1/2];
check["sum_a T^a_12 T^a_21 = 1/2",
  colourValue[fk[Global`TCol[a, 1, 2] Global`TCol[a, 2, 1]], 3, {}] === 1/2];
check["sum_a T^a_11 T^a_22 = -1/6",
  colourValue[fk[Global`TCol[a, 1, 1] Global`TCol[a, 2, 2]], 3, {}] === -1/6];

Print[""];
Print["=== 3. Cartan generators with a fixed adjoint index ==="];
check["TCol[3, A, B] = T^3", colourMatrix[fk[Global`TCol[3, A, B]], 3, {A, B}] === generators[3][[3]]];
check["TCol[8, A, B] = T^8", colourMatrix[fk[Global`TCol[8, A, B]], 3, {A, B}] === generators[3][[8]]];
check["TFlav[3, f1, f2] = T^3 of SU(2)", colourMatrix[fk[Global`TFlav[3, f1, f2]], 2, {f1, f2}] === generators[2][[3]]];

Print[""];
Print["=== 4. flavour blocks (u/d split) ==="];
flavourBlocks[d_] := d[f1, 1] d[1, f2] gu + d[f1, 2] d[2, f2] gd;
check["blind spelling (deltaFundFlav): diag(gu, gd)",
  colourMatrix[fk[flavourBlocks[Global`deltaFundFlav]], 2, {f1, f2}] === DiagonalMatrix[{gu, gd}]];
check["engine spelling (deltaFlavFundGen): diag(gu, gd)",
  colourMatrix[fk[flavourBlocks[Global`deltaFlavFundGen]], 2, {f1, f2}] === DiagonalMatrix[{gu, gd}]];

Print[""];
Print["=== 5. no fixed index: untouched ==="];
With[{net = ntSUNT[3, a, i1, i2] ntSUNDeltaFund[3, i2, i3] ntSUNDiagFund[3, i3, i1, {1 -> y, 2 -> z}] *
    (ntSUNf[3, a, b, c] + ntSUNd[3, a, b, c]) flavDelta[f1, f2] ntGamma[mu, d1, d2] + w},
  check["resolveFixedIndices returns the input itself (SameQ)", resolveFixedIndices[net, 2] === net]];
check["symbolic generator index still maps to ntSUNT",
  fk[Global`TCol[a, A, B]] === ntSUNT[3, a, A, B]];

Print[""];
Print["=== 6. what has no faithful mapping aborts ==="];
check["lone pin (d[A,1] T^a_AB)",
  abortsQ[Hold[fk[Global`deltaFundCol[A, 1] Global`TCol[a, A, B]]], FromFunKit::pinunpaired]];
check["off-diagonal generator entry T^a_12 without its partner",
  abortsQ[Hold[fk[Global`TCol[a, 1, 2] Global`TCol[a, B, B]]], FromFunKit::pinunpaired]];
check["component out of range (4 for SU(3))",
  abortsQ[Hold[fk[Global`deltaFundCol[A, 4] Global`deltaFundCol[4, B]]], FromFunKit::pinrange]];
check["fixed adjoint index on a delta",
  abortsQ[Hold[fk[Global`deltaAdjCol[a, 3] Global`deltaAdjCol[3, b]]], FromFunKit::pinadj]];
check["off-diagonal generator with a fixed adjoint index (TCol[1, ..])",
  abortsQ[Hold[fk[Global`TCol[1, A, B]]], FromFunKit::cartan]];
check["adjoint index beyond the group (TFlav[8, ..] for SU(2))",
  abortsQ[Hold[fk[Global`TFlav[8, f1, f2]]], FromFunKit::cartan]];
]; (* Block *)

Print[""];
If[nRan =!= $nExpected,
  Print["  FAIL  check count is ", nRan, ", expected ", $nExpected,
        " — a check was added/removed (update $nExpected) or an Abort escaped mid-file"];
  $fail++,
  Print["  PASS  all ", $nExpected, " checks ran (no early Abort)"]];
Print[""];
If[TrueQ[$fail > 0],
  Print["FAILED: ", $fail, " of ", nRan, " check(s)"]; End[]; Exit[1],
  Print["all ", nRan, " checks passed"]; End[]; Exit[0]];
