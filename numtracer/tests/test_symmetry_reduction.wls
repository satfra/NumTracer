(* Unit test of the NumTrace option "SymmetryReduction" (SymmetryReduction.m): which diagrams are merged, and above all
   which are not. Run:  wolfram -script tests/test_symmetry_reduction.wls *)
$repo = AbsoluteFileName @ FileNameJoin[{DirectoryName[$InputFileName], "..", ".."}];
Get[FileNameJoin[{$repo, "numtracer", "mathematica", "NumTracer.m"}]];
fails = 0;
check[what_, got_, want_] := (WriteString["stdout", If[got === want, "  ok   ", "FAIL   "], what, If[got === want, "", " got " <> ToString[got, InputForm] <> " want " <> ToString[want, InputForm]], "\n"];
  If[got =!= want, fails++]);
Begin["NumTracer`Private`"];
{l1, c1, c2, ph, p, q1, q2, q3, q4, ql} = {Global`l1, Global`cos1, Global`cos2, Global`phi, Global`p, Global`q1, Global`q2, Global`q3, Global`q4, Global`ql};
fr = sp3Frame[p, l1, c1, c2, q1, q2, q3, ql]; args = {l1, c1, c2, p};
Global`check["loop momentum", ntSymmLoop[fr, args], ql -> {l1, c1, c2}];
Global`check["rotations of the triangle (S3 x reflection)", Length @ ntSymmRotations[N[Values[KeyDrop[fr, ql]] /. p -> 0.7]], 12];
Global`check["rotations of the tetrahedron (S4 x reflection)",
  Length @ ntSymmRotations[N[Values[KeyDrop[sp4Frame[p, l1, c1, c2, ph, q1, q2, q3, q4, ql], ql]] /. p -> 0.7]], 48];
Do[Module[{v = N[c[[1]][ql] /. p -> 0.7], x = c[[2]], t},
    t = v /. Thread[x -> RandomReal[{0.1, 0.9}, Length[x]]];
    Global`check["loop coordinates of a given vector, " <> ToString[Length[x]] <> " variables",
      Norm[(v /. Thread[x -> ntSymmInvert[v, x, t]]) - t] < 1.*^-10, True]],
  {c, {{propFrame[p, l1, c1, q1, ql], {l1, c1}}, {fr, {l1, c1, c2}}, {sp4Frame[p, l1, c1, c2, ph, q1, q2, q3, q4, ql], {l1, c1, c2, ph}}}}];

(* a loop with the external momenta a, b, c entering in this order, and its leg permutations *)
sq[q_] := Expand[Total[(q /. fr)^2]];
term[a_, b_, c_] := Module[{m, n, r}, Global`ZA[Sqrt[sq[ql]]] Global`ZA[Sqrt[sq[ql + a]]]/(sq[ql - c] + Global`ZA[Sqrt[sq[ql - c]]]) *
    ntTransProj[ql + a, m, n] ntVec[a, m] ntTransProj[ql - c, n, r] ntVec[c, r]];
run[ds_, opt_: True] := symmetryReduce[ds, fr, args, opt];
weight[d_] := Times @@ Cases[List @@ d, _?NumericQ];
all = term @@@ Permutations[{q1, q2, q3}];
Global`check["six leg permutations are one diagram", weight /@ run[all], {6}];
Global`check["numeric prefactors add", weight /@ run[MapAt[2 # &, all, 3]], {7}];
Global`check["opposite signs cancel", run[{all[[1]], -all[[2]]}], {}];
Global`check["a loop routed the other way", weight /@ run[{all[[1]], all[[1]] /. ql -> -ql /. {c1 -> -c1, c2 -> -c2}}], {2}];

Global`check["a regulator with a constant argument", weight /@ run[(Global`RB[p^2, sq[ql + #[[1]]]] term @@ #) & /@ Permutations[{q1, q2, q3}]], {6}];
Global`check["a loop momentum named like its length", Module[{f = KeyMap[Replace[ql -> l1], fr], d = all /. {(h : ntTransProj | ntVec)[q_, x__] :> h[q /. ql -> l1, x]}},
    weight /@ symmetryReduce[d, f, args, True]], {6}];

(* not merged *)
zb = Global`ZB[sq[ql + q1]];
Global`check["a dressing on leg 1 survives 2 <-> 3 only", Length @ run[zb all], 3];
Global`check["another tensor", Length @ run[{all[[1]], all[[2]] /. ntTransProj[q_, x__] /; FreeQ[q, q2] -> ntMetric[x]}], 2];
Global`check["a coefficient off by 1e-6", Length @ run[{all[[1]], all[[2]] (1 + p^2/10^6)}], 2];
Global`check["a non-symmetric frame", Length @ symmetryReduce[all,
    gen3Frame[Global`pa, Global`pb, Global`cp, l1, c1, c2, q1, q2, q3, ql], {l1, c1, c2, Global`pa, Global`pb, Global`cp, p}, True], 6];

(* a symbol that may hide the loop momentum is refused until it is declared *)
hid = Global`cosl1q1 all;
Global`check["undeclared symbol: unchanged", Quiet[run[hid], NumTrace::symmskip] === hid, True];
Global`check["declared as an angle", Length @ run[hid, {"AngleDefs" -> {Global`cosl1q1 -> c1}}], 3];
Global`check["declared as a constant", Length @ run[hid, {"Constants" -> {Global`cosl1q1}}], 1];
temporal = ntSpatialVec[ql] all; 
Global`check["a distinguished direction: unchanged", Quiet[run[temporal], NumTrace::symmskip] === temporal, True];

matsubara = <|q1 -> {Global`p0, p, 0, 0}, ql -> {Global`l0, l1 c1, l1 Sqrt[1 - c1^2], 0}|>;
finiteT = {ntVec[ql + q1, Global`a] ntVec[ql + q1, Global`a], ntVec[ql - q1, Global`a] ntVec[ql - q1, Global`a]};
Global`check["a loop frequency: unchanged", Quiet[symmetryReduce[finiteT, matsubara, {Global`l0, l1, c1, p, Global`p0}, True], NumTrace::symmskip] === finiteT, True];
symbolic = ntVec[ql, Global`a] ntVec[ql, Global`a] ntSUNDeltaAdj[Global`Nsym, Global`b, Global`b] {1, 1};
Global`check["a symbolic group rank: unchanged", Quiet[run[symbolic], NumTrace::symmskip] === symbolic, True];

(* diagrams that are equal by an identity, and their ratio *)
{a, b, c, d, e, f, g, h} = {Global`a, Global`b, Global`c, Global`d, Global`e, Global`f, Global`g, Global`h};
ratio[x_, y_] := weight /@ run[{x, y}];
n3 = ntSUNf[3, ##] &; dl = ntSUNDeltaAdj[3, ##] &; tt = ntSUNT[3, ##] &;
pair = ntVec[ql, a] ntVec[q1, a];
Global`check["f_bcd f_bce delta_de = - f_bcd f_cbd", ratio[pair n3[b, c, d] n3[b, c, e] dl[d, e], pair n3[b, c, d] n3[c, b, d]], {}];
Global`check["f_bcd f_bcd = 3 delta_bb", ratio[pair dl[b, c] dl[c, b], pair n3[b, c, d] n3[b, c, d]], {4}];
Global`check["tr T^a T^b = delta/2", ratio[pair dl[b, c] dl[b, c], pair tt[b, d, e] tt[c, e, d] dl[b, c]], {3/2}];
Global`check["tr T^a T^b T^b T^a = 16/3", ratio[pair dl[b, c] dl[b, c], pair tt[b, d, e] tt[b, e, f] tt[c, f, g] tt[c, g, d]], {5/3}];
Global`check["P P = P", ratio[ntVec[q1, a] ntTransProj[ql, a, b] ntVec[q2, b], ntVec[q1, a] ntTransProj[ql, a, c] ntTransProj[ql, c, b] ntVec[q2, b]], {2}];
Global`check["P_T + P_L = 1", ratio[ntVec[q1, a] (ntTransProj[ql, a, b] + ntLongProj[ql, a, b]) ntVec[q2, b], ntVec[q1, a] ntVec[q2, a]], {2}];
Global`check["tr slash slash = 4 p.q", ratio[pair, ntVec[ql, a] ntVec[q1, b] ntGamma[a, d, e] ntGamma[b, e, d]], {5}];
Global`check["tr sigma sigma = 12 for the slashed leg",
  ratio[ntVec[ql, a] ntVec[ql, a], ntSigma[{"slash", {{1, ql}}}, {"free", a}, d, e] ntSigma[{"slash", {{1, ql}}}, {"free", a}, e, d]], {13}];
Global`check["a vanishing diagram is dropped", run[{pair, ntEpsilon[a, b, c, d] ntVec[ql, a] ntVec[q1, b] ntVec[q2, c] ntVec[q2, d]}], {pair}];
six = <|Global`k1 -> {p, 0, 0, 0}, Global`k2 -> {0, p, 0, 0}, Global`k3 -> {0, 0, p, 0}, Global`k4 -> p {1, -2, -2, 0}/3, Global`k5 -> p {-2, 1, -2, 0}/3,
   ql -> sp4Frame[p, l1, c1, c2, ph, q1, q2, q3, q4, ql][ql]|>;
lq[v_] := Global`ZA[Expand[Total[(six[ql] + v)^2]]] ntVec[ql, a] ntVec[ql, a];
Global`check["the mirrored triple point: S3 x mirror x reflection", weight /@ symmetryReduce[
    lq /@ Join[p IdentityMatrix[4][[;; 3]], p {{1, -2, -2, 0}, {-2, 1, -2, 0}, {-2, -2, 1, 0}}/3], six, {l1, c1, c2, ph, p}, True], {6}];
(* the collected heads against the sums they stand for *)
close = ntVec[q1, g] ntGamma[g, e, d];
num1 = Global`ZA[sq[ql]] ntDeltaDirac[d, e] + Global`ZB[sq[ql]] ntVec[ql, f] ntGamma[f, d, e];
Global`check["ntDressedNum", ratio[close num1, close ntDressedNum[{{Global`ZA[sq[ql]], {"ident"}}, {Global`ZB[sq[ql]], {"slash", {{1, ql}}}}}, d, e]], {2}];
vert[mu_] := Global`ZA[sq[ql]] ntGamma[mu, d, e] + Global`ZB[sq[ql]] ntVec[ql, mu] ntDeltaDirac[d, e];
slot = diracSlotDecompose[vert[a]];
Global`check["ntDiracSlot is formed", Count[slot, _ntDiracSlot, {0, Infinity}], 1];
Global`check["ntDiracSlot", ratio[ntVec[q1, a] close vert[a], ntVec[q1, a] close slot], {2}];

(* the choice of the representatives: two orbits that can share the lookups at ql + q2 but start on different ones *)
shared[v_, w_] := {Global`ZB[sq[ql + v]] ntVec[ql + v, a] ntVec[ql + v, a], 2 Global`ZB[sq[ql + v]] Global`ZA[sq[ql]] ntVec[v, a] ntVec[v, a] ntVec[ql, b] ntVec[ql, b]}[[w]];
two = run[{shared[q1, 1], 3 shared[q2, 1], shared[q2, 2], shared[q3, 2]}];
Global`check["representatives share their lookups", {Length[two], Length @ DeleteDuplicates @ Cases[two, _Global`ZB, Infinity]}, {2, 1}];
Global`check["tensor heads are not lookups", ntSymmCalls[shared[q1, 2] ntTransProj[ql, a, b], If[FreeQ[#, Global`ZA | Global`ZB], $Failed, {1., 2.}] &, 2][[All, 2]] // Sort, {Global`ZA, Global`ZB}];
Global`check["with the weights of their orbits", Sort[weight /@ two], {4, 4}];
Global`check["weight of a member with a ratio", weight /@ run[{pair Global`ZB[sq[ql + q1]] Global`ZA[sq[ql + q1]] Global`ZA[sq[ql]], pair Global`ZB[sq[ql + q1]]}], {1, 1}];
End[];
WriteString["stdout", If[fails === 0, "all checks passed", ToString[fails] <> " check(s) FAILED"], "\n"];
Exit[Boole[fails > 0]];
