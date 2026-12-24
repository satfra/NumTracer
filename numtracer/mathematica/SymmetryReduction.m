(* ::Package:: *)

(* Symmetry reduction (NumTrace option "SymmetryReduction").

   Rotating the loop momentum, l -> g l, leaves the loop integral unchanged: a diagram D_a(l) has the same integral as
   D_a(g l). If g maps the external momenta onto each other up to a sign, D_a(g l) can be another diagram D_b(l) of the
   sum. b is then dropped and its numeric prefactor added to that of a.

   Whether D_a(g l) = c D_b(l), with a rational number c, is decided numerically: both sides, coefficients and contracted
   tensors, are evaluated at random loop momenta, with every dressing replaced by a random function of its arguments. So
   nothing about the symmetry of the vertices is assumed, a dressing read at different arguments never matches, and
   diagrams that are equal by a colour or Lorentz identity are found. The integral is unchanged; the integrand, and so
   the quadrature error, is not. *)

NumTrace::symmskip = "\"SymmetryReduction\" is skipped, the diagrams are left as they are: `1`";
NumTrace::symmopt = "\"SymmetryReduction\" -> `1` is not True, False or a list of the rules \"Constants\" -> {symbols that do not \
depend on the loop momentum} and \"AngleDefs\" -> {symbol -> expression in \"Args\"}.";

$ntSymmPoints = 4;        (* random loop momenta per comparison *)
$ntSymmTol = 1.*^-9;      (* relative tolerance of a comparison *)
$ntSymmMaxRatio = 1000;   (* largest numerator and denominator of the number c *)

(* ---- the loop momentum and its rotations ---------------------------------------- *)

(* the loop momentum is the frame vector with the most arguments of its own (its length and angles): {symbol, those args} *)
ntSymmLoop[frame_, args_] := Module[{own},
  own = Association @ KeyValueMap[
    #1 -> Select[args, Function[x, ! FreeQ[#2, x] && FreeQ[Values[KeyDrop[frame, #1]], x]]] &, frame];
  With[{n = Max[Length /@ own]},
    If[n >= 2 && Count[Length /@ Values[own], n] === 1, First @ Normal @ Select[own, Length[#] === n &], $Failed]]];

(* the positions of the coordinates x that are the length of vec; none for a loop with a separate frequency *)
ntSymmLengths[vec_, x_List] := With[{x0 = RandomReal[{0.1, 0.9}, Length[x]]}, With[{v = vec /. Thread[x -> x0]},
  Flatten @ Position[x0, y_ /; Abs[v . v - y^2] < 1.*^-9, {1}]]];

(* the coordinates x with vec(x) = target: Gauss-Newton with step halving, from random starts. $Failed if there are none *)
ntSymmInvert[vec_, x_List, target_] := Module[{jac = D[vec, {x}], r = Norm[target], length, at, real, attempt},
  at[f_, x0_] := f /. Thread[x -> x0];
  real[v_] := VectorQ[v, NumericQ] && Max[Abs[Im[v]]] < 1.*^-12;
  length = ntSymmLengths[vec, x];
  attempt[] := Module[{x0 = RandomReal[{-3, 3}, Length[x]] RandomChoice[{0.3, 1.}, Length[x]], v, step, h, new},
    x0[[length]] = r; v = at[vec, x0];
    If[! real[v], Return[$Failed, Module]];
    Do[
      If[Norm[v - target] < 1.*^-12 (1 + r), Return[Re[x0], Module]];
      step = PseudoInverse[Re @ at[jac, x0]] . Re[v - target]; h = 1.;
      While[new = at[vec, x0 - h step]; ! (real[new] && Norm[new - target] < Norm[v - target]), h = h/2; If[h < 1.*^-4, Return[$Failed, Module]]];
      x0 = x0 - h step; v = new, 40];
    $Failed];
  Quiet @ Do[With[{s = attempt[]}, If[s =!= $Failed && AllTrue[s[[length]], Positive], Return[s, Module]]], 300];
  $Failed];

(* all isometries of the span of the external vectors ext (extended by the identity) that map a basis of it into +-ext *)
ntSymmRotations[ext_List] := Module[{e, basis = {}, signed, tuples, near},
  near[a_, b_] := Max[Abs[a - b]] < 1.*^-9;
  e = DeleteDuplicates[Select[ext, Norm[#] > 1.*^-9 &], near];
  Do[If[MatrixRank[Append[basis, v], Tolerance -> 1.*^-9] > Length[basis], AppendTo[basis, v]], {v, e}];
  If[basis === {}, Return[{IdentityMatrix[4]}, Module]];
  signed = DeleteDuplicates[Join[e, -e], near];
  tuples = {{}};
  Do[tuples = Join @@ Table[
      Append[t, #] & /@ Select[signed, Function[w,
        Abs[w . w - basis[[i]] . basis[[i]]] < 1.*^-9 &&
         AllTrue[Range[i - 1], Abs[w . t[[#]] - basis[[i]] . basis[[#]]] < 1.*^-9 &]]],
      {t, tuples}], {i, Length[basis]}];
  With[{pinv = PseudoInverse[Transpose[basis]]},
    SortBy[# . pinv + IdentityMatrix[4] - Transpose[basis] . pinv & /@ (Transpose /@ tuples),
      Boole[! near[Flatten[#], Flatten[N @ IdentityMatrix[4]]]] &]]];

(* ---- numerical value of a coefficient -------------------------------------------- *)

$ntSymmNumericHeads = {Plus, Times, Power, Exp, Log, Sin, Cos, Tan, ArcSin, ArcCos, ArcTan, Sinh, Cosh, Tanh, Abs, Sign, Min, Max};

(* A numerical evaluator over a list of points: vals = <|symbol -> value or list over the points|>, vecOf[q] = the four
   component lists of a momentum. Any other head is a dressing: a random smooth function of its arguments
   (each a number or a list over the points). *)
ntSymmEvaluator[vals_, vecOf_] := Module[{memo = <||>, dress = <||>, ev, dressing},
  dressing[h_, n_] := Lookup[dress, Key[{h, n}], dress[{h, n}] = {RandomReal[{0, 6}], RandomReal[{0.5, 2.5}, n], RandomReal[{0.5, 2.5}, n]}];
  ev[e_?NumericQ] := N[e];
  ev[s_Symbol] := vals[s];
  ev[e_] := Lookup[memo, Key[e], memo[e] = Which[
    MatchQ[e, ntSP[_, _]], Total[vecOf[e[[1]]] vecOf[e[[2]]]],
    MatchQ[e, ntVec[_, _Integer]], vecOf[e[[1]]][[e[[2]] + 1]],
    MemberQ[$ntSymmNumericHeads, Head[e]], Head[e] @@ (ev /@ List @@ e),
    True, With[{c = dressing[Head[e], Length[e]], a = ev /@ List @@ e},
      1.7 + Sin[c[[1]] + Plus @@ (c[[2]] a)] + 0.4 Cos[Plus @@ (c[[3]] a^2)]]]];
  ev];

(* ---- numerical value of a tensor network ---------------------------------------------- *)

(* gamma matrices in the basis of numtracer/dirac/dirac_data.hpp *)
$ntSymmGamma = N @ Append[Table[ArrayFlatten[{{0, -I PauliMatrix[k]}, {I PauliMatrix[k], 0}}], {k, 3}],
   ArrayFlatten[{{0, IdentityMatrix[2]}, {IdentityMatrix[2], 0}}]];
$ntSymmGamma5 = N @ DiagonalMatrix[{1, 1, -1, -1}];

(* SU(n) generators with tr(T^a T^b) = delta^{ab}/2, and f, d from their traces *)
ntSymmGenerators[n_] := ntSymmGenerators[n] = N @ Join[
   Join @@ Table[With[{e = SparseArray[{i, j} -> 1, {n, n}]}, Normal /@ {(e + Transpose[e])/2, -I (e - Transpose[e])/2}], {j, 2, n}, {i, j - 1}] // Flatten[#, 1] &,
   Table[DiagonalMatrix[Join[ConstantArray[1, k], {-k}, ConstantArray[0, n - k - 1]]]/Sqrt[2 k (k + 1)], {k, n - 1}]];
ntSymmTTT[n_, sign_] := With[{t = ntSymmGenerators[n]},
  Table[Tr[(t[[a]] . t[[b]] + sign t[[b]] . t[[a]]) . t[[c]]], {a, n^2 - 1}, {b, n^2 - 1}, {c, n^2 - 1}]];
ntSymmF[n_] := ntSymmF[n] = Re[-2 I ntSymmTTT[n, -1]];
ntSymmD[n_] := ntSymmD[n] = Re[2 ntSymmTTT[n, 1]];

(* The array of a tensor head, its axes in the order of labelsOf. vec[q] = components of a momentum, scal[e] = value of a
   scalar, net[e] = {labels, array} of a subexpression. $Failed for a head without a value here. *)
ntSymmSlash[vlc_, vec_] := Total[(#[[1]] vec[#[[2]]] . $ntSymmGamma) & /@ vlc];
ntSymmArray[f_, vec_, scal_, net_] := Replace[f, {
  ntMetric[__] | ntDeltaDirac[__] :> N @ IdentityMatrix[4],
  ntVec[q_, _] :> vec[q],
  ntTransProj[q_, __] :> With[{v = vec[q]}, N @ IdentityMatrix[4] - Outer[Times, v, v]/v . v],
  ntLongProj[q_, __] :> With[{v = vec[q]}, Outer[Times, v, v]/v . v],
  ntEpsilon[__] :> N @ Normal @ LeviCivitaTensor[4],
  ntSUNDeltaAdj[n_, __] :> N @ IdentityMatrix[n^2 - 1], ntSUNDeltaFund[n_, __] :> N @ IdentityMatrix[n],
  ntSUNf[n_, __] :> ntSymmF[n], ntSUNd[n_, __] :> ntSymmD[n], ntSUNT[n_, __] :> ntSymmGenerators[n],
  ntGamma[__] :> $ntSymmGamma, ntGamma5[__] :> $ntSymmGamma5, ntC[__] :> $ntSymmGamma[[2]] . $ntSymmGamma[[4]],
  (* I/2 [A, B]; a slashed leg is a matrix, a free one the four gammas *)
  ntSigma[a_, b_, __] :> With[{leg = Replace[#, {{"slash", vlc_} :> {ntSymmSlash[vlc, vec]}, _ :> $ntSymmGamma}] &},
     With[{x = leg[a], y = leg[b]}, With[{t = Table[I/2 (m . n - n . m), {m, x}, {n, y}]},
       ArrayReshape[t, Join[DeleteCases[{Length[x], Length[y]}, 1], {4, 4}]]]]],
  ntDressedNum[opts_, __] :> Total[scal[#[[1]]] Replace[#[[2]], {{"ident"} :> N @ IdentityMatrix[4], {"slash", vlc_} :> ntSymmSlash[vlc, vec]}] & /@ opts],
  ntDiracSlot[opts_, din_, dout_, legs_] :> Total[With[{t = net[#[[2]]]}, scal[#[[1]]] ntSymmAligned[t, Join[legs, {din, dout}]]] & /@ opts],
  _ :> $Failed}];

(* {labels, array}: with the axes in the order of the labels `order`; the contraction of two; the trace over repeated labels *)
ntSymmAligned[{labs_, arr_}, order_] := If[labs === order, arr, Transpose[arr, Flatten[FirstPosition[order, #] & /@ labs]]];
ntSymmContract[{la_, a_}, {lb_, b_}] := Module[{s = Intersection[la, lb], fa, fb, da = Dimensions[a], db = Dimensions[b], ds, ma, mb},
  fa = Complement[la, s]; fb = Complement[lb, s];
  With[{dim = Join[AssociationThread[la -> da], AssociationThread[lb -> db]]},
    ds = Times @@ Lookup[dim, s];
    ma = ArrayReshape[If[la === {}, {a}, ntSymmAligned[{la, a}, Join[fa, s]]], {Times @@ Lookup[dim, fa], ds}];
    mb = ArrayReshape[If[lb === {}, {b}, ntSymmAligned[{lb, b}, Join[s, fb]]], {ds, Times @@ Lookup[dim, fb]}];
    With[{lab = Join[fa, fb]}, {lab, If[lab === {}, First @ Flatten[ma . mb], ArrayReshape[ma . mb, Lookup[dim, lab]]]}]]];
ntSymmSelfTraced[{labs_, arr_}] := With[{rep = Cases[Tally[labs], {l_, 2} :> l]},
  If[rep === {}, {labs, arr}, {DeleteCases[labs, Alternatives @@ rep], TensorContract[arr, Flatten[Position[labs, #]] & /@ rep]}]];

(* the order of the pairwise contractions of factors with the labels labs: the pair with the smallest result first. A
   contracted pair leaves the list and its result is appended. *)
ntSymmOrder[labs_List] := Module[{f = labs, pairs, best},
  Reap[While[Length[f] > 1,
     pairs = Union @ Select[Values @ GroupBy[Join @@ MapIndexed[Thread[{#1, First[#2]}] &, f], First -> Last], Length[#] === 2 && Unequal @@ # &];
     (* nothing left to contract: a product of numbers *)
     If[pairs === {}, pairs = {{1, 2}}];
     best = First @ MinimalBy[pairs, Length[f[[#[[1]]]]] + Length[f[[#[[2]]]]] - 2 Length[Intersection @@ f[[#]]] &, 1];
     Sow[best];
     f = Append[Delete[f, List /@ best], With[{s = Intersection @@ f[[best]]}, Join[Complement[f[[best[[1]]]], s], Complement[f[[best[[2]]]], s]]]]]][[2]] /. {x_List} :> x];

(* {labels, array} of a sum of products of tensor heads and scalars. contractionOrder: ntSymmOrder, or a memo of it *)
ntSymmNet[e_, vec_, scal_, contractionOrder_ : ntSymmOrder] := Module[{net = ntSymmNet[#, vec, scal, contractionOrder] &, terms, order, f, s},
  Which[
    scalarQ[e], {{}, scal[e]},
    tensorQ[e], With[{arr = ntSymmArray[e, vec, scal, net]}, If[arr === $Failed, Throw[Head[e], "ntSymmNet"]]; ntSymmSelfTraced[{labelsOf[e], arr}]],
    Head[e] === Plus, terms = net /@ List @@ e; order = First[First[terms]];
      {order, Total[If[order === {}, Last[#], ntSymmAligned[#, order]] & /@ terms]},
    MatchQ[e, Power[_, 2]], With[{t = net[First[e]]}, ntSymmContract[t, t]],   (* T_ab T_ab *)
    Head[e] =!= Times, Throw[Head[e], "ntSymmNet"],
    True,
      s = Times @@ (scal /@ Select[List @@ e, scalarQ]);
      f = net /@ Select[List @@ e, ! scalarQ[#] &];
      Do[f = Append[Delete[f, List /@ pair], ntSymmContract @@ f[[pair]]], {pair, contractionOrder[f[[All, 1]]]}];
      {f[[1, 1]], s f[[1, 2]]}]];

(* the value of the group factors of a diagram: the deltas are contracted and the sums multiplied out first, since the
   array of a four-leg colour structure has (n^2 - 1)^4 entries or more *)
ntSymmColourValue[factors_List] := Chop[#, 1.*^-10] & @ Total[
   With[{f = If[Head[#] === Times, List @@ #, {#}] //. {x___, (ntSUNDeltaAdj | ntSUNDeltaFund)[_, a_, b_], y___} /; a =!= b && ! FreeQ[{x, y}, a] :> ({x, y} /. a -> b)},
      Last @ ntSymmNet[Times @@ f, None, N]] & /@ (If[Head[#] === Plus, List @@ #, {#}] & @ Expand[Times @@ factors])];

(* ---- the reduction ------------------------------------------------------------------ *)

(* the rational number c with v = c w for the values at the points, or $Failed *)
ntSymmRatio[v_List, w_List] := Module[{j = First @ Ordering[Abs[w], -1], c, q},
  If[w[[j]] == 0, Return[$Failed, Module]];
  c = v[[j]]/w[[j]];
  If[c == 0 || Max[Abs[v - c w]] > $ntSymmTol Max[Abs[v]] || Abs[Im[c]] > $ntSymmTol Abs[c], Return[$Failed, Module]];
  q = Rationalize[Re[c], $ntSymmTol Abs[c]];
  If[Head[q] =!= Real && Max[Abs[Numerator[q]], Denominator[q]] <= $ntSymmMaxRatio, q, $Failed]];

(* cluster numbers of positive reals: values closer than the tolerance share one *)
ntSymmClusters[v_List] := Module[{o = Ordering[v], s, id},
  s = v[[o]];
  id = Prepend[1 + Accumulate[1 - UnitStep[$ntSymmTol Rest[s] - Differences[s]]], 1];
  id[[Ordering[o]]]];

ntSymmetryOptions[opt_] := Replace[opt, {
  True -> <|"Constants" -> {}, "AngleDefs" -> {}|>,
  l : {(_Rule | _RuleDelayed) ...} /; SubsetQ[{"Constants", "AngleDefs"}, Keys[l]] :>
    Join[<|"Constants" -> {}, "AngleDefs" -> {}|>, Association[l]],
  _ :> (Message[NumTrace::symmopt, opt]; Abort[])}];

(* The dressing and regulator calls of an expression that depend on the loop momentum, as {cost, head, values at the first
   points}: calls with equal keys are one lookup of the kernel. A lookup in three or more variables is an interpolation
   on a multi-dimensional grid and costs several one-dimensional ones. *)
ntSymmCalls[e_, ev_, nP_] := DeleteDuplicates @ Cases[e,
  x : h_Symbol[args__] /; ! MemberQ[$ntSymmNumericHeads, h] && ! MatchQ[h, List | ntSP | ntVec] && ! tensorQ[x] :>
    With[{v = ev[x]}, {If[Length[{args}] >= 3, 6., 1.], h, If[ListQ[v] && ! Equal @@ Take[v, nP], Round[Take[v, nP]/$ntSymmTol/10], None]}],
  {0, Infinity}] // DeleteCases[{_, _, None}];

(* One member of every orbit, such that all of them together need few distinct calls: calls[d] = the calls of diagram d.
   Local search: an orbit moves to the member that adds the least cost, with a bonus for calls that many others make,
   which is lowered to zero over the passes. The best of a few random starts and of the first members. *)
ntSymmRepresentatives[orbits_List, calls_] := Module[{all, cost, id, n, add, total, best, sel},
  all = Union @@ (calls /@ Union @@ orbits);
  If[all === {}, Return[First /@ orbits, Module]];
  cost = all[[All, 1]]; id = AssociationThread[all -> Range[Length[all]]];
  add = Map[Lookup[id, calls[#]] &, orbits, {2}];
  total[s_] := Total[cost[[Union @@ MapThread[Part, {add, s}]]]];
  best = ConstantArray[1, Length[orbits]];
  Do[
    sel = RandomInteger[{1, Length[#]}] & /@ orbits;
    n = ConstantArray[0, Length[all]]; Do[n[[a]] += 1, {a, MapThread[Part, {add, sel}]}];
    Do[Do[
        n[[add[[o, sel[[o]]]]]] -= 1;
        sel[[o]] = First @ Ordering[Function[a, With[{m = n[[a]]}, Total[cost[[a]] (1. - Unitize[m] - bonus Clip[m, {0, 50}]/50)]]] /@ add[[o]], 1];
        n[[add[[o, sel[[o]]]]]] += 1,
        {o, RandomSample[Range[Length[orbits]]]}],
      {bonus, {2., 1., 0.5, 0.25, 0.1, 0., 0., 0.}}];
    If[total[sel] < total[best], best = sel],
    4];
  MapThread[Part, {orbits, best}]];

symmetryReduce[diagrams_List, frame_, args_, opt_] := Module[
  {o = ntSymmetryOptions[opt], skip, loop, own, params, num, sca, col, ten, syms, unknown, vec, ext, rots, coords, lvec, vals, vecOf, ev,
   nG, nP = $ntSymmPoints, coef, ids, colour, value, order, callsOf, table = <||>, orbits = <||>, chosen = {}, weight, bad, t0 = AbsoluteTime[]},
  skip[why_] := (Message[NumTrace::symmskip, why]; Return[diagrams, Module]);
  If[! FreeQ[diagrams, ntUnitVec | ntSpatialVec | ntElectricProj | ntMagneticProj],
    skip["the net has a distinguished direction (finite temperature)."]];
  If[! AllTrue[DeleteDuplicates @ Cases[diagrams, h : $ntSUNHeadPat :> First[h], {0, Infinity}], IntegerQ], skip["the rank of a group is symbolic."]];
  loop = ntSymmLoop[frame, args];
  If[loop === $Failed, skip["the frame does not single out one loop momentum."]];
  {loop, own} = List @@ loop;
  (* diagram = number x scalars x group tensors x other tensors *)
  {num, sca, col, ten} = Transpose @ Map[Function[d, With[{f = If[Head[d] === Times, List @@ d, {d}]},
      With[{t = Select[f, ! scalarQ[#] &]},
        {Times @@ Select[f, NumericQ], Select[f, scalarQ[#] && ! NumericQ[#] &], Select[t, FreeQ[#, $ntNonSUNHeadPat] &], Select[t, ! FreeQ[#, $ntNonSUNHeadPat] &]}]]], diagrams];
  (* every scalar symbol must be known: an undeclared one may depend on the loop momentum *)
  syms = DeleteDuplicates @ Cases[{sca, ten} /. $ntTensorPat | (ntSP | ntVec)[__] -> 0, s_Symbol /; ! NumericQ[s], {1, Infinity}];
  unknown = Complement[syms, args, o["Constants"], Keys[o["AngleDefs"]]];
  If[unknown =!= {}, skip[StringTemplate["`1` may depend on the loop momentum. Declare \"SymmetryReduction\" -> {\"Constants\" -> {...}, \"AngleDefs\" -> {...}}."][unknown]]];
  params = Complement[Join[args, o["Constants"], Cases[Values[frame], s_Symbol /; ! NumericQ[s], {0, Infinity}]], own];
  BlockRandom[
    vals = AssociationThread[params -> RandomReal[{0.3, 0.9}, Length[params]]];
    vec = N[Lookup[frame, loop] /. Normal[vals]];
    (* a Matsubara sum is not invariant under rotations that involve the frequency *)
    If[ntSymmLengths[vec, own] === {}, skip["the loop momentum is not given by its length and angles (finite temperature)."]];
    (* with the last leg, minus the sum of the others *)
    ext = With[{e = N[Values[KeyDrop[frame, loop]] /. Normal[vals]]}, Append[e, -Total[e]]];
    If[! MatrixQ[ext, NumericQ], skip["the external momenta of the frame depend on undeclared symbols."]];
    rots = ntSymmRotations[ext];
    (* the points: random loop momenta l_1..l_nP, each at every rotation; the entry (r - 1) nP + i of a value is at rots[[r]].l_i *)
    lvec = Table[vec /. Thread[own -> RandomReal[{0.1, 0.9}, Length[own]]], nP];
    coords = Table[ntSymmInvert[vec, own, g . l], {g, rots}, {l, lvec}];
    (* rotations the loop parametrisation cannot represent are not used *)
    With[{ok = Flatten @ Position[FreeQ[#, $Failed] & /@ coords, True]}, rots = rots[[ok]]; coords = coords[[ok]]];
    nG = Length[rots];
    vals = Join[vals, AssociationThread[own -> Transpose[Flatten[coords, 1]]]];
    vecOf[q_] := vecOf[q] = N[(q /. frame) /. Normal[vals]] + ConstantArray[0., {4, nG nP}];
    ev = ntSymmEvaluator[vals, vecOf];
    vals = Join[vals, Association[KeyValueMap[#1 -> ev[#2] &, Association[o["AngleDefs"]]]]];
    ev = ntSymmEvaluator[vals, vecOf];
    (* coef[[d, r, i]]: the scalars of diagram d at rots[[r]].l_i *)
    coef = Partition[Times @@ (ev /@ #) + ConstantArray[0., nG nP], nP] & /@ sca;
    If[! ArrayQ[coef, 3, NumericQ], skip["a coefficient could not be evaluated numerically."]];
    (* ids[[d, r]]: the cluster numbers of the ratios |coef_i/coef_1|. The tensors are contracted only where these agree,
       i.e. where the coefficients are equal up to a factor *)
    ids = Transpose[Table[Partition[ntSymmClusters[Flatten[Abs[coef[[All, All, i]]/coef[[All, All, 1]]]]], nG], {i, 2, nP}], {3, 1, 2}];
    colour[f_] := colour[f] = ntSymmColourValue[f];
    value[d_, r_] := value[d, r] = colour[col[[d]]] Table[With[{at = (r - 1) nP + i},
        coef[[d, r, i]] If[ten[[d]] === {}, 1, Last @ ntSymmNet[Times @@ ten[[d]], vecOf[#][[All, at]] &, With[{x = ev[#]}, If[ListQ[x], x[[at]], x]] &, order]]], {i, nP}];
    order[labs_] := order[labs] = ntSymmOrder[labs];
    callsOf[d_] := callsOf[d] = ntSymmCalls[{sca[[d]], ten[[d]]}, ev, nP];
    weight = num;
    bad = Catch[
      Do[Module[{hit = None, v = value[d, 1]},
          If[! VectorQ[v, NumericQ], Throw["a free index or symbol", "ntSymmNet"]];
          (* a vanishing diagram, mostly by its colour factor *)
          If[Max[Abs[v]] == 0, weight[[d]] = 0; Continue[]];
          Do[With[{c = ntSymmRatio[v, value @@ cand]}, If[c =!= $Failed, hit = {First[cand], c}; Break[]]],
            {cand, Lookup[table, Key[ids[[d, 1]]], {}]}];
          If[hit === None,
            orbits[d] = {{d, 1}};
            Do[table[ids[[d, r]]] = Append[Lookup[table, Key[ids[[d, r]]], {}], {d, r}], {r, nG}],
            weight[[First[hit]]] += Last[hit] num[[d]]; AppendTo[orbits[First[hit]], {d, Last[hit]}]]],
        {d, Length[diagrams]}], "ntSymmNet"];
    If[bad === Null,
      (* orbits[a] = {{d, c}, ...} with D_d = c D_a: any member can stand for the orbit, with the weight of a over c *)
      orbits = Values @ KeySelect[orbits, weight[[#]] =!= 0 &];
      chosen = ntSymmRepresentatives[orbits, Function[member, member // First // callsOf]];
      weight = Association @ MapThread[First[#2] -> weight[[#1[[1, 1]]]]/Last[#2] &, {orbits, chosen}];
      chosen = Sort[First /@ chosen]],
    RandomSeeding -> 20261222];
  If[bad =!= Null, skip[ToString[bad] <> " has no numerical value here."]];
  ntLog["[symmetry] ", nG, " rotations: ", Length[diagrams], " -> ", Length[chosen], " diagrams, ", Round[AbsoluteTime[] - t0, 0.1], " s"];
  With[{res = Function[d, weight[d] Times @@ sca[[d]] Times @@ col[[d]] Times @@ ten[[d]]] /@ chosen},
    Clear[vecOf, colour, value, order, callsOf];
    res]];
