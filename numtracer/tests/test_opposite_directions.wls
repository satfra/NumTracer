#!/usr/bin/env wolframscript
(* unitLoopMixedFrameSpec (CodegenFrames.m): momenta along the same direction, up to a sign, share one set of
   ntU$ symbols and one unit group. With a set for each sign, (l1 - q)^2 and (l1 + q)^2 of a frame with the legs
   q and -q are polynomials in different symbols, and nothing cancels between them. Runs in a plain ctest (no
   generation, no C++). *)

$repo = AbsoluteFileName @ FileNameJoin[{DirectoryName[$InputFileName], "..", ".."}];
Get[FileNameJoin[{$repo, "numtracer", "mathematica", "NumTracer.m"}]];

spec = NumTracer`Private`unitLoopMixedFrameSpec;
fail = False;
check[label_, got_, want_] := If[got === want,
  Print["  ok   ", label],
  (Print["FAIL: ", label, "\n  got      ", InputForm[got], "\n  expected ", InputForm[want]]; fail = True)];

(* the components with the symbols replaced by what they stand for must be the frame again *)
valueKept[frame_, {components_, defs_, _}] :=
  Simplify[Lookup[components, Keys[frame]] - Values[frame] //. Normal[defs]] === ConstantArray[0, {Length[frame], 4}];

loop = l1 {Sqrt[1 - cos1^2] cos2, Sqrt[1 - cos1^2] Sqrt[1 - cos2^2] Cos[phi], Sqrt[1 - cos1^2] Sqrt[1 - cos2^2] Sin[phi], cos1};
q = Q {Cos[chi] Cos[psi], Cos[chi] Sin[psi], Sin[chi], 0};

(* --- A. External legs q and -q. ------------------------------------------------------------------ *)
frame = <|p1 -> {S0, 0, 0, 0}, p2 -> q, p3 -> -q, l1 -> loop|>;
out = spec[frame, l1];
check["q and -q: one unit group next to that of the loop", Length[out[[3]]], 2];
check["-q has the components of q with the opposite sign", Expand[out[[1]][p2] + out[[1]][p3]], {0, 0, 0, 0}];
check["the components keep their value", valueKept[frame, out], True];

(* --- B. The loop momentum in both signs. ----------------------------------------------------------- *)
frame = <|p1 -> {S0, 0, 0, 0}, l1 -> loop, l2 -> -loop|>;
out = spec[frame, l1];
check["l1 and -l1: one unit group", Length[out[[3]]], 1];
check["the components keep their value", valueKept[frame, out], True];

(* --- C. Different directions keep their own symbols. ----------------------------------------------- *)
frame = <|p1 -> {S0, 0, 0, 0}, p2 -> q, p3 -> Q {Cos[chi], 0, Sin[chi], 0}, l1 -> loop|>;
out = spec[frame, l1];
check["two directions: a unit group each", Length[out[[3]]], 3];
check["the components keep their value", valueKept[frame, out], True];

If[fail, Print["opposite directions: FAILED"]; Exit[1]];
Print["opposite directions: all checks passed"];
