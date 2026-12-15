#!/usr/bin/env wolframscript
(* Codegen gate for a SQUARED tensor sum (DSL.m splitSquaredSums). Times collects two identical
   factors into b^2; when no other factor names a label of b, that is b contracted with itself. It
   arises when a projector is the vertex tensor it projects on and a diagram's vertex carries all the
   legs of that tensor. Without splitSquaredSums, the colour<->Lorentz-bridging square (sqsumb) aborts
   in expandBridges (NumTrace::bridgepow).

     sqsuma (NumTrace, hand-built):  (d_ab d_cd - 4 d_ad d_bc)^2 (q1.ql)
                                     = (N_A^2 - 8 N_A + 16 N_A^2) (q1.ql) = 1024 (q1.ql)
     sqsumb (FromFunKit):            (d_ab q1_m ql_n + (q1.ql) d_ab g_mn)^2
                                     = N_A (q1^2 ql^2 + 2 (q1.ql)^2 + D (q1.ql)^2) = 8 (q1^2 ql^2 + 6 (q1.ql)^2)
   with N_A = 8 (SU(3)) and D = 4. compare_sqsum_num.cpp checks both. A square whose labels another
   factor names stays an error, checked here.

   Run from anywhere:  wolfram -script tests/gen/gen_sqsum_numeric.wls                             *)
If[Quiet[Needs["FunKit`"]] === $Failed,
  Print["SKIP: FunKit is not installed; the FromFunKit kernel cannot be generated."]; Exit[1]];
Needs["FunKit`"]; Get["DiFfRG`"];
SetNc[3];

$repo = AbsoluteFileName @ FileNameJoin[{DirectoryName[$InputFileName], "..", "..", ".."}];
$gen  = FileNameJoin[{$repo, "numtracer", "tests", "gen"}];
Get[FileNameJoin[{$repo, "numtracer", "mathematica", "NumTracer.m"}]];

frame = NumTracer`sp3Frame[Global`p, Global`l1, Global`cos1, Global`cos2,
                                   Global`q1, Global`q2, Global`q3, Global`ql];
args  = {Global`l1, Global`cos1, Global`cos2, Global`p};
make[ntk_, name_String] := MakeNTKernel[ntk,
  FileNameJoin[{$gen, "gen_" <> ToLowerCase[name] <> "_num.cpp"}],
  FileNameJoin[{$gen, name <> "_num_kernel.hh"}],
  FileNameJoin[{$gen, name <> "_num_kernels.hh"}],
  "Name" -> name <> "_num_kernel", "Namespace" -> ToLowerCase[name] <> "_num", "Dressings" -> {}];

colourSum = ntSUNDeltaAdj[3, a, b] ntSUNDeltaAdj[3, c, d] - 4 ntSUNDeltaAdj[3, a, d] ntSUNDeltaAdj[3, b, c];
netA = colourSum^2 ntVec[Global`q1, m] ntVec[Global`ql, m];
If[Head[colourSum^2] =!= Power, Print["FAIL: the square did not collect into a Power; the gate tests nothing."]; Exit[1]];
make[NumTrace[netA, "Frame" -> frame, "Args" -> args, "Dressings" -> {}], "Sqsuma"];

bridge = deltaAdjCol[a1, a2] vec[Global`q1, m1] vec[Global`ql, m2] +
         sp[Global`q1, Global`ql] deltaAdjCol[a1, a2] deltaLorentz[m1, m2];
make[NumTrace[FromFunKit[bridge^2], "Frame" -> frame, "Args" -> args, "Dressings" -> {}], "Sqsumb"];

(* a label of the square on a third tensor: malformed, must still abort *)
If[CheckAbort[Quiet[FromFunKit[bridge^2 vec[Global`q3, m1]]]; True, False],
  Print["FAIL: a squared sum whose label another factor names was accepted."]; Exit[1]];

Print["Squared-sum codegen kernels generated."];
