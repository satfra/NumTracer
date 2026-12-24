#!/usr/bin/env wolframscript
(* Codegen gate for the NumTrace option "SymmetryReduction" (SymmetryReduction.m): one loop with three external legs at
   the symmetric point, summed over the six leg permutations, traced as it is (Symfull_num) and reduced to one diagram
   (Symred_num). compare_symmred_num.cpp checks that both agree after averaging over the rotations of the triangle.
   Run from anywhere:  wolfram -script tests/gen/gen_symmred_numeric.wls                             *)

$repo = AbsoluteFileName @ FileNameJoin[{DirectoryName[$InputFileName], "..", "..", ".."}];
$gen  = FileNameJoin[{$repo, "numtracer", "tests", "gen"}];
Get[FileNameJoin[{$repo, "numtracer", "mathematica", "NumTracer.m"}]];
Global`Nc = 3;

frame = NumTracer`sp3Frame[p, l1, cos1, cos2, q1, q2, q3, ql];
args = {l1, cos1, cos2, p};
sq[q_] := Expand[Total[(q /. frame)^2]];

(* the legs a, b, c enter the loop in this order; no two dressings are read at the same argument *)
diagram[{a_, b_, c_}] := Module[{m, n, r, s, u, v, w},
  ZA[Sqrt[sq[ql]]] ZB[Sqrt[sq[ql + a]]] ZB[Sqrt[sq[ql - c]]]/(sq[ql + a] (1 + sq[ql - c])) *
   ntSUNf[3, u, v, w] ntSUNf[3, v, u, w] ntVec[a, m] ntTransProj[ql + a, m, n] ntTransProj[ql, n, r] *
   (ntMetric[r, s] ntSP[ql, b] - ntVec[c, r] ntVec[a, s]) ntVec[ql - c, s]];
net = Total[diagram /@ Permutations[{q1, q2, q3}]];

Do[Module[{name = variant[[1]], ntk, counts},
    ntk = NumTrace[net, "Frame" -> frame, "Args" -> args, "SymmetryReduction" -> variant[[2]]];
    counts = Length[ntk[[1]]["Diagrams"]];
    Print["[symmred] ", name, ": ", counts, " diagrams"];
    MakeNTKernel[ntk,
      FileNameJoin[{$gen, "gen_" <> ToLowerCase[name] <> ".cpp"}],
      FileNameJoin[{$gen, name <> "_kernel.hh"}],
      FileNameJoin[{$gen, name <> "_kernels.hh"}],
      "Name" -> name <> "_kernel", "Namespace" -> ToLowerCase[name], "Dressings" -> {ZA, ZB}]],
  {variant, {{"Symfull_num", False}, {"Symred_num", True}}}];
