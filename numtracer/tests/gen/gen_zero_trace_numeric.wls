#!/usr/bin/env wolframscript
(* Codegen gate for ZERO TRACES. A trace that the generator contracts to zero is emitted with the
   return type nt_zero_t (numtracer/codegen/gen.hpp, emit_zero_type), whose arithmetic folds at
   compile time: the term it multiplies is dropped, and so is every dressing lookup only that term reads.
   Two diagrams with different dressings, so they are two traces:
     ZA[l1] P_T(l)_{ab} p_a p_b   = ZA(l1) (p^2 - (l.p)^2 / l^2)   non-zero
     ZB[l1] P_T(l)_{ab} l_a p_b   = 0                                zero only after contraction
   compare_zero_trace_num.cpp checks the kernel against the closed form, also with a ZB that returns NaN,
   which only a folded term survives.
   Run from anywhere:  wolfram -script tests/gen/gen_zero_trace_numeric.wls                          *)

$repo = AbsoluteFileName @ FileNameJoin[{DirectoryName[$InputFileName], "..", "..", ".."}];
$gen  = FileNameJoin[{$repo, "numtracer", "tests", "gen"}];
Get[FileNameJoin[{$repo, "numtracer", "mathematica", "NumTracer.m"}]];
Global`Nc = 3;

frame = NumTracer`propFrame[Global`p, Global`l1, Global`cos1, Global`pm, Global`lm];
args = {Global`l1, Global`cos1, Global`p};
net = Global`ZA[Global`l1] ntTransProj[Global`lm, Global`a, Global`b] ntVec[Global`pm, Global`a] ntVec[Global`pm, Global`b] +
      Global`ZB[Global`l1] ntTransProj[Global`lm, Global`c, Global`d] ntVec[Global`lm, Global`c] ntVec[Global`pm, Global`d];
dress = {Global`ZA, Global`ZB};

MakeNTKernel[NumTrace[net, "Frame" -> frame, "Args" -> args, "Dressings" -> dress],
  FileNameJoin[{$gen, "gen_zerotrace_num.cpp"}],
  FileNameJoin[{$gen, "Zerotrace_num_kernel.hh"}],
  FileNameJoin[{$gen, "Zerotrace_num_kernels.hh"}],
  "Name" -> "Zerotrace_num_kernel", "Namespace" -> "zerotrace_num", "Dressings" -> dress];

(* The zero must reach the generator as its own trace: two traces, one of them a nt_zero_t. *)
With[{src = Import[FileNameJoin[{$gen, "Zerotrace_num_kernels.hh"}], "Text"]},
  With[{nTr = StringCount[src, RegularExpression["inline \\S+ tr\\d+\\("]],
        nZero = StringCount[src, RegularExpression["inline nt_zero_t tr\\d+\\("]]},
    If[nTr =!= 2 || nZero =!= 1,
      Print["GUARD FAILED: expected 2 traces, one returning nt_zero_t; got ", nTr, " traces, ", nZero, " nt_zero_t"];
      Exit[1]];
    Print["[gen] ok: 2 traces, 1 nt_zero_t"]]];
Print["Zero-trace kernel generated."];
