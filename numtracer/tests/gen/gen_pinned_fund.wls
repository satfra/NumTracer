#!/usr/bin/env wolframscript
(* FIXED (integer) fundamental indices through FromFunKit — the colour-split quark propagator of a
   Polyakov-loop / A_0 background, written the way FunKit's split bases write it,
       Σ_c deltaFundCol[A1, c] deltaFundCol[c, A2] (Dirac structure)_c .
   Read as contraction labels, the two c's sum block c over c: the per-colour propagator is replaced
   by the sum of the blocks on every colour (a one-propagator flow Nc x too large). FromFunKit pins
   every integer slot, pairs the pins into colour projectors and merges the blocks into one
   ntSUNDiagFund per Dirac structure.

   Emits (see pinned_fund_setup.m for the flows):
     Pinned_phi_num / Pinned_phi_diag_num       phi two-point, FunKit blocks vs hand ntSUNDiagFund
     Pinned_quark_num / Pinned_quark_diag_num   quark two-point (one split line per diagram), same
     Pinned_flavour_num / Pinned_flavour_blind_num
                                                the u/d split of flow_flavour_split as integer flavour
                                                blocks, engine (deltaFlavFundGen) and blind
                                                (deltaFundFlav) spelling
   compare_pinned_fund.cpp grades the colour kernels against each other and against the FORM oracles
   of gen_pinned_fund_form.wls, the flavour kernels against flow_flavour_split.

   Run from numtracer/:   wolfram -script tests/gen/gen_pinned_fund.wls *)

If[Quiet[Needs["FunKit`"]] === $Failed,
  $Path = Prepend[$Path, FileNameJoin[{$HomeDirectory, "Documents", "Uni", "Code", "FunKit"}]]];
Needs["FunKit`"];
Get["DiFfRG`"];

$repo = AbsoluteFileName @ FileNameJoin[{DirectoryName[$InputFileName], "..", "..", ".."}];
$gen  = FileNameJoin[{$repo, "numtracer", "tests", "gen"}];
SetDirectory[$repo];
Get[FileNameJoin[{$repo, "numtracer", "mathematica", "NumTracer.m"}]];
Get[FileNameJoin[{$gen, "pinned_fund_setup.m"}]];

$ntShimOpts = {"RuntimeInclude" -> "shim.hpp", "ExtraIncludes" -> {},
  "KernelNamespace" -> "DiFfRG", "SupportNamespace" -> "DiFfRG",
  "DressingType" -> "SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>"};
SetOptions[MakeNTKernel, Sequence @@ $ntShimOpts];

SetNc[3]; SetNf[2];
frame = NumTracer`propFrame[Global`p, Global`l1, Global`cos1, Global`p1, Global`l1];

emit[name_String, net_, dress_List] := With[{ntk = NumTrace[net, "Frame" -> frame,
    "Args" -> {Global`l1, Global`cos1, Global`p}]},
  MakeNTKernel[ntk, FileNameJoin[{$gen, "gen_" <> ToLowerCase[name] <> ".cpp"}],
    FileNameJoin[{$gen, name <> "_kernel.hh"}], FileNameJoin[{$gen, name <> "_kernels.hh"}],
    "Name" -> name <> "_kernel", "Namespace" -> ToLowerCase[name], "Dressings" -> dress];
  Print[name, " generated."]];

emit["Pinned_phi_num",        FromFunKit[pinPhiFlow["Pinned"]],   $pinPhiDressings];
emit["Pinned_phi_diag_num",   FromFunKit[pinPhiFlow["Diag"]],     $pinPhiDressings];
emit["Pinned_quark_num",      FromFunKit[pinQuarkFlow["Pinned"]], $pinQuarkDressings];
emit["Pinned_quark_diag_num", FromFunKit[pinQuarkFlow["Diag"]],   $pinQuarkDressings];

$flavDress = {Global`Gu, Global`Gd, Global`GuDot, Global`GdDot};
emit["Pinned_flavour_num",       FromFunKit[pinFlavourFlow["Engine"], "FlavourGroup" -> 2], $flavDress];
emit["Pinned_flavour_blind_num", FromFunKit[pinFlavourFlow["Blind"]],                       $flavDress];
