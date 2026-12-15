#!/usr/bin/env wolframscript
(* FormTracer (FORM) oracles for the colour flows of gen_pinned_fund.wls: the SAME FunKit
   expressions (pinned_fund_setup.m), integer colour blocks included, traced by FORM, which reads an
   integer fundamental index as a fixed component. The dressings stay symbolic, so MakeKernel emits
   them as runtime parameters in the numeric kernels' order:
       Pinned_phi_form   kernel(l1, cos1, p, G1, G2, G3, M, RdQ)
       Pinned_quark_form kernel(l1, cos1, p, G1, G2, G3, M1, M2, M3, Gp, RdP)
   Emits Pinned_{phi,quark}_form_kernel.hh into refshim/. Run from numtracer/:
     wolfram -script tests/gen/gen_pinned_fund_form.wls *)

If[Quiet[Needs["FunKit`"]] === $Failed,
  $Path = Prepend[$Path, FileNameJoin[{$HomeDirectory, "Documents", "Uni", "Code", "FunKit"}]]];
Needs["FunKit`"];
Get["DiFfRG`"];
FSetRegisterSize[64];

$repo = AbsoluteFileName @ FileNameJoin[{DirectoryName[$InputFileName], "..", "..", ".."}];
SetDirectory[$repo];
DefineFormExecutable["/usr/bin/tform -w4"];
(* clean cold run: empty this oracle's trace cache so FormTrace reruns tform *)
$cacheDir = FileNameJoin[{$repo, "numtracer", "tests", "gen", "TraceCache_pinned_fund_form"}];
If[DirectoryQ[$cacheDir], DeleteDirectory[$cacheDir, DeleteContents -> True]];
FSetCacheDirectory[$cacheDir];
Get[FileNameJoin[{$repo, "numtracer", "tests", "gen", "pinned_fund_setup.m"}]];

SetNc[3];
(* vacuum 1-angle scalar reduction, matching propFrame in the numeric script *)
PropParam[e_] := UseLorentzLinearity[e] //. {
  lf1 -> l1,
  sp[p1, p1] -> p^2, sp[l1, l1] -> l1^2,
  sp[l1, p1] -> l1 p cos[l1, p], sp[p1, l1] -> l1 p cos[l1, p],
  Sqrt[a_^2] :> a, (a_^2)^(n_/2) :> a^n,
  cos[l1, p] :> cos1};
$Assumptions = p > 0 && l1 > 0 && -1 < cos1 < 1;

interpolatorType = "SplineInterpolator1D<double, LogarithmicCoordinates1D<double>, GPU_memory>";
emitForm[name_String, dressed_, dress_List] := Module[{flow, src, out, txt},
  flow = FormTrace[name, dressed] // PropParam // Simplify;
  MakeKernel[flow,
    "Name" -> name, "Integrator" -> "Integrator_p2_1ang", "d" -> 4, "AD" -> False,
    "ComputeType" -> "double", "Device" -> "GPU", "Type" -> "double",
    "Parameters" -> Join[{<|"Name" -> "p", "Type" -> "double"|>},
      Table[<|"Name" -> ToString[d], "Type" -> interpolatorType, "Const" -> True, "Reference" -> True|>, {d, dress}]],
    "IntegrationVariables" -> {"l1", "cos1"},
    "Coordinates" -> {}, "CoordinateArguments" -> {}];
  (* the compare test includes refshim/<name>_kernel.hh: DiFfRG physics includes -> the shim *)
  src = FileNameJoin[{$repo, "flows", name, "kernel.hh"}];
  out = FileNameJoin[{$repo, "numtracer", "tests", "refshim", name <> "_kernel.hh"}];
  txt = StringReplace[Import[src, "Text"],
    "#include \"DiFfRG/physics/interpolation.hh\"\n#include \"DiFfRG/physics/physics.hh\"" -> "#include \"shim.hpp\""];
  Export[out, txt, "Text"];
  Print["wrote oracle: ", out]];

emitForm["Pinned_phi_form",   pinPhiFlow["Pinned"],   $pinPhiDressings];
emitForm["Pinned_quark_form", pinQuarkFlow["Pinned"], $pinQuarkDressings];
