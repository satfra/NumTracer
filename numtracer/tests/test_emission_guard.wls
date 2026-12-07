#!/usr/bin/env wolframscript
(* The emission guard: a NumTracer emission killed from outside (SIGKILL, OOM killer, batch wall-time limit) runs no
   cleanup, so the files on disk must be safe at every point of it.

   A. Stage 10 (ntWriteKernelAndManifest): $ntBeforeManifest runs after the kernel header and before the manifest;
      offline, the traces header of an earlier emission is gone before the new kernel header is in place; the
      manifest's "generated" switch is 0 offline and 1 online. ntWriteAtomic leaves no temporary behind.
   B. MakeNTKernelDiFfRG / MakeNTKernelGroupDiFfRG (needs DiFfRG's Mathematica package, skipped without it): while the
      kernel is traced, kernel.hh is DiFfRG's scaffold class, its kernel_impl.hh carries the #error, and an earlier
      emission's manifest is gone; an abort inside the session leaves the #error stub and no manifest. ntMakeNTKernel
      is stubbed, so nothing is traced.

   Runs in a plain ctest (no generation, no C++). *)

$repo = AbsoluteFileName @ FileNameJoin[{DirectoryName[$InputFileName], "..", ".."}];
Get[FileNameJoin[{$repo, "numtracer", "mathematica", "NumTracer.m"}]];

fail = False;
check[label_, got_, want_] := If[got === want,
  Print["  ok   ", label],
  (Print["FAIL: ", label, "\n  got      ", InputForm[got], "\n  expected ", InputForm[want]]; fail = True)];

errorStubQ[file_String, name_String] :=
  FileExistsQ[file] &&
    StringContainsQ[ReadString[file], RegularExpression["(^|\\n)\\s*#error [^\\n]*\"" <> name <> "\""]];

tmp = CreateDirectory[];

(* --- A. stage 10 ---------------------------------------------------------------------------- *)
stage10[offline_] :=
  Module[{dir = FileNameJoin[{tmp, If[offline, "off", "on"]}], kernel, traces, manifest, seen = None, json},
    CreateDirectory[dir];
    kernel = FileNameJoin[{dir, "kernel.hh"}];
    traces = FileNameJoin[{dir, "kernels.hh"}];
    manifest = FileNameJoin[{dir, "numtrace.json"}];
    Export[kernel, "// earlier kernel", "Text"];
    Export[traces, "// earlier traces", "Text"];
    Block[{NumTracer`Private`$ntBeforeManifest =
        Function[m, seen = {m, ReadString[kernel], FileExistsQ[traces], FileExistsQ[manifest]}]},
      NumTracer`Private`ntWriteKernelAndManifest[
        <|"Name" -> "X_kernel", "Namespace" -> "x", "Decorator" -> "static inline", "MainOpt" -> "-O1",
          "DeviceTarget" -> False, "Offline" -> offline|>,
        "// new kernel\n", kernel, FileNameJoin[{tmp, "gen", "gen_x_num.cpp"}], traces, {}, False, None, 3]];
    json = Import[manifest, "RawJSON"];
    {seen, json["generated"], Last[Keys[json]] === "generated", FileNames["*.tmp", dir]}];

check["offline: hook sees the new kernel, no earlier traces, no manifest; generated 0",
  stage10[True], {{3, "// new kernel\n", False, False}, 0, False, {}}];
check["online: traces kept (the generator wrote them); generated 1, as the last key",
  stage10[False], {{3, "// new kernel\n", True, False}, 1, True, {}}];

With[{f = FileNameJoin[{tmp, "atomic.txt"}]},
  Export[f, "old", "Text"];
  NumTracer`Private`ntExportCpp[f, "new\n"];
  check["ntExportCpp replaces the file through a temporary", {ReadString[f], FileExistsQ[f <> ".tmp"]}, {"new\n", False}]];

(* --- B. the DiFfRG scaffold --------------------------------------------------------------------- *)
Quiet[Get["DiFfRG`"]];
If[DownValues[DiFfRG`CodeTools`MakeKernel`MakeKernel] === {},
  Print["  SKIP part B: DiFfRG's Mathematica package is not installed"],

  Module[{flows = FileNameJoin[{tmp, "flows"}], opts, snap = None, aborted, dir},
    opts = {"Integrator" -> "Integrator_p2_1ang", "IntegrationVariables" -> {"l1", "cos1"},
      "Parameters" -> {<|"Name" -> "k", "Type" -> "double"|>}, "FlowDirectory" -> flows};

    (* a single flow, re-emitted over a finished earlier emission *)
    dir = FileNameJoin[{flows, "G1"}];
    CreateDirectory[dir, CreateIntermediateDirectories -> True];
    Export[FileNameJoin[{dir, "kernel.hh"}], "#include \"kernels.hh\"\n", "Text"];
    Export[FileNameJoin[{dir, "numtrace.json"}], <|"name" -> "G1", "generated" -> 1|>, "JSON"];
    aborted = Block[{NumTracer`Private`ntMakeNTKernel = Function[
        snap = {errorStubQ[FileNameJoin[{dir, "kernel_impl.hh"}], "G1"], StringContainsQ[ReadString[FileNameJoin[{dir, "kernel.hh"}]], "class G1_kernel"],
                FileExistsQ[FileNameJoin[{dir, "numtrace.json"}]]};
        Abort[]]},
      CheckAbort[Quiet @ MakeNTKernelDiFfRG[NTKernel[<||>], "Name" -> "G1", Sequence @@ opts]; False, True]];
    check["while tracing: the scaffold's kernel_impl.hh has the #error, the earlier manifest is gone", snap, {True, True, False}];
    check["an abort in the session is passed on", aborted, True];
    check["after the abort: #error stub, no manifest, scaffold present, no temporaries",
      {errorStubQ[FileNameJoin[{dir, "kernel.hh"}], "G1"], FileExistsQ[FileNameJoin[{dir, "numtrace.json"}]],
       FileExistsQ[FileNameJoin[{dir, "G1.hh"}]], FileExistsQ[FileNameJoin[{dir, "src", "constructor.cc"}]],
       FileNames["*.tmp", dir, Infinity]},
      {True, False, True, True, {}}];

    (* a kernel group: the group kernel.hh is the stub, the members' earlier manifests are gone *)
    dir = FileNameJoin[{flows, "G2"}];
    Scan[(CreateDirectory[FileNameJoin[{dir, #}], CreateIntermediateDirectories -> True];
          Export[FileNameJoin[{dir, #, "numtrace.json"}], <|"name" -> #, "generated" -> 1|>, "JSON"])&, {"a", "b"}];
    snap = None;
    aborted = Block[{NumTracer`Private`ntMakeNTKernel = Function[
        snap = {errorStubQ[FileNameJoin[{dir, "kernel_impl.hh"}], "G2"], StringContainsQ[ReadString[FileNameJoin[{dir, "kernel.hh"}]], "class G2_kernel"],
                FileExistsQ /@ {FileNameJoin[{dir, "a", "numtrace.json"}], FileNameJoin[{dir, "b", "numtrace.json"}]}};
        Abort[]]},
      CheckAbort[Quiet @ MakeNTKernelGroupDiFfRG[{NTKernel[<||>], NTKernel[<||>]}, "Name" -> "G2", "Outputs" -> {"a", "b"},
        Sequence @@ opts]; False, True]];
    check["group, while tracing: the scaffold's kernel_impl.hh has the #error, the members' manifests are gone",
      snap, {True, True, {False, False}}];
    check["group: an abort leaves the #error stub", {aborted, errorStubQ[FileNameJoin[{dir, "kernel.hh"}], "G2"]}, {True, True}]]];

DeleteDirectory[tmp, DeleteContents -> True];
If[fail, Print["test_emission_guard: FAILED"]; Exit[1], Print["test_emission_guard: all passed"]; Exit[0]];
