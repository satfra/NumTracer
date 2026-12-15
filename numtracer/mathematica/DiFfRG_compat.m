(* ::Package:: *)

(* DiFfRG_compat.m — DiFfRG integration layer for NumTracer.

   Two public functions hide all the DiFfRG-specific wiring so a flow notebook reads as cleanly
   as the FormTracer reference (one trace line + one emit line + one UpdateFlows per flow):

     MakeNTKernelDiFfRG[ntk, "Name"->..., "Integrator"->..., "Parameters"->..., ...]
        = DiFfRG MakeKernel[0.] scaffold  +  NumTracer numeric MakeNTKernel  (with the DiFfRG
          emission constants baked in and the DiFfRG kernel shape — `template<typename REG>` plus
          the `using Regulator = REG;` alias — emitted natively; the general NumTracer emission is a
          plain class with consumer-supplied regulators).
     UpdateNTFlows[name]
        = DiFfRG UpdateFlows[name]  +  an idempotent flows/CMakeLists.txt patch (find_package +
          NumTracer link libs + numtrace target), bundled so the patch can never be left un-applied.

   Loaded by NumTracer.m inside Begin["`Private`"]; the public symbols are declared there. DiFfRG
   symbols are referenced by explicit context so they bind to DiFfRG's whether it is loaded before
   or after NumTracer. *)

(* ---- DiFfRG chatter capture ------------------------------------------------------------------
   DiFfRG Prints a line per emitted file plus a "Please run UpdateFlows[]" nudge, which is WRONG here:
   bare UpdateFlows drops the NumTracer CMake patch (use UpdateNTFlows). So capture the chatter, print
   one NumTracer line instead, and keep the raw lines behind $NumTracerVerbose.
   Internal`InheritedBlock restores Print even if DiFfRG aborts. Print's own definitions are cleared
   inside it: in a session without a front end DiFfRG defines Print[expr__], which is more specific
   than Print[args___] and would otherwise keep printing. *)

SetAttributes[ntCapturePrint, HoldFirst];

ntCapturePrint[expr_] :=
  Module[{lines = {}, res},
    res =
      Internal`InheritedBlock[
        {Print},
        Unprotect[Print];
        DownValues[Print] = {};
        Print[args___] := AppendTo[lines, StringJoin[ToString /@ {args}]];
        expr
      ];
    {res, lines}
  ];

(* Does flows/CMakeLists.txt still need an UpdateNTFlows pass for this flow? True when the file is
   missing, has lost the NumTracer patch, does not mention this flow, or DiFfRG wrote files. *)

ntCMakeStaleQ[flowDir_, name_String, wrote_] :=
  Module[{f = FileNameJoin[{flowDir, "CMakeLists.txt"}], txt},
    If[!FileExistsQ[f],
      Return[True]
    ];
    txt = Quiet @ Check[Import[f, "Text"], ""];
    !StringContainsQ[txt, "find_package(NumTracer"] || !StringContainsQ[txt, name] || wrote =!= {}
  ];

(* One NumTracer-native line in place of DiFfRG's per-file chatter. *)

ntReportDiFfRG[name_String, flowDir_, lines_List] :=
  Module[{unchanged, wrote},
    unchanged = Select[lines, StringContainsQ[#, "unchanged"]&];
    (* everything that is neither an "unchanged" note nor the UpdateFlows nudge = a file DiFfRG wrote *)
    wrote = Select[lines, !StringContainsQ[#, "unchanged"] && !StringContainsQ[#, "UpdateFlows"]&];
    ntLog["[DiFfRG] ", #]& /@ lines;(* raw chatter, verbose only *)
    Print["[NumTracer] " <> name <> ": DiFfRG scaffold — " <> ToString[Length[wrote]] <> " written, " <> ToString[Length[unchanged]] <> " unchanged"];
    If[ntCMakeStaleQ[flowDir, name, wrote],
      Print["[NumTracer] " <> name <> ": flows/CMakeLists.txt needs refreshing — run UpdateNTFlows[\"<library name>\"] after the last flow  (NOT UpdateFlows[], which would drop the NumTracer CMake patch)"]
    ];
    wrote
  ];

(* ---- kernel.hh and kernel_impl.hh ------------------------------------------------------------
   DiFfRG's scaffold declares the kernel's member functions in kernel.hh and defines them in kernel_impl.hh,
   which only the sources that evaluate the kernel include (DiFfRG`CodeTools`MakeKernel`SplitKernelHeader).
   A traced kernel that replaces a scaffold's is split the same way; any other kernel header is written
   whole. kernel_impl.hh goes last, so an emission killed in between leaves the scaffold's bodies, never
   stale traced ones; with an #error in the scaffold's "KernelBody", that flow does not compile. *)
ntExportKernel[kernelFile_String, header_String] :=
  With[{implFile = FileNameJoin[{DirectoryName[kernelFile], "kernel_impl.hh"}]},
    If[FileExistsQ[implFile] && DownValues[DiFfRG`CodeTools`MakeKernel`SplitKernelHeader] =!= {},
      With[{split = ntTimedLog["SplitKernelHeader (DiFfRG)", DiFfRG`CodeTools`MakeKernel`SplitKernelHeader[header]]},
        ntExportCpp[kernelFile, split[[1]]];
        ntExportCpp[implFile, split[[2]]]],
      ntExportCpp[kernelFile, header]]];

(* Resolve the "MatsubaraVar" option to a symbol name (or None). Automatic follows DiFfRG's own
   convention — the Matsubara frequency is the LAST integration variable, which is what MakeKernel
   reads for its "MatsubaraEven" option — so a flow declaring
   "IntegrationVariables" -> {"l1", "cos1", "phi", "f0"} needs no extra option to get the check.
   None opts out; an empty variable list yields None.
   Automatic applies only to finite-T ("_fT") integrators: a vacuum flow's last variable is an angle,
   and a kernel even in cos1 would otherwise be stamped `matsubara_even`. *)
ntMatsubaraVar[None, _, _] := None;
ntMatsubaraVar[Automatic, _, {}] := None;
ntMatsubaraVar[Automatic, integrator_, vars_List] :=
  If[!StringQ[integrator] || !StringContainsQ[integrator, "_fT"],
    None,
    With[{v = Last[vars]},
      Which[
        StringQ[v], v,
        AssociationQ[v] && KeyExistsQ[v, "Name"], v["Name"],
        True, ToString[v]]]];
ntMatsubaraVar[v_, _, _] := v;

(* the name of an "IntegrationVariables" entry *)
ntIntegrationVarName[v_] := Which[StringQ[v], v, AssociationQ[v] && KeyExistsQ[v, "Name"], v["Name"], True, ToString[v]];

(* Resolve the "PhiEvenVar" option to the integration variable that is the integrator's periodic azimuth, or None.
   Automatic: the 4th variable of Integrator_p2_4D_3ang and the 3rd of Integrator_fT_p2_4D_2ang, the integrators
   that fold their phi rule for a `phi_even` kernel; every other integrator has no such angle. *)
ntPhiEvenVar[None, _, _] := None;
ntPhiEvenVar[Automatic, integrator_, vars_List] :=
  With[{pos = Which[
        !StringQ[integrator], None,
        StringContainsQ[integrator, "Integrator_fT_p2_4D_2ang"], 3,
        StringContainsQ[integrator, "Integrator_p2_4D_3ang"], 4,
        True, None]},
    If[pos === None || Length[vars] < pos, None, ntIntegrationVarName[vars[[pos]]]]];
ntPhiEvenVar[v_, _, _] := v;

(* The innermost integration variable of an integrator that evaluates it in an inner loop for a split kernel
   (kernel_has_split, DiFfRG's QuadratureIntegrator): the 4th variable of Integrator_p2_4D_3ang, None otherwise. *)
ntInnerSplitVar[integrator_, vars_List] :=
  If[StringQ[integrator] && StringContainsQ[integrator, "Integrator_p2_4D_3ang"] && Length[vars] >= 4,
    ntIntegrationVarName[vars[[4]]],
    None];

(* ---- DiFfRG flow directory: an explicit path, or DiFfRG's session flowDir ---- *)
ntFlowDir[dir_String] :=
  dir;

ntFlowDir[Automatic] :=
  Module[{d = DiFfRG`CodeTools`Directory`flowDir},
    If[StringQ[d],
      d,
      (* fall back to DiFfRG's own default computation if the symbol is unset *)
      FileNameJoin[
        {
          If[$Notebooks,
            NotebookDirectory[],
            Directory[]
          ],
          "flows"
        }
      ]
    ]
  ];

(* ---- emission guard ------------------------------------------------------------------------
   A session killed from outside runs no cleanup, so from the start of an emission until the traced
   kernel is in place the flow holds this #error: first in kernel.hh, then in the body of DiFfRG's
   scaffold (MakeKernel's "KernelBody", in kernel_impl.hh), which would otherwise compile into a kernel
   that returns 0. *)
ntUnfinishedKernel[what_String] :=
  "#error NumTracer emission of " <> what <> " did not finish (aborted or killed); this is not a traced kernel. Re-run the emission.";

(* The start of an emission: kernel.hh becomes the #error stub, then the manifests of an earlier emission
   in `manifestDirs` are removed, so that none can pass for this one. A kill between the two leaves the stub
   next to an earlier manifest: a flow that does not build. *)
ntBeginEmission[kernelFile_String, what_String, manifestDirs_List] := (
  ntExportCpp[kernelFile, ntUnfinishedKernel[what] <> "\n"];
  Scan[
    With[{f = FileNameJoin[{#, ntManifestFile}]},
      If[FileExistsQ[f],
        DeleteFile[f]]]&,
    manifestDirs]);

(* ============================================================================================
   MakeNTKernelDiFfRG — scaffold + numeric kernel emission for one flow.
   ============================================================================================ *)

Options[MakeNTKernelDiFfRG] =
  {
    "Name" -> Automatic, (* REQUIRED flow name, e.g. "ZA" -> dir flows/ZA, class ZA_kernel *)
    "Integrator" -> Automatic, (* REQUIRED DiFfRG integrator template, e.g. "Integrator_p2_1ang" *)
(* Name of the Matsubara-frequency symbol, for a finite-T flow. NumTracer PROVES whether the kernel
   is even in it and, if so, emits DiFfRG's `matsubara_even` trait (one evaluation per mode instead
   of two). Automatic = Last["IntegrationVariables"] (see ntMatsubaraVar); None skips the check; a
   name matching no frame symbol is reported loudly. MakeKernel's own "MatsubaraEven" cannot be used:
   it sees the placeholder `body = 0.`, so it would stamp the trait on every kernel. *)
    "MatsubaraVar" -> Automatic,
(* The integrator's periodic azimuth, for the `phi_even` trait (see MakeNTKernel's "PhiEvenVar"): NumTracer PROVES
   that the integrand is even in it, and DiFfRG then evaluates half the phi nodes. Automatic = the integrator's phi
   (ntPhiEvenVar); None skips the check. *)
    "PhiEvenVar" -> Automatic,
(* Passed straight through to MakeNTKernel; see the options there. Together they decide whether the
   `matsubara_finite_extent` trait is emitted, i.e. whether DiFfRG replaces the Gaussian Matsubara rule
   with the exact sum over the modes inside the regulator's support. *)
    "DecayingRegulators" -> Automatic,
    "MatsubaraFiniteExtent" -> Automatic,
(* MakeNTKernel's "ShareInterpolatorIndex" / "HoistLoopConstLookups". Automatic: lookups are shared
   among the dressings that are DiFfRG interpolators with a split index() (see ntShareableDressings),
   and k-only lookups are hoisted when every dressing is one of the 1-D/2-D/3-D linear or spline
   interpolators; False turns a pass off, True forces it on for all dressings. *)
    "ShareInterpolatorIndex" -> Automatic,
    "HoistLoopConstLookups" -> Automatic,
(* {{D1, D2, ...}, ...}: dressings on one grid, which may share a coordinate transform (see
   ntShareGridLookups). Default: only the lookups of one dressing share it. *)
    "SharedGrids" -> {},
(* MakeNTKernel's "Hoist" / "PointArguments": also emit the kernel in hoisted form (pre()/post(), see
   kernel_has_pre in DiFfRG's integration/hoist.hh): pre() is tabulated per radial node, per (radial,
   frequency) node at finite T. Automatic = True. PointArguments names the parameters a caller passes per point
   to map_points(), e.g. the field-dependent inputs of a potential flow; pre() never reads them.
   Automatic = the AD parameters (V', V'', ...) with "MapPoints" -> True, none otherwise: map() and get()
   have no per-point arguments, and every listed parameter keeps the lines that read it out of pre().
   A per-point parameter missing from the list costs only the speedup: the integrator then sees that
   pre() reads it and uses the plain kernel. *)
    "Hoist" -> Automatic,
    "PointArguments" -> Automatic,
(* Trace tables (see MakeNTKernel's "TraceTables"): the kernel also gets has_tab, tab() and
   kernel_tab()/post_tab(), which a DiFfRG integrator with table support evaluates instead.
   Automatic tabulates where it pays and falls back to the inline kernel where a flow cannot be. *)
    "TraceTables" -> Automatic,
    "IntegrationVariables" -> Automatic, (* REQUIRED, e.g. {"l1","cos1"} *)
    "Parameters" -> Automatic, (* REQUIRED kernelParameterList; also the source of Dressings *)
    "ParameterOrder" -> Automatic, (* positional runtime ABI; Automatic follows Parameters order *)
    "Namespace" -> Automatic, (* C++ gen namespace tag; Automatic -> ToLowerCase[Name] *)
    "SymbolDefs" -> <||>, (* derived frame symbols -> closed form, forwarded to MakeNTKernel's "SymbolDefs" (fill) *)
    "AngleDefs" -> {}, (* NumTracer symbolic angle map (spAngles3/4) *)
    "Constant" -> 0., (* loop-independent flat-added term -> constant(p,k,dressings) *)
    (* DiFfRG emission constants — baked, overridable *)
    "Coordinates" -> {"LogarithmicCoordinates1D<double>"},
    "CoordinateArguments" -> {"p"},
(* Regulator for the emitted integrator class. Forwarded verbatim to DiFfRG's MakeKernel, which
   turns the pair into

     <optDef>
     using Regulator = <Regulator><<optName>>;

   inside flows/<Name>/<Name>.hh via DiFfRG`CodeTools`Regulator`getRegulator. "RegulatorOpts" is
   {optName, optDef}: leave it at {"", ""} to instantiate the regulator's own default option struct
   (`Regulator<>`), or pass e.g.

     "Regulator" -> "DiFfRG::RationalExpRegulator",
     "RegulatorOpts" -> {"REGOPTS", "struct REGOPTS { static constexpr int order = 8; ... };"}

   to bake a custom one. *)
    "Regulator" -> "DiFfRG::PolynomialExpRegulator",
    "RegulatorOpts" -> {"", ""},
    "Device" -> "GPU",
    "d" -> 4,
    "AD" -> False,
    (* The value type the kernel is evaluated and integrated in -- "double", "float", or a complex type
       of either. "float" makes the whole runtime path single precision (NumTracer's traces and kernel
       body, DiFfRG's integrator); map()/get() still write double results. *)
    "ComputeType" -> "double",
    "ctype" -> Automatic, (* deprecated spelling of "ComputeType" *)
    "Type" -> "double",
    (* Forwarded to DiFfRG's MakeKernel: also emit map_points(dest, args...), the integral at many points in one
       launch, for a model's batched evaluate_batch. *)
    "MapPoints" -> False,
    (* Forwarded to DiFfRG's MakeKernel: False for a flow that is only ever mapped. get() is a translation unit of
       its own with its own copy of every trace, so on a large flow it costs as much device compile as map(). *)
    "Get" -> True,
    "Decorator" -> Automatic, (* Automatic -> derived from Device *)
    "FlowDirectory" -> Automatic, (* Automatic -> DiFfRG`CodeTools`flowDir *)
    "GenDirectory" -> Automatic, (* Automatic -> a "gen" sibling of the flow directory *)
    (* Offline by default: emitting a flow writes the generator/probe sources and a numtrace.json
       switch set to 0, and the `numtrace` CMake target (wired in by UpdateNTFlows) compiles and runs
       them when the flows library is built — keeping the notebook out of the C++ build and giving the
       generation `make -j` parallelism across flows. "Offline" -> False (or NT_OFFLINE=0) generates
       inline. *)
    "Offline" -> True,
    (* Forwarded to MakeNTKernel, DELIBERATELY False even though DiFfRG integrators are real-valued
       (a complex verdict-0 kernel fails to compile there): True silently turns verdict 0 into
       Re[Integral[flow]], and truncating the flow equation is the user's call, not the scaffold's. *)
    "RealOutput" -> False,
    (* Forwarded to MakeNTKernel. Finite-density denominators such as l0 + I muq
       are not polynomial in the imaginary unit stand-in used by the symbolic
       real/imaginary split. Keep them factored and project with ntRe/ntIm in
       generated C++ when explicitly requested. *)
    "ComplexRuntimeProjection" -> False,
    (* Forwarded to MakeNTKernel. For real-valued consumers, keep the full
       assembled integrand complex and return its endpoint real part, avoiding
       the symbolic Pure/RePart projection and probe. *)
    "ComplexEndProjection" -> False
  };

MakeNTKernelDiFfRG::ctypedeprecated = "The option \"ctype\" is deprecated; use \"ComputeType\" -> `1` instead.";

MakeNTKernelDiFfRG::noname = "\"Name\" is required (the flow name, e.g. \"ZA\").";

MakeNTKernelDiFfRG::noparams = "\"Parameters\" is required (the DiFfRG kernelParameterList).";

MakeNTKernelDiFfRG::nointeg = "\"Integrator\" and \"IntegrationVariables\" are required.";

MakeNTKernelDiFfRG::kfirst = "\"Parameters\" must start with k: the kernel takes k first after the coordinates, the DiFfRG wrapper passes the parameters in list order, so `1` ahead of k would permute the kernel's arguments. Pass per-point kinematics after k.";

MakeNTKernelDiFfRG::mixtype = "Parameters declare more than one interpolator type `1`; emitting the dressing parameters as template parameters.";

(* ---- k-only lookup hoisting: patch the DiFfRG-generated wrappers ---------------------------
   When MakeNTKernel hoisted M loop-constant dressing lookups (passed to $ntBeforeManifest, see
   "HoistLoopConstLookups" in CodegenKernel.m), the kernel signature carries M trailing `const double&
   nthk<i>` parameters and the kernel class a static host evaluator ntHoisted(k, scalars...,
   dressings...). The integrator forwards its args... verbatim into the kernel call, so the ONLY
   remaining wiring is the wrapper TUs DiFfRG's MakeKernel scaffold already wrote:

     CT_map_*.cc:  return integrator.map(dest, coordinates, <tail>);
       ->          const auto _nth = <name>_kernel<Regulator>::ntHoisted(<tail>);
                   return integrator.map(dest, coordinates, <tail>, _nth[0], ..., _nth[M-1]);
     CT_get.cc:    integrator.get(dest, <coordinates...>, <tail>);   (same treatment)
     CT_map_points.cc: integrator.map_points(dest, <args>);
       ->          the hoisted values once, or per point if any argument is per point (a PointArg), appended
                   as further PointArgs.

   <tail> is exactly (k, scalars..., dressings...) — ntHoisted's parameter list by construction. The
   coordinates are the flow's "CoordinateArguments" (none, `p`, `p0, p`, ...), so the get form is
   anchored on `k`. A wrapper left unpatched would only fail when the MODEL compiles, inside a DiFfRG
   integrator header ("too few arguments"), so an unrecognised wrapper aborts here instead.
   `Regulator` is the public alias the scaffold puts in the integrator class; the wrapper body
   resolves <name>_kernel through the class's enclosing namespace (DiFfRG). The patch is
   idempotent by the ntHoisted guard (a re-run of the scaffold rewrites the files fresh anyway). *)

ntPatchHoistWrappers::unpatched = "k-only hoist: the wrapper(s) `1` hold no integrator call of the form `integrator.map(dest, coordinates, k, ...)` / `integrator.get(dest, <coordinates...>, k, ...)`, so they cannot pass the `2` hoisted lookup(s) the kernel now expects. The model would fail to compile inside the DiFfRG integrator. Rerun with \"HoistLoopConstLookups\" -> False, or adapt the patterns in ntPatchHoistWrappers.";

ntPatchHoistWrappers[kernelDir_String, name_String, m_Integer] :=
  Module[{kcls = name <> "_kernel<Regulator>", idxs, files, txt, patched, nPatched = 0, unpatched = {}, hdr, hdrTxt, hdrPatched},
    idxs = StringRiffle[("_nth[" <> ToString[#] <> "]")& /@ Range[0, m - 1], ", "];
(* Make the <name>.hh tuple forwarders take the dressings by reference (`const auto&...t`), so
   ntHoisted gets no interpolator copies. A pure cost fix (DiFfRG interpolators are shallow-copyable);
   a no-op on scaffolds that already emit the reference form. *)
    hdr = FileNameJoin[{kernelDir, name <> ".hh"}];
    If[FileExistsQ[hdr],
      hdrTxt = Import[hdr, "Text"];
      hdrPatched = StringReplace[hdrTxt, "(const auto...t)" -> "(const auto&...t)"];
      Which[
        StringContainsQ[hdrTxt, "(const auto&...t)"],
          Null,(* already by-reference *)
        hdrPatched =!= hdrTxt,
          ntWriteAtomic[hdr, Export[#, hdrPatched, "Text"]&],
        True,
          Print["[NumTracer] ", name, ": note — tuple-forwarder pattern not found in ",
            hdr, "; the hoisted-lookup host evaluation may receive interpolator copies (a cost, ",
            "not an error)."]]];
    files = FileNames[{"CT_map_*.cc", "CT_get.cc"}, FileNameJoin[{kernelDir, "src"}]];
    (* CT_map_*.cc also matches CT_map_points.cc, which gets its own pattern below. *)
    Do[
      txt = Import[f, "Text"];
      If[StringContainsQ[txt, "ntHoisted"], Continue[]];
      patched = StringReplace[txt, {
        RegularExpression["(integrator\\w*)\\.map_points\\(dest,\\s*(.*?)\\);"] :>
          ntHoistMapPoints["$1", "$2", kcls, m],
        RegularExpression["return (integrator\\w*)\\.map\\(dest, coordinates,\\s*(.*?)\\);"] :>
          "const auto _nth = " <> kcls <> "::ntHoisted($2);\n  return $1.map(dest, coordinates, $2, " <> idxs <> ");",
        (* $2 = the coordinates, each with its leading whitespace (the scaffold puts two spaces
           before k); re-emitted single-spaced, so `get(dest, p, k, ...)` is spelled as before *)
        RegularExpression["(integrator\\w*)\\.get\\(dest,((?:\\s*\\w+,)*?)\\s*k,\\s*(.*?)\\);"] :>
          "const auto _nth = " <> kcls <> "::ntHoisted(k, $3);\n  $1.get(dest,$2 k, $3, " <> idxs <> ");"}];
      If[patched =!= txt,
        ntWriteAtomic[f, Export[#, patched, "Text"]&];
        nPatched++,
        AppendTo[unpatched, FileNameTake[f]]],
      {f, files}];
    If[unpatched =!= {},
      Message[ntPatchHoistWrappers::unpatched, StringRiffle[unpatched, ", "], m];
      Abort[]];
    Print["[NumTracer] ", name, ": k-only hoist — ", m, " lookup(s) hoisted; ", nPatched,
      " wrapper TU(s) patched to pass host-evaluated values."]];

(* The body of a patched map_points wrapper: ntHoisted evaluated once if all of its arguments are shared, otherwise at
   every point (each argument is a DiFfRG::PointArg, whose [i] is the shared value or that of point i), its m values
   then passed on as m further arguments. *)
ntHoistMapPoints[integrator_String, argString_String, kcls_String, m_Integer] :=
  Module[{args = StringTrim /@ StringSplit[argString, ","], tail, at, perPoint, cols, pass},
    (* ntHoisted takes (k, scalars..., dressings...): drop the coordinate arguments in front of k, as for get. *)
    tail = Drop[args, First[FirstPosition[args, "k", {1}]] - 1];
    at[i_] := StringRiffle[(# <> "[" <> i <> "]")& /@ tail, ", "];
    perPoint = StringRiffle[(# <> ".per_point()")& /@ tail, " || "];
    cols = StringJoin[Table["  std::vector<double> _nth" <> ToString[j] <> "(_m);\n", {j, 0, m - 1}]];
    pass = StringRiffle[Table["_m == 1 ? DiFfRG::PointArg<double>(_nth" <> ToString[j] <> "[0]) : DiFfRG::PointArg<double>(_nth" <> ToString[j] <> ")", {j, 0, m - 1}], ", "];
    "const size_t _m = (" <> perPoint <> ") ? dest.size() : 1;\n" <> cols <>
    "  for (size_t _i = 0; _i < _m; ++_i) {\n    const auto _nth = " <> kcls <> "::ntHoisted(" <> at["_i"] <> ");\n" <>
    StringJoin[Table["    _nth" <> ToString[j] <> "[_i] = _nth[" <> ToString[j] <> "];\n", {j, 0, m - 1}]] <>
    "  }\n  " <> integrator <> ".map_points(dest, " <> StringRiffle[args, ", "] <> ", " <> pass <> ");"
  ];

(* A plain real scalar parameter (k, T, etaQ, ...), as opposed to a dressing's interpolator type. *)
ntScalarTypeQ[t_] := MemberQ[{"double", "float"}, t];

(* A DiFfRG interpolator type with the split index()/at() interface that lookup sharing needs. *)
ntShareableInterpTypeQ[t_] :=
  StringQ[t] &&
    StringMatchQ[t,
      ("SplineInterpolator1D" | "SplineInterpolator1DStack" | "LinearInterpolator1D" | "LinearInterpolator2D" |
        "LinearInterpolator3D" | "PeriodicCubicInterpolator3D") ~~ "<" ~~ ___];

(* The AD-flagged scalar parameters; k and p are never among them. *)
ntADParamNames[params_] :=
  Cases[params,
    a_?AssociationQ /; ntScalarTypeQ[a["Type"]] && TrueQ[a["AD"]] && !MemberQ[{"k", "p"}, ntParamName[a["Name"]]] :> a["Name"]];

(* "PointArguments" -> Automatic: the AD parameters for a kernel with map_points(), none otherwise. *)
ntPointArguments[Automatic, mapPoints_, params_] := If[TrueQ[mapPoints], ntADParamNames[params], {}];
ntPointArguments[names_, _, _] := names;

(* The dressings that share lookups under "ShareInterpolatorIndex" -> Automatic: those of a shareable type. *)
ntShareableDressings[params_List] :=
  Cases[params, a_?AssociationQ /; !ntScalarTypeQ[a["Type"]] && ntShareableInterpTypeQ[a["Type"]] :> a["Name"]];

(* The dressings whose lookups may share coordinate transforms (ntShareAxisIndices), by interpolator dimension; only types
   with index()/at() (1-D) or index_axis()/at() (2-D, 3-D). Double kernels only: in float kernels the shared indices
   made the YM ZA3 kernel 25-50% slower (2026-11-14). *)
ntIndexShareKinds[params_List, computeType_] := None /; computeType =!= "double";
ntIndexShareKinds[params_List, computeType_] :=
  With[{named = Function[rx, Cases[params, a_?AssociationQ /; StringQ[a["Type"]] && StringMatchQ[a["Type"], rx ~~ "<" ~~ ___] :>
      a["Name"]]]},
    <|"1D" -> named["SplineInterpolator1D" | "LinearInterpolator1D"], "2D" -> named["LinearInterpolator2D"],
      "3D" -> named["LinearInterpolator3D" | "PeriodicCubicInterpolator3D"]|>];

(* "SharedGrids" for DiFfRG's MakeKernel/MakeKernelGroup, which emit the run-time grid check. Passed only when
   set, so that a DiFfRG without the option keeps working. *)
ntSharedGridsOpt[groups_] := If[groups === {}, {}, {"SharedGrids" -> groups}];

(* "Get" for DiFfRG's MakeKernel/MakeKernelGroup, passed only when False for the same reason. *)
ntGetOpt[get_] := If[TrueQ[get], {}, {"Get" -> False}];

(* Positional second argument: the constant, mirroring DiFfRG's MakeKernel[kernelExpr, constExpr, ...].
   `constExpr` is a plain expression in p/k and the dressing names (e.g. ZA[p]), NOT an NTKernel.
   If it is also given as "Constant", the positional argument wins (it is spliced ahead of opts). *)

MakeNTKernelDiFfRG[ntk_NTKernel, constExpr_ /; Head[constExpr] =!= Rule && Head[constExpr] =!= NTKernel, opts : OptionsPattern[]] :=
  MakeNTKernelDiFfRG[ntk, "Constant" -> constExpr, opts];

MakeNTKernelDiFfRG[ntk_NTKernel, opts : OptionsPattern[]] :=
  Module[{computeType, name, nsTag, params, parameterOrder, dress, dressTys, hoistableQ, shareIdxOpt, hoistOpt, diffrgOpts, ntOpts, scalarParams, adParams, device, decor, body, flowDir, genDir, kernelDir, genFile, kernelFile, tracesFile},
    computeType = OptionValue["ComputeType"];
    If[OptionValue["ctype"] =!= Automatic,
      Message[MakeNTKernelDiFfRG::ctypedeprecated, ToString[OptionValue["ctype"], InputForm]];
      computeType = OptionValue["ctype"]];
    name = OptionValue["Name"];
    If[name === Automatic,
      Message[MakeNTKernelDiFfRG::noname];
      Abort[]
    ];
    params = OptionValue["Parameters"];
    If[params === Automatic,
      Message[MakeNTKernelDiFfRG::noparams];
      Abort[]
    ];
    parameterOrder = OptionValue["ParameterOrder"] /. Automatic :> Cases[params, a_?AssociationQ :> a];
    (* The kernel takes k right after the coordinates (ntKernelSignature: the frame arguments, k among them, come
       before the runtime parameters), while DiFfRG's wrappers pass the coordinates and then the parameters in this
       list's order. A parameter ahead of k would silently permute the kernel's arguments. *)
    If[Length[parameterOrder] > 0 && MemberQ[parameterOrder, a_ /; a["Name"] === "k"] && parameterOrder[[1]]["Name"] =!= "k",
      Message[MakeNTKernelDiFfRG::kfirst, parameterOrder[[1]]["Name"]];
      Abort[]
    ];
    If[OptionValue["Integrator"] === Automatic || OptionValue["IntegrationVariables"] === Automatic,
      Message[MakeNTKernelDiFfRG::nointeg];
      Abort[]
    ];
    nsTag = OptionValue["Namespace"] /. Automatic :> ToLowerCase[name];
    device = OptionValue["Device"];
    (* Kokkos, not raw CUDA: DiFfRG links Kokkos unconditionally and decorates its own kernels this
       way, so the emitted code works on every backend it supports rather than only nvcc. NumTracer's
       ntKokkosDecor normalises any raw __host__ __device__ spelling to the Kokkos macros regardless. *)
    decor =
      OptionValue["Decorator"] /.
        Automatic :>
          If[device === "GPU",
            "static KOKKOS_INLINE_FUNCTION",
            "static inline"
          ];
    body = 0.; (* placeholder scaffold body — NumTracer overwrites kernel.hh below *)
    (* auto-derive the dressing names + their common interpolator type from the non-scalar params *)
    dress = Cases[params, a_?AssociationQ /; !ntScalarTypeQ[a["Type"]] :> a["Name"]];
    dressTys = DeleteDuplicates[Cases[params, a_?AssociationQ /; !ntScalarTypeQ[a["Type"]] :> a["Type"]]];
(* Lookup sharing (NumTracer's "ShareInterpolatorIndex", see ntShareGridLookups): each coordinate
   transform (an fp64 log1p, the bulk of a lookup's cost) and each lookup computed once, among the
   dressings of a type with DiFfRG's split index()/at(); the others keep their plain lookups. *)
(* k-only hoisting evaluates the lookups on the host; it is on only if every dressing is one of these types *)
    hoistableQ =
      dressTys =!= {} &&
        AllTrue[dressTys,
          StringQ[#] &&
            StringMatchQ[#,
              ("SplineInterpolator1D" | "SplineInterpolator1DStack" | "LinearInterpolator1D" |
                "LinearInterpolator2D" | "LinearInterpolator3D") ~~ "<" ~~ ___] &];
    shareIdxOpt = Replace[OptionValue["ShareInterpolatorIndex"], Automatic :> ntShareableDressings[params]];
    hoistOpt = Replace[OptionValue["HoistLoopConstLookups"], Automatic -> hoistableQ];
(* scalar "double" params (etaPiL, d1V, rhoL, ...) beyond k/p: these are forwarded by DiFfRG's
   integrator between k and the interpolators, so NumTracer must declare them in the kernel /
   constant signature (k and p are already supplied through the NumTrace Args). *)
    scalarParams =
      Cases[
        params,
        a_?AssociationQ /;
            ntScalarTypeQ[a["Type"]] && !MemberQ[{"k", "p"}, ntParamName[a["Name"]]] :> a["Name"]
      ];
(* AD-flagged scalar params (e.g. d1V, d2V for the FE-potential flows): the DiFfRG integrator has an
   autodiff twin (integrator_AD) that forwards these as autodiff::real, so the kernel must declare them
   generically (template parameters), not `const double&`. Thread their names to MakeNTKernel so it types them auto. *)
    adParams = ntADParamNames[params];
    (* resolve paths *)
    flowDir = ntFlowDir[OptionValue["FlowDirectory"]];
    (* create flows/ up front so the DiFfRG scaffold and the kernel/manifest writes have a target *)
    If[!DirectoryQ[flowDir],
      CreateDirectory[flowDir, CreateIntermediateDirectories -> True]
    ];
    (* gen/ as a sibling of flows/, by string surgery: ParentDirectory returns UNEVALUATED for a
       non-existent dir. FileNameDrop tolerates a trailing slash and preserves the filesystem root. *)
    genDir = OptionValue["GenDirectory"] /. Automatic :> FileNameJoin[{FileNameDrop[flowDir, -1], "gen"}];
    If[!DirectoryQ[genDir],
      CreateDirectory[genDir, CreateIntermediateDirectories -> True]
    ];
    kernelDir = FileNameJoin[{flowDir, name}];
    If[!DirectoryQ[kernelDir],
      CreateDirectory[kernelDir, CreateIntermediateDirectories -> True]
    ];
    genFile = FileNameJoin[{genDir, "gen_" <> nsTag <> "_num.cpp"}];
    kernelFile = FileNameJoin[{kernelDir, "kernel.hh"}];
    tracesFile = FileNameJoin[{kernelDir, "kernels.hh"}];
    ntBeginEmission[kernelFile, "flow \"" <> name <> "\"", {kernelDir}];
(* (1) DiFfRG scaffold: lays down flows/<name>/ incl. the integrator TUs + a placeholder kernel whose body
   (kernel_impl.hh) carries the #error of ntUnfinishedKernel. Its per-file Prints are captured and replaced by one
   NumTracer line (see ntReportDiFfRG).

   flowDir is BLOCKED across the call: MakeKernel has no output-directory option and writes to
   DiFfRG`CodeTools`Directory`flowDir, so otherwise "FlowDirectory" would redirect only step (2)
   while the `body = 0.` placeholder overwrote the same-named flow in the session's flow tree. *)
    diffrgOpts = {
      "Name" -> name,
      "KernelBody" -> ntUnfinishedKernel["flow \"" <> name <> "\""],
      "Integrator" -> OptionValue["Integrator"],
      "d" -> OptionValue["d"],
      "AD" -> OptionValue["AD"],
      "ComputeType" -> computeType,
      "Device" -> device,
      "Type" -> OptionValue["Type"],
      "Parameters" -> params,
      "IntegrationVariables" -> OptionValue["IntegrationVariables"],
      "Coordinates" -> OptionValue["Coordinates"],
      "CoordinateArguments" -> OptionValue["CoordinateArguments"],
      "Regulator" -> OptionValue["Regulator"],
      "RegulatorOpts" -> OptionValue["RegulatorOpts"],
      "MapPoints" -> OptionValue["MapPoints"],
      Sequence @@ ntGetOpt[OptionValue["Get"]],
      Sequence @@ ntSharedGridsOpt[OptionValue["SharedGrids"]]};
    Internal`InheritedBlock[{DiFfRG`CodeTools`Directory`flowDir},
      DiFfRG`CodeTools`Directory`flowDir = flowDir;
      ntReportDiFfRG[name, flowDir, Last @ ntCapturePrint[DiFfRG`CodeTools`MakeKernel`MakeKernel[body, Sequence @@ diffrgOpts]]]];
(* (2) NumTracer overwrites kernel.hh + writes kernels.hh with the real, numerically-traced kernel, and
   (3) wires the hoisted k-only lookups through the scaffold's wrapper TUs (ntPatchHoistWrappers, run
   before the manifest through $ntBeforeManifest; a no-op when none are hoisted).

   An abort inside the session is caught and writes the #error kernel.hh again: it may come after the
   traced kernel.hh was written (e.g. from the wrapper patch). The manifest is written last. *)
    ntOpts = {
      "ComputeType" -> computeType,
      "Name" -> name <> "_kernel",
      "Namespace" -> nsTag,
      "AngleDefs" -> OptionValue["AngleDefs"],
      "SymbolDefs" -> OptionValue["SymbolDefs"],
      "Decorator" -> decor,
      "DeviceTarget" -> (device === "GPU"),
      "Dressings" -> dress,
      "ShareInterpolatorIndex" -> shareIdxOpt,
      "SharedGrids" -> OptionValue["SharedGrids"],
      "HoistLoopConstLookups" -> hoistOpt,
      "Hoist" -> (OptionValue["Hoist"] /. Automatic -> True),
      "TraceTables" -> OptionValue["TraceTables"],
      "PointArguments" -> ntPointArguments[OptionValue["PointArguments"], OptionValue["MapPoints"], params],
      "RealOutput" -> OptionValue["RealOutput"],
      "ComplexRuntimeProjection" -> OptionValue["ComplexRuntimeProjection"],
      "ComplexEndProjection" -> OptionValue["ComplexEndProjection"],
      "ScalarParams" -> scalarParams,
      "ADParams" -> adParams,
      "ParameterOrder" -> parameterOrder,
      "Constant" -> OptionValue["Constant"],
      "Offline" -> OptionValue["Offline"],
      "CoordinateArgs" -> OptionValue["CoordinateArguments"],
      "MatsubaraVar" -> ntMatsubaraVar[OptionValue["MatsubaraVar"], OptionValue["Integrator"], OptionValue["IntegrationVariables"]],
      "PhiEvenVar" -> ntPhiEvenVar[OptionValue["PhiEvenVar"], OptionValue["Integrator"], OptionValue["IntegrationVariables"]],
      "InnerSplitVar" -> ntInnerSplitVar[OptionValue["Integrator"], OptionValue["IntegrationVariables"]],
      "IndexShareKinds" -> ntIndexShareKinds[params, computeType],
      "DecayingRegulators" -> OptionValue["DecayingRegulators"],
      "MatsubaraFiniteExtent" -> OptionValue["MatsubaraFiniteExtent"],
      "RuntimeInclude" -> None,
      "ExtraIncludes" -> {"DiFfRG/physics/interpolation.hh", "DiFfRG/physics/physics.hh"},
      "KernelNamespace" -> "DiFfRG",
      "SupportNamespace" -> "DiFfRG",
      "RegulatorTemplate" -> True,
      "RegulatorAlias" -> True};
    If[!TrueQ @ CheckAbort[
         Block[{$ntBeforeManifest = Function[m, If[m > 0, ntPatchHoistWrappers[kernelDir, name, m]]]},
           ntMakeNTKernel[ntk, genFile, kernelFile, tracesFile, Sequence @@ ntOpts]];
         True,
         False],
      ntExportCpp[kernelFile, ntUnfinishedKernel["flow \"" <> name <> "\""] <> "\n"];
      Print["[NumTracer] ", name, ": generation ABORTED — ", kernelFile, " poisoned with #error."];
      Abort[]];
    kernelFile
  ];

(* ============================================================================================
   MakeNTKernelGroupDiFfRG — several projections of one loop as one flow; see CodegenGroup.m.
   ============================================================================================ *)

Options[MakeNTKernelGroupDiFfRG] =
  Join[
    DeleteCases[Options[MakeNTKernelDiFfRG], ("Constant" | "Namespace" | "HoistLoopConstLookups" | "ParameterOrder" | "ctype") -> _],
    {"Outputs" -> Automatic, "Constants" -> Automatic, "Namespaces" -> Automatic}];

MakeNTKernelGroupDiFfRG::outputs = "A kernel group needs at least two NTKernels and \"Outputs\" as a list of as many distinct name strings (`1` kernels given).";

MakeNTKernelGroupDiFfRG::perout = "\"`1`\" must be a list with one entry per output (`2` outputs)`3`.";

MakeNTKernelGroupDiFfRG[ntks : {__NTKernel}, opts : OptionsPattern[]] :=
  Module[{name, outputs, n, consts, namespaces, computeType, params, flowDir, groupDir, genDir, dressParams, shareDress,
          memberOpts, fronts, multiReturn, kernelFile, realT},
    name = OptionValue["Name"];
    If[name === Automatic, Message[MakeNTKernelDiFfRG::noname]; Abort[]];
    params = OptionValue["Parameters"];
    If[params === Automatic, Message[MakeNTKernelDiFfRG::noparams]; Abort[]];
    If[OptionValue["Integrator"] === Automatic || OptionValue["IntegrationVariables"] === Automatic,
      Message[MakeNTKernelDiFfRG::nointeg]; Abort[]];
    n = Length[ntks];
    outputs = OptionValue["Outputs"];
    If[n < 2 || !ListQ[outputs] || Length[outputs] =!= n || !AllTrue[outputs, StringQ] || !DuplicateFreeQ[outputs],
      Message[MakeNTKernelGroupDiFfRG::outputs, n]; Abort[]];
    consts = Replace[OptionValue["Constants"], Automatic -> ConstantArray[0., n]];
    If[!ListQ[consts] || Length[consts] =!= n, Message[MakeNTKernelGroupDiFfRG::perout, "Constants", n, ""]; Abort[]];
    namespaces = Replace[OptionValue["Namespaces"], Automatic -> Map[ToLowerCase[# <> "_" <> name]&, outputs]];
    If[!ListQ[namespaces] || Length[namespaces] =!= n || !AllTrue[namespaces, StringQ] || !DuplicateFreeQ[namespaces],
      Message[MakeNTKernelGroupDiFfRG::perout, "Namespaces", n, ", distinct strings"]; Abort[]];
    computeType = OptionValue["ComputeType"];
    realT = ntRealTypeOf[computeType];
    flowDir = ntFlowDir[OptionValue["FlowDirectory"]];
    groupDir = FileNameJoin[{flowDir, name}];
    genDir = OptionValue["GenDirectory"] /. Automatic :> FileNameJoin[{FileNameDrop[flowDir, -1], "gen"}];
    Scan[If[!DirectoryQ[#], CreateDirectory[#, CreateIntermediateDirectories -> True]]&, {flowDir, groupDir, genDir}];

    kernelFile = FileNameJoin[{groupDir, "kernel.hh"}];
    ntBeginEmission[kernelFile, "kernel group \"" <> name <> "\"", Map[FileNameJoin[{groupDir, #}]&, outputs]];
    (* (1) the DiFfRG scaffold: the integrator class, map()/get() wrappers and a placeholder kernel whose body
       (kernel_impl.hh) carries the #error of ntUnfinishedKernel *)
    Internal`InheritedBlock[{DiFfRG`CodeTools`Directory`flowDir},
      DiFfRG`CodeTools`Directory`flowDir = flowDir;
      ntReportDiFfRG[name, flowDir, Last @ ntCapturePrint[
        DiFfRG`CodeTools`MakeKernel`MakeKernelGroup[Map[{0., 0., #}&, outputs],
          "Name" -> name, "KernelBody" -> ntUnfinishedKernel["kernel group \"" <> name <> "\""],
          "Integrator" -> OptionValue["Integrator"], "d" -> OptionValue["d"], "AD" -> OptionValue["AD"],
          "ComputeType" -> computeType, "Device" -> OptionValue["Device"], "Type" -> OptionValue["Type"],
          "Parameters" -> params, "IntegrationVariables" -> OptionValue["IntegrationVariables"],
          "Coordinates" -> OptionValue["Coordinates"], "CoordinateArguments" -> OptionValue["CoordinateArguments"],
          "Regulator" -> OptionValue["Regulator"], "RegulatorOpts" -> OptionValue["RegulatorOpts"],
          "MapPoints" -> OptionValue["MapPoints"], Sequence @@ ntGetOpt[OptionValue["Get"]],
          Sequence @@ ntSharedGridsOpt[OptionValue["SharedGrids"]]]]]];

    (* (2) every member as an ordinary flow under flows/<name>/<output>/: traces, generator, probe and manifest.
       Lookups are shared, and k-only lookups never hoisted, at the group level. *)
    dressParams = Cases[params, a_?AssociationQ /; !ntScalarTypeQ[a["Type"]] :> a];
    shareDress =
      Replace[OptionValue["ShareInterpolatorIndex"], {
        Automatic :> ntShareableDressings[params], True :> dressParams[[All, "Name"]], False -> {}}];
    memberOpts = Function[j, {
      "ComputeType" -> computeType, "Name" -> name <> "_" <> outputs[[j]] <> "_kernel", "Namespace" -> namespaces[[j]],
      "AngleDefs" -> OptionValue["AngleDefs"], "SymbolDefs" -> OptionValue["SymbolDefs"],
      "Decorator" -> (OptionValue["Decorator"] /. Automatic :> If[OptionValue["Device"] === "GPU", "static KOKKOS_INLINE_FUNCTION", "static inline"]),
      "DeviceTarget" -> (OptionValue["Device"] === "GPU"), "Dressings" -> dressParams[[All, "Name"]],
      "ShareInterpolatorIndex" -> False, "HoistLoopConstLookups" -> False,
      "Hoist" -> (OptionValue["Hoist"] /. Automatic -> True),
      "TraceTables" -> OptionValue["TraceTables"],
      "PointArguments" -> ntPointArguments[OptionValue["PointArguments"], OptionValue["MapPoints"], params],
      "RealOutput" -> OptionValue["RealOutput"], "ComplexRuntimeProjection" -> OptionValue["ComplexRuntimeProjection"],
      "ComplexEndProjection" -> OptionValue["ComplexEndProjection"],
      "ScalarParams" -> Cases[params, a_?AssociationQ /; ntScalarTypeQ[a["Type"]] && !MemberQ[{"k", "p"}, ntParamName[a["Name"]]] :> a["Name"]],
      "ADParams" -> {}, "ParameterOrder" -> Cases[params, a_?AssociationQ :> a], "Constant" -> 0.,
      "Offline" -> OptionValue["Offline"], "CoordinateArgs" -> OptionValue["CoordinateArguments"],
      "MatsubaraVar" -> ntMatsubaraVar[OptionValue["MatsubaraVar"], OptionValue["Integrator"], OptionValue["IntegrationVariables"]],
      "PhiEvenVar" -> ntPhiEvenVar[OptionValue["PhiEvenVar"], OptionValue["Integrator"], OptionValue["IntegrationVariables"]],
      "InnerSplitVar" -> ntInnerSplitVar[OptionValue["Integrator"], OptionValue["IntegrationVariables"]],
      "IndexShareKinds" -> ntIndexShareKinds[params, computeType], "SharedGrids" -> OptionValue["SharedGrids"],
      "DecayingRegulators" -> OptionValue["DecayingRegulators"], "MatsubaraFiniteExtent" -> OptionValue["MatsubaraFiniteExtent"],
      "RuntimeInclude" -> None, "ExtraIncludes" -> {"DiFfRG/physics/interpolation.hh", "DiFfRG/physics/physics.hh"},
      "KernelNamespace" -> "DiFfRG", "SupportNamespace" -> "DiFfRG", "RegulatorTemplate" -> True, "RegulatorAlias" -> True}];
    If[!TrueQ @ CheckAbort[
        fronts = Table[
          With[{dir = FileNameJoin[{groupDir, outputs[[j]]}]},
            If[!DirectoryQ[dir], CreateDirectory[dir]];
            ntMakeNTKernel[ntks[[j]], FileNameJoin[{genDir, "gen_" <> namespaces[[j]] <> "_num.cpp"}],
              FileNameJoin[{dir, "kernel.hh"}], FileNameJoin[{dir, "kernels.hh"}], Sequence @@ memberOpts[j]]["Front"]],
          {j, n}];
        (* (3) the group kernel *)
        multiReturn = "DiFfRG::MultiValue<" <> computeType <> ", " <> ToString[n] <> ">";
        Block[{$ntRealT = realT, FunKit`Private`$codePrecision = If[realT === "float", "single", FunKit`Private`$codePrecision]},
          ntGroupKernel[fronts, name <> "_kernel", consts, multiReturn, shareDress, OptionValue["SharedGrids"],
            groupDir, kernelFile]];
        True,
        False],
      ntExportCpp[kernelFile, ntUnfinishedKernel["kernel group \"" <> name <> "\""] <> "\n"];
      Print["[NumTracer] ", name, ": generation ABORTED — ", kernelFile, " poisoned with #error."];
      Abort[]];
    kernelFile
  ];

(* ============================================================================================
   NTFlowGate — per-flow selection, so one derivation file can be sliced across processes.

   The Wolfram layer is serial, so the wall-clock lever for a big derivation file is to run it several
   times over disjoint flow subsets. Aggregation is filesystem-based (UpdateFlows rebuilds
   flows/CMakeLists.txt from the flow directory), so a single UpdateNTFlows afterwards sees them all.
   The gate must wrap the WHOLE flow, FunKit derivative and NumTrace included (the front end is a
   large share of a flow's cost), hence HoldRest.
   ============================================================================================ *)

(* The selection, re-read on every call (delayed: an immediate `=` would latch at Get[] time and
   ignore a later SetEnvironment). All = no selection = emit everything.
   With, not Module, so the gate does not bump $ModuleNumber (which would rename every later Module
   local relative to an ungated run). *)
$ntFlowSelection :=
  With[{s = Environment["NT_FLOWS"]},
    If[! StringQ[s] || StringTrim[s] === "",
      All,
      DeleteCases[StringTrim /@ StringSplit[s, ","], ""]]];

(* Names actually seen by a gate this run — the other half of the typo check. A selection entry that
   matches no gate produces no output and no error, which is indistinguishable from a run that had
   nothing to do; NTFlowSelectionReport turns that into a message. *)
$ntFlowGateSeen = {};

NTFlowSelectedQ[name_String] :=
  With[{sel = $ntFlowSelection},
    sel === All || MemberQ[sel, name]];

(* Is this run a SLICE (a selection is in force) rather than the whole file? A derivation file uses
   it to decide whether to run the final UpdateNTFlows itself: a slice must not, because the flows
   its siblings are still writing are not on disk yet, and CMakeLists.txt is built from what IS. *)
NTFlowSliceQ[] := $ntFlowSelection =!= All;

SetAttributes[NTFlowGate, HoldRest];

NTFlowGate[name_String, body_] := NTFlowGate[{name}, body];

(* List form, for a block whose FRONT END is shared by several flows (etaPiL/zPiL take one FunKit
   derivative and emit two kernels from it). Gate the block on the whole set and each emit on its own
   name: selecting one of the pair then pays the shared derivative once and emits only what was asked
   for, instead of forcing an all-or-nothing split of a block that is deliberately fused. *)
NTFlowGate[names : {__String}, body_] :=
  ($ntFlowGateSeen = Union[$ntFlowGateSeen, names];
   If[AnyTrue[names, NTFlowSelectedQ],
     body,
     Print["[NumTracer] " <> StringRiffle[names, "/"] <> ": skipped (NT_FLOWS)"];
     Null]);

NTFlowSelectionReport::unmatched = "NT_FLOWS asked for `1`, which no NTFlowGate in this run matched — check the spelling against the gate names in the derivation file. Nothing was emitted for it.";

NTFlowSelectionReport[] :=
  With[{sel = $ntFlowSelection},
    If[sel === All,
      {},
      With[{missing = Complement[sel, $ntFlowGateSeen]},
        If[missing =!= {}, Message[NTFlowSelectionReport::unmatched, missing]];
        missing]]];

(* ============================================================================================
   UpdateNTFlows — DiFfRG UpdateFlows + idempotent NumTracer CMake patch (atomic).
   ============================================================================================ *)

Options[UpdateNTFlows] = {"FlowDirectory" -> Automatic, "NumTracerHints" -> "~/.local/share/NumTracer"};

UpdateNTFlows::nocmake = "Expected the flows CMakeLists at `1` (generate a flow first).";

UpdateNTFlows::patchfail = "Patched `1` but it does not reference NumTracer / numtracer_add_numtrace — the DiFfRG CMake template changed; the find_package / link / numtrace strings in DiFfRG_compat.m need updating.";

UpdateNTFlows[name_String, opts : OptionsPattern[]] :=
  Module[{flowDir, f, txt},
    flowDir = ntFlowDir[OptionValue["FlowDirectory"]];
(* (1) DiFfRG aggregation — regenerates flows/CMakeLists.txt from its template (wipes any prior patch).
   Chatter captured; step (4) prints the NumTracer-native summary once the patch is back on. UpdateFlows has
   no output-directory option and writes to DiFfRG`CodeTools`Directory`flowDir, so that is blocked to flowDir
   as in MakeNTKernelDiFfRG; otherwise "FlowDirectory" would aggregate the session's flow tree instead. *)
    With[{chatter = Last @ ntCapturePrint[Internal`InheritedBlock[{DiFfRG`CodeTools`Directory`flowDir},
        DiFfRG`CodeTools`Directory`flowDir = flowDir;
        DiFfRG`CodeTools`UpdateFlows[name]]]},
      ntLog["[DiFfRG] ", #]& /@ chatter];
    f = FileNameJoin[{flowDir, "CMakeLists.txt"}];
    If[!FileExistsQ[f],
      Message[UpdateNTFlows::nocmake, f];
      Abort[]
    ];
    txt = Import[f, "Text"];
    (* (2) idempotent patch: find_package(NumTracer) + link NumTracer::* *)
    If[!StringContainsQ[txt, "find_package(NumTracer"],
      txt = StringReplace[txt, "add_library(" <> name <> " STATIC ${" <> name <> "_SOURCES})" -> "find_package(NumTracer REQUIRED HINTS " <> OptionValue["NumTracerHints"] <> ")\n\n" <> "add_library(" <> name <> " STATIC ${" <> name <> "_SOURCES})"];
      txt = StringReplace[txt, "target_link_libraries(" <> name <> " DiFfRG::DiFfRG " <> name <> "_nowarn)" -> "target_link_libraries(" <> name <> " DiFfRG::DiFfRG " <> name <> "_nowarn NumTracer::NumTracer)"]
    ];
    (* (2b) the `numtrace` target: reads every flows/<Name>/numtrace.json, builds and runs the
       generator (and probe) of each flow whose switch is still 0, and makes the flows library depend
       on the lot. A no-op once every switch is 1. numtracer_add_numtrace comes from
       NumTracerNumtrace.cmake, pulled in by the find_package(NumTracer) added above. *)
    If[!StringContainsQ[txt, "numtracer_add_numtrace"],
      txt = StringReplace[txt, "target_link_libraries(" <> name <> " DiFfRG::DiFfRG " <> name <> "_nowarn NumTracer::NumTracer)" -> "target_link_libraries(" <> name <> " DiFfRG::DiFfRG " <> name <> "_nowarn NumTracer::NumTracer)\n\n" <> "numtracer_add_numtrace(" <> name <> " ${CMAKE_CURRENT_SOURCE_DIR})"]
    ];
    Export[f, txt, "Text"];
    (* (3) loud failure on template drift — StringReplace no-ops silently on a mismatch *)
    If[!StringContainsQ[txt, "NumTracer::NumTracer"] || !StringContainsQ[txt, "numtracer_add_numtrace"],
      Message[UpdateNTFlows::patchfail, f];
      Abort[]
    ];
    (* (4) NumTracer-native confirmation, in place of DiFfRG's captured chatter *)
    Print[
      "[NumTracer] " <> name <> ": flows/CMakeLists.txt regenerated + NumTracer patch applied " <> "(find_package + NumTracer::* link + numtrace target)"
    ];
    f
  ];
