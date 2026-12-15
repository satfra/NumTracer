(* CodegenKernel.m — the kernel-level driver: mkGenerateKernel (one flow, from an analysed NTKernel
   to generator sources, traces header and kernel header), the kernel-class/header emission helpers,
   and the public MakeNTKernel entry point. Loaded by NumTracer.m via ntLoadPart, in the
   NumTracer`Private` context. *)

(* ---- decorator normalisation: raw CUDA qualifiers -> Kokkos spelling -----------------------
   The decorator is emitted onto every generated function (kernel/constant, regulator wrappers, and
   via the generator's `-d` flag fill/trN/powr). The Kokkos macros expand correctly for every
   backend, including plain `inline` on a host-only build; `__host__ __device__` would hard-code
   CUDA. Longest match first: the inline/__forceinline__ variants must be rewritten before the bare
   rule claims them. *)
ntKokkosDecor[decor_String] := StringReplace[decor, {
  "__host__ __device__ inline"          -> "KOKKOS_INLINE_FUNCTION",
  "__host__ __device__ __forceinline__" -> "KOKKOS_FORCEINLINE_FUNCTION",
  "__host__ __device__"                 -> "KOKKOS_FUNCTION"}];
ntKokkosDecor[d_] := d;

(* The Kokkos macros are not in scope in the standalone build-time programs (e.g. the probe compiles
   the traces header with a bare g++), so this preamble neutralises them there. *)
ntKokkosStubDefs = "#define KOKKOS_INLINE_FUNCTION inline\n#define KOKKOS_FORCEINLINE_FUNCTION \
inline\n#define KOKKOS_FUNCTION\n#define __host__\n#define __device__\n";

(* the regulator functions a kernel body calls *)
$ntRegulatorHeads = {"RB", "RF", "RBdot", "RFdot", "dq2RB", "dq2RF"};

(* regulator wrappers, prefixed with the user-chosen decorator (default plain "static inline";
   pass e.g. "Decorator" -> "static KOKKOS_INLINE_FUNCTION" for device-callable kernels).
   Emitted ONLY under "RegulatorTemplate" -> True (the fRG/DiFfRG shape); see ntKernelClass. *)
ntRegulatorWrappers[decor_] :=
  StringRiffle[(decor <> " auto " <> # <> "(const auto &k2, const auto &p2) { return REG::" <> # <> "(k2, p2); }")& /@ $ntRegulatorHeads, "\n"];

(* Real/imag accessors for the kernel class and the probe. They may be applied to an autodiff-typed
   integrand ("ComplexEndProjection"), so they are type-PRESERVING: a hard `-> double` would drop the
   derivative. The fallback is an UNQUALIFIED real(z)/imag(z) so a DiFfRG consumer's DiFfRG::real/imag
   is found by ordinary lookup. Trailing return types because kernel() calls these before their
   in-class definition, where g++ rejects a deduced `auto`. *)
ntReImAccessors[decor_] :=
  StringRiffle[{
    decor <> " " <> $ntRealT <> " ntRe(" <> $ntRealT <> " x) { return x; }",
    decor <> " " <> $ntRealT <> " ntIm(" <> $ntRealT <> ") { return " <> ntZeroLit[] <> "; }",
    "template <class T> " <> decor <> " auto ntRe(const T &z) -> decltype(z.real()) { return z.real(); }",
    "template <class T> " <> decor <> " auto ntRe(const T &z) -> decltype(real(z)) requires (!requires { z.real(); }) { return real(z); }",
    "template <class T> " <> decor <> " auto ntIm(const T &z) -> decltype(z.imag()) { return z.imag(); }",
    "template <class T> " <> decor <> " auto ntIm(const T &z) -> decltype(imag(z)) requires (!requires { z.imag(); }) { return imag(z); }"}, "\n"];

(* ---- interpolator lookup sharing ------------------------------------------------------------
   A dressing lookup D(x) is D.at(D.index(x)), and index() -- the coordinate transform, an fp64 log1p
   or log+asinh -- is the expensive half. The same lookups appear in many places: in several dressing
   atoms (each its own `dr_<id>` declaration, which COEN never sees) and in the kernel body. Pay each
   coordinate transform and each lookup once:

     [[maybe_unused]] const auto ntgix0 = ZA3.index(<x>);    one per argument and grid,
     [[maybe_unused]] const auto ntglk0 = ZA3.at(ntgix0);    one per lookup used more than once
     [[maybe_unused]] const auto ntglk1 = ZAcbc.at(ntgix0);  or sharing an index,

   and render the atoms and bodies with the ntglk values in place of the calls. Sharing an index is
   legal only between interpolators on one grid: by default that means one interpolator (all its
   lookups at <x> share the transform), "SharedGrids" -> {{ZA3, ZAcbc, ...}, ...} declares groups.
   Regulator calls RF(k^2, q^2), ... are shared as values always, also without "ShareInterpolatorIndex".
   Applied only where code is rendered (ntKernelPreamble, ntKernelFn), never to the integrand the probe,
   the evenness proof and the finite-extent classification read: those need the calls, a hidden
   ZQ[f0 + p0] would look even in f0. *)
ntGridOf[d_, groups_List] :=
  With[{nm = ntParamName[d]},
    Replace[FirstPosition[groups, g_List /; MemberQ[ntParamName /@ g, nm], None, {1}], None -> nm]];

(* The use counts of ntShareGridLookups (occurrences in the atoms + whether the integrand has it) from ONE pass
   over each, keyed exactly: a per-call Count/FreeQ costs (#calls) x (expression size). Exact keys and the
   pattern match behind Count/FreeQ differ only for spellings that SameQ conflates (machine reals one ulp
   apart); if any exist, the counts come from Count/FreeQ per call. *)
ntLookupUses[calls_List, drAtoms_, integrand_, callPat_] :=
  Module[{cnt = Counts[Cases[drAtoms, callPat, {0, Infinity}]], seen = Counts[Cases[integrand, callPat, {0, Infinity}]],
          all},
    all = Join[Keys[cnt], Keys[seen]];
    If[Length[Counts[all]] =!= Length[DeleteDuplicates[all]] || Length[DeleteDuplicates[all]] =!= Length[calls],
      AssociationMap[Count[drAtoms, #, {0, Infinity}] + Boole[!FreeQ[integrand, #]]&, calls],
      AssociationMap[Lookup[cnt, Key[#], 0] + Boole[KeyExistsQ[seen, #]]&, calls]]];

ntShareGridLookups[drAtoms_List, integrand_, dress_List, groups_List, argRules_List : {}] :=
  Module[{dressPat, regPat, calls, uses, keys, sharedKeys, gix = <||>, glk = <||>, idxDecls = {}, valDecls = {}, nIdx = 0, nVal = 0,
          renderArgs},
    (* the regulator calls are shared whatever `dress` says: a dressing atom often evaluates the RF[k^2, q^2] the
       body evaluates too, and COEN never sees the atoms *)
    regPat = Alternatives @@ (Symbol["Global`" <> #]& /@ $ntRegulatorHeads);
    If[dress === {} && FreeQ[drAtoms, regPat[__]], Return[<|"Decls" -> {}, "Rules" -> {}|>]];
    (* argRules: the temporaries of ntShareTranscendentals, declared before these lookups *)
    renderArgs[c_] := StringRiffle[cppFlat /@ ((List @@ c) /. argRules), ", "];
    dressPat = Alternatives @@ Join[If[StringQ[#], Symbol["Global`" <> #], #]& /@ dress, List @@ regPat];
    calls = DeleteDuplicates @ Cases[{drAtoms, integrand}, (_?(MatchQ[#, dressPat]&))[__], {0, Infinity}];
(* a dressing atom is rendered on its own, so every occurrence in the atoms is a separate lookup; COEN
   already shares the body's own repeats *)
    uses = ntLookupUses[calls, drAtoms, integrand, (_?(MatchQ[#, dressPat]&))[__]];
    keys = AssociationMap[{ntGridOf[Head[#], groups], List @@ #}&, calls];
    sharedKeys = Select[Counts[Values[keys]], # > 1&];
    Scan[
      Function[c,
        With[{key = keys[c], d = SymbolName[Head[c]]},
          If[KeyExistsQ[sharedKeys, key] && !KeyExistsQ[gix, key],
            gix[key] = "ntgix" <> ToString[nIdx++];
            AppendTo[idxDecls, "[[maybe_unused]] const auto " <> gix[key] <> " = " <> d <> ".index(" <>
              renderArgs[c] <> ");"]];
          If[KeyExistsQ[gix, key] || uses[c] > 1,
            glk[c] = "ntglk" <> ToString[nVal++];
            AppendTo[valDecls, "[[maybe_unused]] const auto " <> glk[c] <> " = " <>
              If[KeyExistsQ[gix, key],
                d <> ".at(" <> gix[key] <> ")",
                d <> "(" <> renderArgs[c] <> ")"] <> ";"]]]],
      calls];
    ntLog["[interp] ", Length[calls], " distinct lookups: ", nIdx, " shared coordinate transform(s), ",
      nVal, " shared value(s)"];
    (* the index declarations first: the values read them *)
    <|"Decls" -> Join[idxDecls, valDecls],
      "Rules" -> KeyValueMap[#1 -> Symbol["Global`" <> #2]&, glk]|>];

(* ---- kinematic transcendentals --------------------------------------------------------------
   sin(SPhi), cos(SPhi), ... of the kernel's own scalars recur all over one body: in the lookup
   arguments above, in the dressing atoms dr_<id>, and in every lookup COEN hoists. A device compiler
   does not merge the repeats -- nvcc inlines a range reduction with local-memory stores per textual
   sinf -- so each one costs code: on Nf2 ZA4tadpole, 1052 of them were ~90% of post()'s PTX, and
   computing them once cut ptxas time 1.8x. Each is computed once, before the lookups that may read it:

     [[maybe_unused]] const auto ntkt0 = sin(SPhi);

   Like the lookups, only where code is rendered (ntKernelPreamble, ntKernelFn); the probe, the
   evenness proof and the finite-extent classification keep reading the calls. *)
$ntKinematicTranscendental = Sin | Cos | Tan | Sinh | Cosh | Tanh | ArcTan | Log;

ntShareTranscendentals[exprs_List] :=
  Module[{calls, names},
    calls = DeleteDuplicates @ Cases[exprs, $ntKinematicTranscendental[_Symbol], {0, Infinity}];
    names = Table["ntkt" <> ToString[i - 1], {i, Length[calls]}];
    <|"Decls" -> MapThread["[[maybe_unused]] const auto " <> #2 <> " = " <> cppFlat[#1] <> ";"&, {calls, names}],
      "Rules" -> MapThread[#1 -> Symbol["Global`" <> #2]&, {calls, names}]|>];

(* What a kernel body declares up front -- the transcendentals, then the shared lookups, which may
   read them -- and the rules that render the body against those declarations. *)
ntBodyLookups[drAtoms_List, integrands_, dress_List, groups_List] :=
  Module[{trig = ntShareTranscendentals[{drAtoms, integrands}], lk},
    lk = ntShareGridLookups[drAtoms, integrands, dress, groups, trig["Rules"]];
    <|"Decls" -> Join[trig["Decls"], lk["Decls"]], "Rules" -> Dispatch[Join[lk["Rules"], trig["Rules"]]]|>];

(* ---- per-axis sharing of coordinate transforms, on the lowered text ------------------------------
   Runs last, on the finished functions, where every dressing lookup is its own line `const T x = D(args);`. A
   coordinate transform belongs to one AXIS (the S0 of a triangle is shared by triangles whose S1, SPhi differ, and
   ZA3 and ZAcbc read the same triangles), so within each function every distinct (grid, axis, argument) of the
   "SharedGrids" dressings is transformed once and the lookups read through at():

     const auto ntsax0 = ZA3.template index_axis<0>(<S0>);     per distinct axis argument (2-D, 3-D),
     const auto ntsix1 = ZA.index(<q>);                         per distinct argument (1-D),
     const auto _interp14 = ZA3.at({{ntsax0, ntsax2, ntsax5}});

   Equal to D(args) up to rounding (index_axis<a> is index(...)[a]); DiFfRG checks at run time that a group shares one
   grid. A line whose call is not the whole right-hand side, or does not split (at top-level commas, <> counting as
   brackets) into one argument per axis, passes unchanged. Measured on an RTX 4070: the dressed double YM five-point
   kernels gain 18-23%, the float ZA3 of the YM apps loses 25-50%. *)
ntShareAxisIndices[text_String, None, _] := text;
ntShareAxisIndices[text_String, kinds_Association, groups_List] :=
  Module[{dims = <||>, grpOf, seen = <||>, n = 0, nIdx = 0, nLk = 0,
          fnRx = RegularExpression["\\bauto\\s+\\w+\\s*\\("],
          lkRx = RegularExpression["^(\\s*)(\\[\\[maybe_unused\\]\\]\\s*)?const (?:auto|double|float) (\\w+) = (\\w+)(\\(.*\\));\\s*$"],
          rewrite, out},
    KeyValueMap[Function[{kind, ds}, Scan[(dims[ntParamName[#]] = kind)&, ds]],
      KeyMap[Replace[{"1D" -> 1, "2D" -> 2, "3D" -> 3}], kinds]];
    dims = KeySelect[dims, MemberQ[ntParamName /@ Flatten[groups], #]&];
    If[Length[dims] === 0, Return[text, Module]];
    grpOf[d_] := Replace[FirstPosition[groups, g_List /; MemberQ[ntParamName /@ g, d], None, {1}],
      {None -> d, {i_} :> "SharedGrids#" <> ToString[i]}];
    (* one line -> {new transform declarations..., the line} *)
    rewrite[line_String] :=
      Module[{m, ind, mu, var, nm, call, args, key, decls = {}, names},
        If[StringContainsQ[line, fnRx] && !StringContainsQ[line, "="], seen = <||>];
        m = StringCases[line, lkRx :> {"$1", "$2", "$3", "$4", "$5"}];
        If[m === {}, Return[{line}, Module]];
        {ind, mu, var, nm, call} = First[m];
        If[!KeyExistsQ[dims, nm], Return[{line}, Module]];
        If[ntMatchingBracket[call, 1, {"(", ")"}] =!= StringLength[call], Return[{line}, Module]];
        args = ntSplitTopLevel[StringTake[call, {2, -2}]];
        If[Length[args] =!= dims[nm], Return[{line}, Module]];
        nLk++;
        If[dims[nm] === 1,
          key = {grpOf[nm], 1, 0, First[args]};
          If[!KeyExistsQ[seen, key],
            seen[key] = "ntsix" <> ToString[n++]; nIdx++;
            AppendTo[decls, ind <> "const auto " <> seen[key] <> " = " <> nm <> ".index(" <> First[args] <> ");"]];
          Append[decls, ind <> mu <> "const auto " <> var <> " = " <> nm <> ".at(" <> seen[key] <> ");"],
          names = Table[
            key = {grpOf[nm], dims[nm], k - 1, args[[k]]};
            If[!KeyExistsQ[seen, key],
              seen[key] = "ntsax" <> ToString[n++]; nIdx++;
              AppendTo[decls, ind <> "const auto " <> seen[key] <> " = " <> nm <> ".template index_axis<" <>
                ToString[k - 1] <> ">(" <> args[[k]] <> ");"]];
            seen[key], {k, Length[args]}];
          Append[decls, ind <> mu <> "const auto " <> var <> " = " <> nm <> ".at({{" <> StringRiffle[names, ", "] <> "}});"]]];
    out = Flatten[rewrite /@ StringSplit[text, "\n", All]];
    If[nLk > 0, ntLog["[interp] per-axis sharing: ", nLk, " lookups read ", nIdx, " coordinate transforms"]];
    StringRiffle[out, "\n"]];

(* FINITE MATSUBARA EXTENT. Each term of a finite-T kernel carries one dR/dt insertion. Where the
   insertion's ARGUMENT is coercive in the Matsubara symbol, the term dies super-polynomially in it,
   so `T Sum_n f(w_n)` is a finite sum DiFfRG can enumerate exactly instead of using a Gaussian rule.
   Whether the frequency is confined is read off the ARGUMENT, not the function name (one `RB` may
   regulate a 4D species and a 3D one, `RB[k^2, l1^2]`). The decay SHAPE cannot be read off the
   argument (Callan-Symanzik R = k^2 confines nothing), so it is declared per head via
   "DecayingRegulators". *)
ntCoerciveInQ[a_, ms_Symbol] :=
  With[{p = Expand[a]},
    PolynomialQ[p, ms] && Exponent[p, ms] === 2 && TrueQ[Positive[N[Coefficient[p, ms, 2]]]]];

(* True if `e` vanishes for large |ms|. Structural and conservative in the safe direction: a false
   "unbounded" costs an optimisation, a false "finite extent" truncates the sum.
     Plus  -- every summand must vanish (one surviving term is enough to ruin it),
     Times -- ONE vanishing factor suffices, because the declared decay is super-polynomial and the
              other factors (traces, propagators) grow at most polynomially,
     Power -- a positive integer power of something vanishing still vanishes. *)
ntFiniteExtentQ[e_, ms_Symbol, hs_List] :=
  Which[
    Head[e] === Plus, AllTrue[List @@ e, ntFiniteExtentQ[#, ms, hs] &],
    Head[e] === Times, AnyTrue[List @@ e, ntFiniteExtentQ[#, ms, hs] &],
    Head[e] === Power && IntegerQ[e[[2]]] && Positive[e[[2]]], ntFiniteExtentQ[e[[1]], ms, hs],
    (* Matched by NAME, not by symbol identity: the caller's RBdot is Global`RBdot while this file
       reads it from a package context, and MatsubaraVar already resolves its symbol the same way. *)
    Length[e] >= 1 && Head[Head[e]] === Symbol && MemberQ[hs, SymbolName[Head[e]]],
      ntCoerciveInQ[Last[e], ms],
    True, False];

(* ---- the kernel CLASS. Two shapes:
     regTemplate = False (default): a PLAIN class. Regulator calls (RB/RF/RBdot/...) in dressing
       rules are emitted UNQUALIFIED and supplied by the consumer (e.g. via "ExtraIncludes"); lookup
       runs class -> kernel namespace -> global, so global free functions are always found.
     regTemplate = True (fRG/DiFfRG shape): `template<typename REG> class ...` plus private wrappers
       forwarding to REG::, since DiFfRG instantiates the kernel as KERNEL<Regulator>.
   regAlias adds `using Regulator = REG;` and only makes sense with the template, so it implies it. *)
ntKernelClass[name_, members_List, decor_, regTemplate_, regAlias_, extraPriv_List] :=
  FunKit`MakeCppClass[
    Sequence @@
      If[TrueQ[regTemplate],
        {"TemplateTypes" -> {"REG"}},
        {}],
    "Name" -> name,
    "MembersPublic" ->
      If[TrueQ[regAlias],
        Prepend[members, "using Regulator = REG;"],
        members],
    "MembersPrivate" ->
      If[TrueQ[regTemplate],
        Join[{ntRegulatorWrappers[decor]}, extraPriv],
        extraPriv]];

(* ---- emit helpers: support `using`s, namespace wrapping, runtime include -------------------
   A generated kernel pulls its math helpers (complex, powr, pow, sqrt, fma) from a configurable
   SUPPORT namespace and is wrapped in a configurable HOST namespace. The defaults (numtracer /
   numtracer/codegen/runtime.hpp) make the emitted code self-contained against NumTracer's own
   headers; a consumer that already provides equivalents (e.g. DiFfRG) points the codegen at
   them via "SupportNamespace" / "KernelNamespace" / "RuntimeInclude". *)
ntSupportUsings[supportNs_] :=
  DeleteDuplicates[{"using namespace " <> supportNs <> ";", "using namespace " <> supportNs <> "::compute;", "using namespace numtracer;"}];

(* the loop-independent `constant(p, k, dressings...)` function. DiFfRG flat-adds its return to the
   integral (constExpr second arg of MakeKernel). A 0 constant gets no namespace usings (keeps the
   emitted bytes unchanged); a nonzero expr may call compute helpers, so it gets the kernel body's. *)
ntConstFn[constExpr_, decor_, constParams_, supportNs_] := FunKit`MakeCppFunction[
    constExpr,
    "Name" -> "constant",
    "Prefix" -> decor,
    "Return" -> "auto",
    "CodeParser" -> "Cpp",
    "Parameters" -> constParams,
    "Body" ->
      If[MatchQ[constExpr, 0 | 0.],
        "",
        StringRiffle[ntSupportUsings[supportNs], "\n"]]];

ntApplyTraceComplexOverride[header_String, tracesInclude_String, kernelNs_String, supportNs_String, complexQ_] :=
  If[TrueQ[complexQ] && kernelNs === "DiFfRG" && supportNs === "DiFfRG",
    StringReplace[header,
      "#include \"" <> tracesInclude <> "\"" ->
        "#ifndef NT_TRACE_COMPLEX\n#define NT_TRACE_COMPLEX DiFfRG::complex<" <> $ntRealT <> ">\n#endif\n#include \"" <> tracesInclude <> "\"",
      1],
    header];

(* ---- kernel options: the ONE list of defaults. Options[MakeNTKernel] is this plus "ComputeType";
   MakeNTKernel forwards its options here. By default the emitted code is self-contained against
   NumTracer's headers; the namespace/include options point it at a consumer's support API instead. *)
Options[mkGenerateKernel] =
  {
    "Name" -> "nt_kernel",
    "Namespace" -> Automatic,
    "Dressings" -> {},
    "ScalarParams" -> {},
    "ADParams" -> {},
    "ParameterOrder" -> Automatic,
    "IncludeDir" -> Automatic,
(* False: emit the generator sources only; the committed traces header is left untouched. *)
    "RunGenerator" -> True,
(* {sym -> expr}: kinematic angle symbols the dressing keeps SYMBOLIC, emitted once as
   `const double sym = ...;` so a shared sub-expression (a sqrt) is computed once. *)
    "AngleDefs" -> {},
(* <|mom -> {e0,e1,e2,e3}|>: explicit momentum components, taken verbatim (polynomialised);
   Automatic picks the most compact frame parametrisation. *)
    "Components" -> Automatic,
(* <|sym -> expr|>: the C++ fill for DERIVED symbols (e.g. sin1 -> Sqrt[1-cos1^2]); plain free
   symbols are kernel arguments. *)
    "SymbolDefs" -> <||>,
(* Prefix on EVERY emitted function (kernel/constant, regulator wrappers, and via the generator's
   `-d` flag fill/trN/powr). Normalised by ntKokkosDecor. *)
    "Decorator" -> "static inline",
(* Does the kernel target DEVICE code? Drives gen.hpp's size-gated `__noinline__`, a device-only
   lever. Stated, not sniffed from the decorator: ntKokkosDecor rewrites `__device__` away, and the
   KOKKOS_ macros expand to plain `inline` on a host-only build. Automatic = host unless the raw CUDA
   spelling is passed; MakeNTKernelDiFfRG passes its own Device option. *)
    "DeviceTarget" -> Automatic,
(* Matsubara-frequency symbol of a finite-T flow. Asks the generator to PROVE the kernel even in it
   and, if so, emit DiFfRG's `matsubara_even` trait (one evaluation per mode instead of two).
   None = not a finite-T flow. *)
    "MatsubaraVar" -> None,
(* The integrator's periodic azimuth symbol (DiFfRG's Integrator_p2_4D_3ang, Integrator_fT_p2_4D_2ang). Asks for a
   PROOF that the integrand is even in it (ntPhiEvenQ) and, if so, emits DiFfRG's `phi_even` trait: the integrator
   folds its phi rule onto [0, pi], half the evaluations. None = no such angle. *)
    "PhiEvenVar" -> None,
(* The integrator's innermost integration variable when it evaluates that variable in an inner loop (DiFfRG's
   Integrator_p2_4D_3ang: the azimuth). Set by MakeNTKernelDiFfRG; the hoisted post() is then also emitted split at it
   (split()/post_split(), see ntSplitKernelText) where that saves work. None = no split. *)
    "InnerSplitVar" -> None,
(* The dressings whose lookups may share coordinate transforms per argument (1-D) or per axis (2-D, 3-D), by
   interpolator dimension: <|"1D" -> {...}, "2D" -> {...}, "3D" -> {...}|>, see ntShareAxisIndices (which acts on
   the "SharedGrids" groups among them). Set by MakeNTKernelDiFfRG from the parameter types; None = no sharing. *)
    "IndexShareKinds" -> None,
(* Regulator heads that decay super-polynomially in their argument; see ntFiniteExtentQ. Automatic =
   all six DiFfRG wrappers, not just the `dot` pair: a dressed insertion dt(Z R) = Zdot R + Z Rdot
   carries RB itself in half its terms. Only a factor in a PRODUCT counts (RB in a denominator makes
   the term grow). A regulator that decays only algebraically, or not at all, must NOT be listed. *)
    "DecayingRegulators" -> Automatic,
(* Automatic = derive the `matsubara_finite_extent` trait from the algebra. True/False force it;
   forcing True on a summand that does not die above the regulator's support silently truncates the
   Matsubara sum. *)
    "MatsubaraFiniteExtent" -> Automatic,
(* Support header #included first, providing `complex` and compute::{powr,pow,sqrt,fma}; None omits it. *)
    "RuntimeInclude" -> "numtracer/codegen/runtime.hpp",
(* Extra #includes ahead of everything, e.g. a header supplying the regulator functions. *)
    "ExtraIncludes" -> {},
(* Namespace wrapping the kernel class and the trace functions; None emits at the includer's scope. *)
    "KernelNamespace" -> "numtracer_kernels",
(* Where `complex`/`compute` are looked up via `using`. *)
    "SupportNamespace" -> "numtracer",
(* Dressing-parameter type: Automatic = generic (a function-template parameter), or a concrete type string, which also makes
   parameters typed in their own entry use that type. *)
    "DressingType" -> Automatic,
(* Opt-in: compute every coordinate transform and every dressing lookup once (see ntShareGridLookups).
   Needs index()/at() on the interpolator, a DiFfRG property. True = all dressings, or the list of the
   dressings that have them. *)
    "ShareInterpolatorIndex" -> False,
(* {{D1, D2, ...}, ...}: dressings that live on ONE grid and may share a coordinate transform. Without
   it a transform is only shared between the lookups of one dressing. *)
    "SharedGrids" -> {},
(* Opt-in: turn launch-constant dressing lookups into host-evaluated kernel parameters. *)
    "HoistLoopConstLookups" -> False,
(* Opt-in: emit the kernel also in hoisted form, pre()/post() plus pre_reads, so that DiFfRG's
   integrator computes the part depending only on the radial variable (and, for a finite-T flow, the
   frequency) and the shared parameters once per radial node (per (radial, frequency) node); see
   ntHoistKernelText. *)
    "Hoist" -> False,
(* Hoist: the runtime parameters a caller may pass per point to DiFfRG's map_points() (e.g. the
   field-dependent inputs of a potential flow). pre() never reads them. *)
    "PointArguments" -> {},
(* Kernel class shape; see ntKernelClass. RegulatorAlias implies RegulatorTemplate. *)
    "RegulatorTemplate" -> False,
    "RegulatorAlias" -> False,
(* When some coefficient carries an `i`, compile+run a probe on the generated traces to test whether
   Im(integrand) actually vanishes, and select a real kernel body if it does. *)
    "RealProbe" -> True,
(* Emit a `double` trace for groups whose dressing coefficient is real (only Re(trace) is consumed).
   Must be sequenced after the probe, which needs the unpruned traces; see ntPruneSpec. *)
    "PruneRealTraces" -> False,
(* See $ntComplexRuntimeProjection. *)
    "ComplexRuntimeProjection" -> False,
(* See the note above MakeNTKernel::endproj. *)
    "ComplexEndProjection" -> False,
    "RealOutput" -> False,
(* The loop-INDEPENDENT piece flat-added to the integral, emitted as the body of
   `constant(p, k, dressings...)` like DiFfRG MakeKernel's constExpr. A plain Mathematica expression
   (ZA[p] -> ZA(p)), not an NTKernel. *)
    "Constant" -> 0.,
(* True: emit the generator + probe sources and a numtrace.json switch set to 0, but compile and run
   nothing; the `numtrace` CMake target does that as a build step. NT_OFFLINE overrides. *)
    "Offline" -> False,
(* coordinate argument NAMES of this flow's grid; see the "ConstArgQ" key built in ntGenOptions *)
    "CoordinateArgs" -> Automatic,
(* Trace tables (CodegenTables.m): False | True | Automatic | <|"Balance" -> B, "Scales" -> {name}|>.
   Rewrites each trace as a short polynomial in the loop momentum and the external scale whose
   coefficients a DiFfRG integrator tabulates once per run (kernel_tab/post_tab). Automatic tabulates
   where the inline trace costs more than B = $ntTraceTableBalance flops per table byte and silently
   falls back otherwise; True tabulates every trace it can and errors when the flow cannot be. *)
    "TraceTables" -> False
  };

(* The dressing-collection path needs no option: mkGenerateKernel detects the `ntDressedNum` tokens
   NumTrace emits under "DressingCollection" -> True and routes to the DressedPoly generator branch. *)

(* "ComplexRuntimeProjection": what to do when a coefficient carries a Complex below a head the
   symbolic real/imag split cannot traverse — in practice a finite-density denominator l0 + I muq,
   where the split is silently wrong (see ntImagSplitSafeQ). OFF: refuse (MakeNTKernel::cplxnest).
   ON: keep the coefficient intact and project with ntRe/ntIm at C++ runtime (complex arithmetic in the
   kernel, needs the type-generic powr). Every summand, including the Pure body, then takes the exact
   per-summand path. A package global because ntProjectIntegrand reads it several call layers down. *)
$ntComplexRuntimeProjection = False;

(* "ComplexEndProjection": skip the symbolic Pure/RePart projections and the probe; emit one body
   ntRe[integrand], keeping finite-density denominators complex until runtime. This is the pointwise
   real part, not a proof that Im cancels. Requires RealOutput -> True. No fixture exercises it.
   "RealOutput": the consumer takes a REAL value, so the complex body (the expensive one to lower) is
   not emitted. A genuinely complex verdict then falls through to RePart, i.e. Re[flow]: a TRUNCATION
   of the flow equation, flagged by a #warning in the header. Not the default, and not set by
   MakeNTKernelDiFfRG: that truncation must be the consumer's explicit choice. *)

MakeNTKernel::endproj = "ComplexEndProjection requires RealOutput -> True; otherwise the consumer would receive a complex kernel return value instead of the requested endpoint real projection.";

(* ---- runtime-parameter typing ----------------------------------------------------------------
   A parameter name is spelled as a Symbol by a hand-written flow file and as a String by
   DiFfRG_compat (which reads it out of a DiFfRG parameter Association), and option names may be
   either too. Every list that gets MemberQ'd against another must therefore be normalised the same
   way first; ntParamName is that one normalisation. *)
ntParamName[nm_String] := nm;
ntParamName[nm_Symbol] := SymbolName[nm];
ntParamName[nm_] := ToString[nm];

(* The C++ type of ONE runtime parameter (scalar or dressing), as a string for ntMkParam. Every input
   is an explicit argument so the decision is unit-testable (tests/test_ad_param_typing.wls).
   The AD test comes FIRST: a caller may pass ADParams without listing them in ScalarParams, and an
   AD scalar's own entry says "Type" -> "double" (the AD flag is a separate key), so neither the
   scalarNames gate nor the entry's type may decide it. *)
ntRuntimeParamType[entry_, adNames_List, scalarNames_List, dressTy_] :=
  With[{nm = ntParamName[If[AssociationQ[entry], entry["Name"], entry]]},
    Which[
(* `auto` is not cosmetic: it makes the emitted function a template (see ntExplicitTemplates), the only
   reason kernel()/constant() can bind autodiff::real from DiFfRG's integrator_AD twin. Dressings are
   `auto` too unless "DressingType" names a type: DiFfRG's integrators pass a kernel the compact
   handle of each interpolator, in the kernel's precision, while the host-side ntHoisted() receives
   the interpolators themselves. *)
      MemberQ[adNames, nm], "auto",
      MemberQ[scalarNames, nm], $ntRealT,
      dressTy === "auto", "auto",
      AssociationQ[entry], entry["Type"],
      True, dressTy]];

MakeNTKernel::adtype = "ntRuntimeParamType: `1` runtime parameter(s) named in ADParams were not typed auto (const double& instead of a template parameter). The kernel would still compile and run, but its autodiff twin (AD_get.cc in the consumer) cannot bind autodiff::real. Usual cause: the AD name did not survive the ToString/SymbolName normalisation, or ADParams names something that is not a runtime parameter. Offending name(s) and their types:\n`2`";

(* POST-CONDITION on a finished ntMkParam list: every ADParams name in the signature is typed auto.
   kernel(), constant() and ntHoisted share runtimeParams, so one check covers all three. Nothing
   else sees a mistyped AD scalar: generation succeeds and only the consumer's AD twin fails to
   compile. Returns the list unchanged so it can be used inline. *)
ntAssertADTyped[params_List, adNames_List] :=
  With[{missed = Select[params, MemberQ[adNames, #["Name"]] && #["Type"] =!= "auto" &]},
    If[missed =!= {},
      Message[MakeNTKernel::adtype, Length[missed],
        StringRiffle[(#["Name"] <> " got " <> ToString[#["Type"]])& /@ missed, ", "]];
      Abort[]];
    params];

(* Emit every generic ("auto") parameter as an explicit function-template parameter: `const T7& ZA3`
   under `template<typename T7, ...>` instead of `const auto& ZA3`. The two are equivalent C++20, but
   nvcc 12.x's front end (cudafe++) crashes on an abbreviated template with 10 or more `auto`
   parameters ("check_name_hiding_by_template_parameters"). "template" is FunKit's spelling: its
   MakeCppFunction names the parameter at position n `Tn` and writes the template header. *)
ntExplicitTemplates[params_List] := Map[If[#["Type"] === "auto", Append[#, "Type" -> "template"], #]&, params];

(* `template<...>` header and parameter list of `params`, spelled as FunKit's MakeCppFunction spells
   them. For the functions NumTracer writes as text (ntHoisted). *)
ntTemplatedSignature[params_List] :=
  With[{tpos = Flatten[Position[#["Type"]& /@ params, "template", {1}]]},
    {If[tpos === {}, "", "template<" <> StringRiffle[("typename T" <> ToString[#])& /@ tpos, ", "] <> ">\n"],
     StringRiffle[MapIndexed[
       If[TrueQ[#1["Const"]], "const ", ""] <>
         If[#1["Type"] === "template", "T" <> ToString[First[#2]], #1["Type"]] <>
         If[TrueQ[#1["Reference"]], "& ", " "] <> #1["Name"]&,
       params], ", "]}];

(* ---- STAGE: which trace groups may drop their imaginary half ("PruneRealTraces") --------------
   A group whose dressing coefficient is REAL has only Re(trace) consumed (the consumer takes Re of
   the whole kernel; a real coefficient cannot move Im(trace) into the real part). Flag it and the
   generator emits a `double` trace and never computes the dead imaginary half. The default is the
   empty list => all-complex traces, which is also what the probe needs in order to verify the
   cancellation it is checking for.

   netCoeff is an ARGUMENT, never read from an enclosing scope: an unassigned netCoeff makes
   `FreeQ[..., Complex]` vacuously True, silently marking every group real. The guards below make
   that failure loud.

   ORDERING: the probe checks Im(integrand)~0 on the GENERATED traces, so it must see the UNPRUNED
   set (pruned traces can misclassify the flow — an O(1) kernel error). When the probe will run, pass
   1 generates unpruned and the prune is applied in a second pass after the verdict. Without a probe:
   a syntactically real flow prunes directly, RealProbe->False prunes on the caller's assertion, and
   offline/no-generator drops the request with a warning. *)
mkGenerateKernel::prunedata = "PruneRealTraces: the diagram-coefficient table has `1` entries but the trace grouping references diagram index `2`. The table and the grouping have gone out of step, so the per-group real/complex verdict below would be read off the wrong diagram — or off nothing at all. This is the shape of the bug this guard exists for (an unassigned netCoeff read as vacuously real).";

mkGenerateKernel::pruneall = "PruneRealTraces: the flow is complex, yet all `1` trace groups were judged real and would lose their imaginary halves. That is the signature of an unassigned coefficient table, not a plausible result. Refusing to emit; re-run without \"PruneRealTraces\" -> True to get the full complex kernel.";

mkGenerateKernel::pruneoff = "PruneRealTraces ignored: the RealProbe cannot run in this mode (Offline or RunGenerator->False), so pruned traces could not be probe-validated. Emitting all-complex traces; set RealProbe->False to assert the flow is safe to prune without a probe.";

ntPruneSpec[netCoeff_, groups_, complexQ_, offline_, pruneRequested_, realProbe_, runGenerator_] :=
  Module[{pruneG, realOnlyG, probeWillRun},
    pruneG =
      If[pruneRequested,
        Module[{maxDiag = Max[Append[#[[1]]& /@ groups, -1]]},
(* Index guard: an out-of-range Part would stay unevaluated, and FreeQ would call it real. *)
          If[maxDiag >= Length[netCoeff],
            Message[mkGenerateKernel::prunedata, Length[netCoeff], maxDiag]; Abort[]];
          (FreeQ[netCoeff[[#[[1]] + 1]], Complex])& /@ groups],
        {}];
(* "Every group is real" on a flow the complex test flagged is the signature of a lost coefficient
   table, and no oracle would catch it (only the DROPPED imaginary parts are wrong). Refuse it. *)
    If[pruneRequested && TrueQ[complexQ] && pruneG =!= {} && AllTrue[pruneG, TrueQ],
      Message[mkGenerateKernel::pruneall, Length[pruneG]]; Abort[]];
    probeWillRun = TrueQ[complexQ] && realProbe && runGenerator && !TrueQ[offline];
    realOnlyG =
      Which[
        !pruneRequested,   {},
        !TrueQ[complexQ],  pruneG,
        probeWillRun,      {},
        realProbe,         Message[mkGenerateKernel::pruneoff]; {},
        True,              pruneG];
    ntStageResult["ntPruneSpec", {"pruneG", "realOnlyG", "probeWillRun"},
      <|"pruneG" -> pruneG, "realOnlyG" -> realOnlyG, "probeWillRun" -> probeWillRun|>]];

(* ---- mkGenerateKernel: STAGE MAP --------------------------------------------------------------
   The whole generation pipeline for ONE flow, from an analysed NTKernel to three files on disk: the
   build-time generator sources (genFile + its units + decl), the committed straight-line traces
   header (headerFile, printed by RUNNING that generator), and the kernel header the consumer
   includes (kernelFile).

   Each stage is a top-level function of explicit arguments returning an Association checked by
   ntStageResult, so a field a stage forgot to assign fails at the hand-off instead of travelling on
   as an unassigned symbol. mkGenerateKernel only sequences them, in this order:

      1. ntGenOptions             every OptionValue, read once; parameter names normalised.
      2. ntFrameSpec              the frame parametrisation (unit-loop / mixed / polynomial) and the
                                  component table over it.
         ntMatsubaraSymbol        the Matsubara frequency as a symbol and as a Poly variable index.
      3. ntResetGeneration        clear the net-builder memos, stamp $ctCtx, bind fresh interners.
      4. ntBuildNets              per diagram (ntDiagramRecords): colour groups, Dirac chain and
                                  Lorentz remainder -> net records; then the harvested dressing tables.
         ntApplyDiagDressings     per-component diagonal dressings -> runtime colour-sum tokens.
      5. ntGroupTraces            additive trace groups (summed) and factor groups (multiplied).
      6. ntAssembleIntegrand      the symbolic integrand over the groups;
         ntHoistLoopConstLookups  launch-constant dressing lookups -> host-evaluated parameters;
         ntPruneSpec             which groups may drop their imaginary half.
      7. ntKernelPreamble         the fenv/fill block;
         ntKernelSignature        parameter lists, the ntHoisted helper, the fill() signature;
         ntFiniteExtentPartition  the Matsubara finite-extent split;
         ntLowerKernel            FunKit lowering of the bodies (ntKernelBody), ntMatsubaraEvenQ,
                                  class and header text (ntKernelHeader).
      8. ntGenPass                emit + write the generator (ntEmitGeneratorSources); online, compile
                                  (ntCompileGenerator) and run it (ntRunGenerator) into headerFile.
      9. ntProbeAndReprune        complex flow: write the probe and, online, run it into the verdict
                                  header. It also decides whether the deferred PruneRealTraces pass
                                  is due; the driver then re-runs ntGenPass with the pruned groups.
     10. ntWriteKernelAndManifest the kernel header (write-if-changed) and the numtrace.json manifest.

   The driver's Block scopes the package globals a generation assigns to that one generation. *)

(* ---- STAGE 1: options ------------------------------------------------------------------------
   Every OptionValue read happens here; later stages receive the values. *)
$ntDefaultDecayingRegulators = {"RB", "RF", "RBdot", "RFdot", "dq2RB", "dq2RF"};

ntGenOptions[OptionsPattern[mkGenerateKernel]] :=
  Module[{name = OptionValue["Name"], kernelNs = OptionValue["KernelNamespace"], ns, scalarParams,
          regAlias, endProject, offline, runGenerator},
    ns = OptionValue["Namespace"] /. Automatic -> ToLowerCase[name];
(* loop-independent scalar doubles threaded into the signature *)
    scalarParams = OptionValue["ScalarParams"];
(* the fRG/DiFfRG kernel shape (template<typename REG> + the private REG:: wrappers) is opt-in; the
   Regulator alias is meaningless without it, so it implies it. *)
    regAlias = TrueQ[OptionValue["RegulatorAlias"]];
    endProject = TrueQ[OptionValue["ComplexEndProjection"]];
    If[endProject && !TrueQ[OptionValue["RealOutput"]],
      Message[MakeNTKernel::endproj];
      Abort[]];
(* Offline: emit sources + the per-flow numtrace.json switch and let the `numtrace` build target do
   the compiling/running. NT_OFFLINE overrides the option ("0"/"false" force online). *)
    offline =
      With[{e = Environment["NT_OFFLINE"]},
        If[StringQ[e] && StringTrim[e] =!= "",
          !MemberQ[{"0", "false", "no", "off"}, ToLowerCase[StringTrim[e]]],
          TrueQ[OptionValue["Offline"]]]];
    runGenerator = TrueQ[OptionValue["RunGenerator"]];
    ntStageResult["ntGenOptions",
      {"Name", "Namespace", "KernelNamespace", "SupportNamespace", "NsHome", "VerdictMacro",
       "Dressings", "ScalarParams", "ScalarParamNames", "ADNames", "ParameterOrder", "DressingType",
       "ConstArgQ", "AngleDefs", "Decorator", "DeviceTarget", "Offline",
       "RunGenerator", "RunOnline", "MainOpt", "IncludeDir", "RuntimeInclude", "ExtraIncludes",
       "RegulatorTemplate", "RegulatorAlias", "Components", "SymbolDefs", "MatsubaraVar", "PhiEvenVar", "InnerSplitVar",
       "IndexShareKinds", "DecayingRegulators", "MatsubaraFiniteExtent", "HoistLoopConstLookups", "Hoist", "PointArguments",
       "ShareInterpolatorIndex", "SharedGrids", "RealProbe", "PruneRealTraces", "ComplexRuntimeProjection",
       "ComplexEndProjection", "RealOutput", "Constant", "TraceTables", "CoordinateArgNames"},
      <|"Name" -> name,
        "Namespace" -> ns,
        "KernelNamespace" -> kernelNs,
        "SupportNamespace" -> OptionValue["SupportNamespace"],
(* where the generated trace fns / nenv / fill live *)
        "NsHome" -> kernelNs <> "::" <> ns,
(* the #if macro selecting one of the 3 complex-kernel bodies *)
        "VerdictMacro" -> ntVerdictMacro[ns],
        "Dressings" -> OptionValue["Dressings"],
        "ScalarParams" -> scalarParams,
(* AD-flagged scalars (d1V, d2V for FE-potential flows) must be template parameters so the kernel also
   accepts autodiff::real from the integrator_AD twin; everything else stays `const double&`.
   Both name lists are normalised here and nowhere else. *)
        "ScalarParamNames" -> ntParamName /@ scalarParams,
        "ADNames" -> ntParamName /@ OptionValue["ADParams"],
        "ParameterOrder" -> OptionValue["ParameterOrder"],
(* Automatic -> "auto", a template parameter (fully generic); else a concrete type string (an interpolator type) *)
        "DressingType" -> Replace[OptionValue["DressingType"], Automatic -> "auto"],
(* Which of `args` the loop-independent constant() receives. Automatic = p and k (a 1-D grid); a
   caller with another grid passes its coordinate names via "CoordinateArgs". k is always included. *)
        "ConstArgQ" ->
          With[{ca = OptionValue["CoordinateArgs"]},
            If[ca === Automatic,
              Function[a, a === Global`p || a === Global`k],
              Function[a, a === Global`k || MemberQ[ca, If[StringQ[a], a, ToString[a]]]]]],
        "AngleDefs" -> OptionValue["AngleDefs"],
(* normalise raw CUDA qualifiers to the Kokkos macros — see ntKokkosDecor. *)
        "Decorator" -> ntKokkosDecor[OptionValue["Decorator"]],
        "DeviceTarget" -> OptionValue["DeviceTarget"],
        "Offline" -> offline,
        "RunGenerator" -> runGenerator,
        "RunOnline" -> runGenerator && !offline,
(* Main-TU optimisation level of the generator, recorded in the manifest so the offline build
   matches the online one. Compile and run each happen once, so only their SUM matters. -O2 is
   dominated (much longer compile, same run). -O0 is NOT auto-selected: it wins on small non-dressed
   flows, but can cost minutes of run on dressed or dense-trace flows, and neither nSub nor the
   dressed flag predicts that reliably. So -O1 always; NT_GEN_MAIN_OPT=-O0 is the opt-in for flows
   known to be small and non-dressed. *)
        "MainOpt" -> With[{e = Environment["NT_GEN_MAIN_OPT"]}, If[StringQ[e] && e =!= "", e, "-O1"]],
(* unresolved: resolveIncludeDir aborts when no headers are found, so only a stage that needs them
   resolves it (see ntResolveIncludeDir). *)
        "IncludeDir" -> OptionValue["IncludeDir"],
        "RuntimeInclude" -> OptionValue["RuntimeInclude"],
        "ExtraIncludes" -> OptionValue["ExtraIncludes"],
        "RegulatorTemplate" -> (TrueQ[OptionValue["RegulatorTemplate"]] || regAlias),
        "RegulatorAlias" -> regAlias,
        "Components" -> OptionValue["Components"],
        "SymbolDefs" -> OptionValue["SymbolDefs"],
        "MatsubaraVar" -> OptionValue["MatsubaraVar"],
        "PhiEvenVar" -> OptionValue["PhiEvenVar"],
        "InnerSplitVar" -> OptionValue["InnerSplitVar"],
        "IndexShareKinds" -> OptionValue["IndexShareKinds"],
        "DecayingRegulators" ->
          Replace[OptionValue["DecayingRegulators"], Automatic -> $ntDefaultDecayingRegulators],
        "MatsubaraFiniteExtent" -> OptionValue["MatsubaraFiniteExtent"],
        "HoistLoopConstLookups" -> TrueQ[OptionValue["HoistLoopConstLookups"]],
        "Hoist" -> TrueQ[OptionValue["Hoist"]],
        "PointArguments" -> (ntParamName /@ Flatten[{OptionValue["PointArguments"]}]),
        "ShareInterpolatorIndex" ->
          With[{v = OptionValue["ShareInterpolatorIndex"]},
            Which[ListQ[v], v, TrueQ[v], OptionValue["Dressings"], True, {}]],
        "SharedGrids" -> OptionValue["SharedGrids"],
        "RealProbe" -> TrueQ[OptionValue["RealProbe"]],
        "PruneRealTraces" -> TrueQ[OptionValue["PruneRealTraces"]],
        "ComplexRuntimeProjection" -> (TrueQ[OptionValue["ComplexRuntimeProjection"]] || endProject),
        "ComplexEndProjection" -> endProject,
        "RealOutput" -> TrueQ[OptionValue["RealOutput"]],
        "Constant" -> OptionValue["Constant"],
        "TraceTables" -> ntTraceTableOption[OptionValue["TraceTables"]],
        "CoordinateArgNames" -> OptionValue["CoordinateArgs"]|>]];

ntResolveIncludeDir[dir_] := dir /. Automatic :> resolveIncludeDir[];

(* the frame substitution ntSP/ntSPS/ntVec[q,i] -> components, shared by the diagram coefficients,
   the dressed-numerator option coefficients and the diagonal-dressing scales. *)
ntResolveFrame[s_, frame_] :=
  s /. {ntSP[x_, y_] :> resolveComponents[x, frame] . resolveComponents[y, frame],
        ntSPS[x_, y_] :> Rest[resolveComponents[x, frame]] . Rest[resolveComponents[y, frame]],
        ntVec[q_, i_Integer] :> resolveComponents[q, frame][[i + 1]]};

(* ---- STAGE 2: frame spec + component table ----------------------------------------------------
   Timed as one block: each frame-spec test runs a Simplify sweep over the whole frame, and a
   general frame pays all of them before numericComponents starts. *)
ntFrameSpec[k_, components_, userSymDefs_] :=
  Module[{args = k["Args"], frame = k["Frame"], env = k["Env"], mask, fillArgs, ncomp, symDefs,
          pf, ad, ug},
    mask = Association @ KeyValueMap[#1 -> frameMask[resolveComponents[#1, frame]]&, env];
(* scalars the fill needs *)
    fillArgs = Select[args, # =!= Global`k&];
    With[{ntT = First @ AbsoluteTiming[
(* WHICH PARAMETRISATION THE FLOW GETS, most compact first. All three produce the same {components,
   symbol defs, unit groups} triple; they differ only in how the LOOP momentum is written, and that
   decides how big every polynomial downstream is.

     polyFrameSpec[uc]        explicit user "Components". Taken verbatim (polynomialised for any
                              Sqrt/trig). No unit groups — the caller owns the parametrisation.
     unitLoopFrameSpec        the compact vacuum symmetric-point case: BOTH the externals and the
                              loop ride opaque unit-direction symbols with a ΣU²=1 constraint, so a
                              denominator collapses to `l0² + l1²` instead of an angle polynomial.
     unitLoopMixedFrameSpec   the loop rides unit directions but the externals are NUMERIC vectors
                              (a general external configuration, or finite T where the heat bath
                              picks out slot 0); an external that is a magnitude times a unit
                              direction rides one too. Far more compact than the fallback.
     polyFrameSpec[frame]     the general fallback: every component a polynomial in the frame's
                              scalars, no unit constraint. Always correct, never compact.

   The ORDER is the specification: each test is strictly narrower than the next, so the first that
   qualifies is the most compact one available. NT_NO_UNIT_GROUPS disables both unit-loop branches
   (tests/gen/gen_lambda3d_small_numeric.wls builds its control that way). *)
      {pf, ad, ug} =
        Which[
          components =!= Automatic,
            Append[polyFrameSpec[components], {}],
          unitLoopOkQ[frame, Global`p, Global`l1],
            unitLoopFrameSpec[frame, Global`p, Global`l1],
          unitLoopMixedOkQ[frame, Global`l1],
            unitLoopMixedFrameSpec[frame, Global`l1],
          True,
            Append[polyFrameSpec[frame], {}]
        ];
      symDefs = Join[ad, userSymDefs];
      ncomp = numericComponents[env, pf, symDefs, ug];]},
      ntLog["[prof] numericComponents + frame spec: ", ntT, " s"]];
    ntStageResult["ntFrameSpec", {"Args", "Frame", "Env", "Mask", "FillArgs", "NComp", "SymDefs"},
      <|"Args" -> args, "Frame" -> frame, "Env" -> env, "Mask" -> mask, "FillArgs" -> fillArgs,
        "NComp" -> ncomp, "SymDefs" -> symDefs|>]];

(* The Matsubara frequency, in two forms. `MatsubaraSym` is the SYMBOL, used by the Mathematica-side
   evenness test and finite-extent partition. `MVarIdx` is its Poly variable index, used only by the
   generator to prove evenness of the TRACES. -1 is not an error: a purely SCALAR integrand has no
   momentum components, yet still depends on the frequency through its coefficient (denominators,
   regulator arguments). The lookup therefore spans the frame's symbols AND the fill arguments. *)
mkGenerateKernel::matsubaravar = "\"MatsubaraVar\" -> `1` names neither a frame symbol nor a kernel fill argument, so no evenness check was run and no Matsubara trait will be emitted. The frame's symbols are: `2`, the fill arguments are: `3`. (The integration-variable name DiFfRG uses, e.g. \"f\", is often NOT the frame symbol, e.g. \"f0\" — this option wants the frame symbol.)";

ntMatsubaraSymbol[mv_, usyms_, fillArgs_] :=
  Module[{matsubaraSym, mVarIdx},
    matsubaraSym =
      If[mv === None || mv === Automatic,
        None,
        With[{cands = Select[Join[usyms, fillArgs], SymbolName[#] === ToString[mv]&]},
          If[cands === {}, $Failed, First[cands]]]];
(* A name that matches nothing is reported loudly, not turned into a quiet None: otherwise the
   caller gets a valid kernel without the requested optimisation and no way to tell. *)
    If[matsubaraSym === $Failed,
      Message[mkGenerateKernel::matsubaravar, mv, usyms, fillArgs];
      matsubaraSym = None];
    mVarIdx =
      If[matsubaraSym === None,
        -1,
        With[{pos = Position[usyms, matsubaraSym, {1}]}, If[pos === {}, -1, pos[[1, 1]] - 1]]];
    If[matsubaraSym =!= None,
      ntLog["[matsubara] frequency symbol ", matsubaraSym, " = ",
        If[mVarIdx >= 0,
          "Poly var " <> ToString[mVarIdx] <> " — trace evenness will be proven at generation time",
          "not a momentum-component variable (scalar integrand) — the traces carry no Poly " <>
            "variable, so the traits are decided entirely here"]]];
    ntStageResult["ntMatsubaraSymbol", {"MatsubaraSym", "MVarIdx"}, <|"MatsubaraSym" -> matsubaraSym, "MVarIdx" -> mVarIdx|>]];

(* ---- STAGE 3: per-generation reset ------------------------------------------------------------
   Every net-builder memo depends on generation-fixed state ($ntDressResolve, env, mask, frame), so
   all of them are cleared at the start of each generation. Assigns Block'd globals of the driver;
   returns the harvesters of the fresh diagonal-dressing and scalar-dressing (ntDressedNum)
   interners, whose tables are read after the net build (an id is the 0-based position). *)
ntResetGeneration[env_, mask_, frame_] :=
  Module[{diagDrHarvest, drHarvest},
    $ctCache = <||>;
    $dsCache = <||>;
    $odCache = <||>;
    $dslCache = <||>;
    $ntColZeroCache = <||>;
(* the generation-fixed half of every net-builder memo key, hashed ONCE here instead of on each
   (recursive) call. Covers everything those builders read besides the expression and its ids. *)
    $ctCtx = Hash[{env, mask, frame}];
    {$diagDrIntern, diagDrHarvest} = ntMkIntern[];
    {$drIntern, drHarvest} = ntMkIntern[];
(* frame resolver for dressed-numerator option coefficients (compileDirac → dressedSlotStr) *)
    $ntDressResolve = Function[s, ntResolveFrame[s, frame]];
    ntStageResult["ntResetGeneration", {"DiagDrHarvest", "DrHarvest"},
      <|"DiagDrHarvest" -> diagDrHarvest, "DrHarvest" -> drHarvest|>]];

(* ---- STAGE 4: net build -----------------------------------------------------------------------
   One diagram -> its net records {colNet, cores, coeff, rest, factorIds, factorComp} (ntBuildNets
   destructures them by these names). A record's net index is `base` + its position in the returned
   list; factor ids are net indices.
   Each diagram is a Lorentz/Dirac trace x a colour factor x a dressing coefficient.
   An ENTRY is {colNet, cores, scal, rest} (splitColourGroups' shape); ntLorentzEntry wraps one
   colour-free Lorentz net {net, scal} as such. *)
ntLorentzEntry[netScal_List] := {"SUNNet{}", {netScal[[1]]}, netScal[[2]], {{"", 1}}};

mkGenerateKernel::scalarleak = "Diagram `1`: a non-numeric factor `2` reached the generator scalar coefficient (a Lorentz tensor that was not resolved by the net builder, e.g. an un-anchored metric contraction). It would be emitted as undeclared C++. Aborting; fix the net build (compileLorentz) so the contraction folds numerically.";

ntDiagramRecords[diag_, d_, base_, env_, mask_, frame_] :=
  Module[{coeff, colBr, constAcc = {}, pureLorAcc = {}, diracComps = {}, recs = Internal`Bag[],
          nRec = 0, emit, scalarleakCheck, nDir, hasLor, factorComps, factorIds = {}},
(* cache this diagram's canonicalisation rules for ntCanonIds (see there) — one Dispatch per
   diagram instead of one Normal[KeyDrop[...]] per compileLorentz/diracSlotStr call. *)
    $ntCanonIdsSrc = diag["Ids"];
    $ntCanonRules = Dispatch[Normal[KeyDrop[diag["Ids"], Keys[env]]]];
    coeff = ntResolveFrame[diag["Coeff"], frame];
(* A diagram with a vanishing coefficient (e.g. a truncation that sets a dressing to zero) contributes
   nothing: its nets would only form a trace group that the integrand multiplies by zero. *)
    If[MatchQ[coeff, 0 | 0.], Return[{}]];
(* A constant colour part in which every term vanishes (tr T^a = 0, ntSingleGeneratorLoopQ) zeroes
   the whole diagram: compileColourSum would return no branch and nothing would be emitted. Decide it
   here, before the Dirac and Lorentz net build pays for the components. *)
    With[{x = Expand[Times @@ Join @@ (#["Factors"] & /@ Select[diag["Components"], #["Constant"] &])]},
      If[x === 0 || AllTrue[If[Head[x] === Plus, List @@ x, {x}], ntSingleGeneratorLoopQ],
        Return[{}]]];
    Scan[
      Function[comp,
        If[comp["Constant"],
(* Constant SU(N) component (colour and/or flavour; each head carries its own rank N). The fold
   is COMPLEX (sun_value), so an imaginary non-abelian colour survives into the trace. A
   diagram may carry SEVERAL constant components (e.g. a colour AND a flavour trace): ACCUMULATE
   all factors and compile their product once after the loop (colBr), since a component may be a
   PLUS (e.g. the Fierz flavour structure δδ - 4·T·T) with no single-net representation. *)
          constAcc = Join[constAcc, comp["Factors"]],
(* Non-constant component. The DISCONNECTED components of ONE diagram MULTIPLY — they are NOT
   separate summed diagrams. Collect them for the post-loop assembly. Route by structure:
     - any colour (entangled in a Plus, or a top-level T^a × …) or a gamma chain: collect the
       component's splitColourGroups entries (DiracChain + Lorentz net per colour branch / chunked
       Lorentz net) as ONE Dirac/colour component in diracComps;
     - pure Lorentz (no colour, no gamma): accumulate factors — ALL pure-Lorentz components
       fold into ONE product net (disjoint ids make the C++ contract_factors multiply them). *)
          If[hasColourQ[comp["Factors"]] || !FreeQ[comp["Factors"], _ntGamma | _ntGamma5 | _ntC | _ntDeltaDirac | _ntDressedNum | _ntDiracSlot],
            AppendTo[diracComps, ntProfTimed["splitColourGroups", splitColourGroups[comp["Factors"], diag["Ids"], env, mask]]],
            pureLorAcc = Join[pureLorAcc, comp["Factors"]]]]],
      diag["Components"]];
(* A component whose every colour branch vanished (splitColourGroups returned no entry) is a zero
   factor of the product, so the whole diagram is zero. Without this the assembly below would read the
   empty component as a unit net. *)
    If[MemberQ[diracComps, {}], Return[{}]];
(* The diagram's CONSTANT colour/flavour part, as a list of {netString, scalar} branches — one
   branch unless a constant component was a sum. Colour folds to a scalar (sun_value -> Cx)
   and the generator already sums colour by emitting several nets into one group, so a summed
   colour component costs one extra net record per branch and needs no C++ support. *)
    colBr =
      If[constAcc === {},
        {{"SUNNet{}", 1}},
        ntProfTimed["compileColourSum", compileColourSum[Times @@ constAcc, diag["Ids"]]]];
(* ---- assemble the diagram's nets from its non-constant components -----------------------------
   A diagram with K disconnected non-constant components is a PRODUCT of K independent closed
   scalars (each a Dirac/colour trace or a pure-Lorentz scalar): `coeff * Times @@ toks`.
   ALL pure-Lorentz components fold into ONE product factor; each
   Dirac/colour component is its own factor. Two regimes:
     - <= 1 non-constant factor: the additive path. The single Dirac component's entries
       (colour folded, GlobalCollect-fusible) OR the single combined pure-Lorentz product net is
       emitted with netCoeff = coeff*scal.
     - >= 2 factors: FACTORED product. One Dirac component is the additive BASE (traceRef[gi],
       netCoeff = coeff*scal); every other component is emitted as its own fused trace GROUP
       (its per-entry scalar folded into the net, its colour folded by the group sum) and tagged
       with a factor id. The base carries the list of factor ids; the assembly multiplies in
       Π traceRef[factor groups] — P computed ONCE per component, no trace-polynomial blow-up.
   scalarleakCheck: each entry's restNet scalars (e[[4]] {restStr,scal}) become the generator's
   `dsc[]` numeric constants — a symbolic Lorentz tensor the net builder failed to fold would be
   CForm'd into undeclared C++. Catch it loudly, with the offender. *)
    nDir = Length[diracComps];
    hasLor = pureLorAcc =!= {};
    scalarleakCheck =
      Function[es,
        Do[
          Module[{badS = FirstCase[ee[[4]], {_, s_} /; !NumericQ[s] :> s, Missing[]]},
            If[!MissingQ[badS],
              Message[mkGenerateKernel::scalarleak, d, badS];
              Abort[]]],
          {ee, es}]];
    emit = Function[rec, Internal`StuffBag[recs, rec]; nRec++];
    If[nDir + Boole[hasLor] <= 1,
      (* ---- single non-constant factor (or none): additive path ---- *)
      Module[{
        baseEntries =
          Which[
            nDir == 1,
              diracComps[[1]],
            hasLor,
              ntLorentzEntry /@ ntProfTimed["chunkLorentz", chunkLorentz[Times @@ pureLorAcc, diag["Ids"], env, mask]],
            True,
              {}]},
        scalarleakCheck[baseEntries];
        Do[
          emit[{mergeColNet[cb[[1]], e[[1]]], e[[2]], coeff cb[[2]] e[[3]], e[[4]], None, None}],
          {cb, colBr},
          {
            e,
            If[baseEntries === {},
              {ntLorentzEntry[{"konst(1.0)", 1}]},
              baseEntries]}]],
(* ---- >= 2 factors: factored product of disconnected components ----
   EVERY non-constant component becomes its OWN fused trace group: its colour-branch entries
   are summed WITHIN the group (GlobalCollect-style, colour folded by the group sum, the entry
   scalar folded into the net) so the group trace IS the component scalar. The diagram then
   contributes ONE additive ANCHOR term = coeff * colv(col) * Π(component group traces).
   Each component stays exactly ONE trace; splitting its entries into singletons would defeat
   colour-channel fusion and explode the trace count. *)
      factorComps =
        If[hasLor,
          Append[diracComps, {ntLorentzEntry[compileLorentz[Times @@ pureLorAcc, diag["Ids"], env, mask]]}],
          diracComps];
      Do[
        Module[{compEntries = factorComps[[ci]], fid = base + nRec},
          scalarleakCheck[compEntries];
          (* here the entry scalar e[[3]] is folded into the rest scalars below, so it must be
             numeric too *)
          Do[If[! NumericQ[ee[[3]]], Message[mkGenerateKernel::scalarleak, d, ee[[3]]]; Abort[]],
            {ee, compEntries}];
          AppendTo[factorIds, fid];
          Do[emit[{e[[1]], e[[2]], 1, ({#[[1]], #[[2]] e[[3]]}&) /@ e[[4]], None, fid}], {e, compEntries}]
        ],
        {ci, 1, Length[factorComps]}];
(* the anchor: a trivial unit net carrying the diagram coeff, the constant colour branch
   (folded once, via the group sum colv(net)*1), and the list of component factor ids.
   ONE anchor per colour branch — each is an independent additive term
   coeff·scal_b·colv(net_b)·Π(factor traces), and they all reference the SAME factorIds,
   so the expensive component traces are computed once and shared. *)
      Do[emit[{cb[[1]], {"konst(1.0)"}, coeff cb[[2]], {{"", 1}}, factorIds, None}], {cb, colBr}]];
    Internal`BagPart[recs, All]];

(* All diagrams -> the per-net columns (0-based net index = list position - 1). The accumulators
   are BAGS: Append copies, so N appends would be O(N^2) in the net count (often ~30x the diagram
   count). FactorCompOf maps a factor net to its component id. *)
ntBuildNets[diagrams_, env_, mask_, frame_, harvest_] :=
  Module[{bCoreNets = Internal`Bag[], bRestScalars = Internal`Bag[], bColourNets = Internal`Bag[],
          bNetCoeff = Internal`Bag[], bFactorIdsOf = Internal`Bag[], bFactorNets = Internal`Bag[],
          nNet = 0, factorCompOf = <||>, store, res},
    store =
      Function[{colNet, cores, coeff, rest, factorIds, factorComp},
        Internal`StuffBag[bCoreNets, cores];
        Internal`StuffBag[bRestScalars, rest];
        Internal`StuffBag[bColourNets, colNet];
        Internal`StuffBag[bNetCoeff, coeff];
        Internal`StuffBag[bFactorIdsOf, factorIds];
        If[factorComp =!= None,
          Internal`StuffBag[bFactorNets, nNet];
          factorCompOf[nNet] = factorComp];
        nNet++];
(* The net build itself is bound here, not passed as an ntLog argument: it is the work, not a
   diagnostic. See ntExportCpp for why load-bearing work must stay outside ntLog. *)
    $ntProf = <||>;
    With[{ntT =
      First @
        AbsoluteTiming[
          Block[{$ntProfOn = TrueQ[$NumTracerVerbose]},
            MapIndexed[
              Function[{diag, di},
                Scan[Apply[store], ntDiagramRecords[diag, di[[1]] - 1, nNet, env, mask, frame]]],
              diagrams]]]},
      ntLog["[prof] per-diagram net-build (", Length[diagrams], " diagrams): ", ntT, " s"]];
    ntProfReport["[prof]   net-build part "];
    res =
      <|"CoreNets" -> Internal`BagPart[bCoreNets, All],
        "RestScalars" -> Internal`BagPart[bRestScalars, All],
        "ColourNets" -> Internal`BagPart[bColourNets, All],
        "NetCoeff" -> Internal`BagPart[bNetCoeff, All],
        "FactorIdsOf" -> Internal`BagPart[bFactorIdsOf, All],
        "FactorNets" -> Internal`BagPart[bFactorNets, All],
        "FactorCompOf" -> factorCompOf,
        "DiagDrExprs" -> harvest["DiagDrHarvest"][],
        "DrAtoms" -> harvest["DrHarvest"][]|>;
(* memo sizes should track the number of DISTINCT Dirac/Lorentz structures, not the call count;
   if they grow with the call count, a memo has stopped hitting. *)
    ntLog["[prof]   memo sizes: compileLorentz ", Length[$ctCache], " | orderDiracLoops ", Length[$odCache], " | dressedSlotStr ", Length[$dsCache], " | diracSlotStr ", Length[$dslCache], " (nets ", nNet, ")"];
    ntStageResult["ntBuildNets",
      {"CoreNets", "RestScalars", "ColourNets", "NetCoeff", "FactorIdsOf", "FactorNets", "FactorCompOf",
       "DiagDrExprs", "DrAtoms"}, res]];

ntDiagDressedQ[colourNets_] := AnyTrue[colourNets, StringContainsQ[#, ".diag"]&];

(* ---- per-component diagonal dressings (ntSUNDiag{Fund,Adj}) ----------------------------------
   A diagram whose colour net carries a diag factor folds (via the validated C++ engine,
   sun_value_dressed, run through the build-time seam) to a SUNPoly Σ_t coeff_t Π D^{dr}, where
   each dr names a distinct SCALAR runtime dressing (the surviving/named components; dropped ones
   vanish from the sum). Since the dressings are runtime, the colour can't be a compile-time
   constant baked into the trace: instead we (a) replace the diagram's colour net by the IDENTITY
   (so the generator folds colv=1 and the trace stays colour-free), and (b) build a runtime token
   `Σ_t coeff_t Π name(scale)` — ordinary scalar-dressing tokens — multiplied into the integrand.
   The Dirac/Lorentz trace is still computed ONCE, not a diagram per component.
   A token that comes back as a plain NUMBER (a pure pin such as {1 -> 1/2, 2 -> -1/2}) is no runtime
   dressing: it is folded into the net's coefficient and the token reset to 1, so the net groups like
   an undressed one. FACTOR nets are excluded: their coefficient is 1 by construction and their token
   is applied through FactorGroupsOf (ntAssembleIntegrand), so folding it would drop it. *)
ntApplyDiagDressings[colourNets_, diagDrExprs_, netCoeff_, factorNets_, frame_, incDir_] :=
  Module[{nets = colourNets, drx = diagDrExprs, coeff = netCoeff,
          colourDressingToken = Table[1, {Length[colourNets]}], dressedIdx, folded},
    dressedIdx = Select[Range[Length[nets]], StringContainsQ[nets[[#]], ".diag"]&];
    If[dressedIdx =!= {},
      (* whole-list Part assignments: a per-net write into the unpacked token list is O(n^2) *)
      colourDressingToken[[dressedIdx]] =
        Function[p,
          Total[
            Function[term,
                (term[[1]] + I term[[2]]) *
                  (Times @@ (ntResolveFrame[drx[[# + 1]], frame]& /@ term[[3]]))
              ] /@ p]] /@ ntFoldDiagColourNets[nets[[dressedIdx]], incDir];
      nets[[dressedIdx]] = "SUNNet{}";
      folded = Complement[Select[dressedIdx, NumericQ[colourDressingToken[[#]]]&], factorNets + 1];
      If[folded =!= {},
        coeff[[folded]] = coeff[[folded]] colourDressingToken[[folded]];
        colourDressingToken[[folded]] = 1];
      ntLog["[prof] diagonal-dressed diagrams: ", Length[dressedIdx], " (per-component colour-sum folded via sun_value_dressed seam; ",
        Length[folded], " constant token(s) folded into the coefficient)"]
    ];
    ntStageResult["ntApplyDiagDressings", {"ColourNets", "ColourDressingToken", "NetCoeff"},
      <|"ColourNets" -> nets, "ColourDressingToken" -> colourDressingToken, "NetCoeff" -> coeff|>]];

(* ---- STAGE 5: trace grouping ------------------------------------------------------------------
   Group diagrams (0-based) into traces. Colour is folded numerically into the generator polynomial,
   so diagrams FUSE and the kernel evaluates ~one polynomial per Feynman graph. ntAssembleIntegrand
   multiplies each group's trace by its REPRESENTATIVE's coefficient and colour token, so diagrams
   fuse exactly when they share both: the key is {netCoeff, colourDressingToken} (a diag-dressed
   diagram's runtime colour-sum token rides the key). GatherBy is stable, so with no tokens the
   partition and its order are those of netCoeff alone.
   Factored diagrams (factorIdsOf =!= None — a trace times disconnected factor components) stay
   singletons: each carries a per-diagram multiplicative trace, so it must not fuse with another
   diagram's entries.
   The FACTOR nets (P, indices in factorNets) are EXCLUDED from the additive groups and appended as
   their own trace groups at the tail — generated as traces but referenced only multiplicatively via
   factorIdsOf, never summed into the integrand. NAdditiveGroups marks the additive/factor boundary;
   FactorGroupsOf maps a
   factor COMPONENT id to the list of {colour token, (0-based) trace-group ordinal} pairs it was
   split into — one per distinct token, see the GatherBy below. *)
ntGroupTraces[netCoeff_, colourDressingToken_, factorIdsOf_, factorNets_, factorCompOf_] :=
  Module[{fusable, singletons, additivePos, factorPos = (# + 1)& /@ factorNets, additiveGroups,
          factorGroups, nAdditiveGroups},
    additivePos = Complement[Range[Length[netCoeff]], factorPos];
    fusable = Select[additivePos, factorIdsOf[[#]] === None&];
    singletons = Select[additivePos, factorIdsOf[[#]] =!= None&];
    additiveGroups =
      Join[
        (# - 1)& /@
          If[colourDressingToken === ConstantArray[1, Length[colourDressingToken]],
            GatherBy[fusable, netCoeff[[#]]&],   (* no token anywhere: the single key is 2.4x cheaper *)
            GatherBy[fusable, {netCoeff[[#]], colourDressingToken[[#]]}&]],
        List /@ (singletons - 1)];
(* Each disconnected factor COMPONENT fuses into trace groups gathered by {component, COLOUR
   TOKEN}. A diag-dressed entry carries a runtime colour-sum token, which the assembly can only
   apply to a whole group; gathering by component alone would silently drop it. Per component:
       scalar = Σ_t token_t · traceRef[subgroup_t]     ( = Σ_entries token_e · trace_e )
   GatherBy is stable, so with a single token (all undressed flows) this yields one group per
   component, in order. factorNets are 0-based net indices. *)
    factorGroups = GatherBy[factorNets, {factorCompOf[#], colourDressingToken[[# + 1]]}&];
    nAdditiveGroups = Length[additiveGroups];
    ntStageResult["ntGroupTraces", {"Groups", "NAdditiveGroups", "FactorGroupsOf"},
      <|"Groups" -> Join[additiveGroups, factorGroups],
        "NAdditiveGroups" -> nAdditiveGroups,
(* One component maps to a LIST of {token, group ordinal} pairs, one per distinct token. *)
        "FactorGroupsOf" ->
          Merge[
            MapIndexed[
              (factorCompOf[#1[[1]]] -> {colourDressingToken[[#1[[1]] + 1]], nAdditiveGroups + #2[[1]] - 1})&,
              factorGroups],
            Identity]|>]];

(* ---- STAGE 6: integrand -----------------------------------------------------------------------
   Trace reference: the kernel calls the independent tr_i(fenv). *)
ntTraceRef[nsHome_] := nsHome <> "::tr" <> ToString[#] <> "(fenv)"&;

(* The dressing coefficient stays FACTORED in `netCoeff` (COEN CSEs it), so each group is one
   collected kinematic trace × its dressing — not a flat polynomial.
   Sum the ADDITIVE groups only (1..nAdditiveGroups); the factor groups after them are referenced
   multiplicatively via factorIdsOf, each computed ONCE as a separate trace. *)
ntAssembleIntegrand[groups_, nAdditiveGroups_, factorGroupsOf_, netCoeff_, colourDressingToken_, factorIdsOf_, traceRef_] :=
  ntStageResult["ntAssembleIntegrand", {"Integrand"},
    <|"Integrand" ->
      Sum[
        With[{rep = groups[[gi, 1]]},
          netCoeff[[rep + 1]] * colourDressingToken[[rep + 1]] *
            If[factorIdsOf[[rep + 1]] === None,
              1,
(* Each factor component contributes Σ_t token_t · traceRef[subgroup_t]. *)
              Times @@ (
                Function[cid, Total[(First[#] traceRef[Last[#]])& /@ factorGroupsOf[cid]]] /@
                  factorIdsOf[[rep + 1]])
            ] * traceRef[gi - 1]],
        {gi, nAdditiveGroups}]|>];

(* ---- k-only dressing-lookup hoisting ("HoistLoopConstLookups") -----------------------------
   A lookup whose argument contains NO integration variable and NO grid coordinate is a LAUNCH
   CONSTANT: Zc[k] or ZA[(1+k^6)^(1/6)] is the same number for every thread of a map() launch,
   yet each thread pays the full coordinate transform (a fp64 log1p/log+asinh) plus the spline
   evaluation for it. Replace each DISTINCT such call, in the integrand and in the dressing atoms,
   with a scalar kernel parameter nthk<i>, evaluated once on the host by the generated static helper
   ntHoisted() (see ntKernelSignature) that the DiFfRG-side wrapper calls before launching.
   Applied to the integrand BEFORE the complex-branch split, so all #if branches see the same
   substitution and the kernel signature is branch-independent.
   NOT bit-identical (host libm vs device libdevice differ in the last ulp). Opt-in;
   MakeNTKernelDiFfRG enables it after checking the dressing types are DiFfRG interpolators. *)
ntHoistLoopConstLookups[integrand_, args_, dress_, enabled_, drAtoms_List] :=
  Module[{expr = integrand, atoms = drAtoms, hoistCalls = {}, hoistSyms = {}},
    If[enabled && dress =!= {},
      Module[{loopSyms = DeleteCases[args, Global`k], dressPat},
(* "Dressings" may arrive as strings (DiFfRG_compat derives them from the parameter list); in the
   integrand the calls carry SYMBOL heads, so normalise before matching. *)
        dressPat = Alternatives @@ (If[StringQ[#], Symbol["Global`" <> #], #]& /@ dress);
        hoistCalls =
          DeleteDuplicates @
            With[{loopPat = Alternatives @@ loopSyms},
              Cases[{expr, atoms}, (d : dressPat)[a_] /; FreeQ[a, loopPat], {0, Infinity}]];
        If[hoistCalls =!= {},
          hoistSyms = Table[Symbol["Global`nthk" <> ToString[i - 1]], {i, Length[hoistCalls]}];
          expr = expr /. Thread[hoistCalls -> hoistSyms];
          atoms = atoms /. Thread[hoistCalls -> hoistSyms];
          ntLog["[khoist] hoisted ", Length[hoistCalls],
            " loop-constant dressing lookup(s) to host-evaluated kernel parameters"]]]];
    ntStageResult["ntHoistLoopConstLookups", {"Integrand", "DrAtoms", "HoistCalls", "HoistSyms"},
      <|"Integrand" -> expr, "DrAtoms" -> atoms, "HoistCalls" -> hoistCalls, "HoistSyms" -> hoistSyms|>]];

(* ---- STAGE 7: kernel lowering ----------------------------------------------------------------- *)

(* NB: deliberately NO `using std::complex;` — unqualified complex<double> resolves to the
   support namespace's `complex` alias, so a device support header can substitute a device-safe
   complex (nvcc silently miscompiles std::complex arithmetic to 0 in device code).
   The fenv setup block: declare fenv, (dressed only) compute each dressing atom into dr_<id>,
   and fill. Kinematic angle defs (kept symbolic in the
   dressing) are emitted once as named temporaries. *)
ntKernelPreamble[angleDefs_, fillArgs_, drAtoms_, hasDr_, nsHome_, supportNs_, lookups_] :=
  Module[{angleDecls, coreBlock},
    angleDecls = ("const " <> $ntRealT <> " " <> SymbolName[First[#]] <> " = " <> cppFlat[Last[#]] <> ";")& /@ angleDefs;
    coreBlock =
      {
        $ntRealT <> " fenv[(" <> nsHome <> "::nenv) > 0 ? (" <> nsHome <> "::nenv) : 1];",
        Sequence @@
          If[hasDr,
            ntDrDecls[drAtoms, cppFlat[# /. lookups["Rules"]]&],
            {}],
        With[{
          fillCallArgs =
            If[hasDr,
              Join[SymbolName /@ fillArgs, ntDrArgNames[drAtoms]],
              SymbolName /@ fillArgs]},
          nsHome <> "::fill(fenv, " <> StringRiffle[fillCallArgs, ", "] <> ");"]};
(* DRESSED: the dr_<id> dressing expressions can reference the derived kinematic angles, so the
   angle decls must precede the fenv block. NON-dressed: fenv first, then the angle decls. *)
    ntStageResult["ntKernelPreamble", {"Preamble", "AngleDecls"},
      <|"Preamble" ->
          StringRiffle[
(* the shared lookups (ntShareGridLookups) can take the angles as arguments, so they follow them; they
   are not part of "AngleDecls", which the probe reuses without any interpolators in scope *)
            If[hasDr,
              Join[ntSupportUsings[supportNs], angleDecls, lookups["Decls"], coreBlock],
              Join[ntSupportUsings[supportNs], coreBlock, angleDecls, lookups["Decls"]]],
            "\n"],
        "AngleDecls" -> angleDecls|>]];

ntMkParam[nm_, ty_] := <|
    "Name" ->
      If[StringQ[nm],
        nm,
        SymbolName[nm]],
    "Type" -> ty,
    "Const" -> True,
    "Reference" -> True
  |>;

(* Parameter lists of kernel(), constant() and ntHoisted(), and the fill() signature. Every
   dressing — including the named per-component diagonal dressings (ntSUNDiag{Fund,Adj}) — is an
   ordinary scalar interpolator kernel parameter. *)
ntKernelSignature[o_, args_, fillArgs_, hoistCalls_, hoistSyms_, hasDr_, drAtoms_] :=
  Module[{sigArgs, runtimeParams, kernelParams, constParams, hoistFnStr, fillArgSig, dressTy = o["DressingType"],
          scalarParamNames = o["ScalarParamNames"], adNames = o["ADNames"], parameterOrder = o["ParameterOrder"]},
(* the hoisted k-only lookup values ride at the END of the parameter list, so the DiFfRG wrapper
   can append them after the dressings without disturbing any existing argument position. The
   loop-independent constant() is called with the same argument tail (tuple_cat(pos, m_args)), so
   it must accept them too — unused there.
   A scalar that is BOTH a runtime parameter and a frame coordinate (e.g. the temperature T at
   finite T, with an external leg pinned to vec[p,0] = pi T) must be declared once. Drop it from the
   ARGS side only: constParams and ntHoisted are also built from the scalars, and fillArgs keeps
   the full args since the frame needs the symbol.
   Default order is scalars then dressings. A backend with a positional ABI supplies ParameterOrder;
   MakeNTKernelDiFfRG passes DiFfRG's Parameters order to match the integrator's forwarded tuple. *)
    sigArgs = DeleteCases[args, a_ /; MemberQ[scalarParamNames, ntParamName[a]]];
    runtimeParams =
      With[{runtimeNames = Join[o["ScalarParams"], o["Dressings"]]},
        With[{orderedEntries =
            If[parameterOrder === Automatic,
              runtimeNames,
              Join[
                Select[
                  parameterOrder,
                  MemberQ[
                    ToString /@ runtimeNames,
                    ToString[If[AssociationQ[#], #["Name"], #]]
                  ] &
                ],
                Select[
                  runtimeNames,
                  !MemberQ[
                    ToString /@ (If[AssociationQ[#], #["Name"], #] & /@ parameterOrder),
                    ToString[#]
                  ] &
                ]
              ]
            ]},
          Map[
            Function[entry,
              ntMkParam[
                If[AssociationQ[entry], entry["Name"], entry],
                ntRuntimeParamType[entry, adNames, scalarParamNames, dressTy]
              ]
            ],
            orderedEntries
          ]
        ]
      ];
    runtimeParams = ntExplicitTemplates[ntAssertADTyped[runtimeParams, adNames]];
    kernelParams = Join[ntMkParam[#, $ntRealT]& /@ sigArgs, runtimeParams, ntMkParam[#, $ntRealT]& /@ hoistSyms];
(* The loop-independent `constant` is called by DiFfRG as constant(pos..., k, scalars..., dressings...),
   where pos is the FULL coordinate tuple of the flow's grid (quadrature_integrator.hh builds
   full_args = tuple_cat(coordinates.forward(idx), m_args)), so every grid coordinate must be a
   parameter (see ConstArgQ). `args` lists coordinates before k, so filtering preserves the order
   DiFfRG passes them in. *)
    constParams = Join[ntMkParam[#, $ntRealT]& /@ Select[args, o["ConstArgQ"]], runtimeParams, ntMkParam[#, $ntRealT]& /@ hoistSyms];
(* the host-side evaluator for the hoisted k-only lookups. The DiFfRG wrapper (patched by
   DiFfRG_compat.m) calls it once per map()/get() invocation and appends its results to the
   integrator call, in hoistSyms order. The lookups are plain `h(x)` calls: a DiFfRG interpolator's
   operator() picks the host or device buffer itself, so this un-decorated (host) function reads
   the host mirror. Same lowering as in-kernel, so results differ only in last-ulp rounding. *)
    hoistFnStr =
      If[hoistCalls === {},
        None,
        Module[{hkSig, vals},
          hkSig = ntTemplatedSignature[Join[
            ntMkParam[#, $ntRealT]& /@ Select[args, # === Global`k&],
            runtimeParams]];
          vals = (SymbolName[Head[#]] <> "(" <> cppFlat[#[[1]]] <> ")")& /@ hoistCalls;
          hkSig[[1]] <> "static device::array<" <> $ntRealT <> ", " <> ToString[Length[hoistCalls]] <> "> ntHoisted(" <>
            hkSig[[2]] <> ")\n{\n  " <>
            StringRiffle[ntSupportUsings[o["SupportNamespace"]], "\n  "] <> "\n  return {{" <>
            StringRiffle[vals, ",\n    "] <> "}};\n}"]];
(* [[maybe_unused]]: a frame may not reference every fill() argument (e.g. an angle or dressing atom
   that only some diagrams use), so mark each parameter to keep the emitted kernel -Wunused-clean.
   Dressed kernels: fill() also takes one `double dr_<id>` per dressing atom — the kernel body
   computes the atom's value (regulators / interpolators in scope there) and passes it. *)
    fillArgSig = StringRiffle[("[[maybe_unused]] " <> $ntRealT <> " " <> SymbolName[#])& /@ fillArgs, ", "];
    If[hasDr,
      fillArgSig = fillArgSig <> StringJoin[(", [[maybe_unused]] " <> $ntRealT <> " " <> #)& /@ ntDrArgNames[drAtoms]]];
    ntStageResult["ntKernelSignature", {"KernelParams", "ConstParams", "HoistFn", "FillArgSig"},
      <|"KernelParams" -> kernelParams, "ConstParams" -> constParams, "HoistFn" -> hoistFnStr,
        "FillArgSig" -> fillArgSig|>]];

MakeNTKernel::nonnumeric = "the integrand is not numeric: it contains `1` Indeterminate/Infinity value(s), which would be emitted as bare Mathematica symbols in the generated C++ (e.g. `return Indeterminate;`). This almost always means a SINGULAR Gram at the chosen kinematics: the basis's structures are linearly dependent there, so the inverse metric, and every dual projector built from it, carries 0/0. Check Det[TBGetMetric[basis]] under the frame's kinematics (e.g. the symmetric point), and project with a restricted sub-basis whose Gram is non-degenerate. Offending value(s): `2`";

(* LOUD GUARD: the integrand must be numeric-valued before it is lowered to C++. A DEGENERATE input
   — most often a basis whose Gram is singular at the chosen kinematics, so its inverse metric (and
   hence every dual projector) carries 0/0 — leaves Indeterminate / ComplexInfinity / DirectedInfinity
   in the coefficients. FunKit's lowering prints those as bare identifiers (e.g.
   `return Indeterminate;`), and a differently-named leak could compile into a silently wrong
   kernel. Refuse rather than emit. *)
ntAssertNumericIntegrand[integrand_] :=
  With[{bad = Cases[integrand, Indeterminate | _DirectedInfinity | ComplexInfinity, {0, Infinity}]},
    If[bad =!= {},
      Message[MakeNTKernel::nonnumeric, Length[bad], Short[DeleteDuplicates[bad], 4]];
      Abort[]]];

(* FINITE-EXTENT PARTITION. The kernel is a flat sum of per-diagram terms, so classification is a
   Select, not a rewrite. Three outcomes:

     every term finite extent -> `matsubara_finite_extent` on the whole kernel (the pure-gauge case,
                                 and every flow while the quark is still 4D-regulated),
     no term finite extent    -> nothing; the Gaussian rule as before,
     MIXED                    -> emit BOTH halves as separate C++ entry points and let the
                                 integrator run each on the rule that suits it.

   The mixed case pays because term costs are very unequal: the expensive traces get the few exact
   modes, and only the unbounded terms run the full Gaussian rule. COEN's CSE is per-function, so
   each half computes only the traces and lookups it uses. *)
ntFiniteExtentPartition[integrand_, matsubaraSym_, decayRegs_, forced_] :=
  Module[{finiteExtent = False, split = False, finiteExtentPart = 0, tailPart = 0},
    Which[
      matsubaraSym === None, Null,
      forced =!= Automatic,
        finiteExtent = TrueQ[forced],
      True,
        Module[{terms, feT, tlT,
                hs = (If[Head[#] === Symbol, SymbolName[#], ToString[#]] & ) /@ Flatten[{decayRegs}]},
          terms = If[Head[integrand] === Plus, List @@ integrand, {integrand}];
          {feT, tlT} = Lookup[GroupBy[terms, TrueQ[ntFiniteExtentQ[#, matsubaraSym, hs]] &], {True, False}, {}];
          finiteExtent = (tlT === {}) && (feT =!= {});
          split = (feT =!= {}) && (tlT =!= {});
          If[split, finiteExtentPart = Total[feT]; tailPart = Total[tlT]];
          ntLog["[matsubara] ", Length[terms], " term(s), ", Length[feT], " of finite extent",
            If[split, " -- emitting a split kernel", ""]]]];
    ntStageResult["ntFiniteExtentPartition", {"FiniteExtent", "Split", "FiniteExtentExpr", "TailExpr"},
      <|"FiniteExtent" -> finiteExtent, "Split" -> split, "FiniteExtentExpr" -> finiteExtentPart,
        "TailExpr" -> tailPart|>]];

(* ---- LOOP-INVARIANT HOISTING ("Hoist") ----------------------------------------------------------
   For DiFfRG's integrators (kernel_has_pre in DiFfRG/physics/integration/hoist.hh). Next to every
   lowered `kernel(...)` definition this emits
     pre_reads     one flag per kernel() parameter: whether pre() reads it;
     pre(...)      the body's statements that depend neither on an excluded parameter nor on one
                   another that does, returned as a DiFfRG::device::tuple;
     post(P, ...)  the remaining statements, with the hoisted names bound from P; returns kernel().
   The integrator evaluates pre() once per radial node -- per (radial node, frequency node) for a
   finite-T flow -- and post() at every quadrature point. Excluded are every box variable but the
   radial (first) one, the external coordinates (the parameters before the first runtime parameter,
   after the frequency for a finite-T flow) and "PointArguments".
   It works on the lowered TEXT, which COEN emits as one `const T name = expr;` per line (shared
   lookups with a leading [[maybe_unused]]). Only such lines move; declarations, the fill() call and
   the return stay in post(). P holds only the values post() reads. *)

(* Split a parameter list at its top-level commas (template arguments contain commas too). *)
ntSplitTopLevel[str_String] :=
  Module[{depth = 0, cur = {}, out = {}},
    Do[
      Which[
        MemberQ[{"(", "<", "[", "{"}, c], depth++; AppendTo[cur, c],
        MemberQ[{")", ">", "]", "}"}, c], depth--; AppendTo[cur, c],
        c === "," && depth === 0, AppendTo[out, StringJoin[cur]]; cur = {},
        True, AppendTo[cur, c]],
      {c, Characters[str]}];
    If[cur =!= {}, AppendTo[out, StringJoin[cur]]];
    StringTrim /@ out];

ntIdentifiers[str_String] := StringCases[str, RegularExpression["[A-Za-z_][A-Za-z_0-9]*"]];

(* ---- scans of the kernel text -------------------------------------------------------------------
   The kernel text of a large flow is 10-100 MB, so these never take Characters[] of it or loop over it
   character by character: they read it through StringPosition over windows that double from 1 kB, and a
   scan costs the distance it covers. *)

(* Position (1-based) of the bracket closing the one opening at `open` (the character there is l). *)
ntMatchingBracket[text_String, open_Integer, {l_String, r_String}] :=
  Module[{n = StringLength[text], lo = open, w = 1024, depth = 0, seg, op, cl, pos, st, ord, acc, k},
    While[lo <= n,
      seg = StringTake[text, {lo, Min[n, lo + w - 1]}];
      op = StringPosition[seg, l][[All, 1]];
      cl = StringPosition[seg, r][[All, 1]];
      pos = Join[op, cl];
      st = Join[ConstantArray[1, Length[op]], ConstantArray[-1, Length[cl]]];
      ord = Ordering[pos];
      acc = depth + Accumulate[st[[ord]]];
      k = FirstPosition[acc, 0, None, {1}, Heads -> False];
      If[k =!= None, Return[lo - 1 + pos[[ord[[First[k]]]]], Module]];
      If[acc =!= {}, depth = Last[acc]];
      lo += w; w *= 2];
    Missing["Unbalanced", {l, r}]];

(* position (1-based) of the first character c at or after `from` *)
ntNextChar[text_String, from_Integer, c_String] :=
  Module[{n = StringLength[text], lo = from, w = 1024, p},
    While[lo <= n,
      p = StringPosition[StringTake[text, {lo, Min[n, lo + w - 1]}], c, 1];
      If[p =!= {}, Return[lo - 1 + p[[1, 1]], Module]];
      lo += w; w *= 2];
    Missing["NotFound", c]];

(* The excluded parameter names of a kernel with parameters `names` (in order), frequency `mvar` (None
   for a vacuum flow) and runtime parameters `runtime`. *)
ntHoistExcluded[names_List, None, runtime_List, pointArgs_List] :=
  Module[{rIdx = FirstPosition[names, _?(MemberQ[runtime, #]&), {Length[names] + 1}, {1}][[1]]},
    If[rIdx < 2, Return[None, Module]];
    Join[names[[2 ;; rIdx - 1]], Intersection[names, pointArgs]]];
ntHoistExcluded[names_List, mvar_String, runtime_List, pointArgs_List] :=
  Module[{fIdx = FirstPosition[names, mvar, {None}][[1]], rIdx},
    If[fIdx === None, Return[None, Module]];
    rIdx = FirstPosition[names, _?(MemberQ[runtime, #]&), {Length[names] + 1}, {1}][[1]];
    Join[names[[2 ;; fIdx - 1]], names[[fIdx + 1 ;; rIdx - 1]], Intersection[names, pointArgs]]];

(* The line classification of ntHoistDefinition and ntSplitDefinition, one pass over the body lines: a
   statement `const T name = expr;` whose expr reads no DIRTY name moves (its name and `line -> expr` are
   collected), any other line stays and makes what it declares dirty; `skipQ` lines (using / binding
   lines) are collected apart. The dirty names are a hash set and the collections bags, so the pass is
   linear in the line count. Returns {movedNames, movedLines, restLines, skipped}. *)
ntScanDirtyLines[lines_List, dirty0_List, stmtRx_, declRx_, skipQ_] :=
  Module[{dirty = AssociationThread[dirty0 -> True], bN = Internal`Bag[], bM = Internal`Bag[],
          bR = Internal`Bag[], bS = Internal`Bag[]},
    Do[
      If[skipQ[l],
        Internal`StuffBag[bS, l],
        With[{m = StringCases[l, stmtRx -> {"$1", "$2"}]},
          Which[
            m =!= {} && !AnyTrue[ntIdentifiers[m[[1, 2]]], KeyExistsQ[dirty, #]&],
              Internal`StuffBag[bN, m[[1, 1]]]; Internal`StuffBag[bM, l -> m[[1, 2]]],
            m =!= {},
              dirty[m[[1, 1]]] = True; Internal`StuffBag[bR, l],
            True,
              Scan[(dirty[#] = True)&, StringCases[l, declRx -> "$1"]]; Internal`StuffBag[bR, l]]]],
      {l, lines}];
    Internal`BagPart[#, All]& /@ {bN, bM, bR, bS}];

(* Union @@ (ntIdentifiers /@ lines), merged in chunks so the per-line token lists never all coexist *)
ntTokenUnion[lines_List] :=
  Fold[Union[#1, Union @@ Prepend[ntIdentifiers /@ #2, {}]]&, {}, Partition[lines, UpTo[4096]]];

(* the names reachable from `start` (included) through deps, as a set (Association name -> True); each
   name is expanded once *)
ntDepClosure[start_List, deps_] :=
  Module[{seen = AssociationThread[start -> True], queue = DeleteDuplicates[start], next},
    While[queue =!= {},
      next = DeleteDuplicates[Select[Flatten[deps /@ queue], !KeyExistsQ[seen, #]&]];
      Scan[(seen[#] = True)&, next];
      queue = next];
    seen];

(* One definition `fn` (prefix ... "auto kernel(" ... "}") -> {pre_reads, pre, post} as text; None without
   the frequency parameter (finite T) or a radial one before the runtime parameters (vacuum),
   Missing["NothingToHoist"] if post() would take nothing from pre(). *)
ntHoistDefinition[fn_String, mvar_, runtime_List, pointArgs_List] :=
  Module[{kpos, open, close, prefix, sigStr, names, excluded, bOpen, bClose, lines,
          stmtRx = RegularExpression["^\\s*(?:\\[\\[maybe_unused\\]\\]\\s*)?const (?:auto|double|float) (\\w+) = (.*);\\s*$"],
          declRx = RegularExpression["^\\s*[\\w:<>]+\\s+(\\w+)\\s*(?:\\[|=|;)"],
          usingQ = StringStartsQ[StringTrim[#], "using namespace"]&,
          preNames, preLines, postLines, usings, reads, preTokens, exprOf, lineOf, deps, postTokens, exported, needed},
    kpos = First[First[StringPosition[fn, "auto kernel(", 1]]];
    open = kpos + StringLength["auto kernel"];
    close = ntMatchingBracket[fn, open, {"(", ")"}];
    prefix = StringTake[fn, kpos - 1];
    sigStr = StringTake[fn, {open + 1, close - 1}];
    names = Last[ntIdentifiers[#]]& /@ ntSplitTopLevel[sigStr];
    excluded = ntHoistExcluded[names, mvar, runtime, pointArgs];
    If[excluded === None, Return[None, Module]];
    bOpen = ntNextChar[fn, close + 1, "{"];
    bClose = ntMatchingBracket[fn, bOpen, {"{", "}"}];
    lines = StringSplit[StringTake[fn, {bOpen + 1, bClose - 1}], "
"];
    usings = Select[lines, usingQ];
(* anything else a line declares (the fenv array) exists only in post(); the using lines are re-emitted in both *)
    {preNames, preLines, postLines} = ntScanDirtyLines[lines, excluded, stmtRx, declRx, usingQ][[{1, 2, 3}]];
    exprOf = AssociationThread[preNames, Last /@ preLines];
    lineOf = AssociationThread[preNames, First /@ preLines];
    deps[nm_] := Select[ntIdentifiers[exprOf[nm]], KeyExistsQ[exprOf, #]&];
    postTokens = AssociationThread[ntTokenUnion[postLines] -> True];
    exported = Select[preNames, KeyExistsQ[postTokens, #]&];
    If[exported === {}, Return[Missing["NothingToHoist"], Module]];
(* pre() computes what the exported values need, and reads only what those lines read *)
    needed = ntDepClosure[exported, deps];
    preLines = lineOf /@ Select[preNames, KeyExistsQ[needed, #]&];
    preTokens = Union @@ Prepend[ntIdentifiers /@ preLines, {}];
    reads = (If[MemberQ[preTokens, #], "true", "false"])& /@ names;
    {
      "static constexpr std::array<bool, " <> ToString[Length[names]] <> "> pre_reads{" <> StringRiffle[reads, ", "] <> "};",
      prefix <> "auto pre(" <> sigStr <> ")
{
" <> StringRiffle[Join[usings, preLines], "
"] <>
        "
  return DiFfRG::device::make_tuple(" <> StringRiffle[exported, ", "] <> ");
}",
      ntPostPrefix[prefix] <> "auto post(const TP_ &P_, " <> sigStr <> ")
{
" <>
        StringRiffle[Join[usings,
          MapIndexed["  [[maybe_unused]] const auto &" <> #1 <> " = DiFfRG::device::get<" <> ToString[#2[[1]] - 1] <> ">(P_);"&, exported],
          postLines], "
"] <> "
}"}];

(* position of the first character of the line holding character `pos` *)
ntLineStart[text_String, pos_Integer] :=
  Module[{hi = pos - 1, w = 1024, lo, p},
    While[hi >= 1,
      lo = Max[1, hi - w + 1];
      p = StringPosition[StringTake[text, {lo, hi}], "\n"];
      If[p =!= {}, Return[lo - 1 + p[[-1, 1]] + 1, Module]];
      hi = lo - 1; w *= 2];
    1];

(* post()'s prefix: kernel()'s, with one more template parameter for the pre() tuple P_ *)
ntPostPrefix[prefix_String] :=
  If[StringContainsQ[prefix, "template<"],
    StringReplace[prefix, "template<" -> "template<typename TP_, ", 1],
    StringReplace[prefix, StartOfString ~~ ws : WhitespaceCharacter... :> ws <> "template<typename TP_>\n" <> ws, 1]];

(* Every `kernel(...)` definition in `text` (one, or one per #if branch of a complex flow) followed by
   its pre_reads/pre/post; None if a definition has no frequency parameter (mvar a String) or no radial
   one (mvar None), or nothing to hoist. *)
ntHoistKernelText[text_String, mvar_, runtime_List, pointArgs_List] :=
  Module[{starts, pieces = {}, last = 0, ok = True},
    starts = First /@ StringPosition[text, "auto kernel("];
    Do[
      Module[{lineStart, bClose, fn, parts},
        {lineStart, bClose} = ntDefinitionSpan[text, st, "auto kernel("];
        fn = StringTake[text, {lineStart, bClose}];
        parts = ntHoistDefinition[fn, mvar, runtime, pointArgs];
        If[!ListQ[parts], ok = False,
          AppendTo[pieces, StringTake[text, {last + 1, bClose}] <> "
" <> StringRiffle[parts, "
"]];
          last = bClose]],
      {st, starts}];
    If[!ok || starts === {}, None, StringJoin[pieces] <> StringDrop[text, last]]];

(* The kernel text in hoisted form if "Hoist" is on and applicable, else unchanged; and the trait. *)
ntHoistedKernelFn[kernelFn_String, o_, split_, matsubaraSym_] :=
  Module[{res},
    If[!TrueQ[o["Hoist"]], Return[{kernelFn, {}}, Module]];
    If[split,
      ntLog["[hoist] not applied: Matsubara-split kernel"];
      Return[{kernelFn, {}}, Module]];
(* k leads the runtime parameters of a DiFfRG kernel but is not among ScalarParams; without it, k would
   count as an external coordinate and every regulator would stay in post(). *)
    res = ntHoistKernelText[kernelFn, If[matsubaraSym === None, None, ntParamName[matsubaraSym]],
            Join[{"k"}, ntParamName /@ Join[o["ScalarParams"], o["Dressings"]]], o["PointArguments"]];
    If[res === None,
      ntLog["[hoist] not applied: no kernel(...) with the frequency (finite T) or radial (vacuum) parameter, or nothing worth hoisting"];
      {kernelFn, {}},
      {res, {"static constexpr bool has_pre = true;"}}]];

(* ---- INNER SPLIT (DiFfRG kernel_has_split) -------------------------------------------------------
   For integrators that evaluate their innermost variable in an inner loop (Integrator_p2_4D_3ang: the azimuth phi;
   kernel_has_split in DiFfRG/physics/integration/hoist.hh). Next to every hoisted post() / post_tab() this emits
     split(P, ...)                        / split_tab(P, ...)
       the post statements that read neither the innermost variable nor the table row, nor one another that does,
       returned as a DiFfRG::device::tuple S (bitwise the values post() computes);
     post_split(P, S, ...)                / post_split_tab(P, S, row, stride, ...)
       the remaining statements, with those names bound from S; returns post().
   Like the hoist it works on the lowered text (one `const T name = expr;` per line); the pre() bindings are copied
   into both halves. Emitted only if split() takes a dressing lookup (`heavy`): otherwise the extra register state
   costs more than it saves (tree-level W5 1.6x slower; dressed W5/WG5 1.5x faster, RTX 4070). split_reads flags, per
   kernel() parameter, whether split() reads it. *)

ntSplitHeavyRx[heavy_List] := RegularExpression["\\b(?:" <> StringRiffle[heavy, "|"] <> ")\\s*\\("];

(* One post()/post_tab() definition `fn` (head "auto post(" or "auto post_tab(") -> {reads, split, post_split} as text,
   or a Missing[...] *)
ntSplitDefinition[fn_String, head_String, var_String, heavy_List] :=
  Module[{kpos, open, close, prefix, sigStr, params, names, lead, rest, restNames, bOpen,
          bClose, lines, tab = head === "auto post_tab(",
          stmtRx = RegularExpression["^\\s*(?:\\[\\[maybe_unused\\]\\]\\s*)?const (?:auto|double|float) (\\w+) = (.*);\\s*$"],
          bindRx = RegularExpression["^\\s*(?:\\[\\[maybe_unused\\]\\]\\s*)?const auto &\\w+ = DiFfRG::device::get<\\d+>\\(P_\\);\\s*$"],
          declRx = RegularExpression["^\\s*[\\w:<>]+\\s+(\\w+)\\s*(?:\\[|=|;)"],
          usingQ = StringStartsQ[StringTrim[#], "using namespace"]&,
          usings, binds, skipped, movedNames, movedLines, restLines, exprOf, lineOf, deps,
          restTokens, exported, needed, neededLines, tokens, reads, splitName, postName, sPrefix},
    kpos = First[First[StringPosition[fn, head, 1]]];
    open = kpos + StringLength[head] - 1;
    close = ntMatchingBracket[fn, open, {"(", ")"}];
    prefix = StringTake[fn, kpos - 1];
    sigStr = StringTake[fn, {open + 1, close - 1}];
    params = ntSplitTopLevel[sigStr];
    names = Last[ntIdentifiers[#]]& /@ params;
(* the leading parameters: P_ (and row_, stride_ for post_tab); the rest are kernel()'s *)
    lead = If[tab, 3, 1];
    If[Length[names] <= lead || names[[1]] =!= "P_" || !MemberQ[names, var], Return[Missing["NoSplitVariable"], Module]];
    rest = params[[lead + 1 ;;]]; restNames = names[[lead + 1 ;;]];
    bOpen = ntNextChar[fn, close + 1, "{"];
    bClose = ntMatchingBracket[fn, bOpen, {"{", "}"}];
    lines = StringSplit[StringTake[fn, {bOpen + 1, bClose - 1}], "\n"];
(* the using and P_-binding lines go to both halves; anything else a line declares (the fenv array) exists
   only in post_split() *)
    {movedNames, movedLines, restLines, skipped} =
      ntScanDirtyLines[lines, Join[{var}, If[tab, {"row_", "stride_"}, {}]], stmtRx, declRx,
        usingQ[#] || StringMatchQ[#, bindRx]&];
    usings = Select[skipped, usingQ];
    binds = Select[skipped, !usingQ[#]&];
    exprOf = AssociationThread[movedNames, Last /@ movedLines];
    lineOf = AssociationThread[movedNames, First /@ movedLines];
    deps[n_] := Select[ntIdentifiers[exprOf[n]], KeyExistsQ[exprOf, #]&];
    restTokens = AssociationThread[ntTokenUnion[restLines] -> True];
    exported = Select[movedNames, KeyExistsQ[restTokens, #]&];
    If[exported === {}, Return[Missing["NothingToSplit"], Module]];
    needed = ntDepClosure[exported, deps];
    neededLines = lineOf /@ Select[movedNames, KeyExistsQ[needed, #]&];
    If[!AnyTrue[neededLines, StringContainsQ[#, ntSplitHeavyRx[heavy]]&], Return[Missing["NotWorthSplitting"], Module]];
    tokens = Union @@ Prepend[ntIdentifiers /@ neededLines, {}];
    reads = MemberQ[tokens, #]& /@ restNames;
    splitName = If[tab, "split_tab", "split"];
    postName = If[tab, "post_split_tab", "post_split"];
(* post_split's template header: post's (which already has TP_) with one more parameter for S *)
    sPrefix = StringReplace[prefix, "template<" -> "template<typename TS_, ", 1];
    {reads,
     prefix <> "auto " <> splitName <> "(const TP_ &P_, " <> StringRiffle[rest, ", "] <> ")\n{\n" <>
       StringRiffle[Join[usings, binds, neededLines], "\n"] <>
       "\n  return DiFfRG::device::make_tuple(" <> StringRiffle[exported, ", "] <> ");\n}",
     sPrefix <> "auto " <> postName <> "(const TP_ &P_, const TS_ &S_, " <>
       StringRiffle[If[tab, Join[params[[2 ;; 3]], rest], rest], ", "] <> ")\n{\n" <>
       StringRiffle[Join[usings, binds,
         MapIndexed["  [[maybe_unused]] const auto &" <> #1 <> " = DiFfRG::device::get<" <> ToString[#2[[1]] - 1] <> ">(S_);"&,
           exported],
         restLines], "\n"] <> "\n}"}];

(* The kernel text with split()/post_split() after every post() and split_tab()/post_split_tab() after every
   post_tab(), and the traits; the text unchanged and no traits if a definition cannot be split. *)
ntSplitKernelText[text_String, var_, heavy_List] :=
  Module[{spans, out = text, shift = 0, parts = {}, reads, failed = None},
    If[!StringQ[var] || heavy === {}, Return[{text, {}}, Module]];
    spans = SortBy[
        Join[
          ({#, "auto post("}& /@ (First /@ StringPosition[text, "auto post("])),
          ({#, "auto post_tab("}& /@ (First /@ StringPosition[text, "auto post_tab("]))],
        First];
    If[spans === {}, Return[{text, {}}, Module]];
    Do[
      If[failed === None,
        With[{span = ntDefinitionSpan[text, s[[1]], s[[2]]]},
          With[{r = ntSplitDefinition[StringTake[text, span], s[[2]], var, heavy]},
            If[ListQ[r], AppendTo[parts, {span, r}], failed = {s[[2]], r}]]]],
      {s, spans}];
    If[failed =!= None,
      ntLog["[split] not applied: ", failed[[1]], " ", failed[[2]]];
      Return[{text, {}}, Module]];
    Do[
      With[{add = "\n" <> p[[2, 2]] <> "\n" <> p[[2, 3]]},
        out = StringInsert[out, add, p[[1, 2]] + 1 + shift];
        shift += StringLength[add]],
      {p, parts}];
    reads = Or @@@ Transpose[#[[2, 1]]& /@ parts];
    ntLog["[split] ", Length[parts], " definition(s) split at ", var];
    {out,
     {"static constexpr bool has_split = true;",
      "static constexpr std::array<bool, " <> ToString[Length[reads]] <> "> split_reads{" <>
        StringRiffle[If[#, "true", "false"]& /@ reads, ", "] <> "};"}}];

(* The calls that make split() worth its state: the kernel's dressing lookups. *)
ntSplitHeavy[o_] := ntParamName /@ o["Dressings"];

(* One kernel entry point, lowered by FunKit. Each body has its own MakeCppFunction so COEN's CSE
   spans it whole. Per-body timing: the aggregate [prof] line of ntLowerKernel also covers
   constant(), the class and the header, so the cost of one BODY (what "RealOutput" removes) is
   invisible in it. *)
ntKernelFn[nm_, expr_, o_, kernelParams_, preamble_] :=
  FunKit`MakeCppFunction[expr /. o["LookupRules"], "Name" -> nm, "Prefix" -> o["Decorator"], "Return" -> "auto",
    "CodeParser" -> "Cpp", "Parameters" -> kernelParams, "Body" -> preamble];

ntTimedKernelFn[nm_, label_, expr_, o_, kernelParams_, preamble_] :=
  Module[{t, res},
    {t, res} = AbsoluteTiming[ntKernelFn[nm, expr, o, kernelParams, preamble]];
    ntLog["[prof]   body ", nm, "/", label, ": ", t, " s"];
    res];

(* The kernel body text of entry point `nm`. A real flow has one body. A COMPLEX one has three — the
   untouched complex form and the two real projections (ntPureIntegrand / ntRePartIntegrand) — or
   two under "RealOutput", spliced under an `#if` on the macro the probe writes into the flow's
   verdict header (ntVerdictFile). Which is valid depends on the trace VALUES, so the preprocessor
   picks; that is what lets generation run offline. *)
ntKernelBody[nm_, expr_, o_, kernelParams_, preamble_, complexQ_] :=
  With[{body = ntTimedKernelFn[nm, #1, #2, o, kernelParams, preamble]&,
        verdictMacro = o["VerdictMacro"]},
    Which[
      !complexQ,
        body["real", expr],
(* END-PROJECTION mode: build exactly one body, keep the complete assembled expression complex,
   and return its real part at the final C++ level. This avoids the symbolic Pure/RePart projection
   and the probe/verdict machinery. The price is runtime complex arithmetic; the benefit is much
   cheaper Mathematica lowering for finite-density denominators. *)
      o["ComplexEndProjection"],
        body["EndRe", Global`ntRe[expr]],
(* REAL-OUTPUT mode: emit the two real projections only. Verdict 0 then falls through to RePart, a
   TRUNCATION of the flow equation, which must never happen silently. The warning is a PREPROCESSOR
   #warning, not an ntLog, because offline the verdict is only known at `make numtrace` time. It
   rides on the MAIN body only, so a split flow does not print it three times. *)
      o["RealOutput"],
        StringRiffle[Flatten @ {
          "#if " <> verdictMacro <> " == 2   // Pure: the Complex -> Re projection is exact",
          body["Pure", ntPureIntegrand[expr]],
          "#else                              // 1 = RePart; 0 = complex, truncated by RealOutput",
          If[nm === "kernel",
            {"#  if " <> verdictMacro <> " == 0",
             "#    warning \"NumTracer: flow '" <> o["Namespace"] <> "' probed GENUINELY COMPLEX (verdict 0) but was generated with RealOutput -> True. The kernel returns only the real part; the imaginary part of the integrand is discarded. That is a truncation of the flow equation, not an identity. If it is not what you intended, regenerate without RealOutput and give the consumer a complex integrator.\"",
             "#  endif"},
            {}],
          body["RePart", ntRePartIntegrand[expr]],
          "#endif"}, "\n"],
      True,
        StringRiffle[{
          "#if " <> verdictMacro <> " == 2   // Pure: the Complex -> Re projection is exact",
          body["Pure", ntPureIntegrand[expr]],
          "#elif " <> verdictMacro <> " == 1   // RePart: real value via complex trace(s), re/im split",
          body["RePart", ntRePartIntegrand[expr]],
          "#else                              // the imaginary part survives: genuinely complex",
          body["Complex", expr],
          "#endif"}, "\n"]]];

(* MATSUBARA EVENNESS, Mathematica half. The generator proves it for the TRACES; this proves it
   for the rest of the kernel body (dressing/regulator arguments, denominators). The test is
   syntactic and conservative: strip every EVEN power of the symbol, then require it gone.
   `Sqrt[f0^2 + l1^2]` passes; a bare f0, or a shifted argument like ZQ[f0 + p0], does not. A
   missed trait only costs time, a wrong one costs correctness. This side decides whether to emit
   the member; the generator's constant supplies its value (absent member = false in DiFfRG). *)
ntMatsubaraEvenQ[integrand_, matsubaraSym_, mVarIdx_, symDefs_] :=
  With[{evenFreeQ = Function[{e, ms}, FreeQ[e /. Power[ms, n_Integer /; EvenQ[n]] :> 1, ms]]},
    With[{even =
        matsubaraSym =!= None && evenFreeQ[integrand, matsubaraSym] &&
(* mVarIdx >= 0: the traces are the generator's job. Otherwise they can only see the frequency
   through a trace-env atom (symDefs), which no generator proof covers, so check those here. *)
          (mVarIdx >= 0 || AllTrue[Values[symDefs], evenFreeQ[#, matsubaraSym]&])},
      If[matsubaraSym =!= None && !even,
        ntLog["[matsubara] kernel body uses ", matsubaraSym,
          " at an odd power (or inside a shifted dressing argument) — no matsubara_even trait"]];
      even]];

(* PHI EVENNESS: is the integrand even in the integrator's periodic azimuth phi, K(phi) = K(-phi)? A proof, not a
   probe: phi -> -phi must be a reflection R of the Euclidean frame, and the integrand R-invariant.
   1. Frame: every frame vector that depends on phi maps to itself under phi -> -phi up to the signs sigma_c of its
      components, with one common sigma (zero components fit either sign), i.e. v(-phi) = R v(phi), R = diag(sigma).
      Every other frame vector is phi-free and vanishes in the flipped components, so R fixes it.
   2. Diagrams: no Levi-Civita tensor, no gamma5 (whose traces produce one) and no fixed Cartesian axis (ntUnitVec, a
      Lorentz index pinned to an integer). Every other Lorentz structure (metric, projectors, gamma strings and their
      traces) is O(4) covariant, so a full contraction is invariant under R. Heads are matched by name, whatever the
      context they were written in.
   3. Scalar body (dressing and regulator arguments, denominators, coefficients, with the symbol defs substituted
      back): phi only inside Cos[phi] and even powers of Sin[phi].
   Then the integrand at -phi equals the one at phi; it is periodic, so it is even about 0 and about pi. A missed trait
   costs time, a wrong one doubles the even part and drops the odd part of the integrand. *)
(* a Lorentz index pinned to an integer that expandFixedComponents has not yet turned into ntUnitVec (hand-written
   diagrams) *)
ntPinnedIndexQ[diagrams_] :=
  !FreeQ[diagrams, (h_Symbol)[_Integer, _, _] /; SymbolName[h] === "ntGamma"] ||
  !FreeQ[diagrams, (h_Symbol)[___, _Integer, ___] /; SymbolName[h] === "ntMetric"] ||
  !FreeQ[diagrams, {"free", _Integer}];
ntPhiEvenQ[None, ___] := False;
ntPhiEvenQ[name_, frame_, symDefs_, diagrams_, integrand_] :=
  Module[{phi, vecs, dep, rest, sigma, bad = None, body},
    phi = SelectFirst[DeleteDuplicates @ Cases[{Values[frame], integrand, Values[symDefs]}, _Symbol, Infinity],
      SymbolName[#] === ToString[name]&, None];
    If[phi === None,
      ntLog["[phi_even] ", name, " is not a symbol of the flow — no phi_even trait"];
      Return[False, Module]];
    vecs = Select[Normal[frame], ListQ[Last[#]] && Length[Last[#]] === 4&];
    {dep, rest} = {Select[vecs, !FreeQ[Last[#], phi]&], Select[vecs, FreeQ[Last[#], phi]&]};
    (* sigma_c: +1 even, -1 odd, 0 neither; Missing for a component that is zero in every phi-dependent vector *)
    sigma = Table[
      With[{cs = DeleteCases[Map[Last[#][[c]]&, dep], 0]},
        If[cs === {}, Missing[],
          With[{each = Map[Which[
                PossibleZeroQ[Simplify[(# /. phi -> -phi) - #]], 1,
                PossibleZeroQ[Simplify[(# /. phi -> -phi) + #]], -1,
                True, 0]&, cs]},
            If[Length[DeleteDuplicates[each]] === 1 && First[each] =!= 0, First[each], 0]]]],
      {c, 4}];
    Which[
      MemberQ[sigma, 0],
        bad = "a frame component is neither even nor odd in " <> ToString[phi] <> " (or has mixed parity)",
      AnyTrue[rest, Function[w, AnyTrue[Range[4], sigma[[#]] === -1 && !PossibleZeroQ[Simplify[Last[w][[#]]]]&]]],
        bad = "a phi-free frame vector has a component in the reflected direction",
      !FreeQ[diagrams, (h_Symbol)[___] /; MemberQ[{"ntEpsilon", "ntGamma5", "ntUnitVec"}, SymbolName[h]]] ||
        ntPinnedIndexQ[diagrams],
        bad = "the diagrams carry a Levi-Civita tensor, gamma5 or a fixed Cartesian axis",
      True,
        body = (integrand //. Normal[symDefs]) /. Power[Sin[phi], n_Integer /; EvenQ[n]] :> 1 /. Cos[phi] -> 1;
        If[!FreeQ[body, phi], bad = "the scalar body has " <> ToString[phi] <> " outside Cos and even powers of Sin"]];
    If[bad === None,
      ntLog["[phi_even] proven: the integrand is even in ", phi, " — phi_even trait"];
      True,
      ntLog["[phi_even] not proven (", bad, ") — no phi_even trait"];
      False]];

(* The kernel class (traits + entry points) wrapped into the header. The numeric kernel is flat
   straight-line arithmetic: the generated trace functions (the traces header) plus the support
   runtime; no tensor-engine headers. A complex flow pulls the verdict header unless
   ComplexEndProjection emits an unconditional end-real body with no probe/verdict. *)
ntKernelHeader[o_, members_List, complexQ_, headerFile_] :=
  With[{tracesInclude = FileNameTake[headerFile], kernelNs = o["KernelNamespace"], decor = o["Decorator"],
        runInc = o["RuntimeInclude"]},
    With[{classStr =
        ntKernelClass[o["Name"], members, decor, o["RegulatorTemplate"], o["RegulatorAlias"],
(* ntRe/ntIm are needed by both real branches, so a complex flow always carries them. *)
          If[complexQ, {ntReImAccessors[decor]}, {}]]},
      ntApplyTraceComplexOverride[
        FunKit`MakeCppHeader[
          "Includes" -> Join[o["ExtraIncludes"], If[runInc === None || runInc === "", {}, {runInc}],
            {"numtracer/sun/sun_data.hpp", tracesInclude},
            If[complexQ && !o["ComplexEndProjection"], {ntVerdictFile[o["Namespace"]]}, {}]],
(* KernelNamespace None/"" emits the class at the includer's scope *)
          "Body" ->
            If[kernelNs === None || kernelNs === "",
              {classStr},
              {"namespace " <> kernelNs <> "\n{", classStr, "}", "using " <> kernelNs <> "::" <> o["Name"] <> ";"}]
        ],
        tracesInclude, kernelNs, o["SupportNamespace"], complexQ]]];

(* The integrand -> C++ lowering (FunKit). Timed as one block: it is the one heavy stage between the
   net-build and the generator emit, so without this the [prof] trail has a blind spot. *)
ntLowerKernel[o_, integrand_, part_, sig_, preamble_, complexQ_, matsubaraSym_, mVarIdx_, symDefs_, headerFile_,
              tables_ : None] :=
  Module[{bodyFor, kernelFn, hoistTrait, splitTrait, splitFns, constFn, mEvenBody, header},
    With[{ntT =
      First @
        AbsoluteTiming[
          bodyFor = ntKernelBody[#1, #2, o, sig["KernelParams"], preamble, complexQ]&;
          kernelFn = bodyFor["kernel", integrand];
          {kernelFn, hoistTrait} =
            ntTimedLog["hoist (pre/post)", ntHoistedKernelFn[kernelFn, o, part["Split"], matsubaraSym]];
(* trace tables: kernel_tab()/post_tab() next to kernel()/post(), after the hoist made post() *)
          If[tables =!= None,
            kernelFn = ntTimedLog["trace-table text",
                         ntTableKernelText[kernelFn, {<|"Ns" -> o["NsHome"], "Offset" -> "0"|>}, $ntRealT,
                           tables["FillArgNames"]]]];
(* the split at the innermost variable, after the tables made post_tab() *)
          {kernelFn, splitTrait} =
            ntTimedLog["inner split", ntSplitKernelText[kernelFn, o["InnerSplitVar"], ntSplitHeavy[o]]];
(* last, on the finished functions: one coordinate transform per axis argument of the SharedGrids groups *)
          kernelFn = ntShareAxisIndices[kernelFn, o["IndexShareKinds"], o["SharedGrids"]];
(* The two halves are lowered from the SAME machinery as the full body, so a complex flow gets its
   #if ladder in each of them and the verdict macro keeps meaning one thing across all three. *)
          splitFns =
            If[part["Split"],
              ntShareAxisIndices[#, o["IndexShareKinds"], o["SharedGrids"]]& /@
                {bodyFor["kernel_finite_extent", part["FiniteExtentExpr"]],
                 bodyFor["kernel_tail", part["TailExpr"]]},
              {}];
          constFn = ntConstFn[o["Constant"], o["Decorator"], sig["ConstParams"], o["SupportNamespace"]];
          mEvenBody = ntMatsubaraEvenQ[integrand, matsubaraSym, mVarIdx, symDefs];
          If[matsubaraSym =!= None,
            ntLog["[matsubara] decaying regulators: ", o["DecayingRegulators"],
              " — finite extent in ", matsubaraSym, ": ",
              Which[
                part["Split"], "split — kernel_finite_extent on the exact sum, kernel_tail on the Gaussian rule",
                part["FiniteExtent"], "yes — emitting matsubara_finite_extent (exact Matsubara sum)",
                True, "no — the Matsubara sum keeps the Gaussian rule"]]];
          header = ntTimedLog["class + header (MakeCppHeader)", ntKernelHeader[o,
            Join[
(* The generator emits its matsubara_even constant only when mVarIdx >= 0. Otherwise the traces
   are frequency-independent and the atom check above cleared the trace env, so the value is a
   literal true (referencing the absent constant would not compile). *)
              If[mEvenBody,
                {"static constexpr bool matsubara_even = " <>
                   If[mVarIdx >= 0, o["KernelNamespace"] <> "::" <> o["Namespace"] <> "::matsubara_even", "true"] <> ";"},
                {}],
              If[part["FiniteExtent"],
                {"static constexpr bool matsubara_finite_extent = true;"},
                {}],
              If[TrueQ[o["PhiEven"]], {"static constexpr bool phi_even = true;"}, {}],
              hoistTrait,
              splitTrait,
              If[tables =!= None, ntTraceTableTraits[tables, {<|"Ns" -> o["NsHome"]|>}], {}],
(* MIXED flow: two entry points instead of one. `kernel` stays and is still the whole thing -- it is
   what a consumer without the split machinery calls, and what the split is checked against. *)
              If[part["Split"],
                Prepend[splitFns, "static constexpr bool matsubara_split = true;"],
                {}],
              {kernelFn, constFn},
              If[sig["HoistFn"] === None, {}, {sig["HoistFn"]}]],
            complexQ, headerFile]];]},
      ntLog["[prof] FunKit kernel/class/header lowering: ", ntT, " s"]];
    ntStageResult["ntLowerKernel", {"Header"}, <|"Header" -> header|>]];

(* ---- STAGE 8: emit + build the generator ------------------------------------------------------
   Split generator: a main TU + N net-builder unit TUs + a decl header, so the net builders compile
   in parallel (see emitNumericGenerator). The main `#include`s the decl. *)
ntEmitGeneratorSources[coreNets_, restScalars_, colourNets_, groups_, ncomp_, fillArgSig_, complexQ_,
                       realOnlyG_, mVarIdx_, o_, genFile_, tables_ : None] :=
  Module[{genPre, genUnits, genDecl, genMain, nSub, declFile, pchFile, unitFiles},
    With[{ntT = First @ AbsoluteTiming[{genPre, genUnits, genDecl, genMain, nSub} = emitNumericGenerator[coreNets, restScalars, colourNets, groups, ncomp, o["Namespace"], fillArgSig, o["KernelNamespace"], complexQ, realOnlyG, mVarIdx, FileNameTake[genFile], tables];]},
      ntLog["[prof] emitNumericGenerator: ", ntT, " s"]];
    declFile = StringReplace[genFile, ".cpp" -> "_nets.hh"];
(* Precompiled-header source for the -O0 net-builder units. Deliberately a SUPERSET of what any
   one unit includes (a unit skips contract_dressed.hpp when the flow has no dressed nets, and
   sun_net.hpp when it is colour-free). The PCH is built once, so an unused header costs little. *)
    pchFile = StringReplace[genFile, ".cpp" -> "_pch.hh"];
    unitFiles = Table[StringReplace[genFile, ".cpp" -> "_u" <> ToString[u - 1] <> ".cpp"], {u, 1, Length[genUnits]}];
(* Writing the generator sources IS the work — and every write goes through ntExportCpp, whose leak
   scan aborts on a leaked head. Bound here rather than passed to ntLog for that reason. *)
    With[{ntT =
      First @
        AbsoluteTiming[
          ntExportCpp[declFile, genDecl];
          ntExportCpp[pchFile,
            "// GENERATED by MakeNTKernel — do not edit. Precompiled-header source for the -O0\n" <>
            "// net-builder units; see the NT_GEN_PCH guard in each unit TU.\n#pragma once\n" <>
            "#include \"numtracer/network/network.hpp\"\n#include \"numtracer/network/dirac.hpp\"\n" <>
            "#include \"numtracer/core/lit.hpp\"\n#include <utility>\n" <>
            "#include \"numtracer/engine/contract_dressed.hpp\"\n#include \"numtracer/network/sun_net.hpp\"\n"];
(* each unit #includes the shared decl header so its net builders can call the cross-unit CSE
   accessors (lc<k>()/dc<k>()) and sibling net builders, parsed once per TU. *)
          Module[{uInc = "#include \"" <> FileNameTake[declFile] <> "\"\n"},
            Do[ntExportCpp[unitFiles[[u]], uInc <> genUnits[[u]]], {u, 1, Length[genUnits]}]];
          ntExportCpp[genFile, genPre <> "\n#include \"" <> FileNameTake[declFile] <> "\"\n\n" <> genMain];]},
      ntLog[
        "[prof] write generator files (", Length[unitFiles] + 2, " files, ",
        Round[(Total[StringLength /@ genUnits] + StringLength[genDecl] + StringLength[genMain]) / 1000000.],
        " MB): ", ntT, " s"]];
    Print["wrote generator: ", genFile, " (+ ", Length[genUnits], " net units + decl header)"];
    ntStageResult["ntEmitGeneratorSources", {"DeclFile", "PchFile", "UnitFiles", "NSub"},
      <|"DeclFile" -> declFile, "PchFile" -> pchFile, "UnitFiles" -> unitFiles, "NSub" -> nSub|>]];

mkGenerateKernel::genfail = "Generator compile/run failed: `1`";

(* COMPILE the generator into a temp binary. The main TU (mainOpt) and the -O0 net-builder units
   compile CONCURRENTLY, then link. A failed unit compile leaves its .o missing, so the link rc is
   nonzero and the rc check below catches it. *)
ntCompileGenerator[genFile_, src_, o_, incDir_] :=
  Module[
    {tcc, cc, mainObj, unitObjs, ccmds, pcmd, lcmd, pchOut, pchCmd, pchArg,
     bin = FileNameJoin[{$TemporaryDirectory, "gen_" <> o["Namespace"]}], clog, cxx = resolveGenCxx[],
     mainOpt = o["MainOpt"], libPath = resolveGenLib[incDir], useLib, hoDef, libArg,
     declFile = src["DeclFile"], pchFile = src["PchFile"], unitFiles = src["UnitFiles"]},
    clog = bin <> "_compile.log";
(* Default: link the prebuilt libNumTracer.a (engine bodies compiled once). If it is not found,
   fall back to a slower header-only compile (every engine body re-instantiated in the main TU). *)
    useLib = StringQ[libPath] && FileExistsQ[libPath];
    hoDef =
      If[useLib,
        " ",
        " -DNUMTRACER_HEADER_ONLY=1 "];
    libArg =
      If[useLib,
        " '" <> libPath <> "'",
        ""];
    ntLog["[time]   generator engine: ", If[useLib, "linking " <> libPath, "header-only"]];
(* Not just a log line: a missing archive silently changes how the engine is built, and a stale one
   once produced wrong traces (ODR mismatch), so the fallback is always announced. *)
    If[!useLib,
      Print["[warn]  libNumTracer.a not found (", libPath, "); compiling the engine header-only. ",
            "Build it with: cmake --build <repo>/numtracer/build --target NumTracer"]];
    mainObj = bin <> "_main.o";
    unitObjs = Table[bin <> "_u" <> ToString[u - 1] <> ".o", {u, 1, Length[unitFiles]}];
    ntLog["[time]   generator main TU: ", mainOpt, " (nSub = ", src["NSub"], "; NT_GEN_MAIN_OPT=-O0 is a large win on SMALL flows, but see the \"MainOpt\" note in ntGenOptions)"];
(* RAM-bounded parallel compile: at most $ntCompileJobs compiles at once (xargs -P), each capped at
   ~17 GB virtual (ulimit -v). Compiler output goes to `clog` (compile truncates, link appends) so
   genfail can quote the actual diagnostic.
   -fno-exceptions -fno-rtti on UNIT TUs only: at -O0 the exception-cleanup landing pads for their
   many destructible temporaries dominate the compile, and unit code never throws (NT_THROW degrades
   to abort()). The MAIN TU keeps exceptions: its thread-pool fallback uses try/catch.
   PRECOMPILED HEADER for the unit TUs (~5x less compile work per unit; the headers, not the
   emitted tables, dominate what the compiler parses). clang++ only. Without it the units fall back
   to textual includes via the NT_GEN_PCH macro guard, so it has no correctness surface. It MUST be
   built with the units' exact flag set (unitFlags); clang rejects a PCH whose flags disagree. *)
    With[{ccPre = "(ulimit -v 17000000; " <> cxx <> " -std=c++20 -ftemplate-depth=4000 ",
          unitFlags = "-O0 -fno-exceptions -fno-rtti" <> hoDef},
      pchOut = bin <> ".pch";
      pchCmd =
        If[StringContainsQ[cxx, "clang"],
          ccPre <> unitFlags <> "-I '" <> incDir <> "' -x c++-header '" <> pchFile <> "' -o '" <> pchOut <> "') > '" <> clog <> "' 2>&1",
          None];
      pchArg = If[pchCmd === None, "", " -DNT_GEN_PCH -include-pch '" <> pchOut <> "'"];
      ccmds = Join[
          {ccPre <> mainOpt <> hoDef <> "-pthread -I '" <> incDir <> "' -c '" <> genFile <> "' -o '" <> mainObj <> "')"},
          Table[ccPre <> unitFlags <> pchArg <> " -I '" <> incDir <> "' -c '" <> unitFiles[[u]] <> "' -o '" <> unitObjs[[u]] <> "')", {u, 1, Length[unitFiles]}]];
      pcmd = "printf '%s\\0' " <> StringRiffle[("\"" <> # <> "\"")& /@ ccmds, " "] <>
        " | xargs -0 -P " <> ToString[$ntCompileJobs] <> " -I CMD bash -c CMD >> '" <> clog <> "' 2>&1"];
    lcmd = cxx <> " -pthread '" <> mainObj <> "' " <> StringRiffle[("'" <> # <> "'")& /@ unitObjs, " "] <> libArg <> " -o '" <> bin <> "' >> '" <> clog <> "' 2>&1";
(* Content-addressed compile cache: the generator source is a deterministic function of the flow and
   the compile dominates the run, so unchanged sources+engine reuse the binary. The key covers the
   emitted sources, the linked libNumTracer.a, every installed engine header, and the full command
   lines (compiler, -O levels, flags). Deleting the .srckey file forces a rebuild. Relies on the
   emitted source being DETERMINISTIC; if it ever is not, key on the generator inputs instead. *)
    Module[{srcKey, keyFile = bin <> ".srckey", hit},
      srcKey =
        ToString @ Hash[
          {FileHash[#, "SHA256"]& /@ Join[{genFile, declFile, pchFile}, unitFiles],
           If[useLib, FileHash[libPath, "SHA256"], "header-only"],
           FileHash[#, "SHA256"]& /@ Sort[FileNames["*.hpp", incDir, Infinity]],
           ccmds, lcmd}, (* the command lines carry cxx, -O levels and every other flag; not the
                            job count, which follows the free memory *)
          "SHA256"];
      hit = FileExistsQ[bin] && FileExistsQ[keyFile] &&
        StringTrim[Quiet @ Check[ReadString[keyFile], ""]] === srcKey;
      If[hit,
        tcc = 0.;
        cc = 0;
        Print["[time]   generator compile: 0 s (cache hit: sources+engine unchanged, reusing ", bin, ")"],
        {tcc, cc} =
          AbsoluteTiming[
(* A failed PCH build is NOT fatal: drop the flags and let the units use their textual includes. *)
            If[pchCmd =!= None && Run[pchCmd] =!= 0,
              ntLog["[warn]  PCH build failed; falling back to textual includes (see ", clog, ")"];
              pcmd = StringReplace[pcmd, pchArg -> ""]];
            Run[pcmd];
            Run[lcmd]];
        If[cc === 0,
          Quiet @ Export[keyFile, srcKey, "Text"]];
        Print["[time]   generator compile (", cxx, ", ", Length[unitFiles], " parallel units + main): ", tcc, " s"]]];
(* quote the head of the compile log (ntLogHead bounds its length) *)
    If[cc =!= 0,
      Message[mkGenerateKernel::genfail,
        cxx <> " compile/link rc=" <> ToString[cc] <> "\n" <> ntLogHead[clog]];
      Abort[]];
    ntStageResult["ntCompileGenerator", {"Binary"}, <|"Binary" -> bin|>]];

(* RUN the generator into the committed straight-line traces header. stdout goes straight to the
   FILE via the shell (Run), not captured by RunProcess: headers can be ~40k lines. It runs into a
   TEMP file, validated (rc==0 AND non-empty) before it is renamed into place, so neither a crashed
   generator (e.g. thread-limited Run[]) nor a killed session truncates the committed header. *)
ntRunGenerator[bin_, o_, headerFile_] :=
  Module[{tmp = headerFile <> ".tmp", rc, sz, trun},
    {trun, rc} =
      AbsoluteTiming[
        Run[
          ntDeviceEnvPrefix[o["DeviceTarget"], o["Decorator"]] <> ntTcmallocPrefix[] <>
            "'" <> bin <> "' -n '" <> o["Namespace"] <> "' -d '" <> o["Decorator"] <> "' > '" <> tmp <> "'"]];
    Print["[time]   generator run (reduce+rebase+lower): ", trun, " s"];
    sz =
      If[FileExistsQ[tmp],
        FileByteCount[tmp],
        0];
    If[rc =!= 0 || sz < 64,
      If[FileExistsQ[tmp],
        DeleteFile[tmp]];
      Message[mkGenerateKernel::genfail, "generator run rc=" <> ToString[rc] <> " bytes=" <> ToString[sz] <> " (committed header left intact)"];
      Abort[]];
    If[RenameFile[tmp, headerFile, OverwriteTarget -> True] === $Failed,
      Abort[]];
    Print["wrote header: ", headerFile, " (", sz, " bytes)"];
    ntStageResult["ntRunGenerator", {"Bytes"}, <|"Bytes" -> sz|>]];

(* emit -> write -> (online) compile -> run. realOnlyG is an argument because the deferred
   PruneRealTraces pass re-runs this with the pruned groups (see ntProbeAndReprune). OFFLINE mode
   stops after writing: the `numtrace` CMake target compiles and runs the sources as a build step,
   which writes the traces header (stage 10 deletes an earlier one along with a changed kernel header). *)
ntGenPass[coreNets_, restScalars_, colourNets_, groups_, ncomp_, fillArgSig_, complexQ_, realOnlyG_,
          mVarIdx_, o_, incDir_, genFile_, headerFile_, tables_ : None] :=
  Module[{src, bin = None},
    src = ntEmitGeneratorSources[coreNets, restScalars, colourNets, groups, ncomp, fillArgSig, complexQ,
            realOnlyG, mVarIdx, o, genFile, tables];
    If[o["RunOnline"],
      bin = ntCompileGenerator[genFile, src, o, incDir]["Binary"];
(* Free the codegen memo caches before launching the generator subprocess; they are only needed to
   emit the source. A small saving: most of the Wolfram kernel's resident memory is the `ntk`
   argument itself, which cannot be freed here. *)
      If[$NumTracerVerbose, ntLog["[prof] pre-run  MemoryInUse=", Round[MemoryInUse[]/1048576.], " MB  RSS=", Round[ntWolframRssMB[]], " MB"]];
      $ctCache = <||>; $odCache = <||>; $dsCache = <||>; $dslCache = <||>;
      If[$NumTracerVerbose, ntLog["[prof] post-free MemoryInUse=", Round[MemoryInUse[]/1048576.], " MB  RSS=", Round[ntWolframRssMB[]], " MB"]];
      ntRunGenerator[bin, o, headerFile]];
    ntStageResult["ntGenPass", {"UnitFiles", "Binary"},
      <|"UnitFiles" -> src["UnitFiles"], "Binary" -> bin|>]];

(* ---- STAGE 9: probe + re-prune ----------------------------------------------------------------
   Semantic complexQ: the syntactic flag only says SOME coefficient carries an `i`; whether the
   assembled flow is actually real depends on the trace VALUES. The probe settles it against the
   generated traces and writes the verdict macro that selects one of the bodies of ntKernelBody.
   Offline the same probe source is compiled and run by the `numtrace` build target instead.
   "Reprune": the verdict was taken on the UNPRUNED traces, so a real verdict (Pure/RePart)
   certifies the imaginary residual cancels and a pruned re-generation is lossless for the
   consumer. A Complex verdict keeps all-complex traces. *)
ntProbeAndReprune[o_, integrand_, args_, fillArgs_, angleDecls_, drAtoms_, pruneG_,
                  complexQ_, genFile_, headerFile_] :=
  Module[{probeFile = None, verdict = None, reprune = False},
    If[complexQ && !o["ComplexEndProjection"],
      probeFile = FileNameJoin[{DirectoryName[genFile], "probe_" <> o["Namespace"] <> ".cpp"}];
      ntExportCpp[probeFile, ntProbeSource[integrand, args, fillArgs, o["AngleDefs"], angleDecls, o["NsHome"], headerFile, drAtoms]];
      Print["wrote probe: ", probeFile];
      If[o["RunOnline"] && o["RealProbe"],
        verdict = ntRunProbe[probeFile, DirectoryName[headerFile], FileNameJoin[{DirectoryName[headerFile], ntVerdictFile[o["Namespace"]]}], o["VerdictMacro"]];
        ntLog["[probe] verdict -> ", verdict];
        If[o["PruneRealTraces"] && MemberQ[{"Pure", "RePart"}, verdict] && MemberQ[pruneG, True],
          ntLog["[prune] PruneRealTraces: regenerating with ", Count[pruneG, True], "/", Length[pruneG],
            " real-coeff groups pruned (probe verdict '", verdict, "' was taken on the unpruned traces)"];
          reprune = True]]];
    ntStageResult["ntProbeAndReprune", {"ProbeFile", "Verdict", "Reprune"},
      <|"ProbeFile" -> probeFile, "Verdict" -> verdict, "Reprune" -> reprune|>]];

(* ---- STAGE 10: kernel header (write-if-changed) + per-flow numtrace manifest ------------------
   The manifest is written LAST, so a flow that aborted part-way leaves no manifest claiming to be
   buildable. Offline it says 0 (the numtrace target still owes the kernels); online everything is
   already done, so it says 1 and the target skips the flow.
   Offline, the traces header of an earlier emission is deleted before a new kernel header is written:
   the numtrace target regenerates it anyway, and a session killed before the manifest must not leave
   the new kernel header next to the old traces.
   $ntBeforeManifest[hoistCount] runs between the kernel header and the manifest. *)
$ntBeforeManifest = Function[Null];

ntWriteKernelAndManifest[o_, header_, kernelFile_, genFile_, headerFile_, unitFiles_, complexQ_, probeFile_, hoistCount_] :=
  Module[{mf},
    If[FileExistsQ[kernelFile] && Import[kernelFile, "Text"] === header,
      Print["unchanged: ", kernelFile],
      If[o["Offline"] && FileExistsQ[headerFile],
        DeleteFile[headerFile]];
      ntExportKernel[kernelFile, header];
      Print["wrote kernel: ", kernelFile]];
    $ntBeforeManifest[hoistCount];
    mf = ntWriteManifest[DirectoryName[kernelFile],
      <|"Class" -> o["Name"], "Namespace" -> o["Namespace"], "Generator" -> genFile, "Traces" -> headerFile, "Units" -> unitFiles,
        "Decorator" -> o["Decorator"], "MainOpt" -> o["MainOpt"], "Complex" -> complexQ, "Probe" -> probeFile,
        "DeviceTarget" -> o["DeviceTarget"], "Generated" -> !o["Offline"]|>];
    Print["wrote manifest: ", mf, If[o["Offline"], " (generated: 0 — run `make numtrace`)", " (generated: 1)"]];
    ntStageResult["ntWriteKernelAndManifest", {"Manifest"}, <|"Manifest" -> mf|>]];

(* ---- the driver -------------------------------------------------------------------------------- *)
mkGenerateKernel::emptynets = "Flow `1` produced no generator nets (nets=`2`, groups=`3`) — nothing to emit. Aborting instead of writing a placeholder kernel. (Either NumTrace returned no usable diagrams, or every diagram was dropped during the net build.)";

mkGenerateKernel[NTKernel[k_], genFile_, kernelFile_, headerFile_, opts : OptionsPattern[]] :=
  Block[{$RecursionLimit = $RecursionLimit, $ctCtx = $ctCtx, $ntDressResolve = $ntDressResolve,
         $ntCanonIdsSrc = $ntCanonIdsSrc, $ntCanonRules = $ntCanonRules,
         $ntComplexRuntimeProjection = $ntComplexRuntimeProjection,
         $diagDrIntern = $diagDrIntern, $drIntern = $drIntern,
         $ctCache = <||>, $dsCache = <||>, $odCache = <||>, $dslCache = <||>},
  Module[{o, fr, ms, complexQ, nets, incDir, dd, grp, assembled, hoist, integrand, prune, nGrp, tables,
          hasDr, lookups, pre, sig, part, header, ncomp, gen, probe},
    Needs["FunKit`"];
(* The integrand Sum and COEN's lowering recurse ~linearly in the number of trace groups (>1000 on
   large flows). Hitting $RecursionLimit does NOT abort: it returns a held expression and the kernel
   is silently skipped. Raise the limit; a real runaway still hits the ceiling. *)
    $RecursionLimit = Max[$RecursionLimit, 1048576];
    o = ntGenOptions[opts];
    fr = ntFrameSpec[k, o["Components"], o["SymbolDefs"]];
    ms = ntMatsubaraSymbol[o["MatsubaraVar"], fr["NComp"]["usyms"], fr["FillArgs"]];
(* A syntactic `i` anywhere (e.g. projector i x imaginary non-abelian colour f^abc T^b T^c =
   (iN/2) T^a) makes the flow complexQ; the colour constant stays COMPLEX and the probe decides
   whether the assembled integrand is actually real. A complex FRAME (a quark frequency p0 - I muq)
   makes the traces themselves complex, with no `i` in any diagram. *)
    complexQ = !FreeQ[k["Diagrams"], Complex] || TrueQ[fr["NComp"]["complex"]];
    nets = ntBuildNets[k["Diagrams"], fr["Env"], fr["Mask"], fr["Frame"],
             ntResetGeneration[fr["Env"], fr["Mask"], fr["Frame"]]];
(* the C++ headers are needed by the diagonal-dressing seam and by an online generator build *)
    incDir =
      If[o["RunOnline"] || ntDiagDressedQ[nets["ColourNets"]],
        ntResolveIncludeDir[o["IncludeDir"]],
        None];
    dd = ntApplyDiagDressings[nets["ColourNets"], nets["DiagDrExprs"], nets["NetCoeff"], nets["FactorNets"],
           fr["Frame"], incDir];
    grp = ntTimedLog["group traces",
            ntGroupTraces[dd["NetCoeff"], dd["ColourDressingToken"], nets["FactorIdsOf"], nets["FactorNets"],
              nets["FactorCompOf"]]];
    assembled = ntTimedLog["assemble integrand",
                  ntAssembleIntegrand[grp["Groups"], grp["NAdditiveGroups"], grp["FactorGroupsOf"], dd["NetCoeff"],
                    dd["ColourDressingToken"], nets["FactorIdsOf"], ntTraceRef[o["NsHome"]]]["Integrand"]];
    hoist = ntTimedLog["k-only lookup hoist",
              ntHoistLoopConstLookups[assembled, fr["Args"], o["Dressings"], o["HoistLoopConstLookups"], nets["DrAtoms"]]];
    integrand = hoist["Integrand"];
    nets["DrAtoms"] = hoist["DrAtoms"];
(* a package global read several call layers down (ntPureIntegrand/ntRePartIntegrand ->
   ntProjectIntegrand); assigned unconditionally so a flow never inherits another's setting. *)
    $ntComplexRuntimeProjection = o["ComplexRuntimeProjection"];
    prune = ntPruneSpec[dd["NetCoeff"], grp["Groups"], complexQ, o["Offline"],
              o["PruneRealTraces"], o["RealProbe"], o["RunGenerator"]];
    nGrp = Length[grp["Groups"]];
(* surface the post-net-build shape, and abort on empty nets / empty grouping rather than emit a
   placeholder kernel. *)
    ntLog["[prof] post-net-build: nets=", Length[nets["CoreNets"]], " groups(nGrp)=", nGrp, " complexQ=", complexQ];
    If[Length[nets["CoreNets"]] === 0 || nGrp === 0,
      Message[mkGenerateKernel::emptynets, o["Name"], Length[nets["CoreNets"]], nGrp];
      Abort[]];
    hasDr = !FreeQ[nets["CoreNets"], _ntDressedCore];
    lookups = ntTimedLog["body lookups",
                ntBodyLookups[If[hasDr, nets["DrAtoms"], {}], integrand, o["ShareInterpolatorIndex"], o["SharedGrids"]]];
    o["LookupRules"] = lookups["Rules"];
    pre = ntKernelPreamble[o["AngleDefs"], fr["FillArgs"], nets["DrAtoms"], hasDr, o["NsHome"],
            o["SupportNamespace"], lookups];
    sig = ntKernelSignature[o, fr["Args"], fr["FillArgs"], hoist["HoistCalls"], hoist["HoistSyms"],
            hasDr, nets["DrAtoms"]];
    ntAssertNumericIntegrand[integrand];
    part = ntTimedLog["finite-extent partition",
             ntFiniteExtentPartition[integrand, ms["MatsubaraSym"], o["DecayingRegulators"], o["MatsubaraFiniteExtent"]]];
    tables =
      With[{t = ntTraceTableSpec[o, fr["NComp"], fr["Args"], o["CoordinateArgNames"], ms["MatsubaraSym"]]},
        If[t === None, None,
          (* the table fill takes the kinematic fill arguments only, never the dressings *)
          Join[t, <|"FillArgNames" -> (SymbolName /@ fr["FillArgs"]),
                    "FillArgSigDouble" -> StringRiffle[("[[maybe_unused]] double " <> SymbolName[#])& /@ fr["FillArgs"], ", "]|>]]];
    o["PhiEven"] = ntTimedLog["phi parity",
                     ntPhiEvenQ[o["PhiEvenVar"], fr["Frame"], fr["SymDefs"], k["Diagrams"], integrand]];
    header = ntLowerKernel[o, integrand, part, sig, pre["Preamble"], complexQ, ms["MatsubaraSym"],
               ms["MVarIdx"], fr["SymDefs"], headerFile, tables]["Header"];
    (* the generator also needs which dressing atoms are complex (see ntDrSplit) *)
    ncomp = Append[fr["NComp"], "drComplex" -> (ntDrComplexQ /@ nets["DrAtoms"])];
    gen = ntGenPass[nets["CoreNets"], nets["RestScalars"], dd["ColourNets"], grp["Groups"], ncomp,
            sig["FillArgSig"], complexQ, prune["realOnlyG"], ms["MVarIdx"], o, incDir, genFile, headerFile, tables];
    probe = ntProbeAndReprune[o, integrand, fr["Args"], fr["FillArgs"], pre["AngleDecls"],
              nets["DrAtoms"], prune["pruneG"], complexQ, genFile, headerFile];
(* the deferred PruneRealTraces pass: re-emit with the pruned groups *)
    If[probe["Reprune"],
      gen = ntGenPass[nets["CoreNets"], nets["RestScalars"], dd["ColourNets"], grp["Groups"], ncomp,
              sig["FillArgSig"], complexQ, prune["pruneG"], ms["MVarIdx"], o, incDir, genFile, headerFile, tables]];
    ntWriteKernelAndManifest[o, header, kernelFile, genFile, headerFile, gen["UnitFiles"], complexQ,
      probe["ProbeFile"], Length[hoist["HoistCalls"]]];
(* "Front": what a kernel group (MakeNTKernelGroupDiFfRG) needs to lower this flow together with others *)
    <|"KernelFile" -> kernelFile,
      "Front" -> <|"Options" -> o, "Integrand" -> integrand, "DrAtoms" -> nets["DrAtoms"], "HasDr" -> hasDr,
        "Args" -> fr["Args"], "FillArgs" -> fr["FillArgs"], "SymDefs" -> fr["SymDefs"], "Signature" -> sig,
        "Partition" -> part, "MatsubaraSym" -> ms["MatsubaraSym"], "MVarIdx" -> ms["MVarIdx"],
        "ComplexQ" -> complexQ, "TracesFile" -> headerFile, "Tables" -> tables|>|>]];

(* ---- MakeNTKernel: the public kernel emitter. --------------------------------------
   MakeNTKernel[ntk, genFile, kernelFile, tracesFile] emits the numeric matrix-product kernel:
   a build-time generator program (genFile, + net-builder units + decl header), run to produce the
   committed straight-line traces header (tracesFile), and the kernel header (kernelFile) that fills
   the fundamental symbols and calls the traces. Options are forwarded to mkGenerateKernel, whose
   Options list documents them. *)
Options[MakeNTKernel] = Prepend[Options[mkGenerateKernel], "ComputeType" -> "double"];

MakeNTKernel::nfiles = "MakeNTKernel needs three output files: MakeNTKernel[ntk, genFile, kernelFile, tracesFile].";

MakeNTKernel[ntk : NTKernel[_], file_, opts : OptionsPattern[]] := (
    Message[MakeNTKernel::nfiles];
    Abort[]);

(* An UNKNOWN option name is refused, not ignored: `OptionsPattern[]` matches any rule, so a typo or
   a removed option would otherwise be swallowed silently. Checked at the public entry point, where
   the user's spelling arrives. *)
MakeNTKernel::optname = "Unknown option name(s) `1`. MakeNTKernel accepts: `2`. An unrecognised name is NOT applied — OptionsPattern[] matches any rule, so it would otherwise be swallowed silently and the setting would simply not take effect (this is what happened to \"Backend\" -> \"Dense\" after that option was removed). Check the spelling, or drop the option.";

ntAssertKnownOptions[opts_List] :=
  With[{unknown = Complement[Cases[opts, (nm_ -> _) | (nm_ :> _) :> ntParamName[nm]], ntParamName /@ Keys[Options[MakeNTKernel]]]},
    If[unknown =!= {},
      Message[MakeNTKernel::optname, unknown, Sort[ntParamName /@ Keys[Options[MakeNTKernel]]]];
      Abort[]]];

(* "ComputeType" picks the precision the EMITTED kernel runs in ("double" or "float", or a complex type
   of either, as for DiFfRG's MakeKernel); derivation and the generator stay in double. It is scoped to
   this one generation: the emitter strings read $ntRealT, and FunKit prints float literals. *)
MakeNTKernel::ctype = "\"ComputeType\" -> `1` is neither a double nor a float type.";

ntRealTypeOf[t_String] :=
  Which[
    StringContainsQ[t, "float"], "float",
    StringContainsQ[t, "double"], "double",
    True, Message[MakeNTKernel::ctype, t]; Abort[]];

MakeNTKernel[ntk : NTKernel[_], genFile_, kernelFile_, tracesFile_, opts : OptionsPattern[]] :=
  ntMakeNTKernel[ntk, genFile, kernelFile, tracesFile, opts]["KernelFile"];

(* MakeNTKernel's body, returning <|"KernelFile", "Front"|> ("Front" for MakeNTKernelGroupDiFfRG). Explicit
   opts win (first match) and MakeNTKernel's own defaults fill the rest, so SetOptions[MakeNTKernel, ...]
   reaches the generator. *)
ntMakeNTKernel[ntk : NTKernel[_], genFile_, kernelFile_, tracesFile_, opts : OptionsPattern[MakeNTKernel]] := (
  ntAssertKnownOptions[Flatten[{opts}]];
  With[{realT = ntRealTypeOf[OptionValue[MakeNTKernel, {opts}, "ComputeType"]]},
    Block[{$ntRealT = realT,
           FunKit`Private`$codePrecision = If[realT === "float", "single", FunKit`Private`$codePrecision]},
      mkGenerateKernel[ntk, genFile, kernelFile, tracesFile, Sequence @@ FilterRules[Join[{opts}, Options[MakeNTKernel]], Options[mkGenerateKernel]]]]]);
