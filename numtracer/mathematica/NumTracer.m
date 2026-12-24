(* ::Package:: *)

(* NumTracer` — Mathematica front-end that turns a traced tensor network into a
   C++ kernel (engine headers in include/numtracer/).

   Two public entry points:
     NumTrace[net, opts]     builds an intermediate-expression tree (an NTKernel)
                             from a network written in the DSL heads below;
     MakeNTKernel[ntk, ...]  serialises that tree to C++ via the numeric
                             matrix-product backend (the sole generation path).

   The network is `Σ_terms coeff(dressings…) × trace(momenta)`: the trace is a
   contraction of the tensor heads (contracted numerically to a Poly, then
   Horner-lowered to a real straight-line kernel), the coeff is flat C++. This is exactly the split
   tests/refshim/flow_ym_zc.hpp demonstrates by hand — we generate it. *)

BeginPackage["NumTracer`"];

Unprotect["NumTracer`*"];

ClearAll["NumTracer`*"];

(* ---- public entry points ---- *)

NumTrace::usage = "NumTrace[net, \"Frame\"->frame, \"Args\"->{...}] analyses a DSL tensor network into an NTKernel[<|...|>]: a list of terms, each a scalar coefficient times one or more independent contraction components, plus the env-id layout and frame needed to emit code. \"SymmetryReduction\" -> True (default False) keeps one of the diagrams that a rotation of the loop momentum maps onto each other; the integral is unchanged, the integrand is not. Scalar symbols outside \"Args\" are declared with \"SymmetryReduction\" -> {\"Constants\" -> {...}, \"AngleDefs\" -> {symbol -> expression}}.";

MakeNTKernel::usage = "MakeNTKernel[ntk, genFile, kernelFile, tracesFile, \"Name\"->\"X\", \"Namespace\"->ns, \"Dressings\"->{...}] serialises an NTKernel to C++ via the numeric matrix-product backend: a build-time generator program at `genFile`, run to produce the committed straight-line traces header `tracesFile`, and the kernel header `kernelFile` that fills the fundamental symbols and calls them. \"ComputeType\" -> \"float\" emits a kernel that runs purely in single precision (the derivation stays in double).";

NTKernel::usage = "NTKernel[assoc] is the analysed intermediate-expression tree produced by NumTrace and consumed by MakeNTKernel.";

(* Attached to the package's primary entry point rather than to a symbol of its own: the file that
   failed may be the one that would have defined any more specific symbol. See ntLoadPart below. *)
NumTrace::loadsyntax = "NumTracer FAILED TO LOAD: `1` has a syntax error (see the Syntax:: message above). Get does not fail on it — the definitions after the error are silently missing — so loading is aborted. An unbalanced bracket is reported where parsing gave up, not where it is: look for the unclosed bracket earlier in the file.";

FromFunKit::usage = "FromFunKit[flow, \"FlavourGroup\"->n] rewrites a FunKit traced flow (after // dressingRules) into the NumTracer DSL; scalar products become ntSP, resolved by the frame. SU(N) group tokens get their rank baked into the ntSUN* heads — colour from Global`Nc, the isospin group from \"FlavourGroup\" (default Global`Nf or 2). Dummy labels are numbered per call: multiply FunKit expressions before FromFunKit, not FromFunKit results.";

MakeNTKernelDiFfRG::usage = "MakeNTKernelDiFfRG[ntk, \"Name\"->\"ZA\", \"Integrator\"->\"Integrator_p2_1ang\", \"Parameters\"->kernelParameterList, \"IntegrationVariables\"->{\"l1\",\"cos1\"}, \"AngleDefs\"->{...}] scaffolds the DiFfRG flows/<Name>/ plumbing (MakeKernel on a placeholder body that carries an #error until the traced kernel replaces it, so an emission killed partway leaves a flow that does not compile) and overwrites kernel.hh/kernel_impl.hh/kernels.hh with the NumTracer-traced numeric kernel. Dressings and their interpolator type are auto-derived from Parameters; the Regulator alias and the DiFfRG emission constants (namespace, includes, support API) are baked in. A loop-independent term flat-added to the integral (DiFfRG's constExpr) can be passed either positionally — MakeNTKernelDiFfRG[ntk, constExpr, opts] — or as \"Constant\"->expr; it populates constant(p,k,dressings) and is a plain expression (e.g. ZA[p]), not an NTKernel. \"ComputeType\" -> \"float\" makes the whole runtime path (traces, kernel body, DiFfRG integrator) single precision while map()/get() keep double results; \"ctype\" is its deprecated spelling. Pair with UpdateNTFlows. Requires DiFfRG to be loaded.";

MakeNTKernelGroupDiFfRG::usage = "MakeNTKernelGroupDiFfRG[{ntk1, ntk2, ...}, \"Name\"->\"G\", \"Outputs\"->{\"o1\", \"o2\", ...}, opts] generates ONE DiFfRG flow G that computes several projections of the same loop at once and returns them as a DiFfRG::MultiValue: map() takes one destination per output (flows.G.map({&res[i], &res[j]}, coordinates, args...)), get() a DiFfRG::MultiValue<double, N>&. Everything the members share -- angles, dressing lookups and their coordinate transforms, dressing atoms, common subexpressions -- is computed once, which makes the group cheaper than separate flows. Each member keeps its own traces, generated as an ordinary flow under flows/G/<output>/. \"Constants\" -> {c1, c2, ...} gives one loop-independent constant per output; the other options are those of MakeNTKernelDiFfRG and apply to all members (under \"TraceTables\" the group keeps one table with the entries of every tabulated member, which must then agree in their table scales), and \"Namespaces\" -> {...} names the members' C++ namespaces (default ToLowerCase[<output>_<G>]). The members must agree in parameters, frame and Matsubara traits, and must not mix genuinely complex and real probe verdicts, which the generated kernel checks at compile time. Requires DiFfRG with MakeKernelGroup and FunKit with \"MultiReturn\".";

UpdateNTFlows::usage = "UpdateNTFlows[name] runs DiFfRG's UpdateFlows[name] then idempotently patches flows/CMakeLists.txt (find_package(NumTracer), NumTracer link, numtrace target). Bundling the two makes the CMake patch atomic, so it can never be left un-applied after an UpdateFlows regenerates the file. Requires DiFfRG to be loaded.";

NTFlowSelectedQ::usage = "NTFlowSelectedQ[name] is True when the flow `name` is part of the current selection. The selection comes from the NT_FLOWS environment variable (a comma-separated list of flow names); unset or empty selects EVERY flow, so an ungated script is unaffected. Read fresh on every call, so SetEnvironment[\"NT_FLOWS\" -> ...] works from a .wls that has already loaded the package.";

NTFlowGate::usage = "NTFlowGate[name, body] evaluates `body` only when NTFlowSelectedQ[name]; otherwise it prints one skip line and returns Null. HoldRest, so a skipped flow costs nothing -- wrap the WHOLE flow (the FunKit derivative and NumTrace included, not just the emit call), or the expensive part still runs. This is what lets one derivation file be sliced across several processes: run it N times with disjoint NT_FLOWS, then aggregate once with UpdateNTFlows (which rebuilds flows/CMakeLists.txt by scanning the flows directory, so it does not care which process wrote what).";

NTFlowSliceQ::usage = "NTFlowSliceQ[] is True when an NT_FLOWS selection is in force, i.e. this run emits a SLICE of the derivation file rather than all of it. A derivation file guards its final UpdateNTFlows with it: UpdateFlows builds flows/CMakeLists.txt from what is on disk, and in a slice the sibling processes have not finished writing their flows yet, so the aggregation must happen once, afterwards.";

NTFlowSelectionReport::usage = "NTFlowSelectionReport[] prints the NT_FLOWS entries that no NTFlowGate in this run ever matched -- i.e. the typos. Returns that list ({} when the selection was clean or absent). Call it at the END of a derivation file: a sliced run that silently emits nothing is otherwise indistinguishable from one that had nothing to do.";

SetNumTracerThreads::usage = "SetNumTracerThreads[n] caps the code-generator to n worker threads for BOTH generation phases; SetNumTracerThreads[nA, nB] sets them separately. Phase A is the parallel Dirac-trace contraction (peak RSS ~nA x the per-contraction working set). Phase B is the per-net fold AND the CSE/Horner LOWERING of the kernel. Two consequences for nB: (1) each phase-B worker holds one full (possibly large) contraction, so on the dense quark flows a large nB drives peak memory; but (2) the lowering is compute-heavy and parallel, so a SMALL nB badly slows compute-bound flows with big kernels (e.g. the pure-gauge ZA4 / ZA4-full-basis: its phase-B+lower is ~600 s at nB=2 vs tens of seconds unthrottled). Therefore throttle ONLY around the RAM-heavy flows (the 4-point two-quark-two-gluon vertices) and keep nB high (or unset) everywhere else — do NOT set a low global cap at the top of a multi-flow script. The counts are exported as the NT_GEN_MAXW / NT_GEN_MAXW_B environment variables, read by the generator at run time (inherited through Run[]); call it any time BEFORE code generation. Under \"Offline\" -> True there is no Run[] to inherit them — the generator is launched later by the `numtrace` CMake target — so the values in force at emit time are additionally RECORDED into the flow's numtrace.json (\"maxw\"/\"maxw_b\", 0 = unset) and re-applied per flow by the build, where they lower (never raise) the build's own -jN. Returns {nA, nB}. SetNumTracerThreads[] reports the current setting. NT_GEN_MAXW only ever LOWERS the count below hardware concurrency; it cannot raise it.";

GetNumTracerThreads::usage = "GetNumTracerThreads[] returns {nA, nB} = the currently configured {phase-A, phase-B} generator thread caps (Automatic when unset, i.e. hardware concurrency). See SetNumTracerThreads.";

(* ---- DSL tensor heads (inert tags; first arg of the momentum-bearing ones is
        a momentum/4-vector symbol, the rest are contraction index labels) ---- *)

ntMetric::usage = "ntMetric[mu, nu] — Euclidean Lorentz metric delta_{mu nu}.";

ntVec::usage = "ntVec[q, mu] — tensor leg q_mu of momentum q (mu a symbolic Lorentz label). ntVec[q, i] with a literal INTEGER i (0-based, 0 = temporal/Matsubara) is the scalar component q_i, resolved by the frame like ntSP — used for finite-T objects such as ntVec[p, 0] = pi T.";

ntEpsFund::usage = "ntEpsFund[N, i1, ..., iN] -- the SU(N) FUNDAMENTAL Levi-Civita (totally antisymmetric invariant), carrying exactly N indices (colour SU(3): 3; isospin SU(2): 2). Comes from FunKit's epsFundCol/epsFundFlav. Never reaches the C++ engine: NumTrace contracts epsilon PAIRS into Kronecker deltas (eps.eps = k! det(delta)) via expandFundEps, since a lone epsilon is not an SU(N) invariant. The ADJOINT epsilon is separate and SU(2)-only -- there eps^abc = f^abc exactly, so FromFunKit rewrites it to ntSUNf[2,...]; that identification does NOT generalise to SU(N).";

ntUnitVec::usage = "ntUnitVec[i] — the constant unit basis 4-vector e_i (i = 0..3, 0 = temporal/Matsubara). Not written by hand: NumTrace introduces it when it rewrites a FIXED-component Lorentz index (gamma^0 and friends, the finite-T 3+1 split used by the four-quark Fierz bases) into a contraction with e_i, and injects its components into the frame. A fixed-component gamma is therefore emitted as an ordinary slash.";

ntSpatialVec::usage = "ntSpatialVec[q] — the SPATIAL part of momentum q as a momentum in its own right: components {0, q_1, q_2, q_3} (slot 0 = temporal/Matsubara). Not written by hand: FromFunKit introduces it for FormTracer's finite-T acronym vecs[q, mu], which becomes ntVec[ntSpatialVec[q], mu]. NumTrace pushes it through sums (it is linear) and injects the resulting components into the frame, so downstream it is an ORDINARY momentum leaf — in particular a spatial slash vecs[q,mu] gamma[mu,d1,d2] is emitted as an ordinary slash and frameMask prunes its zero temporal component. Contrast ntSPS, the spatial scalar product, which is a scalar coefficient and needs no leaf.";

ntTransProj::usage = "ntTransProj[q, mu, nu] — transverse projector P_{mu nu}(q) = delta - q_mu q_nu/q^2 (valid at finite T).";

ntLongProj::usage = "ntLongProj[q, mu, nu] — longitudinal projector q_mu q_nu/q^2.";

ntElectricProj::usage = "ntElectricProj[q, mu, nu] — finite-T electric (time-like-transverse) projector P_E = P_T - P_M. Component 0 is the heat-bath/temporal direction.";

ntMagneticProj::usage = "ntMagneticProj[q, mu, nu] — finite-T magnetic (spatial-transverse) projector P_M_{ij} = delta_{ij} - q_i q_j/|q_vec|^2 (i,j spatial; temporal rows/cols vanish).";

(* ---- SU(N) group heads (colour, flavour/isospin, or any further group): one
        N-parameterized family. The leading argument N is the SU(N) rank, so several
        groups of different (or even equal) rank coexist in one network — the engine keeps
        them apart by their disjoint contraction ids and contracts each rank separately. ---- *)

ntSUNf::usage = "ntSUNf[N, a, b, c] — SU(N) structure constant f^{abc} (adjoint indices). The leading argument N is the SU(N) rank of the group the indices belong to.";

ntSUNd::usage = "ntSUNd[N, a, b, c] — SU(N) totally symmetric tensor d^{abc} = 2 tr({T^a, T^b} T^c) (adjoint indices, rank N), i.e. {T^a, T^b} = delta^{ab}/N + d^{abc} T^c. Vanishes identically for SU(2). FunKit has no d token, so this head is written directly in the DSL.";

ntSUNDeltaAdj::usage = "ntSUNDeltaAdj[N, a, b] — SU(N) adjoint Kronecker delta^{ab} (rank N).";

ntSUNT::usage = "ntSUNT[N, a, i, j] — SU(N) fundamental generator (T^a)_{ij} (adjoint a, fundamental i,j; rank N).";

ntSUNDeltaFund::usage = "ntSUNDeltaFund[N, i, j] — SU(N) fundamental Kronecker delta_{ij} (rank N).";

ntSUNDiagFund::usage = "ntSUNDiagFund[N, i, j, spec] — a fundamental Kronecker delta_{ij} (rank N) carrying a PER-COMPONENT dressing. `spec` is a rules list {c1 -> expr1, c2 -> expr2, ..., Default -> defExpr}: `ci` are 1-based component indices (1..N) and each `expri` is a COMPLETE scalar dressing expression, kinematics included — e.g. {1 -> Zu[scale], 2 -> Zd[scale]}. A Default -> defExpr rule dresses every unnamed component, and components with neither a rule nor a Default are DROPPED (contribute nothing). Folds (via sun_value_dressed) to Σ_i c_i expr_i instead of the flavour-blind δ — this dresses e.g. the u- and d-quark differently WITHIN the SU(N) trace, no per-flavour diagram split. Each component may use its own scale. Kinematic heads (ntVec/ntSP/ntSPS) inside an expr are frame-resolved at kernel generation; a component that is a pure PROJECTOR rather than a carrier of physics is simply `c -> 1`.";

ntSUNDiagAdj::usage = "ntSUNDiagAdj[N, a, b, spec] — an adjoint Kronecker delta^{ab} (rank N) carrying a PER-COMPONENT adjoint dressing. `spec` is a rules list {c1 -> expr1, ..., Default -> defExpr} over the N^2-1 adjoint components, each `expri` a COMPLETE scalar dressing expression. This is how a gluon condensed along the Cartan is written (ntSUNDiagAdj[3, a, b, {7 -> A03[scale], 8 -> A08[scale]}] — the adjoint components follow the generalized Gell-Mann order, off-diagonal generators first and the diagonal ones last, so lambda_3, lambda_8 are components 7, 8), the other 6 colours dropping out with no dead terms. Pinning a FIXED adjoint index uses the same head with `c -> 1`, since SUNFac has no pinned-index kind of its own.";


ntSP::usage = "ntSP[q1, q2] — Lorentz scalar product q1.q2 (a scalar coefficient).";

ntSPS::usage = "ntSPS[q1, q2] — spatial (finite-T) scalar product q1_vec.q2_vec = ntSP[q1,q2] - q1_0 q2_0 (a scalar coefficient).";

ntDress::usage = "ntDress[head, args...] — an opaque scalar dressing emitted verbatim as head(args).";

(* ---- Dirac (spinor) sector heads. din/dout are spinor axis labels; mu a Lorentz label.
        A slashed momentum is ntGamma[mu, din, dout] contracted with ntVec[q, mu]. ---- *)

ntGamma::usage = "ntGamma[mu, din, dout] — Dirac gamma^mu carrying a Lorentz axis mu and spinor axes din,dout (-> Dirac::gamma_axis).";

ntGamma5::usage = "ntGamma5[din, dout] — Dirac gamma_5 on spinor axes din,dout.";

ntC::usage = "ntC[din, dout] — the charge-conjugation matrix C = gamma^2 gamma^4 on spinor axes din,dout. Satisfies C^T = C^-1 = -C, C gamma_mu^T C^-1 = -gamma_mu and C gamma5^T C^-1 = +gamma5 (arXiv:2606.23772 Eq. 46). Like gamma5 it is block-diagonal in the Weyl basis, so it does not flip the odd-trace parity. It is what makes an anomalous (qq / qbar qbar) vertex writable — see orderDiracFacs in CodegenNets.m.";

ntSigma::usage = "ntSigma[legA, legB, din, dout] — INTERNAL codegen token for the bare γ-commutator [A,B] on spinor axes din,dout, folded from the struct-7 quark-gluon-vertex σ^{μν}. Each leg is {\"slash\", mom} (a slashed momentum) or {\"free\", mu} (an open Lorentz id). Emitted by foldDiracSigma so the antisymmetric γ-pair is never distributed into two traces.";

ntDeltaDirac::usage = "ntDeltaDirac[din, dout] — spinor identity delta (Dirac::identity); closes a spinor trace.";

(* ---- frame builders (public): a frame fixes each momentum's four components as closed-form
        expressions in the runtime scalars, and is passed to NumTrace via "Frame"->frame. ---- *)

propFrame::usage = "propFrame[p, l1, cos1, q1, ql] — one external direction (q1 along axis 0) + loop (ql in the 0-1 plane at angle cos1). The Zc/ZA symmetric-point kinematics.";

sp3Frame::usage = "sp3Frame[p, l1, cos1, cos2, q1, q2, q3, ql] — three externals at the symmetric point (120 deg in the 0-1 plane) + loop with two angles. The A3 kinematics.";
gen3Frame::usage = "gen3Frame[p1m, p2m, cosP, l1, cos1, cos2, q1, q2, q3, ql] — three externals in a GENERAL configuration (independent magnitudes p1m,p2m and opening angle cosP; q3 = -(q1+q2)) + loop with two angles. Use instead of sp3Frame whenever the symmetric point would be a degenerate slice: the full AqbqDirect basis, for one, has Det[Gram] = 0 there. p1m==p2m, cosP==-1/2 recovers sp3Frame.";

sp4Frame::usage = "sp4Frame[p, l1, cos1, cos2, phi, q1, q2, q3, q4, ql] — four externals at a regular tetrahedron + loop with three angles. The A4 kinematics.";

propFrameFT::usage = "propFrameFT[p0, p, l0, l1, cos1, pSym, lSym] — finite-temperature frame: component 0 is the Matsubara/temporal direction (heat bath u=(1,0,0,0)). External pSym = {p0, p, 0, 0} (p0 e.g. the lowest fermionic Matsubara frequency pi T), loop lSym = {l0, l1 cos1, l1 sqrt(1-cos1^2), 0} with an independent temporal l0.";

sp3FrameFT::usage = "sp3FrameFT[{p10,p20,p30}, p, l0, l1, cos1, phi, q1, q2, q3, ql] — finite-temperature 3-point frame: three externals at the SPATIAL symmetric point (equal spatial length p, 120 deg apart in the spatial 1-2 plane, summing to zero), each carrying its own temporal component from p0s; loop ql = {l0, l1 sin1 cos(phi), l1 sin1 sin(phi), l1 cos1} with an independent Matsubara l0. Slot 0 is temporal, 1..3 spatial. The spatial configuration and the loop parametrisation match DiFfRG's DeclareSymmetricPoints3DP3 exactly, so cos(l,p_i) agrees term by term. The finite-T analogue of sp3Frame.";

sp4FrameFT::usage = "sp4FrameFT[{p10,p20,p30,p40}, p, l0, l1, cos1, phi, q1, q2, q3, q4, ql] — finite-temperature 4-point frame: four externals at the SPATIAL symmetric point (regular tetrahedron in the spatial slots, mutual cosines -1/3), each with its own temporal component; loop as in sp3FrameFT. Matches DiFfRG's DeclareSymmetricPoints3DP4. Note this needs only TWO loop angles where the vacuum sp4Frame needs three: four SPATIAL vectors summing to zero fit in three dimensions.";

frameShiftedLoop::usage = "frameShiftedLoop[frame, lSym, lfSym, shift] — add the FERMIONIC loop-momentum partner lfSym to a finite-T frame: same three-momentum as lSym, temporal component shifted by `shift` (typically pi T). FunKit routes the bare loop momentum onto the regulated line and names it after that line's statistics, so a quark self-energy carries BOTH l1 (gluon-regulator diagram) and lf1 (quark-regulator diagram) at once; with the integrator summing the bosonic tower f0 = 2 pi n T, lf0 = f0 + pi T is the odd tower and the shifted bosonic quadrature reproduces the fermionic sum exactly. Do NOT rewrite lf1 -> l1 at finite T (the vacuum derivations do, correctly, because there the two coincide).";

frameSpatialCosines::usage = "frameSpatialCosines[frame, ql, {q1,...,qn}, p, l1] — the loop-external SPATIAL cosines cos(l,p_i) read off `frame`, returned as the rule list {cosl1p1 -> ..., ...} that the dressing parametrisation and MakeNTKernel's \"AngleDefs\" both consume. Derive them rather than restating them: the tensor part resolves momenta through the frame while the dressings go through AngleDefs, and nothing downstream compares the two.";

Begin["`Private`"];

$NumTracerDirectory = DirectoryName[$InputFileName];

(* ---- generator thread / RAM caps ----
   The generator binary reads NT_GEN_MAXW (phase A: parallel Dirac-trace contraction) and
   NT_GEN_MAXW_B (phase B: per-net fold) via getenv at run time. SetEnvironment mutates the
   process environment that Run[]'s child shell inherits, so setting them here reaches the
   generator with no extra plumbing. Phase A's peak RSS is ~W x the per-contraction working
   set (a hard ceiling), and each phase-B worker holds one full contraction — so for dense
   flows nB is the dominant RAM lever. *)
SetNumTracerThreads[nA_Integer?Positive, nB_Integer?Positive] := (
   SetEnvironment["NT_GEN_MAXW" -> ToString[nA]];
   SetEnvironment["NT_GEN_MAXW_B" -> ToString[nB]];
   {nA, nB});

SetNumTracerThreads[n_Integer?Positive] := SetNumTracerThreads[n, n];

SetNumTracerThreads[] := GetNumTracerThreads[];

GetNumTracerThreads[] := Replace[ntEnvPosInt /@ {"NT_GEN_MAXW", "NT_GEN_MAXW_B"}, 0 -> Automatic, {1}];


(* ---- load the implementation files, LOUDLY ----
   On a syntax error Get returns Null (NOT $Failed), installs every definition before the malformed
   expression and silently drops the rest of the file, leaving the package half-defined with
   symptoms far away (e.g. a missing Options[MakeNTKernel]). Check with the Syntax messages turns
   that into an abort at load time; it is inert on a clean file. *)
ntLoadPart[file_String] :=
  If[Check[Get[FileNameJoin[{$NumTracerDirectory, file}]], $Failed,
       Syntax::sntue, Syntax::sntx, Syntax::sntxi,
       Syntax::bktmcp, Syntax::bktmop, Syntax::tsntxi] === $Failed,
    Message[NumTrace::loadsyntax, file]; Abort[]];

ntLoadPart["DSL.m"];

ntLoadPart["Frames.m"];

ntLoadPart["SymmetryReduction.m"];

ntLoadPart["CodegenCommon.m"];

ntLoadPart["CodegenNets.m"];

ntLoadPart["CodegenFrames.m"];

ntLoadPart["CodegenRealProjection.m"];

ntLoadPart["CodegenBuild.m"];

ntLoadPart["CodegenProbe.m"];

ntLoadPart["CodegenGenerator.m"];

ntLoadPart["CodegenKernel.m"];

ntLoadPart["CodegenTables.m"];

ntLoadPart["CodegenGroup.m"];

ntLoadPart["FunKitAdapter.m"];

ntLoadPart["DiFfRG_compat.m"];

End[];

Protect["NumTracer`*"];

EndPackage[];
