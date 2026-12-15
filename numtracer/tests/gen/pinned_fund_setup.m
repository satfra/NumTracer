(* ::Package:: *)

(* pinned_fund_setup.m — TEST fixture shared by gen_pinned_fund.wls (NumTracer kernels) and
   gen_pinned_fund_form.wls (FORM oracles), so both trace the SAME FunKit expressions.

   A quark propagator that is colour-DIAGONAL but colour-DEPENDENT (the Polyakov-loop / A_0 shape),
   written the way FunKit's colour-split bases write it: one block per colour with a FIXED integer
   fundamental index,
       Σ_c deltaFundCol[A1, c] deltaFundCol[c, A2] ((-i) q-slash G_c(q) + M_c(q) 1).
   FromFunKit must read block c as the projector onto colour c, never as a sum over c.

   Two flows, both with an SU(3)-adjoint scalar phi coupled as phi^a qbar T^a q (colour generator,
   Dirac 1):
     pinPhiFlow[]   the phi two-point from the quark loop: three quark lines, so colour correlates
                    across lines through Σ_a T^a_AB T^a_BA; the mass M is colour-blind here, so its
                    blocks must fold back into a plain delta.
     pinQuarkFlow[] the quark two-point from the phi loop (regulator on phi only): ONE split quark
                    line per diagram, which a contraction reading makes Nc x too large.
   Each flow comes in two spellings of the same propagator: "Pinned" (FunKit's integer blocks, each
   with its own Lorentz dummy) and "Diag" (regrouped by hand into ntSUNDiagFund, one per Dirac
   structure). Plus the flavour analogue, pinFlavourFlow[spelling], the u/d-split scalar two-point of
   gen_flavour_ingroup.wls written with integer flavour blocks. *)

(* ---- colour ---------------------------------------------------------------------------------- *)

pinColourSetup[rdot_] := FSetGlobalSetup[<|
  "FieldSpace" -> <|"Commuting" -> {phi[p, {a}]}, "Grassmann" -> {{qb[p, {d, A}], q[p, {d, A}]}}|>,
  "Truncation" -> <|GammaN -> {{phi, phi}, {phi, qb, q}, {qb, q}}, Propagator -> {{phi, phi}, {qb, q}},
    R -> rdot, Rdot -> rdot, Field -> {{}}|>,
  "FeynmanRules" -> <|GammaN -> {}, Propagator -> {}, R -> {}, Rdot -> {}|>|>];

pinVertex = GammaN[{phi, qb, q}, {{_, {ai_}}, {_, {dqb_, cqb_}}, {_, {dq_, cq_}}}] :>
  TCol[ai, cqb, cq] deltaDirac[dqb, dq];

(* gs, ms: the per-colour slash and mass dressings (heads), each applied to |q| *)
pinQuarkProp["Pinned", gs_, ms_] :=
  Propagator[{q, qb} | {qb, q}, {{m1_, {d1_, c1_}}, {m2_, {d2_, c2_}}}] :>
    With[{s = Sqrt[sp[m2, m2]]},
      Total @ Table[With[{mu = Unique["lm"]},
        deltaFundCol[c1, c] deltaFundCol[c, c2] *
          ((-I) gamma[mu, d1, d2] vec[m2, mu] gs[[c]][s] + ms[[c]][s] deltaDirac[d1, d2])], {c, 1, 3}]];
pinQuarkProp["Diag", gs_, ms_] :=
  Propagator[{q, qb} | {qb, q}, {{m1_, {d1_, c1_}}, {m2_, {d2_, c2_}}}] :>
    With[{s = Sqrt[sp[m2, m2]], mu = Unique["lm"]},
      (-I) gamma[mu, d1, d2] vec[m2, mu] NumTracer`ntSUNDiagFund[3, c1, c2, Thread[{1, 2, 3} -> Through[gs[s]]]] +
        deltaDirac[d1, d2] NumTracer`ntSUNDiagFund[3, c1, c2, Thread[{1, 2, 3} -> Through[ms[s]]]]];

pinQuarkRdot = Rdot[{qb, q}, {{m1_, {d1_, c1_}}, {m2_, {d2_, c2_}}}] :>
  With[{mu = Unique["lm"]}, deltaFundCol[c1, c2] (-I) gamma[mu, d1, d2] vec[m2, mu] RdQ[Sqrt[sp[m2, m2]]]];
pinPhiProp = Propagator[{phi, phi}, {{m1_, {a1_}}, {m2_, {a2_}}}] :> deltaAdjCol[a1, a2] Gp[Sqrt[sp[m2, m2]]];
pinPhiRdot = Rdot[{phi, phi}, {{m1_, {a1_}}, {m2_, {a2_}}}] :> deltaAdjCol[a1, a2] RdP[Sqrt[sp[m2, m2]]];

$pinPhiDressings   = {G1, G2, G3, M, RdQ};
$pinQuarkDressings = {G1, G2, G3, M1, M2, M3, Gp, RdP};

(* phi^a phi^b two-point, projected on delta^ab / 8 *)
pinPhiFlow[spelling_] := Module[{fRG, ext, a1, a2},
  pinColourSetup[{{qb, q}}];
  fRG = FTakeDerivatives[WetterichEquation, {phi[i1], phi[i2]}] // FTruncate // FRoute;
  ext = fRG["1-Loop"]["ExternalIndices"];
  {a1, a2} = (First @ Last[# /. ext] &) /@ {i1, i2};
  UseLorentzLinearity[FTerm[1/8, deltaAdjCol[a1, a2]] **
    (fRG["1-Loop"]["Expression"] /. {pinVertex, pinQuarkProp[spelling, {G1, G2, G3}, {M, M, M}],
      pinQuarkRdot, pinPhiProp})] //. {lf1 -> l1}];

(* qbar q two-point, projected on delta_col (1 + i p-slash) / (4 Nc) *)
pinQuarkFlow[spelling_] := Module[{fRG, ext, dA, cA, dB, cB},
  pinColourSetup[{{phi, phi}}];
  fRG = FTakeDerivatives[WetterichEquation, {qb[i1], q[i2]}] // FTruncate // FRoute;
  ext = fRG["1-Loop"]["ExternalIndices"];
  {{dA, cA}, {dB, cB}} = (Last[# /. ext] &) /@ {i1, i2};
  UseLorentzLinearity[
    FTerm[1/12, deltaFundCol[cB, cA], deltaDirac[dB, dA] + I gamma[nu, dB, dA] vec[p1, nu]] **
    (fRG["1-Loop"]["Expression"] /. {pinVertex, pinQuarkProp[spelling, {G1, G2, G3}, {M1, M2, M3}],
      pinPhiProp, pinPhiRdot})] //. {lf1 -> l1}];

(* ---- flavour ---------------------------------------------------------------------------------
   gen_flavour_ingroup.wls's scalar two-point (Yukawa i gamma5, colour delta) with the u/d dressings
   as integer flavour blocks, in the engine spelling (deltaFlavFundGen, SU(2) via "FlavourGroup") or
   the blind one (deltaFundFlav, which needs Nf = 2). Same kernel signature as flow_flavour_split. *)
pinFlavourFlow[spelling_] := Module[{fd, fRG, vtx, prop, rdot},
  fd = Switch[spelling, "Engine", deltaFlavFundGen, "Blind", deltaFundFlav];
  FSetGlobalSetup[<|
    "FieldSpace" -> <|"Commuting" -> {sig[p]}, "Grassmann" -> {{qb[p, {di, ci, fi}], q[p, {di, ci, fi}]}}|>,
    "Truncation" -> <|GammaN -> {{sig, sig}, {sig, qb, q}, {qb, q}}, Propagator -> {{sig, sig}, {qb, q}},
      R -> {{qb, q}}, Rdot -> {{qb, q}}, Field -> {{}}|>,
    "FeynmanRules" -> <|GammaN -> {}, Propagator -> {}, R -> {}, Rdot -> {}|>|>];
  fRG = FTakeDerivatives[WetterichEquation, {sig[i1], sig[i2]}] // FTruncate // FRoute;
  vtx = GammaN[{sig, qb, q}, {{_}, {_, {dqb_, cqb_, fqb_}}, {_, {dq_, cq_, fq_}}}] :>
    I gamma5[dqb, dq] deltaFundCol[cqb, cq] fd[fqb, fq];
  prop[h_, gu_, gd_] := h[{q, qb} | {qb, q}, {{m1_, {d1_, c1_, f1_}}, {m2_, {d2_, c2_, f2_}}}] :>
    With[{s = Sqrt[sp[m2, m2]], mu = Unique["lm"]},
      deltaFundCol[c1, c2] (fd[f1, 1] fd[1, f2] gu[s] + fd[f1, 2] fd[2, f2] gd[s]) *
        (-I) gamma[mu, d1, d2] vec[m2, mu]];
  UseLorentzLinearity[fRG["1-Loop"]["Expression"] /.
    {vtx, prop[Propagator, Gu, Gd], prop[Rdot, GuDot, GdDot]}] //. {lf1 -> l1}];
