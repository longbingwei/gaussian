(* ----------------------------------------------------------------------
   One-off O49 numerical validation script (Wolfram Language)
   Not part of the CTest suite and not referenced by CMake.
   Run: wolframscript -file scripts/oneoff/sep_pair_scattering_numeric.wl

   Checks docs/physics.tex eq:sep-pair-a and eq:sep-pair-re for the
   normalized Gaussian separable pair projector without using the closed
   forms in the reference calculation:

   1. Momentum-space Lippmann-Schwinger: evaluate the principal-value
      loop integral of the rank-one separable T matrix numerically at
      small k (PV-singularity subtracted analytically), fit
      k cot(delta_0) = c0 + c1 k^2 + c2 k^4 + ..., and extract
      a = -1/c0 and r_e = 2 c1; compare with the note formulas.
   2. Coordinate-space zero-energy finite-difference check of the
      nonlocal radial equation -K u'' + 4 Pi g r phi(r) int r' phi u = 0
      with u(r) ~ r - a asymptotically.

   Conventions: K = hbar^2/m_N from the gausscode PhysConst defaults
   (hbarC = 197.3269804 MeV fm, mN = 939.0 MeV), E = K k^2,
   k cot(delta_0) = -1/a + r_e k^2/2 + O(k^4).
   ---------------------------------------------------------------------- *)
ClearAll["Global`*"];

wp = 50;
failures = 0;
fmt[x_, n_] := ToString[NumberForm[x, n]];
fmtSci[x_] := ToString[x, InputForm];
check[name_, cond_] := If[TrueQ[cond],
  Print["PASS  ", name],
  Print["FAIL  ", name]; failures++];

hbarC = SetPrecision[197.3269804, wp];
mN = SetPrecision[939.0, wp];
Kdefault = hbarC^2/mN;
Kalt = SetPrecision[197.3, wp]^2/SetPrecision[940.0, wp];

aFormula[g_, R_, K_] := Sqrt[Pi/2] R^3 g/(K + g R^2);
reFormula[g_, R_, K_] := Sqrt[2/Pi] (R - K/(g R));

(* Momentum-space LS T matrix on-shell k cot(delta_0) from the numerical
   principal-value integral (singularity subtracted: PV int dq/(k^2-q^2)=0). *)
numericPair[g_, R_, Kval_, kRvalues_List] := Module[
  {gw, Rw, Kw, fx, iraw, phi2, jre, kcot, ks, us, ys, design, coeffs},
  gw = SetPrecision[g, wp];
  Rw = SetPrecision[R, wp];
  Kw = SetPrecision[Kval, wp];
  fx[q_?NumericQ] := Exp[-q^2 Rw^2/2];
  iraw[k_?NumericQ] := NIntegrate[
    (q^2 fx[q] - k^2 fx[k])/(k^2 - q^2), {q, 0, Infinity},
    WorkingPrecision -> 45, AccuracyGoal -> 30, PrecisionGoal -> 30,
    MaxRecursion -> 50];
  phi2[k_] := (2 Pi)^(3/2) Rw^3 Exp[-k^2 Rw^2/2];
  jre[k_?NumericQ] := (1/(2 Pi^2 Kw)) (2 Pi)^(3/2) Rw^3 iraw[k];
  kcot[k_?NumericQ] := -4 Pi Kw/(gw phi2[k]) +
    4 Pi Kw jre[k]/phi2[k];
  ks = Table[SetPrecision[x/Rw, wp], {x, kRvalues}];
  us = ks^2;
  ys = kcot /@ ks;
  design = Table[u^j, {u, us}, {j, 0, 4}];
  coeffs = LeastSquares[design, ys];
  {-1/coeffs[[1]], 2 coeffs[[2]]}
];

kRvals = {1/200, 1/100, 3/200, 1/50, 1/40};
cases = {
  {"Set0/1 H0 common g=-17 R=2", -17, 2, Kdefault, kRvals},
  {"Set0/1 W1 singlet g=-12 R=1.7", -12, 17/10, Kdefault, kRvals},
  {"Set0/1 W1 triplet g=-6 R=1.7", -6, 17/10, Kdefault, kRvals},
  {"Set2 H0 singlet g=-20 R=2", -20, 2, Kdefault, kRvals},
  {"Set2 H0 triplet g=-11 R=2", -11, 2, Kdefault, kRvals},
  {"Set2 W1 singlet g=-15 R=1.7", -15, 17/10, Kdefault, kRvals},
  {"Set2 W1 triplet g=-7 R=1.7", -7, 17/10, Kdefault, kRvals},
  {"repulsive g=+5 R=1.8", 5, 9/5, Kdefault, kRvals},
  {"near-unitary g=-1.05 K/R^2 R=2", -(105/100) Kdefault/4, 2,
   Kdefault, {1/500, 1/250, 3/500, 1/125, 3/250}},
  {"alternate constants hbarC=197.3 mN=940", -17, 2, Kalt, kRvals}
};

Print["Momentum-space Lippmann-Schwinger fit:"];
Do[
  Module[{label, g, R, Kval, kR, num, aNum, reNum, aRef, reRef, errA,
    errRe},
   {label, g, R, Kval, kR} = c;
   {aNum, reNum} = numericPair[g, R, Kval, kR];
   aRef = aFormula[g, R, Kval];
   reRef = reFormula[g, R, Kval];
   errA = Abs[N[(aNum - aRef)/aRef]];
   errRe = Abs[N[(reNum - reRef)/reRef]];
   Print["  ", label];
   Print["    a: numeric=", fmt[N[aNum, 12], 10],
     "  formula=", fmt[N[aRef, 12], 10],
     "  rel=", fmtSci[errA]];
   Print["    r_e: numeric=", fmt[N[reNum, 12], 10],
     "  formula=", fmt[N[reRef, 12], 10],
     "  rel=", fmtSci[errRe]];
   check[label <> " a", errA < 10^-6];
   check[label <> " r_e", errRe < 10^-5]],
  {c, cases}];

(* Scaling check: R -> lambda R, g -> g/lambda^2 scales a and r_e by lambda *)
Module[{base, scaled, lambda},
  lambda = 3/2;
  base = numericPair[-17, 2, Kdefault, kRvals];
  scaled = numericPair[-17/lambda^2, lambda 2, Kdefault, kRvals];
  Print["scaling check lambda=3/2: a ratio=",
    fmt[N[scaled[[1]]/base[[1]]], 8],
    "  r_e ratio=", fmt[N[scaled[[2]]/base[[2]]], 8]];
  check["scaling a -> lambda a",
    Abs[N[scaled[[1]]/base[[1]] - lambda]] < 10^-6];
  check["scaling r_e -> lambda r_e",
    Abs[N[scaled[[2]]/base[[2]] - lambda]] < 10^-5]];

(* Coordinate-space zero-energy finite-difference check of the nonlocal
   radial equation.  u(0)=0, u'(r_max)=1, a = r_max - u(r_max). *)
phiR[r_, R_] := (2/(Pi R^2))^(3/4) Exp[-r^2/R^2];
coordA[g_, R_, npts_] := Module[
  {h, rmax, ri, phii, w, mat, rhs, u},
  rmax = 20.;
  h = rmax/npts;
  ri = Table[N[i h], {i, 1, npts}];
  phii = Table[N[phiR[ri[[i]], R]], {i, 1, npts}];
  w = Table[Which[i == npts, 1, EvenQ[i], 2, True, 4], {i, 1, npts}]
    h/3.;
  mat = ConstantArray[0., {npts, npts}];
  Do[
    mat[[i, i]] = 2 Kdefault/h^2;
    If[i > 1, mat[[i, i - 1]] = -Kdefault/h^2];
    If[i < npts, mat[[i, i + 1]] = -Kdefault/h^2];
    Do[mat[[i, j]] += 4 Pi g ri[[i]] phii[[i]] w[[j]] ri[[j]] phii[[j]],
      {j, 1, npts}],
    {i, 1, npts - 1}];
  mat[[npts]] = ConstantArray[0., npts];
  mat[[npts, npts]] = 1.;
  mat[[npts, npts - 1]] = -1.;
  rhs = ConstantArray[0., npts];
  rhs[[npts]] = h;
  u = LinearSolve[mat, rhs];
  rmax - u[[npts]]];

Print["Coordinate-space zero-energy finite difference (npts=400, rmax=20 fm):"];
Do[
  Module[{label, g, R, aNum, aRef, err},
   {label, g, R} = c;
   aNum = coordA[g, R, 400];
   aRef = N[aFormula[g, R, Kdefault]];
   err = Abs[(aNum - aRef)/aRef];
   Print["  ", label, ": a_coord=", fmt[aNum, 8],
     "  formula=", fmt[aRef, 8],
     "  rel=", fmtSci[err]];
   check[label <> " coordinate a", err < 10^-3]],
  {c, {
    {"g=-17 R=2", -17, 2},
    {"g=-6 R=1.7", -6, 17/10},
    {"g=+5 R=1.8", 5, 9/5},
    {"g=-20 R=2", -20, 2}}}];

Print[""];
If[failures == 0,
  Print["numeric O49 check: PASS (0 failures)"],
  Print["numeric O49 check: FAIL (", failures, " failures)"]; Exit[1]];
