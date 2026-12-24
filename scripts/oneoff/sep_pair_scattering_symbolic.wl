(* ----------------------------------------------------------------------
   One-off O49 validation script (Wolfram Language)
   Not part of the CTest suite and not referenced by CMake.
   Run: wolframscript -file scripts/oneoff/sep_pair_scattering_symbolic.wl

   Derives the low-energy S-wave scattering length a and effective range
   r_e for the normalized Gaussian separable pair projector
   (docs/physics.tex eq:sep-pair-projector) from the momentum-space
   Lippmann-Schwinger T matrix, and compares them with eq:sep-pair-a and
   eq:sep-pair-re.

   Conventions: K = hbar^2/m_N, relative kinetic energy E = K k^2,
   k cot(delta_0) = -1/a + r_e k^2/2 + O(k^4).
   ---------------------------------------------------------------------- *)
ClearAll["Global`*"];
$Assumptions = R > 0 && K > 0 && g \[Element] Reals && k > 0 &&
  p \[Element] Reals;

failures = 0;
check[name_, cond_] := If[TrueQ[cond],
  Print["PASS  ", name],
  Print["FAIL  ", name]; failures++];

(* Coordinate-space form factor eq:sep-pair-projector *)
phiR[r_] := (2/(Pi R^2))^(3/4) Exp[-r^2/R^2];
check["normalization int d^3r |phi_R|^2 = 1",
  Simplify[4 Pi Integrate[r^2 phiR[r]^2, {r, 0, Infinity},
      Assumptions -> R > 0] == 1]];

(* Fourier transform Phi(p) = int d^3r Exp[-I p.r] phi_R(r) *)
PhiR[p_] = FullSimplify[
  4 Pi Integrate[r^2 Sinc[p r] phiR[r], {r, 0, Infinity},
    Assumptions -> R > 0 && p \[Element] Reals]];
Print["Phi_R(p) = ", PhiR[p]];
check["momentum normalization (2 Pi)^-3 int d^3p Phi^2 = 1",
  Simplify[1/(2 Pi)^3 4 Pi Integrate[p^2 PhiR[p]^2, {p, 0, Infinity},
      Assumptions -> R > 0] == 1]];

(* S-wave Lippmann-Schwinger denominator J(k) with i0:
   J(k) = int d^3q/(2 Pi)^3 Phi(q)^2 / (K (k^2 - q^2 + i0)).
   Its real part is the principal-value integral; the imaginary part
   -I k Phi(k)^2/(4 Pi K) is fixed by unitarity. *)
intq = Integrate[q^2 Exp[-q^2 R^2/2]/(k^2 - q^2), {q, 0, Infinity},
  PrincipalValue -> True, Assumptions -> k > 0 && R > 0];
Jre = Simplify[1/(2 Pi^2 K) (2 Pi)^(3/2) R^3 intq];
Phi2[k_] = Simplify[PhiR[k]^2];
(* On-shell k cot(delta_0) = -4 Pi K/(g Phi^2) + 4 Pi K Re[J]/Phi^2 *)
kcot[k_] = Simplify[-4 Pi K/(g Phi2[k]) + 4 Pi K Jre/Phi2[k]];
series = Normal[Series[kcot[k], {k, 0, 2}]];
aDerived = Simplify[-1/Coefficient[series, k, 0]];
reDerived = Simplify[2 Coefficient[series, k, 2]];
aNote = Sqrt[Pi/2] R^3 g/(K + g R^2);
reNote = Sqrt[2/Pi] (R - K/(g R));
Print["a derived   = ", aDerived];
Print["a note      = ", aNote];
Print["r_e derived = ", reDerived];
Print["r_e note    = ", reNote];
check["a matches eq:sep-pair-a", Simplify[aDerived - aNote] === 0];
check["r_e matches eq:sep-pair-re", Simplify[reDerived - reNote] === 0];
check["Born limit a/g -> Sqrt[Pi/2] R^3/K as g -> 0",
  Simplify[Limit[aDerived/g, g -> 0] - Sqrt[Pi/2] R^3/K] === 0];
check["threshold denominator K + g R^2",
  Simplify[Denominator[Together[aNote/Sqrt[Pi/2]]] -
      (K + g R^2)] === 0];
check["1/a vanishes at the unitary threshold K + g R^2 = 0",
  Simplify[1/aNote /. g -> -K/R^2] === 0];
check["per-channel substitution g -> g_s or g_t at common R",
  Simplify[(aNote /. g -> gs) -
      Sqrt[Pi/2] R^3 gs/(K + gs R^2)] === 0 &&
   Simplify[(reNote /. g -> gt) -
      Sqrt[2/Pi] (R - K/(gt R))] === 0];

Print[""];
If[failures == 0,
  Print["symbolic O49 check: PASS (0 failures)"],
  Print["symbolic O49 check: FAIL (", failures, " failures)"]; Exit[1]];
