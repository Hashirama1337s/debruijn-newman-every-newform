# CC-SPEC-ALLK: certified computations for the all-weight bound (proof seat, round 7, 2026-12-17)

Companion to proof/allk/LEMMA-L-ALLK.md and DESIGN-ALLK.md. To be sealed before any code is written. Arb (python-flint), 256 bits, all quantities balls,
UP/LO as in the sealed weight-2 spec (uni/cc/CC-SPEC-sealed.md, called [S] below; its section 0 conventions are binding here too). Run under memcap.
Output one JSON with every named quantity and one PASS/FAIL per check. Floats quoted here are canaries from one mpmath line, not thresholds, unless a threshold is stated.

## A. Positive control: weight 2, N = 11 (must reproduce BAR-CC, seal 0cd958b9d1)

A.1 Run [S] sections 1-7 unchanged (CC-4, CC-1, CC-2, CC-3, CC-5). **PASS iff** every check of [S] passes and
  UP(e_G) in [0.0034367, 0.0034368];  UP(e_D) in [0.0032345, 0.0032346];  UP(e_R) in [1.36e-28, 1.38e-28];  UP(c) in [0.48163517, 0.48163518].
A.2 Keep from this run: eG := UP(e_G), eD := UP(e_D), and the per-cell arrays EG_k, ED_k (k = 0..383), EG_S, ED_S.
A.3 (new formulas at the old case) Evaluate section C at (k, N) = (2, 11). **PASS iff** E_a1 and E_a2 equal [S]'s Ea1 and Ea2 to relative 1e-30 (same formulas; 18! = prod_{j=0}^{16}(2 + j)),
  and UP(e_R(2, 11)) in [1.36e-28, 1.38e-28] (the new E_b is smaller than the old Eb; canary 4.5e-44).

## B. Monotonicity control (a test of DESIGN-ALLK (U1) that can fail; not a logical step)

For each a in AL := {21/2, 23/2, 25/2, 27/2, 29/2, 61/2, 201/2}: rerun [S] CC-1 and CC-2 with the a-specific constants
  p1 := psi'(a), p2 := -psi''(a), om(t) := lgamma(a - t) - lgamma(a) + t psi(a) - (t^2/2) psi'(a), omega7 := om(7), omega1 := om(1), c1 := max(UP(p2)/6, UP(omega1)),
and with the numbers 0.972, 0.079, 3, 0.83, the grid, the tails C, D and every formula of [S] unchanged (they remain valid bounds for a >= 19/2).
B.1 **PASS iff** for every a in AL: UP(p1(a)) <= LO(p1(19/2)), UP(p2(a)) <= LO(p2(19/2)), UP(om_a(t)) <= LO(om_{19/2}(t)) for t in {1, 2, ..., 7}.
B.2 **PASS iff** for every a in AL and every cell k: UP(EG_k(a)) <= UP(EG_k(19/2)) and UP(ED_k(a)) <= UP(ED_k(19/2)); same for the block-S values.
B.3 **PASS iff** the maxima e_G(a), e_D(a) are nonincreasing along AL in the listed order. Print them (information for a later sharpening; not used).
B.4 Negative control (the instrument must respond): a = 17/2 (below the range). **PASS iff** LO(e_G(17/2)) > UP(e_G(19/2)).
A FAIL of B.1-B.3 means the monotonicity argument is wrong: stop, return to the proof seat.

## C. Per-case arithmetic (the new constants)

Cases (k, N, a): (2, 11, 19/2), (4, 5, 21/2), (6, 3, 23/2), (8, 2, 25/2), (10, 2, 27/2), (12, 1, 29/2). Q := sqrt(N)/(2 pi) as a ball. Z := zeta(3/2)^2.
For each case compute, in this order:
  P := log Q + psi(a).                                   Check C.1: LO(P) > 0.     Check C.2: UP(Q) < 1.
  P17 := prod_{j=0}^{16} (a - 15/2 + j) (exact rational);   R17 := Q^-17/P17.
  E_a1 := Z R17 * ((21 + 9.5 + 0.815)/8.8) * exp(-41.96)/(0.69 sqrt(pi/2)).
  E_a2 := Z Q^-17 * 2^20 * 3.6 * 19 * exp(-161.5)/0.69.
  q := Q^(-15/2)  (valid as max(Q^-7, Q^-15/2) by C.2);   P5 := prod_{i=1}^{5} (a - i) (exact rational);   S_b := Z q/P5.
  K_b := Z * ( q * ( (1.028*0.112 + 1.63)/P5 + 1.028 sqrt(2) log(a)/((a - 5)^4 (a - 1)) ) + 1.028/(7 e P5) ).
  E_b := (38 S_b + K_b) * (1/28) * (pi/2)^(-1/2) * exp(-98)/0.69.
  eR := (max(E_a1, E_a2) + E_b)/(1 - 1e-20).           Check C.3: UP(eR) <= 1e-20.
  eL := eG + eD + UP(eR)  (eG, eD from A.2).             Check C.4: eL <= 0.01.
  Lcal0 := (P - 0.01)/2;   G0 := Lcal0/17 - 2/288;       Check C.5: LO(G0) > 0.
  c := log(1 + 2 G0)/(4 G0).                             Check C.6: UP(c) < T_k, with the thresholds
    T_2 = 0.48164, T_4 = 0.48553, T_6 = 0.48772, T_8 = 0.48932, T_10 = 0.48821, T_12 = 0.49201.
Canaries (float): P = 1.5588084, 1.2698429, 1.1096682, 0.9938922, 1.0738922, 0.8013927; c = 0.48163517, 0.48552347, 0.48771495, 0.48931542, 0.48820803, 0.49200767;
R17 = 8.145e-12, 6.978e-10, 8.046e-9, 4.810e-8, 1.093e-8, 1.033e-6; E_a1 = 1.369e-28, 1.173e-26, 1.352e-25, 8.084e-25, 1.837e-25, 1.735e-23; E_b = 4.5e-44, 4.0e-43, 1.4e-42, 3.6e-42, 2.1e-42, 1.8e-41.
**Output c_all := max over the six cases of UP(c). PASS iff c_all = UP(c at (12, 1)) and c_all < 0.49201.**

## D. Exact side checks used in the proof text

D.1 psi(3/2) > 0 (LO).   D.2 0.631^(-17) <= 2^20.   D.3 0.894 exp(9.5) - 19/4 - 15/2 >= 0.893 exp(9.5).   D.4 exp(-0.112) >= 0.894 and log(19/17) <= 0.112.
D.5 38/37 <= 1.028.   D.6 (3/2 + 1/2)(5/2 + 1/2) >= 6.   D.7 (pi/2)/0.972 + eG + eD <= 1.63.
D.8 (monotone in k at level 1, spot; the proof is psi increasing) for k = 12, 14, ..., 60 with N = 1: c(k) computed as in C is nonincreasing in k. Canaries: k = 14: 0.49104; k = 24: 0.48705.
D.9 log(a)/((a - 5)^4 (a - 1)) at a = 29/2, 31/2, ..., 201/2 is decreasing (spot; the proof is elementary).

## E. What a FAIL means

- A.1 FAIL: the instrument does not reproduce the sealed weight-2 run; nothing else is scored.
- B FAIL: return to the proof seat (monotonicity in a).
- C or D FAIL: a constant in LEMMA-L-ALLK is wrong; report the case and the quantity. Do not change thresholds, the case list or the formulas after seeing results.
- The minimal levels (11, 5, 3, 2, 2 for k = 2..10) are inputs from uni/gate/LMFDB-MINLEVEL-2026-12-17.md, not computed here. For k >= 12 the case N = 1 needs no input.
