# CC-SPEC: the five certified computations behind Lemma L (proof seat, round 4, 2026-12-16)

Companion to proof/LEMMA-L-v2.md (section numbers refer to it). Purpose: a build seat codes this in Arb (python-flint) with no
judgement calls. Nothing here evaluates H_t or any L-function; only Gamma/polygamma, one-dimensional integrals of entire or
holomorphic integrands, and finite sums. Every decimal marked (r3) is a float from uni/referee3 and is a canary, not a threshold.

## 0. Conventions (binding)

- Precision 256 bits. Every quantity is an arb ball. UP(x) = upper endpoint, LO(x) = lower endpoint. A bound is "certified" only
  through UP of an upper bound or LO of a lower bound. No floats anywhere in a scored quantity.
- Integrals: acb.integral(f, a, b, rel_tol = 2^-80, abs_tol = 2^-160) on the finite intervals listed, with the integrand written in
  the variable stated (each is holomorphic in a neighbourhood of the interval; the callback ignores the analytic flag only because
  no abs, min, max, sqrt or branch appears in any integrand below). INSTRUMENT FAIL if any returned radius exceeds 1e-20.
- Run under memcap. Output one JSON with every named quantity (midpoint, radius) and one PASS/FAIL per check.
- Constants: a := 19/2; Q11 := sqrt(11)/(2 pi); p1 := psi'(a); p2 := -psi''(a) (trigamma, tetragamma as balls).
- Closed form of omega on the negative side (Taylor remainder of log Gamma; equals the integral in (3c) because psi'' < 0 on x > 0):
  **om(t) := lgamma(a - t) - lgamma(a) + t psi(a) - (t^2/2) p1, for 0 <= t <= 7** (omega(-t) = om(t)).

## 1. CC-4: constants (run first)

| id | quantity | check |
|---|---|---|
| 4.1 | psi(19/2) | in [2.1977, 2.1979] (r3: 2.1977379) |
| 4.2 | p1 | UP <= 0.1111 (r3: 0.1109973) |
| 4.3 | p2 | UP <= 0.0124 (r3: 0.0123078) |
| 4.4 | x^2 * (-psi''(x)) on [5/2, 50]: 3040 closed cells of width 1/64, x a ball covering the cell | UP <= 1.5 on every cell (r3: sup 1.4763 at 5/2). For x >= 50 the proof uses 1 + 2/x <= 1.04 (series vs integral), no computation |
| 4.5 | omega7 := om(7); omega1 := om(1); c1 := max(UP(p2)/6, UP(omega1)) | UP(omega7) <= 2.17 (so omega7 + 0.83 <= 3); print c1 (hand: about 0.0023) |
| 4.6 | 0.972 check: 1 - UP(p1)/4 | LO >= 0.972 |
| 4.7 | 0.079 check: 1.5/(2 * 9.5) | <= 0.079 (exact rational) |
| 4.8 | cubic branch on [0, 30]: UP(p2) * 30/6 | <= 0.079 (so min(p2 rho^3/6, 0.079 rho^2) = p2 rho^3/6 on [0, 30]) |

## 2. The routine EPS(j, B) (j in {0, 1}; B a positive arb, B >= 0.9)

Upper bound for eps_j(1; B) of (3d). Return UP of the sum of four pieces:
- A (rho in [-7, 0], t = -rho): integral over t in [0, 7] of t^j exp(-B t^2) (exp(om(t)) - 1). Use expm1.
- Bp (rho in [0, 30]): integral over rho in [0, 30] of rho^j exp(-B rho^2) expm1(p2 rho^3/6).
- C (rho > 30): exp(-900 (B - 0.079)) / (2 (B - 0.079)).
- D (rho < -7): exp(-49 (B - 0.75/7)) / (2 (B - 0.75/7)).
(C: omega <= 0.079 rho^2. D: 0.75 t <= (0.75/7) t^2 for t >= 7. Both closed forms bound the j = 0 and the j = 1 tail.)
Canary (r3, v1 hand): EPS(0, 1.944) about 5.4e-4, EPS(1, 1.944) about 5.2e-4.

## 3. The tau cover

- Block S: tau in (0, 1/128].
- Grid: q := 2^(1/64); cells k = 0..383, tl_k := (1/128) q^k, th_k := (1/128) q^(k+1), th_383 = 1/2 exactly (set it to the rational 1/2;
  compute the other endpoints as balls and use UP for th, LO for tl).
Per cell define (all with outward rounding):
  bm := 1/th - UP(p1)/2;   betaM := 1/tl + UP(p1)/2;   Glow := sqrt(pi/betaM) * exp(-pi^2/(16 bm));   m0 := (pi/4)/bm;   twot := 2/tl;   den := 1/(1 - UP(p1) th/2).

## 4. CC-1: e_G

Per cell: e0 := EPS(0, bm), e1 := EPS(1, bm). Check Glow - e0 > 0.
  **EG_k := twot (e1 + m0 e0)/(Glow - e0).**
Block S, with c1 from 4.5, ts0 := 128^3 exp(-(0.972*128 - 3))/(0.972*128 - 3), gS := (1 + UP(p1)/256)^(-1/2) exp(-pi^2/(16 * 0.972 * 128)), t := 1/128:
  e0S := 2 c1 (t/0.972)^2 + t^3 ts0;   e1S := 2 c1 Gamma(5/2) (t/0.972)^(5/2) + t^3 ts0;   m0S := (pi/4) t/0.972;
  **EG_S := (2/t)(e1S + m0S e0S)/(sqrt(pi t) gS - e0S).**
  (Each term of the numerator over sqrt(t) is a positive power of tau and the denominator over sqrt(tau) decreases in tau, so the value at
  tau = 1/128 bounds the block. Requires 4.5.)
**Output e_G := max(EG_S, max_k EG_k). PASS iff UP(e_G) <= 0.004.**
Canaries (r3, pointwise, not cell values): 5.64e-5 (1/64), 5.54e-4 (1/8), 1.30e-3 (1/4), 2.25e-3 (3/8), 3.41e-3 (1/2); cell values run up to about 4 percent higher.
Cross-check (not scored): EG_k nondecreasing in k up to 5 percent jitter.

## 5. CC-2: e_D

d(n) := number of divisors, exact, n = 2..200. Ln := log n. Per cell, with h0 := EPS(0, bm/2), h1 := EPS(1, bm/2), EG := EG_k:
  kap0 := 1/(1 - e0/Glow);   W := twot (h1 + m0 h0)/Glow;   V := h0/Glow;
  g(n) := exp(Ln^2/(4 bm));   k(n) := exp(Ln^2/(2 bm));
  main1 := sum_{n=2}^{200} d(n) n^-9 [ den Ln g(n) + W k(n) + EG (g(n) + V k(n)) ];
  main0 := sum_{n=2}^{200} d(n) n^-9 [ g(n) + V k(n) ];
  A1 := 2 * 200^-4 (log(200)/4 + 1/16);   A3 := 200^-4/2;   A2 := (2/3) 200^-3 + 2 (9 bm + 2) exp(-9 bm);
  bp := bm - 0.079;   J0 := exp(omega7 + 0.2813/bp) sqrt(2 pi/bp);   J1 := exp(omega7 + 0.2813/bp) (2/bp);   far := 2 (14 bm + 2) exp(-14 bm);
  S1 := kap0 [ main1 + den A1 + W A2 + EG (A3 + V A2) + twot (J1 + (m0 + th EG/2) J0) far / Glow ];
  S0 := kap0 [ main0 + A3 + V A2 + J0 far / Glow ].
Checks per cell: exp(14 bm) >= 200; S0 < 1.   **ED_k := S1/(1 - S0).**
Block S (t = 1/128, bS := 0.972 * 128; EPS replaced by the closed forms of section 4 with 0.972 replaced by 0.486 for h0, h1 (i.e. B = bS/2) and ts0 replaced by
128^3 exp(-(0.486*128 - 3))/(0.486*128 - 3); Glow replaced by sqrt(pi t) gS; twot = 256; den = 1/(1 - UP(p1)/256); bm replaced by bS in g, k, A2; EG = EG_S;
the far term replaced by the constant 1e-700 after checking that 256 e^{2.2} (2.3/128 + 2.7/sqrt(128)) sqrt(128/pi)/gS * 2 (14.1*128 + 2) exp(-13.6*128) <= 1e-700):
  **ED_S** by the same formulas. (Every term is nondecreasing in tau on the block: g, k, den, A2, W, V, kap0, EG.)
**Output e_D := max(ED_S, max_k ED_k); S0max := max S0. PASS iff UP(e_D) <= 0.004 and UP(S0max) <= 0.006.**
Canaries (r3, tau = 1/2 pointwise): main sum 0.0031489, S0 0.0043273, ratio 0.0031626; tau -> 0 limit of the bound 0.0029194.

## 6. CC-3: e_R and the lower bound for A

- 3.1 (g_A): per cell gA_k := (Glow - e0)(1 - S0)/sqrt(pi th); block S: gA_S := (sqrt(pi) gS - e0S/sqrt(t))(1 - S0_S)/sqrt(pi). **PASS iff LO >= 0.69 for all.**
- 3.2 (the 1.5 constant of (6a) case 2): per cell K_k := sqrt(pi/bm) + 1/bm + e0 + e1; **PASS iff UP(K_k) <= 1.5 sqrt(pi tl) for all k**; block S:
  sqrt(pi t/0.972) + t/0.972 + e0S + e1S <= 1.5 sqrt(pi t) at t = 1/128 (smaller tau follows by the same scaling).
- 3.3 (case r0 <= 19/4), Z := zeta(3/2)^2, at tau = 1/2: Ea1 := Z Q11^-17/18! * ((21 + 9.5 + 0.815)/8.8) * exp(-20.98 * 2)/(0.69 sqrt(pi/2)). Also check 0.93 (19/4)^2 >= 20.98 and (0.972 - 0.079/2) >= 0.93.
- 3.4 (case r0 > 19/4): Ea2 := Z Q11^-17 2^20 * 3.6 * 19 * exp(-8.5 * 19)/0.69. Also check 19/2 + 19/4 <= 0.447 exp(9.5), 0.447^-17 <= 2^20, exp(-0.112) >= 0.894, log(19/17) <= 0.112, (42/19) + 1.63/19 <= 2.4 and 1.5 * 2.4 <= 3.6.
- 3.5 (strip), X0 := pi Q11 (ball; check LO >= 1.658), at tau = 1/2: Eb := [100 * 26.9^9 Q11^(-1/2)/Gamma(19/2)] * X0^(-11/2) * (4 * 9.5 + 1.028 log X0 + 2.89) * (1/28) (pi/2)^(-1/2) exp(-98)/0.69.
  Also check 2 e^(1/2) Gamma(5/2) 2^(5/2) * 4 <= 100 (r3: 99.186) and pi sqrt(73.25) <= 26.9.
- **Output e_R := (max(Ea1, Ea2) + Eb)/(1 - 1e-20). PASS iff UP(e_R) <= 1e-20.** (Hand: Ea1 about 2e-28, Ea2 about 3e-57, Eb about 3e-34.)

## 7. CC-5: the number

e_L := e_G + e_D + e_R. **PASS iff UP(e_L) <= 0.01.** Then with eL := 0.01 exactly (not the measured value):
Lcal0 := (log Q11 + psi(19/2) - 0.01)/2;   G0 := Lcal0/17 - 2/288;   c := log(1 + 2 G0)/(4 G0).
**PASS iff LO(G0) > 0 and UP(c) < 0.482.** Print c (r3: 0.4816352; Lcal0 0.774404; G0 0.0386087). Also print c at the measured e_L (information only).
Bridge hypothesis of C2 at eta0 = 17: 17 >= sqrt(5) * 1 (exact). Also print the threshold Lcal0 >= 0.351 margin.

## 8. What a FAIL means

- 4.x FAIL: a constant in the proof text is wrong; stop, return to the proof seat.
- CC-1 or CC-2 FAIL with canaries matched: the cell inflation is too coarse or the margin is gone; report the worst cell and value; do not change q, thresholds or
  the routine after seeing the result (a finer grid is a new sealed run).
- INSTRUMENT FAIL: raise precision to 512 bits once; if it persists, report.
- Optional non-scored truth canary (needs an evaluator of M, not specified here): Re M - (log Q + psi(19/2)) at Q11 = 0.0420085 (tau 1/2, T 0), 0.0209334 (1/4, 0), 0.0945102 (1/2, T 3) (r3).
