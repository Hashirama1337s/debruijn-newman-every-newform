# Seat B: blind second implementation of the Lemma L error constants (BAR-CC, seal 0cd958b9d1)

## 0. Disclosures (read first)

- **Brief hygiene.** My brief and the two files I was allowed to read contain targets and hand estimates:
  - e_G <= 0.004, with r3 floats 3.41e-3 and canaries 5.64e-5, 5.54e-4, 1.30e-3, 2.25e-3.
  - e_D <= 0.004, with r3 0.00316, main sum 0.0031489, S0 0.0043273 and limit 0.0029194.
  - e_R <= 1e-20, with hand values 2e-28, 3e-57 and 3e-34.
  - c = 0.482 (r3 0.4816352), Lcal0 0.774404, G0 0.0386087.
  - omega7 <= 1.63, c1 about 0.0023, and the EPS canaries 5.4e-4 and 5.2e-4.

  I treated none of these as a threshold or a target. I fitted nothing, and no number was identified, so identify.py was not needed. I compared with the canaries only after my own runs had finished.
- **Memory.** The auto-loaded memory index was in my context. Its only line about this lane says "UNI raid <LAB>; qualitative theorem proved but routine; fight = uniform number". It contains no numbers for this computation.
- **Forbidden paths.** I opened none: no cc/, referee3-5, unif0, seatB_unif0, build2, LEMMA-L-v3, DESIGN-UNIFORM-v3, THEOREM-UNIFORM, WAYPOINTS, memory topic files or transcripts.
- **What I read.** Only lab/DOCTRINE.md (all of it), proof/LEMMA-L-v2.md and proof/CC-SPEC.md.
- **Resume.** No script checkpoints, so resume does not apply: `"resume_tested": "not applicable"`. Nothing was pickled. The omega grids are cached as `arb.str(radius=True)` strings in JSON.

## 1. Results (main certified run)

Main run settings: M=512, NP=2048, K=720, 192 bits, Ndir=200. Output: `result_main_M512_K720_P192.json`. Every value below is an arb ball copied verbatim; the certified bound is the ball's upper endpoint.

| quantity | arb ball | worst tau cell |
|---|---|---|
| e_G | [0.00341933383145991273924747183269253326430934327922030300353 +/- 7.58e-60] | k=719, [0.496317768894 +/- 4.98e-13] .. 1/2 |
| e_D | [0.003234059717994543485893029620023416692906794560485130742 +/- 3.43e-58] | k=719, same cell |
| e_R | [1.0855718674352618231123125998729880228801535280090837505e-28 +/- 8.77e-84] | k=719, same cell |
| e_L = UP(e_G)+UP(e_D)+UP(e_R) | [0.00665339354945445622514050156127313670074232015093669373277 +/- 3.80e-60] | |
| c at eL = 0.01 (exact) | [0.48163517327364504591936465746001994595417088279071709182 +/- 7.25e-57] | |
| c at the measured e_L | [0.48159062431045845883377233395522198228772062061782815119 +/- 4.62e-57] | |
| Lcal0 (eL = 0.01) | [0.77440422319639466081882135456317929015454397696383445141 +/- 5.80e-57] | |
| G0 (eL = 0.01) | [0.0386087451553434767801921058239778667411169659651928762270 +/- 8.18e-59] | |

How e_R splits on the worst cell (`er_split.log`):

| piece | value |
|---|---|
| (6a) case r0 <= 19/4 | [1.085570059e-28 +/- 1.55e-39] |
| (6a) case r0 > 19/4 | [1.962684366e-57 +/- 4.40e-67] |
| (6b) strip | [1.808419776e-34 +/- 3.14e-44] |

The analytic block (0, 5/2048] is far from the worst case:

| block quantity | value |
|---|---|
| EG | [8.2149509342535836595751040623009644068650028726273731515e-6 +/- 1.24e-62] |
| ED | [0.002850622408061506150073671397459801685124907800672283163 +/- 5.61e-58] |
| ER | [1.05765228408734040230973238127926086942784588792191219e-4021 +/- 8.78e-4075] |

All three per-cell bounds increase with tau, with no decrease between any consecutive cells in any run (`csvcheck.py`). So the supremum always sits in the top cell next to tau = 1/2.

Constants the proof text needs, all certified on the full cover:

| check | value | needed |
|---|---|---|
| min g_A/sqrt(pi tau) | 0.712163767412... | >= 0.69 |
| max K/sqrt(pi tl) | 1.430649250055... | <= 1.5 |
| max S0 | 0.004304931611566... | |
| max of pi/(2(1-p1 th/2)) + e_G + e_D | 1.622282328070... | <= 1.63; this is the section-7 condition \|B/A\| <= Lam0 + 1.63 |

Other constants:
- p1 = [0.110997288469099032372919240697549509749787564342951156098 +/- 2.64e-58]
- p2 = [0.0123078458077093375314059340364788525014827832455723378026 +/- 4.38e-59]
- psi(19/2) = [2.19773787640294953316733039295502921012102947423452714086 +/- 5.44e-57]
- omega7 = [1.260081017003371116097843445735770895659975011 +/- 2.02e-46]
- omega1 = [0.002173068672129246148568276191304487733432813838 +/- 5.02e-49]

## 2. Convergence: which digits survive

| run | e_G | e_D | e_R |
|---|---|---|---|
| main: M512, NP2048, K720, 192 bits | 0.0034193338314599 | 0.0032340597179945 | 1.0855718674e-28 |
| quadrature x2: M1024, NP4096, K720, 192 bits | 0.0034192717052981 | 0.0032340574468846 | 1.0855718552e-28 |
| precision x2: M512, K720, 384 bits | 0.0034193338314599127392474718326925332643093432790799 | 0.003234059717994543485893029620023416692906794560481635 | 1.08557186743526182311231259987298802288015352800905367e-28 |
| tau cover x2: K1440 | 0.0034005951711960 | 0.0032335217925583 | 1.0797321971e-28 |
| pointwise at tau = 1/2 (information) | 0.0033819598 | 0.0032329868 | |
| Ndir 1000, sparse cells (information) | | 0.0032340564338451 | |

- **Precision doubling** changes nothing until about the 46th significant digit. The remaining difference equals the radius of the 192-bit omega grid (about 1e-46), which the run absorbs by using the upper endpoints of the eps balls.
- **Quadrature doubling** moves e_G by 2e-5 relative and e_D by 7e-7 relative. The upper sum and the lower sum on the same grid differ by at most 9.7e-5 relative at M=512 and 4.8e-5 at M=1024.
- **Tau-cover doubling** moves e_G by 0.55% and e_D by 0.017%. The bound converges toward the pointwise value at tau = 1/2, which is the true supremum of the bound function because it increases with tau.

Digits I trust, as values of the supremum of the written bounds:
- **e_G:** 2 significant digits, 0.0034. The certified cover bounds are 0.0034193 (K720) and 0.0034006 (K1440); the limit is 0.003382.
- **e_D:** 4 digits, 0.003233.
- **e_R:** 2 digits, about 1.08e-28.

Each certified number above is a rigorous upper bound as it stands.

## 3. Method (different from CC-SPEC on purpose)

1. **omega on the negative side, by direct quadrature of the Taylor remainder** (`omega_grid.py`).
   - The formula is omega(-t) = int_0^t ((t-u)^2/2)(-psi''(19/2-u)) du.
   - On a dyadic grid t_n = n/M, I integrate the moments int_cell u^k g(u) du (k = 0, 1, 2) with acb.integral and the acb polygamma, then combine them as (t^2 S0 - 2t S1 + S2)/2.
   - No lgamma closed form is used. It appears only as a cross-check: agreement to 3.1e-46.
2. **eps_j(1;B) is never an acb.integral.**
   - I write it as int |rho|^{3+j} h(|rho|) e^{-B rho^2}, with h = (e^omega - 1)/t^3.
   - **h is nondecreasing; proof:** omega/t^3 = int_0^1 ((1-v)^2/2)|psi''(19/2 - tv)| dv increases in t because |psi''| decreases, and (e^x - 1)/x increases. On the positive side, (e^{p2 rho^3/6} - 1)/rho^3 increases.
   - So on each cell, h(left) x mom <= integral <= h(right) x mom. The Gaussian moments mom come exactly from the antiderivatives:
     - F3 = -(1+Bt^2)e^{-Bt^2}/(2B^2)
     - F4 = 3 sqrt(pi) erf(sqrt(B) t)/(8B^{5/2}) - e^{-Bt^2}(2Bt^3+3t)/(4B^2)
   - This gives a rigorous upper and lower Riemann-Stieltjes bracket.
   - The rho < -7 piece is exact, by completing the square and using erfc.
   - The positive side uses p2 rho^3/6 on [0, R] with R = 12/sqrt(B). The tail beyond R uses e^{0.079 rho^2}, with an exact erfc or exp form.
3. **Tau cover.**
   - K = 720 cells, uniform in log tau on [5/2048, 1/2]. Cell endpoints are balls; I take LO for tl and UP for th, and set th = 1/2 exactly for the last cell.
   - Inside a cell the worst cases are: 2/tl; b- = 1/th - UP(p1)/2 (LO); |beta| <= 1/tl + UP(p1)/2; Glow with b-.
   - This inflation is the same logic as the proof's, and I re-derived it. Each eps is used as UP of its ball.
4. **My own analytic block for tau <= tau1 = 5/2048.**
   - b- >= kappa/tau with kappa = 1 - UP(p1) tau1/2.
   - eps_j(B) <= H1 Gamma((4+j)/2)/B^{(4+j)/2} + T(B), where:
     - H1 = max(h_neg(1), h_pos(1)) = 0.0021754;
     - T(B) = e^{omega7} e^{-(B-0.75)}/(2(B-0.75)) + e^{-(B-0.079)}/(2(B-0.079)).
   - Every piece of the e_G, e_D and e_R formulas, written through these majorants, increases in tau on (0, tau1]:
     - numerators divided by sqrt(tau) grow like tau, or like tau^{-3/2} e^{-c/tau} for c ~ kappa;
     - Glow/sqrt(tau) decreases;
     - S0, kap0, g, k, A2, the far term and J all increase.
   - So the block value is the formula evaluated at tau1. The quadrature eps at the same B (1.2253e-8, against the majorant 1.2970e-8) confirms the majorant is valid there.
5. **e_D** follows the section-5 chain, which I re-derived:
   - exact d(n) for n <= 200;
   - the proof's tail bounds A1, A2, A3;
   - exact closed forms of my own for J0 and J1: e^{omega7} times the exact integral of e^{-c rho^2 + 0.75|rho|}, with c = b - 0.079.
6. **e_R** follows the section-6 chain, re-derived and evaluated **per cell** rather than by the hand constants:
   - exact Gaussian tails instead of the 8.8, 20.98, 14 and 0.93 roundings;
   - the cell's own certified g_A instead of 0.69 sqrt(pi tau);
   - K = sqrt(pi/b) + 1/b + eps0 + eps1 directly, instead of 1.5 sqrt(pi tau);
   - exact constants instead of 100, 26.9^9 and 2^20: 8 e^{1/2} Gamma(5/2) 2^{5/2} = 99.1856, (pi^2 * 73.25)^{9/2}, and (38/17)^{17};
   - Lam0 <= (38/37)(log X + log(19/(2pi)) + log(19/17)).
   - Then e_R = (max(Ea1, Ea2) + Eb)/(1 - (max(Ea1, Ea2) + Eb)).

## 4. Controls (`controls_M512_P192.json`, all pass)

- **C1, toy with a known answer.** With h = e^{0.3 t^2} I compared against an independent acb.integral at B = 1, 2, 50 and 400 (for example, B=1, j=0 gives exact 1.0204081633 = 1/(2*0.7^2)). The lower <= exact <= upper bracket holds at every B. The relative gap is 1.9e-3 at B=1 and 8e-5 at B=400. A negative control with a decreasing h fails the bracket, as it should.
- **C2, antiderivatives.** F3 and F4 match acb.integral to within 5e-57.
- **C3, omega.** The direct quadrature matches the lgamma closed form to 3.1e-46, the size of the ball radius.
- **C4, eps against an independent reference.** The reference is a CC-SPEC-style acb.integral (lgamma omega, expm1 on [0, 30], exact rho < -7 piece) at B = 0.95, 1.9, 30 and 400. It lies inside my bracket every time, and my upper bound sits 2.7e-5 to 4.9e-5 relative above it.
- **C5, monotonicity of h.** The grid shows 0 violations of the monotonicity of h. h(0+) = 0.0020515 is close to p2/6 = 0.0020513, and h(7) = 0.0073636.
- **C6, constants**, each certified:
  - x^2 |psi''(x)| on [5/2, 4] has upper bound 1.48089 <= 1.5; for x >= 4 I use 1 + 2/x, from the series against its integral;
  - 1.5/19 <= 0.079;
  - 19/2 + L/4 <= (17/38) e^{L/2} for L >= 19;
  - (38/17)^17 <= 2^20;
  - psi(1) + log 2 > 0, so Gamma(p+1) 2^{p+1} increases;
  - X0 = pi Q11 = 1.65831239518;
  - log Q11 + psi(19/2) = 1.55880844639;
  - 1 - UP(p1)/4 >= 0.972;
  - log(19/17) <= 0.112.
- **Planted errors** (sparse cover, every 24th cell plus the last):
  - dropping the m0*eps0 term moves e_G from 0.0034193 to 0.0024049 (-30%);
  - dropping the W term moves e_D from 0.0032341 to 0.0031514 (-2.6%);
  - dropping the rho < -7 piece moves the outputs only at about 1e-30 relative. That piece is of size e^{-49 B}, so this plant is real but has no useful teeth.
- **Precision doubling:** see section 2.

## 5. Re-derivations and remarks on LEMMA-L-v2 and CC-SPEC

I re-derived every inequality I use. No mathematical error found. The derivations I re-checked:
- **Section 3:**
  - the expansion and beta;
  - the three omega regimes;
  - the 0.079 cap: |psi''(x)| <= 1.5/x^2 with integral 1/9.5;
  - the 0.75|rho| bound;
  - the majorant omegabar.
- **Section 3d:**
  - eps_j(n;b) as a bound for |N_j - G_j| on all three domain pieces;
  - the AM-GM step n^{Ln/(2b)} eps_j(b/2);
  - Glow, using |theta| < pi/2 and Re(1/beta) <= 1/b;
  - |G_0(n)/G_0(1)| <= e^{Ln^2/(4b)}, using theta Im(beta) >= 0, where sign Im(beta) = sign T because Im psi'(z) has the sign of -Im z.
- **Section 4:** the Dl bound (delta1 - <rho>_0 delta0)/N0, and each worst-case substitution.
- **Section 5:**
  - the exact identity for B/A;
  - the decomposition of N1 - <rho> N0;
  - all three tail ranges;
  - sum_{n>x} d(n)/n^2 <= 2(log x + 2)/x, by partial summation with D(x) <= x log x + x;
  - the J bound |N_j(n)| n^{-r0} <= n^7 J_j.
- **Section 6a:**
  - the functional equation with Lambda(s) = Q^s Gamma(s+1/2) L(s);
  - the 17-factor Pochhammer relation, P <= 1/18!;
  - both cases;
  - Re psi(z) <= log|z| + log(19/17).
- **Section 6b:**
  - the Mellin normalisation Lambda = Q^{-1/2} int f(iy/sqrt N) y^{s+1/2} dy/y;
  - Fricke parity and the conjugation symmetry;
  - the contour at th = pi/4 - 1/(4(T+1));
  - sin x >= 2x/pi;
  - sum 2e^{-n kp/2} <= 4/kp;
  - the inequality (T+1)^2 <= 73.25(1 + T^2/72.25), which is exactly (T - 72.25)^2 >= 0;
  - |Gamma(19/2 + iT)|^2 >= Gamma(19/2)^2 e^{-pi|T|}(1 + T^2/72.25)^9.
- **Section 7:** the assembly. It needs e_G + e_D <= 1.63 - pi/(2*0.972) = 0.01395, and certifiably holds (1.62228 <= 1.63).

Remarks, none fatal:
1. **The r3 canary for the section-5 main sum at tau = 1/2 (0.0031489) does not evaluate the bound as written.**
   - The written formula at the single point tau = 1/2 gives main1 = 0.0032170483, which is 2.2% higher. Its terms are: den*Ln*g = 0.003121124136; W*k = 8.137431228e-5; EG*(g + V k) = 1.454988394e-5 (`breakdown_half.log`).
   - r3's S0 of 0.0043273 is likewise 0.5% above my 0.0043048803.
   - A build seat that "matches" these canaries closely is not evaluating the written chain.
   - The thresholds are not affected.
2. **The r3 pointwise e_G canaries carry a factor 0.972^{-5/2} = 1.073 at small tau.** At tau = 1/64, mine is 5.2541946e-5 and r3's is 5.64e-5, a ratio of 0.9316 = 0.972^{2.5}. This suggests r3 used b = 0.972/tau instead of b- = 1/tau - p1/2. That is conservative, so harmless. At tau = 1/2 mine is 0.0033819598 and r3's is 3.41e-3.
3. **Section 5, "As tau -> 0 this bound tends to ... /0.972 = 0.0029194".** The bound's real limit has den -> 1, so it is sum d(n) n^-9 log n = 0.002837652152. My block value at tau1 is 0.0028506.
4. **Section 4 (i), "provided omega7 + 0.83 <= 3".** Only omega7 <= 3 is needed for the |rho| > 1 step, because 0.75|rho| <= 3 rho^2 for |rho| >= 1. The 0.83 is unexplained but harmless. The true omega7 is 1.2601.
5. **Section 6a, case r0 > 19/4.** Using 17/19 exactly gives (38/17)^17 = 8.7e5 in place of 2^20. This is cosmetic.
6. **CC-SPEC.** Nothing found wrong:
   - its J0/J1 use the AM-GM form e^{0.2813/bp} sqrt(2 pi/bp), which is valid (0.75|rho| <= bp rho^2/2 + 0.28125/bp);
   - its block-S monotonicity claims are consistent with my explicit majorant argument.
7. **Where the margins are thin:**
   - the section-7 constant, at 1.62228 against 1.63;
   - g_A at 0.7122 against 0.69;
   - K at 1.4306 against 1.5.

   All three are worst at tau -> 1/2, and every one holds with certified margin.

## 6. Files (<LAB>/seatB_cc/)

- **Instruments, sha256:**
  - omega_grid.py: 67a9baff26e2a225aa8e17efa51a3634a472876ebdde104c43c3aeb39eee40c2
  - ccb_core.py: 7ae361e5edd14ae882cb15d5ed2744bdac25138516fa61b451a52a815c5a1331
  - ccb_run.py: 6bf25fb72628ecaca0044174165da108b96e54cdbf7233f2ad0484922a1bfe27
  - controls.py: b01dbb3e7c2efaff71bf199f24159cb6b72b288cd2b64ebbabe9e415ba4f0193

  Every run used these exact versions; the last edit to ccb_core.py, at 21:12, came before every run.
- **Results:**
  - result_main_M512_K720_P192.json (certified main run)
  - result_conv_M1024_NP4096_K720_P192.json
  - result_prec_M512_K720_P384.json
  - result_conv_M512_K1440_P192.json
  - the plant_* results
  - result_info_Ndir1000_sparse.json
  - cells_*.csv, one per run
  - controls_M512_P192.json
  - breakdown_half.log
  - er_split.log
- **omega grids:** omega_M512_P192.json, omega_M1024_P192.json, omega_M512_P384.json (arb strings).
