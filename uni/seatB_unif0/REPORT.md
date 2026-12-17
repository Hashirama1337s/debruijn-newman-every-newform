# UNIF0 blind seat B (seal 1b17997b2b): report

## Disclosures first

- **Brief hygiene.** The brief gave no target numbers. It did give the subtraction forms that define the outputs: d1 = 2L - (log Q + digamma(19/2)) and d2 = 2L - (log Q + Re digamma((eta+2)/2 + i x/2)). Those are leading-term forms for the pull. I treated them as definitions of the requested outputs only. I fitted no forms and identified no constants, so identify.py was not needed.
- **Memory index.** The harness auto-loaded the user's MEMORY.md index into my context, so I could not avoid seeing it. Its relevant lines were "ECDBN 11a Lambda<=0.449938 PUBLISHED" and "UNI raid <LAB>; qualitative theorem proved but routine; fight = uniform number". The index gives no value for any quantity computed here. I did not open any memory topic file.
- **Forbidden paths.** I did not open any forbidden path: build2, unif0, probe, referee2, BAR-*/TARGETS-*, ECDBN/cert, or transcripts. I read only DOCTRINE.md and my own folder.
- **Positive-control references from memory, not from opened sources.** No downloads were allowed, so two references come from memory. (1) The eta-product q prod(1-q^n)^2(1-q^{11n})^2 as the level-11 newform. (2) L(11a,1) = 0.2538418608559106843... Both reproduced exactly (see Controls). Everything else was derived by me (below).

## Formulation (derived; different from a Fourier-kernel/theta quadrature)

Coefficients. I counted points on y^2 + y = x^3 - x^2 - 10x - 20 over F_p. For odd p, (2y+1)^2 = 4 rhs + 1 gives a Legendre-symbol count; p = 2 is done by brute force. Then a_p = p - #affine points, which also holds at the bad prime 11, where a_11 = +1. Prime powers use a_{p^{k+1}} = a_p a_{p^k} - p a_{p^{k-1}} for good p and a_{11^k} = a_11^k at p = 11. Other a_n are filled in multiplicatively, and lambda(n) = a_n / sqrt n.

Mellin side (derivation). Gamma(s+1/2) = int e^{-t} t^{s+1/2} dt/t, so after t = n y / Q:
Lambda(s) = int_0^inf theta(y) y^s dy/y with theta(y) = (y/Q)^{1/2} sum a_n e^{-n y/Q}.
With s = 1/2 + i z/2 and y = e^{2u}, this gives Phi(u) = 2 e^{u} theta(e^{2u}). Phi is even because eps = +1 forces theta(1/y) = y theta(y). I never integrate Phi on the real line.

**Main formulation: heat-kernel convolution in the imaginary z-direction.** Since e^{tau u^2} = int_R G_tau(w) e^{w u} dw with G_tau(w) = exp(-w^2/(4 tau)) / sqrt(4 pi tau), Fubini gives (Phi decays double-exponentially):

    H_tau(z)  = int_R G_tau(w) H_0(z - i w) dw,
    H_tau'(z) = (i/(2 tau)) int_R w G_tau(w) H_0(z - i w) dw      (integration by parts in w),
    H_0(x + i eta - i w) = Lambda((1 + eta - w)/2 - i x/2)       (using H_0 even, i.e. eps = +1).

For eta = 17 and |w| <= W (W = 10 or 12), Re s stays in [3, 15] or [4, 14]. There Lambda = Q^s Gamma(s+1/2) L(s), and L is an absolutely convergent Dirichlet series. I used rigorous acb.integral (Petras) with absolute tolerance scaled to |Lambda(9 - i x/2)|, because the values fall to about e^{-314} at x = 400. The pull is L = -Im(H_tau'/H_tau).

tau = 0, eta = 17: 2L = log Q + Re digamma(s'+1/2) + Re L'/L(s'), where s' = 9 - i x/2 and L, L' come from Dirichlet series with tail bounds.
(Check: H_0'/H_0 = -(i/2) Lambda'/Lambda(s'), so -Im(H'/H) = (1/2) Re Lambda'/Lambda(s').)

eta = 2, tau = 0 (D): Re s' = 3/2, where the Dirichlet series is useless. I used the Lavrik-type smoothed series, which I derived from the Mellin form split at y = c:
Lambda(s) = sum lambda(n)[(Q/n)^s Gamma(s+1/2, n c/Q) + (Q/n)^{1-s} Gamma(3/2-s, n/(cQ))].
It is entire in s. Lambda' comes from the Cauchy integral (1/(2 pi r)) int_0^{2pi} Lambda(s'+r e^{i th}) e^{-i th} d th, evaluated with acb.integral on ball inputs.

## Error terms bounded (all added as ball radii)

1. Dirichlet tail, Re s >= sigma > 3/2. |lambda(n)| <= d(n) <= 2 sqrt n (Deligne/Hasse, with a_11 = 1). So |sum_{n>N}| <= 2 N^{3/2-sigma}/(sigma-3/2). For L' the bound is 2 N^{3/2-sigma}(log N/(sigma-3/2) + 1/(sigma-3/2)^2). Both are evaluated at the lowest Re s over each complex ball.
2. Convolution tails |w| > W. I covered [W, 80] on both sides with intervals of width 0.25. On each one I take G at the inner end, times max(1, |w|/(2 tau)), times a rigorous ball bound on |Lambda(sigma + i t)| over the sigma-interval:
   - sigma >= 3/2: Q^sigma |Gamma(s+1/2)| zeta(sigma)^2.
   - 1/2 <= sigma <= 3/2: Q^sigma |Gamma(s+1/2)| Q^2 zeta(3/2)^2 |s+3/2|^2. Derivation: Phragmen-Lindelof / three lines for F = L(s)/(s+3/2)^2 on -1/2 <= sigma <= 3/2. On sigma = 3/2, |F| <= zeta(3/2)^2/9. On sigma = -1/2, the functional equation gives |L(s)| = Q^2 |1-it||t| |L(3/2-it)| <= Q^2 zeta(3/2)^2 |1+it|^2. L has finite order in the strip, so PL applies.
   - sigma <= 1/2: the functional equation maps it to the case above. That avoids the Gamma pole at s = -1/2 when x = 0.
   The far tail |w| >= 80 uses Gamma(A) <= |w|^{|w|} <= e^{w^2/(8 tau)}, which gives <= 2 zeta(3/2)^2/sqrt(4 pi tau)/(2 tau) * 4 tau * e^{-80^2/(8 tau)}.
   The printed tail bounds were 3e-55 to 5e-168 (tau = 0.25) and 2e-24 to 4e-137 (tau = 0.5), all relative to H values of order >= e^{-314} scaled. The largest relative effect is about 1e-26, far below the radii.
3. Lavrik tail n > N. |Gamma(a,X)| <= X^{alpha-1} e^{-X}/(1 - max(alpha-1,0)/X), summed geometrically with |lambda_n| <= 2 sqrt n and a safety factor of 2.
4. Integration error: rigorous (arb Petras/Gauss-Legendre with analytic bounds). The integrands are entire, so no branch cuts and no analytic-flag issue.

## Positive controls (all PASS; controls.log, controls2.log, control_c3.log)

- C1: a_n from point counting equals the eta-product coefficients for every n <= 400 (0 mismatches). a_2..a_13 = -2,-1,2,1,2,-2,0,-2,-2,1,-2,4. The Hasse bound holds for p <= 2000, and a_11 = 1.
- C2 (toy the brief asked for): H = cos z through my pull code. At eta = 2 and 17, x in {0,7,10,100,400}, it matches sinh(2 eta)/(cos 2x + cosh 2 eta) to relative error 6.4e-58, and every ball contains the exact value.
- C3: the convolution machinery on toys with exact heat flow. cos z -> e^tau cos z, and e^{-z^2} -> (1-4tau)^{-1/2} e^{-z^2/(1-4 tau)}, both H and H', at tau = 0.1, 0.2 and three points. At 512 bits all 24 balls contain the exact value (max relative difference 1.4e-46). The first 192-bit attempt "FAILED" on the Gaussian toy at x = 7, tau = 0.2. That toy has about 83 digits of cancellation, more than 192 bits hold, so the instrument correctly returned a wide ball, and the original metric compared midpoints only. I recorded this and reran at 512 bits; no engine change was needed.
- C4: L(E,1) = Lambda(1/2)/Q^{1/2} = [0.253841860855910684337758923351 +/- 9.06e-32], which matches the remembered 0.25384186085591068433...
- C5: the Lavrik value is independent of the split point (c = 1 vs c = 1.3) at s = 1.5-15i, 0.3+4i and 9-50i. Since c-independence holds only if eps = +1 and the a_n are right, this tests the functional equation. At 9-50i it also equals the Dirichlet-side value.
- C6: the tau = 0, eta = 17 pull from the Dirichlet side equals the Lavrik+Cauchy route at x = 0, 7 and 100, with all balls overlapping.

## Convergence evidence

- Run r1 used 128-bit precision, N = 600 and W = 10. Run r2 used 192-bit precision, N = 1000 and W = 12, so its tail-bound partition differs. All 15 (A) balls, 15 (B) balls, 82 (C) balls and 7 (D) balls overlap pairwise (0 disagreements). The reported balls are from r2.
- (D): in both r1 and r2 the Lavrik route used N = 150, c = 1 and r = 0.25, so r1 vs r2 varies only the precision there (128 vs 192 bits). Second route: Lavrik split c = 1.3 with Cauchy radius r = 0.15, at 160 bits and N = 120. It agrees with r2 at all 7 points, compared at the 20-digit log level.
- tau > 0 independent route: the heat operator as a Taylor series, H_tau = sum_k (-tau)^k/k! H_0^{(2k)}, using power-series (jet) arithmetic of Lambda at 9 - i x/2. This route uses no convolution and no tail bounds. With truncation M = 60 vs M = 90 it agrees with the convolution balls at all 11 compared points: tau in {0.25, 0.5}, x in {0, 7, 100, 250, 400}, plus (0.5, 40). Its k-truncation and its Dirichlet tail are NOT bounded, so it is corroboration, not certification.
- Digits trusted: every digit inside each r2 ball. Those balls are rigorous enclosures, and the 128-bit run, the alternative-split (D) run and the Taylor route all fall inside them. The radii are at most 1.8e-19 for (A), at most 4.1e-19 for (B), at most 9.4e-21 for (C) and at most 6.7e-38 for (D), all well below the required 1e-8.

## Results (every ball verbatim from results.json; source run r2 = 192-bit, N=1000, W=12)

### (A) L_17(tau, x) and (B) d1 = 2L - (log Q + digamma(19/2))

| tau | x | L_17(tau,x) | d1 |
|---|---|---|---|
| 0 | 0 | [0.7803774514319390875645 +/- 6.86e-23] | [0.0019464564710888534914 +/- 9.45e-23] |
| 0 | 7 | [0.8137860824017732013436 +/- 3.24e-23] | [0.068763718410757081050 +/- 5.08e-22] |
| 0 | 100 | [1.6435574098329126599660 +/- 4.22e-23] | [1.7283063732730359982943 +/- 9.16e-23] |
| 0 | 250 | [2.0962297430323494683201 +/- 6.79e-23] | [2.6336510396719096150026 +/- 9.30e-23] |
| 0 | 400 | [2.3310969640523343518741 +/- 5.55e-23] | [3.1033854817118793821105 +/- 6.56e-23] |
| 0.25 | 0 | [0.790757367730168607526 +/- 5.15e-22] | [0.022706289067547893414 +/- 6.72e-22] |
| 0.25 | 7 | [0.824293995197330969735 +/- 5.63e-22] | [0.089779544001872617832 +/- 7.69e-22] |
| 0.25 | 100 | [1.646202854954587685843 +/- 4.65e-22] | [1.733597263516386050048 +/- 5.72e-22] |
| 0.25 | 250 | [2.0971445536856932643177 +/- 6.23e-23] | [2.6354806609785972069978 +/- 8.19e-23] |
| 0.25 | 400 | [2.3313189271644777403498 +/- 6.86e-23] | [3.103829407936166159062 +/- 9.45e-23] |
| 0.5 | 0 | [0.80121344296423667309 +/- 4.19e-21] | [0.04361843953568402455 +/- 3.73e-21] |
| 0.5 | 7 | [0.83482644685366358908 +/- 3.70e-21] | [0.11084444731453785653 +/- 7.54e-21] |
| 0.5 | 100 | [1.648800309511338124238 +/- 4.13e-22] | [1.738792172629886926839 +/- 7.22e-22] |
| 0.5 | 250 | [2.0980294537596125898 +/- 3.62e-20] | [2.6372504611264358579 +/- 3.86e-20] |
| 0.5 | 400 | [2.331648696417124442 +/- 1.79e-19] | [3.104488946441459562 +/- 4.06e-19] |

### (C) minimum of d1 over tau in {0, 0.5}, x in {0..40} (82 points)

- argmin (tau, x) = (0,0)
- d1_min = [0.0019464564710888534914 +/- 9.45e-23]
- runner-up (tau, x) = (0,1), d1 = [0.0033641062801822333719 +/- 7.92e-23]
- certified lower bound on (d1 at any other point) - (d1_min): 1.417650e-03 (balls strictly separated)

All 82 balls:

| (tau,x) | d1 | (tau,x) | d1 |
|---|---|---|---|
| 0,0 | [0.0019464564710888534914 +/- 9.45e-23] | 0.5,0 | [0.04361843953568402455 +/- 3.73e-21] |
| 0,1 | [0.0033641062801822333719 +/- 7.92e-23] | 0.5,1 | [0.04505481760741174188 +/- 8.21e-21] |
| 0,2 | [0.007603927634679765529 +/- 1.08e-22] | 0.5,2 | [0.04934796237777923274 +/- 5.77e-21] |
| 0,3 | [0.0146262207419354942760 +/- 6.54e-23] | 0.5,3 | [0.05644976173649029717 +/- 9.40e-21] |
| 0,4 | [0.0243638578407886179173 +/- 9.76e-23] | 0.5,4 | [0.06627964916860683510 +/- 5.89e-21] |
| 0,5 | [0.0367211490079270004298 +/- 6.89e-23] | 0.5,5 | [0.07872436690992435118 +/- 5.53e-21] |
| 0,6 | [0.0515728368174802101043 +/- 9.32e-23] | 0.5,6 | [0.09363824188692119614 +/- 4.88e-21] |
| 0,7 | [0.068763718410757081050 +/- 5.08e-22] | 0.5,7 | [0.11084444731453785653 +/- 7.54e-21] |
| 0,8 | [0.0881094063812273835706 +/- 6.97e-23] | 0.5,8 | [0.13013767266149388241 +/- 7.50e-21] |
| 0,9 | [0.1093986530789531112035 +/- 7.07e-23] | 0.5,9 | [0.15128846234028513651 +/- 7.25e-21] |
| 0,10 | [0.1323974744954795893446 +/- 8.13e-23] | 0.5,10 | [0.17404923174836432130 +/- 4.85e-21] |
| 0,11 | [0.1568550479623340638757 +/- 9.74e-23] | 0.5,11 | [0.19816168438468159628 +/- 5.98e-21] |
| 0,12 | [0.1825110815832108119250 +/- 6.98e-23] | 0.5,12 | [0.22336511244191263779 +/- 4.23e-21] |
| 0,13 | [0.2091041359392123604278 +/- 6.05e-23] | 0.5,13 | [0.24940493354917546585 +/- 4.12e-21] |
| 0,14 | [0.2363802763451809968641 +/- 8.75e-23] | 0.5,14 | [0.27604082475935705107 +/- 7.39e-21] |
| 0,15 | [0.2641014558346619920010 +/- 9.10e-23] | 0.5,15 | [0.30305393131533615204 +/- 5.12e-21] |
| 0,16 | [0.2920531297255279104472 +/- 9.54e-23] | 0.5,16 | [0.33025278170282381108 +/- 4.97e-21] |
| 0,17 | [0.3200507079154597962691 +/- 8.73e-23] | 0.5,17 | [0.35747766189116453669 +/- 5.73e-21] |
| 0,18 | [0.3479445035796144249706 +/- 6.90e-23] | 0.5,18 | [0.38460325986219675825 +/- 2.62e-21] |
| 0,19 | [0.3756228315563260830000 +/- 7.86e-23] | 0.5,19 | [0.41153940749729494881 +/- 6.61e-21] |
| 0,20 | [0.4030128950716380492278 +/- 7.04e-23] | 0.5,20 | [0.43822977333297183906 +/- 5.37e-21] |
| 0,21 | [0.4300791463376326529066 +/- 9.11e-23] | 0.5,21 | [0.46464844636099829474 +/- 4.89e-21] |
| 0,22 | [0.456818965742778817453 +/- 1.19e-22] | 0.5,22 | [0.49079451785156459049 +/- 5.83e-21] |
| 0,23 | [0.4832557794036457049244 +/- 7.62e-23] | 0.5,23 | [0.51668499759177573272 +/- 2.22e-21] |
| 0,24 | [0.5094300807012538668279 +/- 8.28e-23] | 0.5,24 | [0.54234664725671622106 +/- 3.74e-21] |
| 0,25 | [0.535389163695206608194 +/- 2.10e-22] | 0.5,25 | [0.56780752033618973941 +/- 2.67e-21] |
| 0,26 | [0.5611766386697289163261 +/- 7.27e-23] | 0.5,26 | [0.59308911512884162049 +/- 3.05e-21] |
| 0,27 | [0.5868229270150262470876 +/- 7.68e-23] | 0.5,27 | [0.61820004313331673729 +/- 2.03e-21] |
| 0,28 | [0.612337898785242085978 +/- 3.10e-22] | 0.5,28 | [0.64313197987551727448 +/- 2.05e-21] |
| 0,29 | [0.6377066207981082042891 +/- 8.32e-23] | 0.5,29 | [0.66785840774672259036 +/- 1.48e-21] |
| 0,30 | [0.6628888385345968273056 +/- 8.44e-23] | 0.5,30 | [0.69233630537297928522 +/- 4.97e-21] |
| 0,31 | [0.6878223443094403779962 +/- 7.43e-23] | 0.5,31 | [0.71651052751597165648 +/- 4.39e-21] |
| 0,32 | [0.7124298323211721858145 +/- 6.90e-23] | 0.5,32 | [0.74032021657679542973 +/- 5.95e-21] |
| 0,33 | [0.7366282898907931747313 +/- 7.52e-23] | 0.5,33 | [0.76370626977472299012 +/- 4.22e-21] |
| 0,34 | [0.7603395372529465243759 +/- 7.78e-23] | 0.5,34 | [0.78661872802077417845 +/- 4.83e-21] |
| 0,35 | [0.783500318708161236146 +/- 5.05e-22] | 0.5,35 | [0.80902299345310008347 +/- 1.73e-21] |
| 0,36 | [0.8060704312009330401587 +/- 8.22e-23] | 0.5,36 | [0.83090401184444292373 +/- 5.97e-21] |
| 0,37 | [0.8280377384081199822048 +/- 7.56e-23] | 0.5,37 | [0.85226791585043050669 +/- 5.63e-21] |
| 0,38 | [0.8494194690352488485706 +/- 9.13e-23] | 0.5,38 | [0.87314103287578320697 +/- 3.29e-21] |
| 0,39 | [0.8702598063122504067068 +/- 6.60e-23] | 0.5,39 | [0.89356653764190362126 +/- 3.86e-21] |
| 0,40 | [0.8906243156924694120074 +/- 6.49e-23] | 0.5,40 | [0.91359931707610090750 +/- 4.33e-21] |

### (D) eta = 2, tau = 0: L_2(0, x) and d2 = 2L - (log Q + Re digamma(2 + i x/2))

| x | L_2(0,x) | d2 |
|---|---|---|
| 0 | [0.1265493108338352593374270378976022011817049 +/- 2.80e-44] | [0.4692437165793635908110538497062774632175107 +/- 2.88e-44] |
| 10 | [0.333145729223156514600236964511135499212790931654 +/- 3.92e-49] | [-0.346025494620811806192038138581308312559262374380 +/- 7.33e-49] |
| 20 | [1.014909904141096580167642746108266681423894953 +/- 3.08e-46] | [0.35542898452193093570565646013915791241830543 +/- 5.01e-45] |
| 30 | [0.79795157452527742461317495453739035708764393 +/- 9.02e-45] | [-0.4780129361319988411033435994543147155771248 +/- 5.49e-44] |
| 40 | [1.199264737797310733520053294946778173507962 +/- 9.26e-43] | [0.03902448098592163205782954268692132201508 +/- 1.51e-42] |
| 50 | [1.3041245623128274005622252916204990736134 +/- 7.30e-41] | [0.026571930995209373062022982287872563158 +/- 2.69e-40] |
| 60 | [1.3114041415431418871009247175813879147 +/- 6.74e-38] | [-0.1406621493652491332568749525770005134 +/- 8.84e-38] |

### Cross-check summary (from results.json 'checks')

```
{
 "taylor_route_compared": 11,
 "D_alt_from_log_20digit": 7,
 "disagreements": [],
 "max_rad_A_L": 1.7900000057992868e-19,
 "max_rad_B_d1": 4.060000008482928e-19,
 "max_rad_D_L": 6.740000018330266e-38,
 "max_rad_C_d1": 9.400000029862048e-21
}
```


## Observations (no claims)

- (C): over the 82-point grid, d1 is smallest at tau = 0, x = 0. That point is strictly separated from every other point by a certified gap of at least 1.4e-3, and the runner-up is (tau, x) = (0, 1). Along the grid, d1 increases with x for both tau, and at each x it is larger at tau = 0.5 than at tau = 0. At tau = 0, d1 = Re digamma(9.5 - ix/2) - digamma(9.5) + Re L'/L(9 - ix/2). So its growth in x is mostly the digamma term, plus a small arithmetic part of order 2^{-9} (lambda(2) = -sqrt 2).
- The heat flow raises the pull at eta = 17. L(0.5,x) - L(0,x) is about 0.0208 at x = 0 and about 0.00055 at x = 400: the effect shrinks as x grows.
- (D) at eta = 2: d2 changes sign across x = 0..60 (+0.469, -0.346, +0.355, -0.478, +0.039, +0.027, -0.141), which reflects Re L'/L(3/2 - ix/2).

## Deviations and what I could not do

- A third route for tau > 0 was started and then killed: the convolution with Lambda from the Lavrik series, integrated straight across the critical strip with W = 24. It was much slower (ball evaluations of incomplete gamma inside the strip), and the Taylor route covers the same purpose. No result from it is used, and cross.json was never written; the D alternative-split values were compared from the 20-digit lines of cross.log.
- C3 needed a 512-bit rerun (explained above). The original 192-bit FAIL line remains in controls.log and controls2.log.
- Checkpointing: none. Every run took 10 minutes or less, so there is no resume logic and nothing was pickled.
- Nothing here is uncertified, except that the Taylor-route cross-check is explicitly non-rigorous corroboration.

## Files (all in <LAB>/seatB_unif0/)

u0_engine.py (engine), u0_controls.py + u0_control_c3.py (controls), u0_main.py (runs r1/r2), u0_cross.py (D alternative), u0_taylor.py/u0_taylor2.py (Taylor route), u0_collect.py (comparison -> results.json), u0_report.py (assembles this file). Outputs: run_r1.json, run_r2.json, results.json, taylor.json, taylor2.json, controls.json, *.log.
