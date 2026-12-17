# Figure captions and sources

Both figures are drawn by `figures/make_figures.py` from shipped files only; no number is typed into a plot. Values are
read as exact balls [mid - rad, mid + rad] and drawn as intervals (their widths are far below one pixel).

## heat_dial.svg (hero, README "In plain words")

Point: one bound per weight, all just below de Bruijn's 1/2, far from the 0 of the Riemann hypothesis.

Caption (README): Left: the whole dial. Each bar is the proved bound c(k, N) for the smallest level N of weight k
(k = 2, 4, 6, 8, 10) and for every weight k >= 12, where Delta (k = 12, N = 1) is the worst case; de Bruijn's 1950
guarantee 1/2 and the value 0 that the Riemann hypothesis for L(s, f) would give are marked. Right: zoom. Green dots are
the certified values (intervals about 1e-76 wide, far below a pixel); the printed bounds 0.48164, 0.48553, 0.48772,
0.48932, 0.48821 and 0.49201 sit less than 7e-6 above them; the dashed line is the uniform bound 0.4921. Larger levels
give smaller bounds.

Alt text: The heat dial from 0 to 1/2 with one bar per weight, all ending just below 1/2, and a zoom showing the
certified bound for each weight between 0.4816 and 0.4920.

Sources:
- bars and green dots: `uni/cc_allk/allk_results.json`, `cases.<k,N>.c` for (2,11), (4,5), (6,3), (8,2), (10,2), (12,1)
- printed bounds 0.48164 ... 0.49201: `cases.<k,N>.T_k` (the sealed thresholds of CC-SPEC-ALLK, check C.6)
- "less than 7e-6 above": the largest gap T_k - c is 6.53e-6 (k = 4), from the same fields (the smallest, 1.9e-6 at k = 10,
  is printed by `tools/fill_balls.py`)
- interval width "about 1e-76": radii in `cases.<k,N>.c` (4.75e-76 to 8.59e-76) and `c_all` (3.78e-77)
- dashed line 0.4921: the uniform bound; `c_all` (upper end 0.49200766...) lies below it (asserted in the script)
- 1/2 and 0: the definitions in the paper, Part I.1 (de Bruijn's bound; the Riemann hypothesis for L(s, f))
- bound range in the alt text, 0.4816 to 0.4920: the smallest and largest `c` (0.481635... and 0.492007...)

## true_pull.svg (README "How it was checked")

Point: the quantity the theorem bounds from below (by -0.01) is, in fact, positive wherever it was computed.

Caption (README): What the theorem uses against what is there. The vertical axis is the true pull 2L at height 17 minus
its main term log Q + psi(a); the proof only needs it to stay above -0.01 (dashed). Blue and orange: the curve 11a at
heat times 0 and 1/2, certified intervals on x from 0 to 12 (the sealed grid runs to x = 400, minimum 0.0019464 at heat
time 0, x = 0). Green: Delta at heat time 0, x = 0, 1, 3, 10, computed by an independent seat from Ramanujan's tau(n);
the closest is 0.000688 at x = 0.

Alt text: The true pull minus its main term, for the curve 11a at heat times 0 and 1/2 and for Delta at four points, all
above zero and well above the proved floor at -0.01.

Sources:
- blue and orange bands: `uni/unif0/results_unif0.json`, entries with mode "pull", eta 17, tau "0" and "0.5", x <= 12
  (25 points each), field `result.d1` (= 2L - log Q - psi(19/2), N = 11)
- 400 and the minimum 0.0019464 at (0, 0): `uni/unif0/verdict_unif0.json`, `P2.d1` and `P2.argmin` (lower end, rounded down)
- green diamonds: `uni/seatB_allk/part3_delta.json`, `400_256.pts.<x>.excess_twoL_minus_P`, x = 2T; 0.000688 is the lower
  end of the x = 0 ball rounded down
- -0.01: the budget of the theorem (paper, Part II, section 8: Lcal0 = (log Q + psi(9 + kappa) - 0.01)/2)
