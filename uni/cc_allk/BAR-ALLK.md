# BAR-ALLK: certified computations for the all-weight bound (every newform, even weight, trivial character)

## In plain words
DESIGN-ALLK / LEMMA-L-ALLK extend the elliptic-curve theorem (BAR-CC 0cd958b9d1, HOLD) to every even weight k and level N
with trivial character. The claim reduces to: (A) the weight-2 computation reproduces exactly; (B) the weight-2 error
constants dominate every larger Gamma shift a = 9 + (k-1)/2 (a control that can fail); (C) six per-case arithmetic checks
at (k, N_min) = (2,11), (4,5), (6,3), (8,2), (10,2), (12,1); (D) nine exact side checks. Sealed before any code exists.
A HOLD means the computations are certified; the analytic monotonicity claims and the new (6b) still need a hostile read.

## Spec (sealed, binding)
CC-SPEC-ALLK-sealed.md (byte copy of proof/allk/CC-SPEC-ALLK.md, round 7). Thresholds, case list, a-list and formulas fixed;
no change after results (spec section E).

## Predictions (verdict_allk.py)
- A: positive control reproduces BAR-CC (e_G, e_D, e_R, c bands as in spec A).
- B: every a in the a-list has cell values <= weight-2 cell values; negative control a = 17/2 strictly larger.
- C: each case c upper < T_k (0.48164, 0.48553, 0.48772, 0.48932, 0.48821, 0.49201), e_R <= 1e-20, e_L <= 0.01.
- C_all: c_all upper < 0.49201 and attained at (12, 1).
- D: all nine side checks pass. Instrument: radii within spec, sha recorded.
- OVERALL HOLDS iff all items hold. Descriptive: c per case, B maxima along the a-list.
- Can fail: the Delta threshold sits 2.3e-6 above the hand value; B can fail if monotonicity in a is false; B.4 must respond.

## Seal fields
formula_ref: CC-SPEC-ALLK-sealed.md:7-58, ../proof/allk/LEMMA-L-ALLK.md:1-97, ../proof/allk/DESIGN-ALLK.md:1-91
calibrated_on: 0cd958b9d1 - the weight-2 certified constants are the positive control and the dominating values in B
depends_on: 0cd958b9d1
null_not_symmetry: B.4 lowers the Gamma shift below the proved range (a = 17/2), where the error constants must grow; not a relabel or sign flip
target_form: UP(c) < T_k per case as listed; c_all < 0.49201 at (12,1); bands in spec A
parameters: k in {2,4,6,8,10,12} with N_min from gate/LMFDB-MINLEVEL-2026-12-17.md (k>=12: N>=1); a-list 19/2..201/2 (seven values) + 17/2 control
instruments: cc_allk_run.py (to be pinned before the first result)
tolerances: 256-bit; Delta margin 2.3e-6 vs certified radius target <= 1e-20
ceiling: c_all -> 1/2 as the worst pull -> 0; Delta at eta0 = 24 would give about 0.4913 (not used)
toy_model: case (2,11) reproduces BAR-CC exactly (c 0.48163517)
