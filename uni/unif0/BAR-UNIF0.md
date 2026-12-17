# BAR-UNIF0 — certified pull at height 17 for the smallest-conductor curve (11a): first evidence for Lemma L

## In plain words
The uniform-number route (proof/DESIGN-UNIFORM.md, refereed in referee2/REFEREE-UNIFORM.md) needs a lower bound on the
"pull" L_eta = -Im H_tau'/H_tau at height eta = 17 for every curve, every x and every heat time tau. The smallest conductor
(11) is the hardest case. This test certifies the pull for curve 11a on a dense grid with interval arithmetic, checks the
predicted shape (smallest at the start of the flow at x = 0, growing with heat), runs a null that must fail, 100 random
"fake curves" obeying only Deligne's bound, exact toy models, a planted error, and turns the certified minimum into the
candidate constant c. A HOLD is evidence for Lemma L at N = 11 on a grid of five heat times, NOT a proof of the uniform
theorem (proof seat round 3 owns the analytic part; tau between grid values and x > 400 are not covered here).

## Inputs (fixed)
- Instrument: ../build2/certify_pull.py, sha256 ecb3dcc936100e7a8c216968b33f6ff0ec268b409156db6c4ad1bed5b1ac6e2a (prec 128;
  kernel route via cert_core_ec.Block + Dirichlet route, intersected; a point is refused if the d1 ball radius > 1e-6 or the
  two routes are disjoint).
- Points: points_unif0.json sha256 f8a646b4fce83c8ffc27fce3c7fb9bd870d3f216e52721e3e6c7fa5e94190360 (4005 eta=17 pull
  points: tau in {0, 1/8, 1/4, 3/8, 1/2} x x in {0, 0.5, ..., 400}; 121 eta=2 null points tau=0, x in [0,60];
  600 seq points seeds 1..100 x {0,50,100} x tau {0, 0.5}; 2 flip points; 168 Gamma-only points at a = 19/2;
  4 toy items) and points_unif0_plant.json sha256 c38bccd236316ee515258dd302845019282946dea3f022084a0872fbabf49ec6
  (5 points, eta=17, tau=1/4, x in {0,100,200,300,400}). Generator: gen_sealed_unif0.py.
- Run: `--points points_unif0.json --out results_unif0.json --allow_sealed`, then
  `--points points_unif0_plant.json --out results_unif0_plant.json --allow_sealed --plant_error drop_dirichlet_terms`.
- Definitions: Q = sqrt(11)/(2 pi); d1 = 2L - (log Q + psi((eta+2)/2)); d2 = 2L - (log Q + Re psi((eta+2)/2 + ix/2)).

## Predictions (scored by verdict_unif0.py exactly)
- **P1** All 4005 eta=17 points certified, and min d1 (lower endpoints) minus the certified grid loss
  2*(h^2/8)*2*Lmax*e^{h/16}/16^2 (h = 1/2; Lmax = max certified L upper; zeros of H_tau in |Im| <= 1) is >= -0.02.
- **P2** The global minimum of d1 (by midpoint) over the P1 grid is at tau = 0, x = 0, and that ball lies in [0.0005, 0.005].
- **P3** At each x in {0,100,200,300,400}, d1 is certifiably strictly increasing across the five tau values.
- **P4 (strict-catch null, must fail the bound's tightness)** At eta = 2, tau = 0, x in [0,60]: at least one certified
  point with |d2| > 0.1 (the Gamma-only comparator is NOT tight at low height). **P4b (contrast)** at eta = 17, tau = 0,
  x in [0,60]: every |d2| upper < 0.01.
- **P5 (theory-free null: Deligne only)** All 600 random multiplicative sequences (|lambda(p)| <= 2, seeds 1..100) have
  d1 lower >= -0.02. **P5b** flipping a_2 of 11a moves 2L (eta=17, x=0, tau=0) by a certified amount > 1e-6.
- **P6** Gamma-only grid at a = 19/2 (log Q in {-0.64,0,1,3,10,30}, T in {0,0.5,1,2,5,20,200}, tau in {1/64,1/8,1/4,1/2}):
  every Re M - log Q - psi(a) >= -0.005.
- **P7 (toy models with exact answers)** cos z at eta in {2,17}: L agrees with sinh 2eta/(cos 2x + cosh 2eta) at every x;
  z^2+1 and (z^2+1)(z^2-4): C1 holds at every tau, C2 never violated.
- **P8 (planted error)** with drop_dirichlet_terms, none of the 5 plant points certifies, while the same points certify in P1.
- **S (the number)** Lcal0 = min certified L lower - lossL; G0 = Lcal0/17 - 2/288; c = log(1+2G0)/(4G0). Prediction:
  c upper <= 0.4820.
- Integrity: both result files carry the sealed instrument hash; plant flag only on the plant file.
- OVERALL HOLDS iff integrity and every item holds. Descriptive only: timing, the d1 surface, per-seed minima.

## Dev twins (rule 12/16; run before sealing on non-scored points, probe/probe_ends_out.json and build2/dev_results_v2.json)
eta=15 and 20, x in {0,0.5,1,3}, tau in {0,1/8,1/2}: all certified, kernel and Dirichlet overlap, minimum at (tau,x)=(0,0)
(eta=15: d1 = 0.0039; eta=20: d1 = 0.00068), increasing in tau and in x near 0. eta=2 at x in {61,...,66}: |d2| 0.15-0.47.
Random seed 9006 at eta=15, x=0, tau=0: d1 = -0.0047. Gamma-only at a = 8.5, 9, 11: min 0.00124.

Incumbent / baseline: the only prior number for 11a is our per-curve release bound 0.449938 (better for that one curve); the prior uniform statement for every curve is de Bruijn's 1/2. No method is being beaten here; S compares against 1/2 and the design target 0.4820.

## Seal fields
formula_ref: ../proof/DESIGN-UNIFORM.md:56-68, ../proof/DESIGN-UNIFORM.md:80-86, ../build2/certify_pull.py:586-590, ../build2/certify_pull.py:392-400
calibrated_on: none - first sealed test of this instrument; thresholds set from DESIGN-UNIFORM §4 sketch, referee2 fixes and the dev twins above
depends_on: none - no settled bar underlies this instrument (cert_core_ec.Block is reused from ECDBN release code, refereed there)
null_not_symmetry: P4 changes the height (eta 17 -> 2) where the Gamma-only comparator is analytically non-tight (|Re L'/L| large near Re s = 3/2); P5 replaces the true coefficients by random Deligne-bounded ones; P8 removes terms; none is a sign flip or relabel
target_form: d1 ball in [0.0005, 0.005] at (tau,x)=(0,0); c upper <= 0.4820; thresholds -0.02 / -0.005 / 0.1 / 0.01 / 1e-6 as written
parameters: eta = 17 scored, 2 null, (15, 20 dev); tau = 0, 1/8, 1/4, 3/8, 1/2; N = 11 fixed - smallest conductor (LMFDB, opened by proof seat), the hardest case by DESIGN-UNIFORM §3; other N are the proof seat's job
instruments: ../build2/certify_pull.py, gen_sealed_unif0.py, verdict_unif0.py
tolerances: d1 radius <= 1e-6 (vs P2 band width 4.5e-3: 4500x headroom); grid h = 1/2 (loss ~1.2e-3 in d1 vs -0.02 threshold)
ceiling: c -> 1/2 as G0 -> 0 (de Bruijn); best this route can give at N = 11 is about 0.4815 (DESIGN-UNIFORM §3)
toy_model: cos z, L = sinh 2eta/(cos 2x + cosh 2eta) exactly; z^2+1, C1 exact (d(y^2)/dtau = -2)
