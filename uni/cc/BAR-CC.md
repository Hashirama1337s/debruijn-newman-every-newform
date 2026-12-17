# BAR-CC: the five certified computations that complete Lemma L (uniform pull floor at height 17, every E/Q)

## In plain words
LEMMA-L-v2 proves the pull floor for every elliptic curve on paper, except for five finite computations with explicit
integrands (CC-1..CC-5). This bar seals their exact spec and pass thresholds BEFORE any code is written. A HOLD means
those five computations are certified in ball arithmetic. Lemma L also needs a hostile read of v2 to count as proved;
then the uniform number c < 0.482 follows for every E/Q (either root number).

## Spec (sealed, binding)
CC-SPEC-sealed.md (byte copy of proof/CC-SPEC.md round 4). Every integrand, cover, cell count (block S + 384 cells),
tolerance and FAIL rule is as written there. No regrid, no threshold change after results (CC-SPEC §8).

## Predictions (scored by verdict_cc.py)
- **CC4** all eight constant checks PASS (incl. x^2 |psi''(x)| <= 1.5 on 3040 cells of [5/2, 50]).
- **CC1** UP(e_G) <= 0.004.   **CC2** UP(e_D) <= 0.004 and UP(S0max) <= 0.006.
- **CC3** g_A >= 0.69 on every cell, the 1.5 constant on every cell, UP(e_R) <= 1e-20.
- **CC5** UP(e_L) <= 0.01; with e_L := 0.01 exactly, LO(G0) > 0 and UP(c) < 0.482.
- instrument_ok: no returned radius > 1e-20 where CC-SPEC §0 requires it, after at most one 512-bit retry.
- OVERALL HOLDS iff every item holds. Descriptive: c at the measured e_L, the worst cell, timings.
- Built-in failure case: CC-SPEC's thresholds are tight against referee3 floats (e_G about 0.0035 vs 0.004), so this
  bar can fail; a planted control (drop the omega cap, or set B := 0.5 B) must make CC1 or CC3 fail in the controls run.

## Seal fields
formula_ref: CC-SPEC-sealed.md:19-97, ../proof/LEMMA-L-v2.md:1-156
calibrated_on: none - thresholds come from the proof text's budget (e_L <= 0.01) and referee3 floats, not from a sealed run
depends_on: none - analytic computation; BAR-UNIF0 1b17997b2b is an independent truth control at N = 11, not a dependency
null_not_symmetry: the planted control removes a term from an error bound (makes the bound smaller, so a correct instrument must still show CC1/CC3 with a changed value and the cross-check vs referee3 floats must break); not a sign flip
target_form: UP(e_G) <= 0.004, UP(e_D) <= 0.004, UP(S0max) <= 0.006, UP(e_R) <= 1e-20, UP(e_L) <= 0.01, UP(c) < 0.482 (upper endpoints of arb balls)
parameters: eta0 = 17 fixed - the design height (DESIGN-UNIFORM-v2); tau over (0, 1/2] by block S + 384 cells; Q >= Q11 (all conductors via suprema)
instruments: cc_run.py (to be pinned before the first result)
tolerances: 256-bit, radius <= 1e-20 vs smallest margin ~5e-4 (e_G): 1e16 headroom
ceiling: c -> 1/2 as e_L grows; at e_L = 0 the route gives c about 0.4815 at N = 11
toy_model: CC-4's psi(19/2), log Q11, zeta'(9)/zeta(9) reproduce known values (psi(19/2) = 2.1977379..., referee3)
