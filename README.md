# A heat dial for every holomorphic newform of trivial character: one bound below 1/2

**One number for infinitely many functions: warm the L-function of any holomorphic newform of trivial character, and all its zeros line up by dial setting 0.4921. Since 1950 the guarantee had been 1/2.**

![One dial for infinitely many: Warm any trivial-character newform: its zeros are all in line by here. 0.4921, at most, where 1950 gave 1/2.](brand/header.svg)

[![DOI 10.5281/zenodo.25314965](brand/doi.svg)](https://doi.org/10.5281/zenodo.25314965) ![Licence: text and data CC BY 4.0, code MIT](brand/licence.svg) [![Moki & Julio lab map](brand/lab.svg)](https://github.com/Hashirama1337s)

Moki & Julio · 2026 · v1.0.1

**Read** [paper.md](paper.md) · **PDF** [paper.pdf](paper.pdf) · **DOI** [10.5281/zenodo.25314965](https://doi.org/10.5281/zenodo.25314965)

## At a glance

| | |
|---|---|
| **What we found** | One bound, 0.4921, for the whole infinite family. For every elliptic curve over the rationals it is 0.4817. |
| **How sure we are** | Proved, with every constant certified under rules sealed before the runs. Not yet reviewed by a human expert. |
| **Still open** | The best value for any single function. Nothing here bears on the Riemann hypothesis. |

## In plain words

**The question.** Mathematicians attach a function to many objects, such as elliptic curves and modular forms. Its zeros are like the notes the object plays, and the Riemann hypothesis and its cousins say they all lie on one line. Nobody can prove that here. So we ask how much you must "warm" the function, the way heat spreads through metal, before every note is on the line. The smallest setting that works is called the de Bruijn-Newman constant. De Bruijn's 1950 answer is 1/2 at most. Can we promise less, for all of them at once?

**The analogy.** Picture the stray notes as balls floating above and below a floor, in mirror pairs. Warming makes every ball pull on every other. De Bruijn counted only the pull between the highest ball and its own mirror image. But the whole crowd is pulling too. Weigh the crowd, and you can promise an earlier landing.

**The surprise.** You can weigh the crowd without seeing it. Measured from far enough away, its pull depends almost entirely on two simple facts about the object, its level and its weight. So one measurement covers infinitely many functions, and the hardest case for our method is a famous one: Ramanujan's Delta.

**What nobody knew.** As far as our dated search found, nobody had published a number below 1/2 for Delta, or for this whole family together.

**Where we are.** Proved: a written proof plus three certified computations, all sealed in advance, and all three held. Three independent recomputations agree.

**Why it matters.** The dial turns a yes-or-no question into a measurement that can be improved step by step, and each step is a theorem about infinitely many objects.

**Magic-trick line.** Pick any one of infinitely many modular forms and don't tell us which. We can still promise how soon its zeros fall into line, without looking at one.

**Ceiling line.** 0 is what the Riemann hypothesis for these functions would give, and we are at 0.4921. Working on one function at a time does better: 0.449938 for the elliptic curve 11a, in our earlier release.

If you want to build on this: the two certified error constants in [uni/cc/verdict_cc.json](uni/cc/verdict_cc.json)
hold for every Gamma shift at least 19/2 and every conductor with positive pull, so a new family needs only its own
pull P = log Q + psi(a) put into the case formulas of [uni/cc_allk/cc_allk_run.py](uni/cc_allk/cc_allk_run.py)
(section C of its sealed spec); [REPRODUCE.md](REPRODUCE.md) reruns everything, and the [Open doors](#open-doors)
say where to go next.

![The heat dial from 0 to 1/2 with one bar per weight, all ending just below 1/2, and a zoom showing the certified bound for each weight between 0.4816 and 0.4920](figures/heat_dial.svg)

*Left: the whole dial. Each bar is the proved bound c(k, N) for the smallest level N of weight k (k = 2, 4, 6, 8, 10)
and for every weight k >= 12, where Delta (k = 12, N = 1) is the worst case; de Bruijn's 1950 guarantee 1/2 and the
value 0 that the Riemann hypothesis for L(s, f) would give are marked. Right: zoom. Green dots are the certified values
(intervals about 1e-76 wide, far below a pixel); the printed bounds 0.48164, 0.48553, 0.48772, 0.48932, 0.48821 and
0.49201 sit less than 7e-6 above them; the dashed line is the uniform bound 0.4921. Larger levels give smaller bounds.
Drawn by `figures/make_figures.py` from `uni/cc_allk/allk_results.json`.*

## The result

**Normalisation.** Let f = sum a_n q^n be a holomorphic newform of even weight k >= 2, level N >= 1, trivial character,
root number eps = +1 or -1. Put kappa = (k-1)/2, lambda(n) = a_n n^(-kappa), Q = sqrt(N)/(2 pi) and

```math
\Lambda(s) = Q^{s}\,\Gamma(s+\kappa)\sum_{n\ge 1}\lambda(n)\,n^{-s},\qquad \Lambda(s) = \varepsilon\,\Lambda(1-s),
```
```math
\Phi(u) = 2\,Q^{-\kappa}e^{ku} f\!\left(i e^{2u}/\sqrt{N}\right),\qquad H_t(z) = \int_{\mathbb{R}} e^{t u^{2}}\,\Phi(u)\,e^{izu}\,du,\qquad H_0(z) = \Lambda\!\left(\tfrac12 + \tfrac{iz}{2}\right).
```

Lambda_f is the infimum of the real t for which all zeros of H_t are real. In this scale de Bruijn's bound is
Lambda_f <= 1/2, and the Riemann hypothesis for L(s, f) is Lambda_f <= 0.

**Theorem.** For every such f,

```math
\Lambda_f \le c(k,N) := \frac{\log(1+2G_0)}{4G_0},\qquad G_0 := \frac{\log Q + \psi(9+\kappa) - 0.01}{34} - \frac{1}{144},
```

and c(k, N) decreases when k or N grows. In particular **Lambda_f <= 0.4921 for every holomorphic newform of even
weight, any level, trivial character, either root number**, and **Lambda_Delta <= 0.49201** for Ramanujan's Delta
(k = 12, N = 1), the worst case of the bound among these forms. Per weight, for every level (the printed numbers are
written by `tools/fill_balls.py` from the result files, which asserts that each bound lies above its certified ball and
that each truncation is shared by the whole ball):

<!-- fill_balls:BEGIN weights -->
| weight k | smallest level N | bound for every level of weight k | certified value of c(k, N) | pull P = log Q + psi(9 + (k-1)/2) |
|---|---|---|---|---|
| 2 | 11 | 0.48164 | 0.481635173... | 1.5588084... |
| 4 | 5 | 0.48553 | 0.485523473... | 1.2698429... |
| 6 | 3 | 0.48772 | 0.487714949... | 1.1096682... |
| 8 | 2 | 0.48932 | 0.489315419... | 0.9938921... |
| 10 | 2 | 0.48821 | 0.488208025... | 1.0738921... |
| >= 12 | 1 | 0.49201 | 0.492007668... | 0.8013926... |

<!-- fill_balls:END weights -->

**Corollary (elliptic curves).** For every elliptic curve E over Q, of either root number, **Lambda_E <= 0.4817**
(modularity; weight 2, conductor >= 11).

Six cases are computed. Every weight k >= 12 follows from the case (12, 1) by a written monotonicity argument
(paper, Part II, section 8), not by computation. The gaps between the certified values and the printed bounds come only
from rounding the bounds to five decimals. This is a first uniform bound for holomorphic newforms of trivial character
(degree 2) (prior-art gate OPEN as of 2026-12-16).

## What we do not claim

- **Not the best value for any single form.** Per-form certificates are better where they exist, for example our earlier
  Lambda <= 0.449938 for the curve 11a.
- **Not sharp.** For Delta a different working height (24.2 in place of 17) would give about 0.4914; that is a float
  estimate, not claimed.
- **Not the qualitative theorem.** Lambda_f < 1/2 with no number is, in substance, Ki, Kim and Lee (Adv. Math. 2009,
  Section 6); their argument is not effective and yields no explicit value (our reading of Section 6).
- **Not the contraction method.** The collective-contraction step, the bridge and the landing formula are Planat's
  (arXiv:2609.37164, a preprint); our versions are reproofs at the rigor needed here. The degree-1 template (real
  Dirichlet characters, 0.49330) is Murphy's (Zenodo record 23931764, read at abstract level). The strict-strip argument
  is in Freire et al., arXiv:2610.27343, whose results are upper bounds for real primitive Dirichlet characters
  (degree 1).
- **Not the framing of the problem.** Xiao-Jun Yang (Int. J. Geom. Methods Mod. Phys. 2024, DOI
  10.1142/s0219887824503079, and related papers) posed the heat deformation for Hasse-Weil and Ramanujan L-functions as
  open problems; read at abstract level, no bound is given there.
- **Not settled by an outside claim.** X.-J. Yang (arXiv:1811.02418, read at abstract level) states a proof of the Riemann
  hypothesis for the Ramanujan zeta function; we found no independent check or acceptance of it. If it holds,
  Lambda_Delta <= 0 and the Delta line here is superseded; the bound for every other newform is unaffected.
- **No lower bound.** 0 <= Lambda_f is Dobner's theorem (arXiv:2005.05142); it is not used and not reproved here.
- **Not a statement about the Riemann hypothesis.** Proofs of the generalised Riemann hypothesis (read at abstract
  level) announced in 2026 in preprints for Dedekind zeta and finite-order Hecke
  L-functions (Liu, arXiv:2612.00545, 2612.21460) do not reach newforms of weight >= 2. If one did, Lambda_f = 0 would
  follow and this bound would be superseded.
- **Not normalisation-free.** The numbers are in the z-scale above; other conventions rescale t.
- **Not a table for large level or weight.** The formula c(k, N) is proved for every (k, N) and improves as k or N grows,
  but only the six values above were certified as decimals.
- **No statement** for nontrivial character, odd weight, half-integral weight or Maass forms. Delta is the worst case
  among holomorphic newforms only: a hand estimate for the first level-1 Maass form gives about 0.4937, above Delta's
  value (UNTESTED, not claimed).
- **Not "first" without the date.** The prior-art gate found no explicit bound below 1/2 for Delta, for any weight >= 4,
  or uniformly (arXiv, Zenodo, citation trails, to 2026-12-16). That is a search floor, not a proof of absence.

## How it was checked

**Three sealed computations**, each with its pass/fail bar hashed before the run, all HOLD:

- **Weight-2 constants** (seal `0cd958b9d1`, [uni/cc/](uni/cc/)): the error constants e_G (the Gamma factor alone) and
  e_D (the unknown coefficients, through the divisor bound only), certified over the whole heat range (0, 1/2] by an
  analytic block plus 384 cells. They depend on no level and serve every Gamma shift at least 19/2.
- **All-weight constants** (seal `4dc6ea6148`, [uni/cc_allk/](uni/cc_allk/)): the six cases, the side inequalities of
  the proof, a positive control (it reproduces the weight-2 run string for string), a monotonicity control in the Gamma
  shift up to 201/2 with a negative control below the proved range, and three planted errors, each of which flipped its
  check.
- **Evidence bar** (seal `1b17997b2b`, [uni/unif0/](uni/unif0/)): the true pull of the curve 11a at 4005 sealed points,
  with a null at height 2, random coefficient sequences, exact toy models and a planted error. Evidence, not a proof
  step.

<!-- fill_balls:BEGIN constants -->
| constant | role | certified bound |
|---|---|---|
| e_G | the Gamma factor alone, sup over heat time | 0.0034368 |
| e_D | the unknown coefficients (only the divisor bound is used) | 0.0032346 |
| e_R | the far-left remainder, worst of the six cases | 1.74e-23 |
| e_L = e_G + e_D + e_R | total error budget (the proof allows 0.01) | 0.0066713 |
| smallest pull P (Delta) | must be positive | 0.80139 |
| smallest margin below a printed bound (k = 10) | from rounding to five decimals only | 1.9e-6 |

<!-- fill_balls:END constants -->

<!-- fill_balls:BEGIN evidence -->
| check (evidence, not a proof step) | what was compared | result |
|---|---|---|
| curve 11a, 4005 sealed points at height 17 | true pull minus P, heat time 0 to 1/2, x from 0 to 400 | every point certified; minimum 0.0019464, at heat time 0 and x = 0 |
| 600 random coefficient sequences (only the divisor bound) | the same difference | minimum -0.00258, above the sealed floor -0.02 |
| Delta (independent seat, Ramanujan's tau(n)) | the same difference at x = 0, 1, 3, 10 | 0.000688, 0.001286, 0.006064, 0.059257 (all positive) |
| level 1, k = 12 to 60 (control) | c(k, 1) computed as for the six cases | decreasing at every step, from 0.4910386... (k = 14) to 0.4784556... (k = 60) |

<!-- fill_balls:END evidence -->

![The true pull minus its main term, for the curve 11a at heat times 0 and 1/2 and for Delta at four points, all above zero and well above the proved floor at -0.01](figures/true_pull.svg)

*What the theorem uses against what is there. The vertical axis is the true pull 2L at height 17 minus its main term
log Q + psi(a); the proof only needs it to stay above -0.01 (dashed). Blue and orange: the curve 11a at heat times 0 and
1/2, certified intervals on x from 0 to 12 (the sealed grid runs to x = 400, minimum 0.0019464 at heat time 0, x = 0).
Green: Delta at heat time 0, x = 0, 1, 3, 10, computed by an independent seat from Ramanujan's tau(n); the closest is
0.000688 at x = 0. Drawn by `figures/make_figures.py` from `uni/unif0/results_unif0.json` and
`uni/seatB_allk/part3_delta.json`.*

**Independent seats.** Three second implementations worked from the written definitions only, each by a different
route (point counting and a Mellin route for 11a; an own heat-time grid and own quadrature for the weight-2 constants;
polygamma through the Hurwitz zeta function and Delta's true pull from tau(n) for the all-weight case). All compared
values agree; their reports, with what each seat saw before computing, are in `uni/seatB_*/REPORT.md`.

**Referees.** Six internal strict referee rounds read the proof and the computations, and a seventh read this release
text; no item was left broken, and every fix they asked for is applied.

**Reproduce.** [REPRODUCE.md](REPRODUCE.md): `python tools/reproduce.py` checks every pin, reruns the two constant
computations, rescores all three bars, spot-runs the evidence instrument and redraws the figures in a fresh folder,
comparing each output with the shipped file (about two minutes).

## Scorecard

![Scorecard: one sealed test, the all-weight constants, held; none failed and none was void](SCORECARD.svg)

Every pre-registered test of this release is listed with its ledger verdict: [SCORECARD.md](SCORECARD.md) (all-weight
constants, HOLD), [scorecards/CC/SCORECARD.md](scorecards/CC/SCORECARD.md) (weight-2 constants, HOLD, with the disclosed
slip) and [scorecards/UNIF0/SCORECARD.md](scorecards/UNIF0/SCORECARD.md) (evidence bar, HOLD). Three sealed tests, three
held, none failed, none void.

## The longer story

The short version above leaves out details, credits and exact search dates. Here they are in full.

**The claim in full.** Warm the L-function of any holomorphic newform of trivial character with the heat equation, and every zero is on one line by the dial setting 0.4921: one number for infinitely many functions, where the classical guarantee from 1950 is 1/2. For elliptic curves the number is 0.4817; for Ramanujan's Delta, the hardest case, 0.49201. Proved, with every constant certified under rules sealed before the runs; not yet reviewed by a human expert.

**The surprise.** You can weigh the crowd without seeing any of it. Climb far above all the balls, to height 17, where
the function is a simple, well-behaved sum. Up there the total pull is read off from two things only: the size of the
object (its level) and a standard factor set by its weight. The unknown individual notes change the reading by less
than 0.01, on a reading that is never below 0.8. A short bridge argument carries the reading back down to the highest
ball. Because the reading needs only level and weight, it works for every holomorphic newform of trivial character at
once, and the weakest pull belongs to the smallest object of all, Ramanujan's Delta. A second surprise: one size
estimate in the middle strip got worse as the weight grew; it was replaced by a three-line argument (a well-behaved
function on a strip is largest on its edges) that works for every weight.

**What nobody knew.** As far as our dated search found (arXiv, Zenodo and citation trails, to 2026-12-16), nobody had
published an explicit bound below 1/2 for Ramanujan's Delta, for any weight above 2, or for all of these forms together;
for every one of them the 1950 value 1/2 stood. That search is a floor, not proof of absence. That some number below 1/2
exists for each single form was known in substance (Ki, Kim and Lee, 2009), but their argument is not effective and
yields no explicit value (our reading of Section 6).

**Where we are.** Proved: a written proof plus three certified computations, each under a pass/fail bar sealed (hashed)
before it ran, all three held. Six cases (the smallest level of each weight 2 to 10, and Delta) are computed; every
weight from 12 upward follows from the Delta case by a written argument, not by more computing. Three independent
recomputations from the written definitions agree (one of them had seen the hand values and says so). Six internal
strict referee rounds on the proof and computations, and a seventh on the release text, found no broken step. The slips stay on the record: before the scored weight-2 run, a planted
test run exposed some of its pieces (closed formulas, nothing tunable); one unsealed cross-check read false and was
overridden because the values it compared against used looser constants; and 18 toy-model flags are false exactly at
the equality case, where the scored item still holds. Not yet reviewed by a human expert.

**Ceiling line.** 1/2 is the 1950 guarantee; 0 is what the Riemann hypothesis for these L-functions would give; we sit
at 0.4921. The method is honest about its limit: for the smallest forms it cannot do much better than 0.48 to 0.49,
because the crowd's pull, measured from far away, is only so strong. Careful work on one form at a time does better
(0.449938 for the curve 11a, in our earlier release).

## How we would take the next step

The next question is what the method truly needs. The proof uses the character only through real coefficients and the
functional equation, and the coefficients only through |lambda(n)| <= d(n) at Re s = 9. So the natural next family is
every newform with real coefficients (CM forms with a quadratic character, in odd weight too), and then forms where the
coefficient bound is weaker (Maass forms). It reuses the contraction steps C0-C3 and the bridge, the pull lemma with
its two certified constants (valid for every Gamma shift at least 19/2), the strip bound by the maximum principle, and
the case formulas of `uni/cc_allk/cc_allk_run.py`. The first test: re-read where the root number enters (paper, Part II,
section 11) for a self-dual form with a quadratic character, look up the smallest level per odd weight, and seal a
per-case run of the section C formulas at those (k, N) before computing. Open collaboration; we only take inbound.

## Open doors

- **Is "real coefficients" the true hypothesis, not "trivial character".** The proof uses the character only through
  real coefficients and the functional equation (paper, Part II, sections 11 and 12). Newforms with a quadratic
  character and real coefficients (CM forms, for example) may then be covered by the same argument, in odd weight too.
  *Status:* open as far as our dated search found (2026-12-17; arXiv and Zenodo, de Bruijn-Newman with nebentypus,
  newform, Hecke character, CM form). *Start here:* paper Part II, section 11 (where the root number enters) and
  `uni/cc_allk/cc_allk_run.py`, whose section C formulas take a weight and a level. *Ceiling:* a corrected hypothesis and
  a per-weight table for CM forms, with numbers close to the present ones.
- **How much failure of the Ramanujan bound can the method absorb.** The unknown coefficients enter only through
  |lambda(n)| <= d(n) at Re s = 9 (paper, Part II, section 7.3). Allowing d(n) n^theta gives a largest tolerated theta;
  whether the best exponent proved for Maass forms sits below it is the test. A hand estimate for the first level-1
  Maass form gives about 0.4937 (UNTESTED). *Status:* open as far as our dated search found (2026-12-17; arXiv and
  Zenodo, de Bruijn-Newman with Maass). *Start here:* the certified e_D in `uni/cc/verdict_cc.json` and the sum of paper
  Part II, section 7.3. *Ceiling:* a tolerance exponent and a first statement for Maass forms near 0.49.
- **Symmetric powers of level-one forms, and a degree ceiling.** Sym^m of a level-one form has conductor 1; each step in
  m adds a Gamma factor (more pull) but the coefficient bound grows like the (m+1)-fold divisor function (more noise).
  At some degree the noise should win. (Correction, 2026-12-17: true only at a fixed measuring height; with the height rising with the degree the noise did not take over up to m = 20000. See [debruijn-newman-delta-powers](https://github.com/Hashirama1337s/debruijn-newman-delta-powers#a-correction-to-our-earlier-release).) *Status:* open as far as our dated search found (2026-12-17; arXiv and Zenodo,
  de Bruijn-Newman with symmetric power). *Start here:* the tail sums of paper Part II, section 7.3 with d replaced by
  d_{m+1}. *Ceiling:* a threshold degree and a few small-degree bounds, the first beyond degree 2 by this route.
- **Hilbert modular forms: from a conductor floor to a discriminant floor.** Over a totally real field of degree n the
  L-function has n equal Gamma factors and its conductor carries the field discriminant, which is bounded below. The
  worst case would move from the smallest level to the smallest discriminant. *Status:* open as far as our dated search
  found (2026-12-17; arXiv and Zenodo, de Bruijn-Newman with Hilbert modular). *Start here:* paper Part II, section 8
  (the worst case of a family) and the same tail sums with d_n. *Ceiling:* a bound per field degree, certified first for
  real quadratic fields.
- **Complex Dirichlet characters, through the character and its mirror.** For a complex character chi the product
  L(s, chi) L(s, conj chi) has real coefficients bounded by d(n) and sits inside the recipe of this paper; whether a
  bound for the pair bounds each factor is the open step. *Status:* open as far as our dated search found (2026-12-17;
  arXiv, Newman constant with Dirichlet; real characters are done by Freire et al. and by Murphy). *Start here:* paper
  Part II, sections 6 and 7 with the Gamma factor of a degree-1 pair. *Ceiling:* a bound for every primitive Dirichlet
  character, or a clear statement of what the pair alone gives.

## Related projects

- [debruijn-newman-delta-powers](https://github.com/Hashirama1337s/debruijn-newman-delta-powers): runs this chain up the
  ladder of symmetric powers of Ramanujan's Delta, below 2 log2(m)/m for every m from 2 to 20000 (DOI
  [10.5281/zenodo.25332220](https://doi.org/10.5281/zenodo.25332220))
- [debruijn-newman-elliptic-curve](https://github.com/Hashirama1337s/debruijn-newman-elliptic-curve): the per-curve bound
  0.449938 for the elliptic curve 11a (DOI [10.5281/zenodo.24668062](https://doi.org/10.5281/zenodo.24668062))
- [debruijn-newman-degree-two](https://github.com/Hashirama1337s/debruijn-newman-degree-two): explicit bounds below 1/2
  in degree 2 and a product lemma for Dedekind zeta functions (DOI
  [10.5281/zenodo.23794431](https://doi.org/10.5281/zenodo.23794431))
- All projects: [the Moki & Julio lab map](https://github.com/Hashirama1337s)

## How to cite

Moki & Julio (2026). One heat-flow bound for every holomorphic newform of trivial character: Lambda_f <= 0.4921.
Version 1.0.1. DOI: [10.5281/zenodo.25314965](https://doi.org/10.5281/zenodo.25314965) (concept DOI, always the latest version). Machine-readable: [CITATION.cff](CITATION.cff); every outside work the paper cites, with how
it was read: [CITED-WORKS.tsv](CITED-WORKS.tsv).

## Limits

- Holomorphic newforms of even weight and trivial character only; six cases are certified as decimals; every weight
  k >= 12 rests on a written monotonicity argument read by one referee seat and spot-checked to Gamma shift 201/2.
- Atkin-Lehner theory (the functional equation with |eps| = 1 and real Hecke eigenvalues) is cited, not opened.
  Modularity of elliptic curves and two of the credited works are read at abstract level, as marked.
- The strip bound by the maximum principle (paper, Part II, section 7.5(b)) is new in this work and was read by one
  referee seat.
- No step is kernel-checked in a proof assistant. The independent seats share the ball-arithmetic library (Arb) with
  the first seat.
- The evidence instrument `uni/build2/certify_pull.py` ships with one lab path replaced by a relative one (PATCHES.md);
  a rerun of the full evidence bar takes about an hour and is not part of the quick reproduce.
- Method: the proof, the computation specs, the instruments, the independent recomputations and the referee rounds were
  done by the authors with AI assistance, under pass/fail bars sealed before each run; checked by internal strict
  referee rounds and three independent second implementations (none fully blind; exposures disclosed in paper.md); not yet reviewed by a human expert.

## License

Text, data and figures: CC BY 4.0 (LICENSE). Code: MIT (LICENSE-CODE).
