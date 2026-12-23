# One heat-flow bound for every holomorphic newform of trivial character

Moki & Julio · 2026 · v1.0 (text dated 2026-12-17)

## Abstract

For every holomorphic newform f of even weight k >= 2, any level N and trivial character, of either root number, we prove
that the de Bruijn-Newman constant of L(s, f) satisfies Lambda_f <= c(k, N) = log(1 + 2 G0)/(4 G0) with
G0 = (log Q + psi(9 + (k-1)/2) - 0.01)/34 - 1/144 and Q = sqrt(N)/(2 pi), in the scale where de Bruijn's 1950 bound is
1/2 and the Riemann hypothesis for L(s, f) is Lambda_f <= 0. The bound decreases in k and in N. Hence Lambda_f <= 0.4921
for all such f, Lambda_Delta <= 0.49201 for Ramanujan's Delta (the worst case of the bound), per-weight bounds 0.48164,
0.48553, 0.48772, 0.48932, 0.48821 for k = 2, 4, 6, 8, 10, and Lambda_E <= 0.4817 for every elliptic curve over Q. The
proof follows the highest off-axis zero under the heat flow (a collective-contraction inequality with a bridge to an
off-zero logarithmic derivative) and bounds that logarithmic derivative from below at height 17, where only the Gamma
factor, the conductor and Deligne's bound enter. Three error constants are certified once by ball arithmetic at weight 2
and serve every weight by monotonicity in the Gamma shift; six cases are certified, and every weight k >= 12 follows
from the case of Delta by a written argument. Every computation ran under a pass/fail bar sealed before the run; three
independent recomputations agree. As far as our dated search found (2026-12-16), this is a first uniform bound for
holomorphic newforms of trivial character (degree 2). Not yet reviewed by a human expert.

## In plain words

Warm an L-function with the heat equation and its zeros that are off the line fall onto it. A 1950 theorem of de Bruijn says they have
all landed by heat setting 1/2. If the Riemann hypothesis holds for the L-function, they were on the line from the start, at heat setting 0.
We prove one number below 1/2 that works for the L-function of every holomorphic newform with trivial character at once: 0.4921. For elliptic curves it is 0.4817.

How to read this paper. Part I states the theorem, its inputs, what it does not claim, and the credits. Part II is the
proof, meant to be read alone. Part III lists the computations, the files and hashes that check them, and the known
weak points. "Certified" always means ball arithmetic under a pass/fail bar sealed (hashed) before the run; the seal ids
are 0cd958b9d1 (weight-2 constants), 4dc6ea6148 (all-weight constants) and 1b17997b2b (an evidence bar for the curve
11a, not a proof step). The files named are in this repository.


## Part I. The statement

### I.1 Statement

**Normalisation.** Let f = sum a_n q^n be a holomorphic newform of even weight k >= 2, level N >= 1, trivial character, with root number eps = +1 or -1.
Put kappa = (k-1)/2, lambda(n) = a_n n^{-kappa}, Q = sqrt(N)/(2 pi), and
  Lambda(s) = Q^s Gamma(s + kappa) sum_{n>=1} lambda(n) n^{-s},  so that Lambda(s) = eps Lambda(1 - s);
  Phi(u) = 2 Q^{-kappa} e^{ku} f(i e^{2u}/sqrt N);  H_t(z) = int_R e^{t u^2} Phi(u) e^{izu} du,  so that H_0(z) = Lambda(1/2 + iz/2).
Lambda_f is the infimum of the real t for which all zeros of H_t are real. (In this scale de Bruijn's bound is Lambda_f <= 1/2, and the Riemann
hypothesis for L(s, f) is Lambda_f <= 0.)

**Theorem.** For every such f,
  Lambda_f <= c(k, N) := log(1 + 2 G0)/(4 G0),   G0 := (log Q + psi(9 + kappa) - 0.01)/34 - 1/144,
and c(k, N) decreases when k or N grows. In particular:

1. **Lambda_f <= 0.4921 for every newform of even weight k >= 2, any level, trivial character, either root number.**
2. **Lambda_Delta <= 0.49201** for the Ramanujan Delta function (k = 12, N = 1), which is the worst case of the bound among holomorphic newforms of trivial character.
3. Per weight, for every level:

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

**Corollary (elliptic curves).** For every elliptic curve E over Q, of either root number, **Lambda_E <= 0.4817** (modularity; weight 2, conductor >= 11).

Reach of the computation: six cases (k, N_min) are computed. Every weight k >= 12 follows from the case (12, 1) by a written monotonicity argument
(Part II, section 8), not by computation. The margins between the certified values and the printed bounds (smallest 1.9e-6, at k = 10)
come only from rounding the bounds to five decimals; the certified radii are about 1e-76.

This is a first uniform bound for holomorphic newforms of trivial character (degree 2) (prior-art gate OPEN as of 2026-12-16).

### I.2 Inputs

| input | used for | status |
|---|---|---|
| Deligne's bound \|lambda(n)\| <= d(n) (Weil I, Thm 8.2); Hasse's bound suffices for elliptic curves (Hasse: cited, not opened; Deligne's bound already covers weight 2) | every Dirichlet-series estimate | CITED; statement OPENED by a referee seat |
| de Bruijn 1950, Thm 13, in the form of Dobner, arXiv:2005.05142, Thm 3 | zeros of H_t in (Im z)^2 <= 1 - 2t | OPENED |
| Atkin-Lehner theory: functional equation with \|eps\| = 1; real Hecke eigenvalues for trivial character | symmetries of H_t | CITED, NOT OPENED. Only \|eps\| = 1 and real coefficients are used |
| Smallest levels 11, 5, 3, 2, 2 for k = 2, 4, 6, 8, 10 | the per-weight table | OPENED (LMFDB newform data, 2026-12-17); confirmed independently by the dimension formula (referee seat). k >= 12 uses no level input |
| Trivial character forces even weight | scope | standard (-I lies in Gamma_0(N)) |
| Modularity: Breuil, Conrad, Diamond, Taylor, J. Amer. Math. Soc. 14 (2001) 843-939 | the corollary only | OPENED at abstract level: "We complete the proof that every elliptic curve over the rational numbers is modular." |
| Smallest conductor of an elliptic curve over Q is 11 | the corollary only | OPENED (LMFDB, 2026-12-16) |
| Gamma and digamma: series for psi, psi', psi''; reflection-type formula for \|Gamma(m + iT)\|, integer m | Lemma L | proved from the series in the text, or certified |

### I.3 What is not claimed

- **Not the best value for any single form.** Per-form certificates are better where they exist, for example our earlier Lambda <= 0.449938 for the curve 11a.
- **Not sharp.** For Delta a different working height (17 replaced by 24.2) would give about 0.4914; that is a float estimate, not claimed, and would need new certified constants.
- **Not the qualitative theorem.** Lambda_f < 1/2 with no number is, in substance, Ki, Kim and Lee (Adv. Math. 2009, Section 6); their argument is not effective and yields no explicit value (our reading of Section 6).
- **Not the contraction method.** The collective-contraction step, the bridge and the landing formula are Planat's (arXiv:2609.37164, a preprint); our versions are reproofs at the rigor needed here. The degree-1
  template (real Dirichlet characters, 0.49330) is Murphy's (Zenodo record 23931764, read at abstract level). The strict-strip argument is in Freire et al., arXiv:2610.27343, whose results are upper bounds for real primitive Dirichlet characters (degree 1).
- **Not the framing of the problem.** Xiao-Jun Yang (Int. J. Geom. Methods Mod. Phys. 2024, DOI 10.1142/s0219887824503079, and related papers) posed the heat deformation for Hasse-Weil and Ramanujan L-functions as open problems; read at abstract level, no bound is given there.
- **Not settled by an outside claim.** X.-J. Yang (arXiv:1811.02418, read at abstract level) states a proof of the Riemann hypothesis for the Ramanujan zeta function; we found no independent check or acceptance of it. If it holds, Lambda_Delta <= 0 and the Delta line here is superseded; the bound for every other newform is unaffected.
- **No lower bound.** 0 <= Lambda_f is Dobner's theorem (arXiv:2005.05142); it is not used and not reproved here.
- **Not a statement about the Riemann hypothesis.** Proofs of the generalised Riemann hypothesis (read at abstract level) announced in 2026 in preprints for Dedekind zeta and finite-order Hecke L-functions (Liu, arXiv:2612.00545, 2612.21460)
  do not reach newforms of weight >= 2. If one did, Lambda_f = 0 would follow and this bound would be superseded.
- **Not normalisation-free.** The numbers are in the z-scale of the Statement; other conventions rescale t.
- **Not a table for large level or weight.** The formula c(k, N) is proved for every (k, N), and it improves as k or N grows, but only the six values above were certified as decimals.
- **No statement** for nontrivial character, odd weight, half-integral weight or Maass forms. Delta is the worst case among holomorphic newforms only: a hand estimate for the first level-1 Maass form gives about 0.4937, above Delta's value (UNTESTED, not claimed).
- **Not the natural hypothesis, perhaps.** The proof uses real coefficients (a self-dual L-function); whether "trivial character" can be replaced by "real coefficients" is an untested reading and is not claimed.
- **Not "first" without the date.** The prior-art gate found no explicit bound below 1/2 for Delta, for any weight >= 4, or uniformly (arXiv, Zenodo, citation trails, to 2026-12-16). That is a search floor, not a proof of absence.
- **Refereeing.** The proof was read by internal strict referee seats only (six reports, no item left broken). It has not been externally refereed.

### I.4 Credits

N. G. de Bruijn (1950): the strip theorem and the bound 1/2. C. M. Newman: the constant. H. Ki, Y.-O. Kim, J. Lee: Lambda < 1/2 for zeta and the remark that extends it.
A. Dobner: the heat flow for the Selberg class and the lower bound. M. Planat: collective contraction of zeros. P. W. Murphy: the degree-1 uniform bound that served as template.
Freire et al.: upper bounds in degree 1 (real primitive Dirichlet characters) and the boundary argument. D. H. J. Polymath: zero dynamics and the Hermite splitting. P. Deligne, H. Hasse: coefficient bounds. A. O. L. Atkin, J. Lehner: newform theory.
Breuil, Conrad, Diamond, Taylor (after Wiles and Taylor-Wiles): modularity. X.-J. Yang: framing of the heat problem for modular L-functions. The LMFDB: newform data.

## Part II. The proof

Section numbers 0 to 12 below are the proof's own; "section 7.5(b)" anywhere in this paper means Part II, section 7.5(b).

### 0. In plain words

The zeros of the heated function H_t move like particles that attract each other toward the real axis. De Bruijn's argument watches the
highest zero and uses only the pull of its mirror image; that gives landing by t = 1/2. Every other zero pulls the same way. We measure
the total pull from a point far above all zeros (height 17), where the L-function is a convergent series and the answer is, up to an
error below 0.01, "logarithm of the conductor factor plus the logarithmic derivative of the Gamma factor". That quantity is positive
for every holomorphic modular form of trivial character, smallest among these for Ramanujan's Delta, and it shortens the landing time to 0.4921.

### 1. Setting and statement

f = sum a_n q^n: a holomorphic newform of even weight k >= 2, level N >= 1, trivial character. kappa := (k-1)/2, lambda(n) := a_n n^{-kappa}, Q := sqrt N/(2 pi),
L(s) := sum lambda(n) n^{-s}, Lambda(s) := Q^s Gamma(s + kappa) L(s). Phi(u) := 2 Q^{-kappa} e^{ku} f(i e^{2u}/sqrt N), H_t(z) := int_R e^{t u^2} Phi(u) e^{izu} du.
Lambda_f := inf{t : all zeros of H_t are real}. d(n) is the number of divisors of n; psi = Gamma'/Gamma; Z := zeta(3/2)^2.

**Theorem.** Lambda_f <= c(k, N) := log(1 + 2 G0)/(4 G0), G0 := (log Q + psi(9 + kappa) - 0.01)/34 - 1/144 > 0. In particular Lambda_f <= 0.4921 for all f,
with the per-weight values of section 9.

### 2. Inputs

- **(I1) Coefficients.** |lambda(n)| <= d(n) (Deligne; Hasse for elliptic curves). The lambda(n) are real (Hecke operators are self-adjoint for trivial character).
  Hence L(s) = prod_p (...) converges absolutely for Re s > 1, |L(s)| <= zeta(Re s)^2 there, and L(s) != 0 for Re s > 1.
- **(I2) Functional equation.** f | W_N = +-f gives Phi(-u) = eps Phi(u), eps = +-1, equivalently Lambda(s) = eps Lambda(1 - s). (Atkin-Lehner theory; cited, not opened. Only |eps| = 1 is used below, except in (I4).)
- **(I3) Mellin transform.** int_0^inf f(iy/sqrt N) y^{s + kappa} dy/y = Q^{s + kappa} Gamma(s + kappa) L(s) for Re s > 1; with y = e^{2u} and s = 1/2 + iz/2 this is H_0(z) = Lambda(1/2 + iz/2) (note 2 kappa + 1 = k).
  Phi is real on the real line and analytic in |Im u| < pi/4. From |a_n| <= d(n) n^kappa: |Phi(u)| <= 2 Q^{-kappa} e^{ku} sum_n d(n) n^kappa exp(-n e^{2u}/Q) for real u, which decays like exp(-c e^{2u}) as u -> +infinity;
  by (I2) the same holds as u -> -infinity. So H_t is entire for every real t, and int |Phi(u)| e^{t u^2 + A|u|} du < infinity for all t, A.
- **(I4) de Bruijn's strip theorem** (de Bruijn 1950, Thm 13; Dobner arXiv:2005.05142, Thm 3; opened). Let phi be integrable, phi(u) = conj phi(-u), phi(u) = O(e^{-|u|^b}) for some b > 2, G_t(z) := int e^{tu^2} phi(u) e^{izu} du.
  If all zeros of G_0 lie in |Im z| <= Delta, then all zeros of G_t lie in |Im z| <= max(Delta^2 - 2t, 0)^{1/2}.
  We apply it to phi = Phi when eps = +1 and to **phi = i Phi when eps = -1** (then conj(i Phi(-u)) = i Phi(u)); G_t = i H_t has the same zeros as H_t. The same holds with e^{t1 u^2} Phi in place of Phi (restart at time t1).

### 3. Basic facts about H_t

**(F1) Symmetries.** H_t(-z) = eps H_t(z) and conj H_t(conj z) = H_t(-z). The zero set is symmetric under z -> -z and z -> conj z. For eps = -1, H_t is odd, so H_t(0) = 0 for all t.
**(F2) Heat equation.** d/dt H_t = -H_t'' (differentiate under the integral). F(t, z) := H_t(z) is entire in both variables.
**(F3) Order and product.** |H_t(x + iy)| <= int e^{tu^2}|Phi| e^{|y||u|} du <= exp(C|y| log(2 + |y|)), so H_t has order <= 1. By (F1), H_t(z) = z^e g(z^2) with e in {0, 1} and g entire of order <= 1/2;
order < 1 means genus 0, so g has no exponential factor, and
  **(3.1)  H_t'/H_t(z) = m0/z + sum_k [1/(z - rho_k) + 1/(z + rho_k)],   sum |rho_k|^{-2} < infinity,**
absolutely convergent off the zeros; m0 >= 0 is the multiplicity of the zero at the origin (even for eps = +1, odd for eps = -1). H_t is not a polynomial (H_t(x) -> 0 as x -> infinity, Riemann-Lebesgue), so it has infinitely many zeros.
**(F4) Initial strip.** Lambda(s) != 0 for Re s > 1 by (I1), and for Re s < 0 by (I2). So every zero of H_0 has |Im z| <= 1, and by (I4):
  **(3.2)  every zero rho of H_t, 0 <= t <= 1/2, has (Im rho)^2 <= 1 - 2t;**
all zeros are real for t >= 1/2 (de Bruijn's bound), and "all zeros real" persists once it holds (apply (I4) with Delta = 0 from that time). So Lambda_f is a threshold.
**(F5) Heat-kernel form.** e^{tu^2} = (4 pi t)^{-1/2} int e^{-v^2/4t + uv} dv gives, for t > 0, H_t(z) = (4 pi t)^{-1/2} int e^{-v^2/4t} H_0(z - iv) dv. Define for tau > 0
  Lambda_tau(s) := (pi tau)^{-1/2} int_R e^{-r^2/tau} Lambda(s + r) dr   (entire; Lambda_tau(s) = eps Lambda_tau(1 - s); Lambda_tau(conj s) = conj Lambda_tau(s)).
Then H_tau(z) = Lambda_tau(1/2 + iz/2). For z = x + i eta: Lambda_tau((1 - eta)/2 + ix/2) = eps Lambda_tau((1 + eta)/2 - ix/2), so
  **(3.3)  |H_tau(x + i eta)| = |Lambda_tau(sigma1 + iT)|,   sigma1 := (1 + eta)/2,  T := x/2.**
Integration by parts: Lambda_tau'(s) = (2/tau)(pi tau)^{-1/2} int r e^{-r^2/tau} Lambda(s + r) dr.

### 4. Lemma S: multiple zeros split; velocity of a simple zero

**Lemma S.** (a) Let 0 < t1 < 1/2 and let z* be a zero of H_{t1} of multiplicity m >= 2 with Im z* = Y > 0. Then for small s > 0, H_{t1 - s} has a zero with imaginary part Y + sqrt(2s) lam + o(sqrt s), where lam > 0 is the largest root of the Hermite polynomial He_m.
(b) At a simple zero z(t) one has z'(t) = H_t''/H_t'(z(t)) = 2 sum_{rho != z} 1/(z - rho), the sum over all other zeros with multiplicity, grouped as in (3.1).
*Proof.* (b): implicit function theorem and (F2) give z' = -(dF/dt)/(dF/dz) = H''/H'. Write H = (z - z(t)) G; then H''/H' = 2 G'/G at z(t), and G'/G is (3.1) with the term of z(t) removed.
(a): by (F2), H_{t1 - s}(z) = sum_j (s^j/j!) H_{t1}^{(2j)}(z). Put z = z* + sqrt(s) zeta. With c := H_{t1}^{(m)}(z*)/m! != 0: H_{t1 - s}(z* + sqrt s zeta) = c s^{m/2}[P_m(zeta) + O(sqrt s)] uniformly on compact sets,
P_m(zeta) = sum_{0 <= j <= m/2} m!/(j!(m - 2j)!) zeta^{m - 2j} = (i sqrt2)^m He_m(zeta/(i sqrt2)). He_m has m real simple roots, symmetric about 0, so a largest root lam > 0. Hurwitz's theorem gives a zero at z* + sqrt(s)(i sqrt2 lam + o(1)). QED
(The argument is local and uses no symmetry. It is the computation of Polymath15, arXiv:1904.12438, Prop. 3.1, and of Freire et al., arXiv:2610.27343, Lemma 3.3.)

### 5. Proposition Z': far out, there are no zeros off the axis

**Proposition Z'.** Let K = [t-, t+] be a compact subset of (0, 1/2) and 0 < y1 <= 1. There is X0 = X0(f, K, y1) such that H_t(x + iy) != 0 for all t in K, |x| >= X0, y1 <= |y| <= 1.
Only existence is used; X0 may depend on f.
*Proof.* By (F1) take x = 2T > 0, y > 0. sigma1 := (1 + y)/2, ell := log(QT). "o(1)" means: tends to 0 as T -> infinity uniformly in t in K, y in [y1, 1]. C, c denote positive constants depending on (f, K, y1).
(Z1) By (3.3), |H_t(x + iy)| = (pi t)^{-1/2}|W|, W := int_R e^{-(sigma - sigma1)^2/t} Lambda(sigma + iT) d sigma.
(Z2) *Crude size in the strip.* For -1 <= sigma <= 2 and T >= 2: |Lambda(sigma + iT)| <= C T^{k+5} e^{-pi T/2}. (Any polynomial factor will do. Proof: for -1/2 <= sigma <= 3/2 by the Claim of section 7.5(b), |Lambda| <= Z Q^{3/2}|Gamma(sigma + kappa + 2 + iT)|;
for sigma in [3/2, 2] by the Dirichlet series; for sigma in [-1, -1/2] by (I2); then (Z3)(up).)
(Z3) *Gamma bounds* (Stirling's formula with remainder, DLMF 5.11.1-2; psi(z) - log z = O(1/|z|) and psi'(z) = O(1/|z|) in Re z >= 1/2). For b >= 1: (up) |Gamma(a + ib)| <= C b^{a - 1/2} e^{-pi b/2} e^{a^2/b} for all real a
(for a < 1 use Gamma(z) = Gamma(z + m)/prod (z + j), |z + j| >= b); (low) |Gamma(a + ib)| >= c b^{a - 1/2} e^{-pi b/2} for a in [1/2, k + 1]; (ratio) for w = a + ib, a in [1/2, k + 1], and real |r| <= b^{1/4}:
Gamma(w + r) = Gamma(w) w^r e^{D}, |D| <= C b^{-1/2} (integrate psi(w + u) - log w = O((1 + |u|)/b) over u in [0, r]).
(Z4) *Split* W = W_L + W_mid + W_R over sigma <= -1, -1 < sigma < 2, sigma >= 2. On sigma >= 2, Lambda = sum_n lambda(n) g_n, g_n(s) := (Q/n)^s Gamma(s + kappa), absolutely. So W_R = E_1 - E_1^{<2} + sum_{n>=2} lambda(n) J_n, where
E_1 := int_R e^{-(sigma - sigma1)^2/t} g_1(sigma + iT) d sigma, E_1^{<2} its part over sigma < 2, J_n := int_{sigma >= 2} e^{-(sigma - sigma1)^2/t} g_n. On sigma <= -1: |Lambda(sigma + iT)| = |Lambda(1 - sigma - iT)| <= zeta(2)^2 Q^{1 - sigma}|Gamma(1 - sigma + kappa + iT)|.
(Z5) *Sizes.* Put S := T^{kappa - 1/2} e^{-pi T/2}. By (up), for c0 in {sigma0 := (1 - y)/2, sigma1} and m in {1, 2}:
int_R e^{-(sigma - c0)^2/t}(Q/m)^sigma |Gamma(sigma + kappa + iT)| d sigma <= (1 + o(1)) C S sqrt(pi t) exp(c0(ell - log m) + (t/4)(ell - log m)^2).
Hence |W_L| <= C S e^{sigma0 ell + (t/4) ell^2} (substitute sigma -> 1 - sigma); |sum_{n>=2} lambda(n) J_n| <= C S 2^{-(t/2) ell} e^{sigma1 ell + (t/4) ell^2} (sum_{n>=2} d(n) n^{-sigma} <= C 2^{-sigma} for sigma >= 2);
|E_1^{<2}| <= C S e^{2 ell}; |W_mid| <= C T^{k+5} e^{-pi T/2}. Lower bound for E_1: with w := sigma1 + kappa + iT and calL := log(Qw) = ell + O(T^{-2}) + i arg w, (ratio) on |r| <= T^{1/4} gives
int e^{-r^2/t} Q^r Gamma(w + r) dr = Gamma(w)[sqrt(pi t) e^{t calL^2/4} + err], |sqrt(pi t) e^{t calL^2/4}| >= sqrt(pi t) e^{(t/4) ell^2 - t pi^2/16}, |err| <= (C T^{-1/2} + o(1)) sqrt(pi t) e^{(t/4)(Re calL)^2};
the part |r| > T^{1/4} is o(1) of the same size by (up), once T^{1/4} > t+ ell/2. With (low): |E_1| >= c S e^{sigma1 ell + (t/4) ell^2}(e^{-t pi^2/16} - o(1)).
(Z6) *Conclusion.* |W|/(c S e^{sigma1 ell + (t/4) ell^2}) >= e^{-t+ pi^2/16} - o(1) - C e^{-y1 ell} - C 2^{-(t-/2) ell} - C e^{(2 - sigma1) ell - (t-/4) ell^2} - C T^{k+6} e^{-(t-/4) ell^2}.
Every subtracted term tends to 0 as T -> infinity, uniformly on K x [y1, 1] (e^{-(t-/4) log^2 T} dominates any power of T). The constants in (Z2), (Z3) do not contain t; all others are continuous in t on K. QED
(y1 > 0 is needed for the term e^{-y1 ell}, the reflected series. At y = 0 the two series have equal size; that is where the real zeros are.)

### 6. Contraction: the height of the top zero obeys a differential inequality

For zeta = x + i eta with eta > 1 define **L_eta(tau, x) := -Im (H_tau'/H_tau)(x + i eta) = d/d eta log|H_tau(x + i eta)|.** By (3.1) and (3.2),
L_eta = sum over all zeros rho = a + iv (with multiplicity) of (eta - v)/((x - a)^2 + (eta - v)^2) > 0. For D >= 0, 0 <= v <= u, (D, v) != (0, u) let
P_u(D, v) := (u - v)/(D + (u - v)^2) + (u + v)/(D + (u + v)^2): the contribution of a conjugate pair a +- iv seen from height u at horizontal distance sqrt D. A real zero contributes u/(D + u^2).

**C0 (algebra).** P_u(D, v) = 2uA/(A^2 + 4 v^2 D), A := D + u^2 - v^2.
*Proof.* Numerator (u - v)(D + (u + v)^2) + (u + v)(D + (u - v)^2) = 2uD + 2u(u^2 - v^2) = 2uA. Denominator (D + u^2 + v^2)^2 - 4u^2 v^2 = (A + 2v^2)^2 - 4u^2v^2 = A^2 + 4v^2(A + v^2 - u^2) = A^2 + 4v^2 D. QED

**C1 (height law).** Let z = x + iy, y > 0, be a simple zero of H_tau, with all zeros in |Im rho| <= y. Along its continuation in tau: d(y^2)/d tau = -2 - 4 y^2 Gcal, where
Gcal := (1/y) sum_ext P_y(D, v) >= 0, the sum over the zeros other than z and conj z, grouped in conjugate pairs (real zeros singly), D = (x - a)^2.
*Proof.* Lemma S(b): z' = 2 sum_{rho != z} 1/(z - rho). Im 1/(z - rho) = -(y - v)/|z - rho|^2. The zero conj z gives -1/(2y). So y' = -1/y - 2 sum_ext P_y; multiply by 2y. Regrouping into conjugate pairs is legitimate:
Im 1/(z - rho) = O(|rho|^{-2}) and sum |rho|^{-2} < infinity. QED

**C2 (bridge).** In the situation of C1, for every eta >= sqrt5 y: Gcal >= L_eta(tau, x)/eta - 2/(eta^2 - y^2).
*Proof.* L_eta = P_eta(0, y) + sum_ext P_eta(D, v), and P_eta(0, y) = 2 eta/(eta^2 - y^2). Claim: P_eta/eta <= P_y/y for each external pair. By C0 this is A_eta/(A_eta^2 + 4v^2 D) <= A_y/(A_y^2 + 4 v^2 D), i.e. (A_eta > A_y > 0, or D = 0 trivially)
4 v^2 D <= A_y A_eta. Now A_y = D + y^2 - v^2 >= D and A_eta >= eta^2 - v^2 >= 4 v^2 since eta^2 >= 5y^2 >= 5v^2. For a real zero, 1/(D + eta^2) <= 1/(D + y^2). (A_y = 0 would mean D = 0 and v = y: another zero at z, excluded by simplicity.) QED

**C3 (landing).** Fix eta0 > sqrt5 and Lcal0 > 0 with G0 := Lcal0/eta0 - 2/(eta0^2 - 1) > 0; c := log(1 + 2G0)/(4G0) (< 1/2). Suppose
  (HL)  L_eta0(tau, x) >= Lcal0 for all real x and all tau in (0, c'], for some c' > c.
Then all zeros of H_t are real for t >= c, that is, Lambda_f <= c.
*Proof.* For small delta > 0 let G_d := Lcal0/eta0 - 2/(eta0^2 - 1 - delta) - delta > 0 and U(tau) := (1 + delta + 1/(2G_d)) e^{-4 G_d tau} - 1/(2 G_d), the solution of U' = -2 - 4 G_d U, U(0) = 1 + delta.
Claim: while U(tau) > 0, every zero of H_tau has (Im rho)^2 < U(tau). For tau < tau_d := delta/(4 G_d(1 + delta)) this follows from (3.2), since U(tau) - (1 - 2 tau) >= delta - 4 G_d(1 + delta) tau > 0.
Let tau1 >= tau_d be the infimum of the times at which the claim fails, Y := sqrt(U(tau1)) > 0. By Proposition Z' (K a compact neighbourhood of tau1 in (0, 1/2), y1 = Y/2; heights are <= 1 by (3.2)) the zeros of height >= Y/2 stay in a compact set
for tau near tau1, so by Hurwitz: at tau1 every zero has |Im| <= Y and some zero z has Im z = Y. If z is multiple, Lemma S(a) puts a zero of H_{tau1 - s} at height Y + sqrt(2s) lam + o(sqrt s) > sqrt(U(tau1 - s)) = Y + O(s): the claim failed before tau1.
If z is simple, C1, C2 (eta0 >= sqrt5 sqrt(1 + delta) >= sqrt5 Y for small delta) and (HL) give d(y^2)/d tau <= -2 - 4Y^2(Lcal0/eta0 - 2/(eta0^2 - Y^2)) <= -2 - 4Y^2(G_d + delta) < U'(tau1), so the zero was above the barrier just before tau1.
Contradiction both ways. So the claim holds until U reaches any e^2 > 0, at a time tau_e; then (I4) restarted at tau_e gives reality for t >= tau_e + e^2/2. Let e -> 0 and then delta -> 0: U reaches 0 at (1/(4G_d)) log(1 + 2G_d(1 + delta)) -> c from above. QED
With G0 = 0 this is de Bruijn's 1/2; c = 1/2 - G0/2 + (2/3)G0^2 - ...

**Both signs.** Nothing in C0-C3 distinguishes eps = +1 from eps = -1. For eps = -1 the origin is a real zero of odd multiplicity m0 for every tau; it appears in C1, C2 and in L_eta as a real zero with D = x^2 (m0 times), each time with a
favourable sign. If the top zero lies on the imaginary axis then conj z = -z, and nothing is double counted because sums run over zeros, not over symmetry orbits. A multiple zero at the origin is real and never meets Lemma S(a), which is applied only at height Y > 0.

### 7. Lemma L: the pull at height 17

Fix eta0 = 17, so sigma1 = 9. Write s = 9 + iT, **a := 9 + kappa = (k + 17)/2** (a >= 19/2), w := a + iT, tau in (0, 1/2]. By (3.3),
  2 L_17(tau, 2T) = Re (Lambda_tau'/Lambda_tau)(9 + iT).
Let **P := log Q + psi(a)**. In every case of this paper P > 0 (section 8; the minimum is 0.80139). Q < 1 is allowed.

**Lemma L.** If P > 0 then Lambda_tau(s) != 0 and, for all real T and all tau in (0, 1/2],
  2 L_17(tau, 2T) >= log Q + psi(a) - e_G - e_D - e_R(a, Q),
where e_G <= 0.0034368 and e_D <= 0.0032346 are absolute constants (certified, seal 0cd958b9d1) and e_R(a, Q) is given in 7.5; e_R is nonincreasing in a and in Q, and e_R <= 1.74e-23 in all cases (certified, seal 4dc6ea6148).

Constants defined at the abscissa 19/2 and used for every a >= 19/2: p1 := psi'(19/2) = 0.1109973..., p2 := |psi''(19/2)| = 0.0123078... . For x > 0, psi'(x) = sum_n (x + n)^{-2} and |psi''(x)| = 2 sum_n (x + n)^{-3} decrease in x, and termwise
|psi'(z)| <= psi'(Re z), |psi''(z)| <= |psi''(Re z)|. Also x^2|psi''(x)| <= 1.5 for x >= 5/2 (certified on [5/2, 50]; 1 + 2/x beyond). **This monotonicity is the reason the weight-2 constants serve for every weight:** every bound below needs
only a lower bound 19/2 for a real part.

#### 7.1 Recentring

F(r) := -r^2/tau + r log Q + log|Gamma(w + r)/Gamma(w)| for r >= 0. F'(r) = -2r/tau + log Q + Re psi(w + r), F'' <= -2/tau + p1 < 0, and F'(0) = log Q + Re psi(a + iT) >= P > 0
(Re psi(a + iT) - psi(a) = sum_n T^2/((n + a)((n + a)^2 + T^2)) >= 0). So there is a unique r0 > 0 with
  2 r0/tau = log Q + Re psi(w + r0) =: Lam0,   and Lam0 >= log Q + psi(a)  (Re psi(x + iT) increases in x).
Put w0 := w + r0, theta := Im psi(w0) (|theta| < pi/2, sign of T), beta := 1/tau - psi'(w0)/2, b := Re beta. Then 1/tau - p1/2 <= b <= |beta| <= 1/tau + p1/2, b >= 0.972/tau, and theta Im beta >= 0.
For rho >= -7 - r0 (r = r0 + rho):
  e^{-r^2/tau} Q^r Gamma(w + r) = C0 exp(-beta rho^2 + i theta rho + R3(rho)),  C0 := e^{-r0^2/tau} Q^{r0} Gamma(w0),  |C0| = |Gamma(w)| e^{F(r0)} >= |Gamma(w)|,
  R3(rho) = int_0^rho ((rho - u)^2/2) psi''(w0 + u) du,   |R3(rho)| <= omega(rho), where
  omega(rho) := min(p2 rho^3/6, 0.079 rho^2) for rho >= 0;  := int_0^{|rho|} ((|rho| - u)^2/2)|psi''(19/2 - u)| du for -7 <= rho < 0;  := 0.75|rho| for rho < -7.
(For rho >= 0, Re(w0 + u) >= 19/2 + u; for -7 <= rho < 0, >= 19/2 - |u|; for rho < -7, >= 5/2 + |rho| - |u| because |rho| <= 7 + r0.) omega does not depend on Q, T, tau, k.
Moments, for n >= 1 and j in {0, 1}, Ln := log n:
  N_j(n) := int_{rho >= -7 - r0} rho^j e^{-beta rho^2 + i theta rho + R3} n^{-rho} d rho;   G_j(n) := int_R rho^j e^{-beta rho^2 + i theta rho} n^{-rho} d rho,
  G_0(n) = sqrt(pi/beta) exp((i theta - Ln)^2/(4 beta)),  G_1(n) = ((i theta - Ln)/(2 beta)) G_0(n);
  eps_j(n; b) := int_{-7}^{inf} |rho|^j e^{-b rho^2}(e^{omega(rho)} - 1) n^{-rho} d rho + int_{-inf}^{-7} |rho|^j e^{-b rho^2 + 0.75|rho|} n^{-rho} d rho.
Then |N_j(n) - G_j(n)| <= eps_j(n; b) (on (-inf, -7 - r0) only G_j is present, with factor 1 <= e^{0.75|rho|}), eps_j(n; b) <= n^{Ln/(2b)} eps_j(1; b/2), and
|G_0(1)| >= sqrt(pi/|beta|) e^{-pi^2/(16 b)} =: Glow;  |G_0(n)/G_0(1)| <= e^{Ln^2/(4b)}.
The kept part of the smoothing (r >= -7, where Re(s + r) >= 2 and the Dirichlet series converges absolutely) is
  A := Q^s sum_n lambda(n) n^{-s} K_0(n),  B := (2/tau) Q^s sum_n lambda(n) n^{-s} K_1(n),  K_j(n) := (pi tau)^{-1/2} int_{r >= -7} r^j e^{-r^2/tau}(Q/n)^r Gamma(w + r) dr,
with sqrt(pi tau) K_0(n) = C0 n^{-r0} N_0(n) and sqrt(pi tau) K_1(n) = C0 n^{-r0}(r0 N_0(n) + N_1(n)). So Lambda_tau = A + Rem_0, Lambda_tau' = B + (2/tau) Rem_1, Rem_j := (pi tau)^{-1/2} int_{r < -7} r^j e^{-r^2/tau} Lambda(s + r) dr.

#### 7.2 The Gamma factor alone: heat can only add pull

M := (2/tau) K_1(1)/K_0(1) = Lam0 + (2/tau)<rho>, <rho> := N_1(1)/N_0(1). The Gaussian model value is <rho>_0 := G_1(1)/G_0(1) = i theta/(2 beta), with (2/tau) Re <rho>_0 = theta Im beta/(tau |beta|^2) >= 0. Hence
  Re M >= Lam0 - (2/tau) Dl >= log Q + psi(a) - (2/tau) Dl,   Dl := |<rho> - <rho>_0| <= (eps_1 + m0 eps_0)/(Glow - eps_0),  m0 := (pi/4)/b,  eps_j := eps_j(1; b),
and |M - Lam0| <= (2/tau)(m0 + Dl) <= (pi/2)/0.972 + e_G = 1.61605 + e_G.
**e_G := sup over tau in (0, 1/2] of (2/tau)(eps_1 + m0 eps_0)/(Glow - eps_0)**, each quantity taken at its unfavourable end (b = 1/tau - p1/2, |beta| = 1/tau + p1/2).
The supremum is certified by a cover of (0, 1/2]: on (0, 1/128] analytically (on |rho| <= 1, omega <= c1|rho|^3 with c1 := max(p2/6, omega(-1)); on |rho| > 1 the integrand is at most |rho|^j e^{-(b - 3) rho^2} (this needs omega(-7) + 0.83 <= 3, certified CC-4); this gives e_G(tau) <= 3.7 c1 tau);
on [1/128, 1/2] by 384 geometric cells with worst-case endpoints. **Certified: e_G = 0.00343674 (stated as 0.0034368).**

#### 7.3 The coefficients: only |lambda(n)| <= d(n)

S0 := sum_{n>=2} lambda(n) n^{-s - r0} N_0(n)/N_0(1), S1 := sum_{n>=2} lambda(n) n^{-s - r0}(N_1(n) - <rho> N_0(n))/N_0(1). Exactly: **B/A = M + (2/tau) S1/(1 + S0).**
For every n: N_1(n) - <rho> N_0(n) = (-Ln/(2 beta)) G_0(n) + (N_1 - G_1)(n) - <rho>_0 (N_0 - G_0)(n) - (<rho> - <rho>_0) N_0(n). With kap0 := 1/(1 - eps_0/Glow), n^{-r0} <= 1 (this is the only use of r0 here: r0 >= 0), 1/(tau|beta|) <= 1/(1 - p1 tau/2):
  (2/tau)|S1| <= kap0 sum_{n>=2} d(n) n^{-9} [ (Ln/(1 - p1 tau/2)) e^{Ln^2/(4b)} + W n^{Ln/(2b)} + e_G (e^{Ln^2/(4b)} + n^{Ln/(2b)} eps_0(1; b/2)/Glow) ],  W := (2/tau)(eps_1(1; b/2) + m0 eps_0(1; b/2))/Glow,
  |S0| <= kap0 sum_{n>=2} d(n) n^{-9} [ e^{Ln^2/(4b)} + n^{Ln/(2b)} eps_0(1; b/2)/Glow ],
for n <= n* := e^{14b} (there Ln^2/(4b) <= 3.5 Ln and Ln^2/(2b) <= 7 Ln). The terms 2 <= n <= 200 are summed exactly; 200 < n <= n* is bounded with d(n) <= 2 sqrt n and sum_{n > x} d(n) n^{-2} <= 2(log x + 2)/x;
for n > n* one uses n^{-rho - r0} <= n^7 on the domain, so |N_j(n)| n^{-r0 - 9} <= n^{-2} int |rho|^j e^{-b rho^2 + omegabar(rho)} d rho with omegabar := omega(-7) + 0.75|rho| + 0.079 rho^2.
**e_D := sup_tau (2/tau)|S1|/(1 - |S0|).** Certified on the same cover: **e_D = 0.0032346, |S0| <= 0.006.** Also |A| >= Q^9|C0| g_A/sqrt(pi tau), g_A := (Glow - eps_0)(1 - |S0|) >= 0.69 sqrt(pi tau) (certified on every cell).

#### 7.4 Why 7.1-7.3 hold for every weight and level

a enters 7.1-7.3 only through lower bounds for real parts (>= 19/2, >= 19/2 - |u|, >= 5/2), and Q only through r0 > 0, which needs P > 0. So the two certified numbers above are valid for every (k, N) with P > 0.
(A table of uncertified floats for e_G printed in an earlier working document sits 0.8 to 7.3 percent above the pointwise values; it is not used. The values used are the certified suprema.)

#### 7.5 The remainder r < -7

To bound: [(2/tau)|Rem_1| + (Lam0 + 1.63)|Rem_0|]/|A| (see 7.6). Auxiliary: for x > 1, Re psi(x + iT) <= psi(x) + int_{x-1}^inf T^2 du/(u(u^2 + T^2)) = psi(x) + log|x - 1 + iT| - log(x - 1); with psi(x) <= log x and x >= 19/2:
Re psi(z) <= log|z| + 0.112 for Re z >= 19/2. With |w0| <= a + |T| + Lam0/4 and log(y + L/4) <= log y + L/38 (y >= 19/2):
  **(7.1)  Lam0 <= 1.028 (log^+ Q + log(a + |T|) + 0.112).**

**(a) Reflected range r <= -19/2.** r' := |r|. |Lambda(s + r)| = |Lambda(1 - s - r)| <= Z Q^{r' - 8}|Gamma(r' - 8 + kappa + iT)| (Re(1 - s - r) >= 3/2), and Gamma(w + r') = Gamma(r' - 8 + kappa + iT) prod_{j=0}^{16}(r' - 8 + kappa + j + iT). So
|Lambda(s + r)| <= Z Q^{-17} Pr Q^{9 + r'}|Gamma(w + r')|, Pr <= 1/prod_{j=0}^{16}|a - 15/2 + j + iT|. The Gaussian is kept: e^{-r'^2/tau} Q^{r'}|Gamma(w + r')| <= |C0| e^{-b rho^2 + omega(rho)}, rho = r' - r0. With
I_j := int_{rho >= 19/2 - r0} (r0 + rho)^j e^{-b rho^2 + omega} d rho the quantity is at most Z Q^{-17} sup Pr [(2/tau) I_1 + (Lam0 + 1.63) I_0]/g_A.
- Case r0 <= 19/4: rho >= 19/4, omega <= 0.079 rho^2, Lam0 <= 19/(2 tau), I_j <= 10.5^j (tau/8.8) e^{-20.98/tau}; the bound increases in tau; at tau = 1/2:
  **E_a1 := Z R17 ((21 + 9.5 + 0.815)/8.8) e^{-41.96}/(0.69 sqrt(pi/2)),  R17 := Q^{-17}/prod_{j=0}^{16}(a - 15/2 + j).**
- Case r0 > 19/4: Lam0 > 19/(2 tau) >= 19, 2/tau < (4/19) Lam0, I_j <= 1.5 (r0 + 1)^j sqrt(pi tau) (certified per cell), so the bracket is <= 3.6 sqrt(pi tau) Lam0. If log Q >= Lam0/2 then Q^{-17} <= e^{-8.5 Lam0}.
  Otherwise |w0| > 0.894 e^{Lam0/2}, so a - 15/2 + |T| >= 0.893 e^{Lam0/2}, each factor |a - 15/2 + j + iT| >= (a - 15/2 + |T|)/sqrt2 >= 0.631 e^{Lam0/2}, and Pr <= 2^{20} e^{-8.5 Lam0}. (Large Lam0 may come from large weight; the product sees a and |T| together.) Either way
  **E_a2 := Z max(1, Q^{-17}) 2^{20} * 3.6 * 19 e^{-161.5}/0.69.**

**(b) Strip range -19/2 < r < -7, i.e. sigma := 9 + r in (-1/2, 2).**
*Claim.* For -1/2 <= sigma <= 3/2 and all real T: |Lambda(sigma + iT)| <= Z Q^{3/2}|Gamma(sigma + kappa + 2 + iT)|.
*Proof.* F(s) := Lambda(s)/Gamma(s + kappa + 2) is entire. On Re s = 3/2: |Lambda| <= Z Q^{3/2}|Gamma(3/2 + kappa + iT)| and |Gamma(7/2 + kappa + iT)| >= (3/2 + kappa)(5/2 + kappa)|Gamma(3/2 + kappa + iT)| >= 6|Gamma(3/2 + kappa + iT)|: |F| <= Z Q^{3/2}/6.
On Re s = -1/2: |Lambda(-1/2 + iT)| = |Lambda(3/2 - iT)| <= Z Q^{3/2}|Gamma(3/2 + kappa - iT)|, and the denominator has the same modulus: |F| <= Z Q^{3/2}.
*Growth inside the strip.* |Lambda(sigma + iT)| = |H_0(2T + i(1 - 2 sigma))| <= B_Lambda := int |Phi(u)| e^{2|u|} du. For the Gamma factor: |Gamma(x + iT)| increases in x on [3/2, infinity), because d/dx log|Gamma(x + iT)| = Re psi(x + iT) >= psi(x) >= psi(3/2) > 0.
Since k is even, m := kappa + 3/2 = k/2 + 1 is an integer >= 2, and |Gamma(m + iT)|^2 = (pi T/sinh pi T) prod_{j=1}^{m-1}(j^2 + T^2) >= pi|T|/sinh(pi|T|) >= e^{-pi|T|} (as 1 - e^{-2t} <= 2t). In the strip Re(s + kappa + 2) is in [m, m + 2], so
|Gamma(s + kappa + 2)| >= |Gamma(m + iT)| >= e^{-pi|T|/2} and **|F(s)| <= B_Lambda e^{pi|T|/2}.** For delta > 0 let F_delta(s) := F(s) e^{delta(s - 1/2)^2}; |e^{delta(s - 1/2)^2}| = e^{delta((sigma - 1/2)^2 - T^2)} <= e^{delta(1 - T^2)}.
So F_delta -> 0 as |T| -> infinity in the strip and |F_delta| <= e^{delta} Z Q^{3/2} on both lines; the maximum principle on a tall rectangle gives |F(s)| <= e^{delta} Z Q^{3/2} e^{delta T^2}; let delta -> 0. QED
*Consequence.* For sigma in (-1/2, 3/2): 2 <= sigma + kappa + 2 <= a - 5, so |Gamma(sigma + kappa + 2 + iT)| <= |Gamma(a - 5 + iT)| = |Gamma(w)|/D5, D5 := prod_{i=1}^{5}|a - i + iT|. For sigma in [3/2, 2): Dirichlet series and
|Gamma(sigma + kappa + iT)| <= |Gamma(a - 7 + iT)| <= |Gamma(w)|/D5. With q(Q) := max(Q^{-7}, Q^{-15/2}):
  **(7.2)  |Lambda(sigma + iT)| <= Z q(Q) Q^9 |Gamma(w)|/D5(a, T) for sigma in (-1/2, 2), T real.**
D5 >= P5 := prod_{i=1}^5 (a - i) and D5 >= (a - 5)^4 (a - 1 + |T|)/sqrt2. By (7.1) and q log^+ Q <= 1/(7e): Z q/D5 <= S_b := Z q/P5 and Z (Lam0 + 1.63) q/D5 <= K_b,
  K_b := Z { q [ (1.028 * 0.112 + 1.63)/P5 + 1.028 sqrt2 log a/((a - 5)^4 (a - 1)) ] + 1.028/(7e P5) }.
The Gaussian weight is (pi tau)^{-1/2} int_{-19/2}^{-7} |r|^j e^{-r^2/tau} dr <= (pi tau)^{-1/2} 9.5^j (tau/14) e^{-49/tau}; the resulting bound increases in tau; at tau = 1/2:
  **E_b := (38 S_b + K_b)(1/28)(pi/2)^{-1/2} e^{-98}/0.69.**
(This step replaces a contour-shift estimate used at weight 2, whose constant grows like (2 pi)^{k/2} and would fail for large weight.)

**e_R(a, Q) := (max(E_a1, E_a2) + E_b)/(1 - 1e-20)**, and |Rem_0/A| <= E_a + E_b because Lam0 + 1.63 >= 1. R17, max(1, Q^{-17}), q are nonincreasing in Q; prod(a - 15/2 + j), P5, (a - 5)^4 (a - 1)/log a increase in a.

#### 7.6 Assembly

|A| > |Rem_0|, so Lambda_tau != 0, and exactly Lambda_tau'/Lambda_tau - B/A = ((2/tau) Rem_1/A - (B/A) Rem_0/A)/(1 + Rem_0/A). |B/A| <= Lam0 + |M - Lam0| + e_D <= Lam0 + 1.61605 + 0.0066714 <= Lam0 + 1.63.
So the difference is at most e_R, and Re Lambda_tau'/Lambda_tau >= Re M - e_D - e_R >= log Q + psi(a) - e_G - e_D - e_R. QED

### 8. Uniformity: six cases cover everything

- **Fixed weight.** log Q increases with N and e_R is nonincreasing in Q; e_G, e_D do not contain Q. So the smallest level N_min(k) is the worst case of weight k. N_min = 11, 5, 3, 2, 2 for k = 2, 4, 6, 8, 10 (LMFDB; no newform of smaller level exists).
- **k >= 12.** Use only N >= 1. psi(a) is strictly increasing in a = (k + 17)/2, and e_R(a, Q) is nonincreasing in a. So P(k, 1) = -log(2 pi) + psi((k + 17)/2) increases with k and the floor P - e_L at (k, N) is at least the floor at (12, 1), for every even k >= 12
  (k = 16, 18, 20, ... included) and every N >= 1. This is an analytic step; no computation is involved in it.
- **The six cases** (k, N) = (2, 11), (4, 5), (6, 3), (8, 2), (10, 2), (12, 1): P = 1.5588084, 1.2698429, 1.1096682, 0.9938922, 1.0738922, 0.8013927 (all > 0), e_R <= 1.74e-23, and e_L := e_G + e_D + e_R <= 0.0066713 <= 0.01.
Hence for every (k, N) in scope: L_17(tau, x) >= Lcal0 := (log Q + psi(9 + kappa) - 0.01)/2 for all real x and all tau in (0, 1/2].

### 9. Conclusion and numbers

Apply C3 with eta0 = 17 (17 >= sqrt5), Lcal0 as above, G0 = Lcal0/17 - 2/288 = (log Q + psi(9 + kappa) - 0.01)/34 - 1/144 > 0, and c' = 1/2 > c. This proves the Theorem. c is decreasing in G0, hence in k (N fixed) and in N (k fixed).
Certified values (seal 4dc6ea6148; radii about 1e-76): c(2, 11) = 0.481635173..., c(4, 5) = 0.485523473..., c(6, 3) = 0.487714949..., c(8, 2) = 0.489315419..., c(10, 2) = 0.488208025..., c(12, 1) = 0.492007668... (all truncated, not rounded).
So Lambda_f <= 0.49201 for all f, and the per-weight bounds 0.48164, 0.48553, 0.48772, 0.48932, 0.48821, 0.49201. For elliptic curves: weight 2, N >= 11, so Lambda_E <= 0.48164.
Why height 17: the unknown coefficients cost sum d(n) n^{-9}-type terms (0.003); at a low height they would cost far more (at Re s = 3 about 0.33). For Delta alone a height near 24 would be slightly better (about 0.4914, uncertified); 17 is kept for all weights so that one set of certified constants serves.

### 10. The computations, and what rests on them

| quantity | where used | seal | certified value |
|---|---|---|---|
| p1, p2, x^2\|psi''\| <= 1.5, omega(-7), omega(-1), 0.972, 0.079 | 7.1 | 0cd958b9d1 | checks pass |
| e_G | 7.2 | 0cd958b9d1 | 0.00343674 |
| e_D, \|S0\| <= 0.006 | 7.3 | 0cd958b9d1 | 0.00323456 |
| g_A >= 0.69 sqrt(pi tau); I_j <= 1.5 (r0+1)^j sqrt(pi tau) | 7.3, 7.5 | 0cd958b9d1 | every cell |
| weight-2 e_R, c | positive control | 0cd958b9d1 | 1.37e-28; 0.48163517 |
| P, R17, E_a1, E_a2, E_b, e_R, c for six cases; side inequalities | 7.5, 8, 9 | 4dc6ea6148 | section 9 |
| monotonicity in a (seven values up to 201/2, one negative control) | control for 7.4, not a proof step | 4dc6ea6148 | holds |

A third bar (seal 1b17997b2b) certified the true pull of the curve 11a at height 17 on a grid: minimum excess 0.0019464 over log Q + psi(19/2), at tau = 0, x = 0. An independent computation for Delta from Ramanujan's tau(n) found the true pull above the floor
at x = 0, 1, 3, 10 (excess +0.00069 at x = 0). These are evidence, not steps of the proof.

### 11. Root number -1, in one place

The sign eps is used as follows. (I4): the kernel is i Phi instead of Phi. (F3): m0 is odd; the origin is a zero for every tau and is carried as a real zero. Everywhere else only |eps| = 1 enters:
(3.3), Proposition Z' (moduli of reflected values), 7.5(a) and the Claim of 7.5(b) (|Lambda(s)| = |Lambda(1 - s)|). Sections 7.1-7.3 do not use the functional equation at all. Every constant is the same for both signs.

### 12. Status and sources

Read by internal strict referee seats: qualitative chain and Lemma S (report 1); C0-C3 (reports 2 and 5); Lemma L at weight 2 (reports 3 and 4); the whole weight-2 chain including eps = -1 (report 5, 13 of 13 items hold); the all-weight extension (report 6, no item broken).
All requested fixes are applied here, including: the bridge condition is eta >= sqrt5 y (an earlier working note printed 5y); the absence of an exponential factor in (3.1) is by genus 0; the growth of 1/Gamma in 7.5(b) is written out at integer abscissa.
One difference from the refereed working text: in step (Z2) of Proposition Z' the crude strip bound is now deduced from the Claim of 7.5(b) instead of a contour shift; the statement used downstream is unchanged, and this substitution was refereed by referee7 (HOLDS).
Not externally refereed. External statements used: Deligne; Atkin-Lehner (cited, not opened); de Bruijn/Dobner (opened); Stirling with remainder (DLMF 5.11); LMFDB levels (opened).
Not covered: Maass forms, nontrivial character, odd weight (a hand estimate for the first level-1 Maass form is about 0.4937, UNTESTED). The proof uses the character only through real coefficients and (I2); whether real coefficients suffice in general is untested.
Sources: de Bruijn, Duke Math. J. 17 (1950); Ki-Kim-Lee, Adv. Math. 222 (2009); Dobner, arXiv:2005.05142; Polymath15, arXiv:1904.12438; Planat, arXiv:2609.37164; Freire et al., arXiv:2610.27343 (degree 1, real primitive characters); Murphy, Zenodo 23931764 (read at abstract level); Breuil-Conrad-Diamond-Taylor, J. Amer. Math. Soc. 14 (2001).

## Part III. The certificate

Every hash below is the sha256 of the lab file as it stood when the certificate was written. Six shipped copies carry a reversible path substitution (PATCHES.md); `tools/check_pins.py` restores them in memory and checks these hashes.

### C1. What is claimed

- Statement, as it should be quoted:
  > For every holomorphic newform f of even weight k >= 2, level N, trivial character and either root number, with Lambda(s) = (sqrt N/2 pi)^s Gamma(s + (k-1)/2) L(s, f) in the analytic normalisation and
  > H_t(z) = int e^{tu^2} Phi(u) e^{izu} du, H_0(z) = Lambda(1/2 + iz/2), the de Bruijn-Newman constant satisfies Lambda_f <= 0.4921. For the Ramanujan Delta function, Lambda_Delta <= 0.49201.
  > For every elliptic curve E over Q, Lambda_E <= 0.4817.
- Kind: theorem with certified computation. The computation certifies (i) three absolute error constants of the pull lemma at weight 2, (ii) six per-case landing constants c(k, N_min), (iii) the side inequalities quoted in the proof.
- What it does NOT claim: see Part I, section I.3. In particular: six cases are computed; all weights k >= 12 rest on a written monotonicity argument, not on computation;
  the monotonicity runs (seven Gamma shifts up to 201/2) and the spot checks are controls, not proof steps; Delta is the worst case among holomorphic newforms only; no Maass forms; z-scale normalisation.
- Status: PROVED, internally refereed (see Methods and review status). Six internal referee reports, no item left broken; fixes applied in Part II. Not externally refereed.
- Ledger: seal 1b17997b2b (BAR-UNIF0) settled HOLD 2026-12-17 (UTC); seal 0cd958b9d1 (BAR-CC) settled HOLD 2026-12-17 (UTC); seal 4dc6ea6148 (BAR-ALLK) settled HOLD 2026-12-17 (UTC), 6/6 items. In BAR-CC and BAR-ALLK the instrument was pinned (hash recorded) after the bar and before the first scored result.
- BAR-CC slip (ledger): a planted full run exposed plant-independent pieces (CC-4, e_R, c at e_L = 0.01, block S) before the scored run; closed forms, not tunable. One unsealed dev cross-check (e_G within 1% of a referee's floats) read false and was overridden: the floats used looser constants.
- BAR-UNIF0 overrides: 18 C2_strict_certified flags are false on the z^2+1 toy (the exact equality case); the scored item P7 holds.

### C2. Inputs (with hashes)

| file | role | sha256 |
|---|---|---|
| uni/unif0/BAR-UNIF0.md | sealed bar: true pull of the curve 11a at height 17 (evidence bar) | 02d22c864a78d78d870033aa5a7eea79fe35adddf4439812c831a20e6b2ef0ab |
| uni/unif0/points_unif0.json | sealed evaluation points (4005 pull points, nulls, random sequences, toys) | f8a646b4fce83c8ffc27fce3c7fb9bd870d3f216e52721e3e6c7fa5e94190360 |
| uni/cc/BAR-CC.md | sealed bar: weight-2 constants e_G, e_D, e_R, c | ffbc928ce18170c7d27f19509380cd4f0aff03aa903c55c333e5c35741a1d6c6 |
| uni/cc/CC-SPEC-sealed.md | sealed spec of the five weight-2 computations | 40a43c57a8f382aa38c6aed2fb04f94c35c17efecd72291ed4c9c03dced51c8f |
| uni/cc_allk/BAR-ALLK.md | sealed bar: all-weight constants | 3a985d7cb234a1093f99c297f7ffac15b4188bd1806a9ab0dc5fb78ed97ad4fc |
| uni/cc_allk/CC-SPEC-ALLK-sealed.md | sealed spec: positive control A, monotonicity control B, six cases C, side checks D | b272b575ce8de31dc4164bd3483e93e9d56b66b6f3b9d0b480e89d2b63e5b7a6 |
| (lab notes, not shipped) | smallest levels 11, 5, 3, 2, 2 for k = 2..10 (external input from LMFDB, not computed) | not hashed here |

Precision and environment: ball arithmetic (Arb through python-flint 0.9.0), 256 bits for the constants (128 bits for the evidence bar); integrals by rigorous quadrature (acb.integral, rel 2^-80, abs 2^-160); decimals enter as exact strings or rationals, never floats. Windows 11, Python 3.11. Every run under a memory cap of 8 GB.
Free parameters and the values checked: heat time tau over all of (0, 1/2] (analytic block (0, 1/128] plus 384 cells); Gamma shift a = 19/2 (scored) and 21/2, 23/2, 25/2, 27/2, 29/2, 61/2, 201/2 (control), 17/2 (negative control);
cases (k, N) = (2,11), (4,5), (6,3), (8,2), (10,2), (12,1); precision doubled in controls (128 vs 256 bits). Height eta0 = 17 fixed by design (heights 15, 20 and 2 appear only in the evidence bar and its null).

### C3. The checkers

Commands (paths from the repository root; the lab ran each one under its memory-cap wrapper, which any equivalent replaces):
```
cd uni/cc      && python cc_run.py --full        && python verdict_cc.py cc_results.json
cd uni/cc_allk && python cc_allk_run.py --full   && python verdict_allk.py allk_results.json
cd uni/unif0   && python ../build2/certify_pull.py --points points_unif0.json --out results_unif0.json --allow_sealed && python verdict_unif0.py
```
Controls and planted errors: `cc_run.py --controls`; `cc_allk_run.py --controls`; `cc_allk_run.py --full --plant=halfB|noQ17|noshift`; for unif0 add `--points points_unif0_plant.json --out results_unif0_plant.json --allow_sealed --plant_error drop_dirichlet_terms`.

| script | role | sha256 |
|---|---|---|
| uni/cc/cc_run.py | weight-2 instrument | cff0af90adfa0d6ecda2efe8e19644a640ac5d343364c5c081961cc4e1e0678d |
| uni/cc/verdict_cc.py | scorer | c9f2c14ec6fa771db1ee46a769df1769649d0e5eed8a8052e99ab1e04908e6a3 |
| uni/cc_allk/cc_allk_run.py | all-weight instrument (imports cc_run.py read-only and checks its hash against the pin) | d6619cd1db4e0b1309eb6cbe5c93ac645ce6091528652850628c799138a75d0c |
| uni/cc_allk/verdict_allk.py | scorer | 972f0a1c4e0f6708ead3e48de887ff706e0856be71f49ce78fe79dbd06e11211 |
| uni/build2/certify_pull.py | evidence-bar instrument | ecb3dcc936100e7a8c216968b33f6ff0ec268b409156db6c4ad1bed5b1ac6e2a |
| uni/unif0/verdict_unif0.py | scorer | 2e17c514f47613b48ee850e26c9954ac6ccd8578f5fbe92352e87d5d7e43dc74 |
| cert/cert_core_ec.py | kernel imported by certify_pull.py | 6657436467dab218fe9464a6b198590fe47d887b6b9175aad7b458b28a6e901d |

The file cert/cert_core_ec.py sits one level above `uni/`, and certify_pull.py imports it from CERT_DIR (line 30). In the lab copy CERT_DIR was an absolute lab path; in this repository it is the relative path `../../cert`, valid when the instrument runs from `uni/unif0/` as above (PATCHES.md). A run with the patched copy records the patched file's hash, so `verdict_unif0.py`, which checks the sealed hash, reports integrity false for it; REPRODUCE.md gives the route that restores the sealed bytes first.
Each script reads only the sealed spec or points file named above and writes one JSON, except certify_pull.py, which also imports the kernel cert/cert_core_ec.py; the scorer prints the verdict. Run time: seconds (CC, ALLK); about an hour (UNIF0); memory well under 1 GB. (Run times were not re-measured for this certificate.)

### C4. Expected output

```
verdict_cc.json     overall HOLDS   e_G = 0.0034367371...  e_D = 0.0032345589...  e_R = 1.3687215...e-28  e_L = 0.0066712961...  c = 0.4816351732736450...
verdict_allk.json   overall HOLDS   items A, B, C, C_all, D, instrument: true
                    c: (2,11) 0.481635173273645...  (4,5) 0.485523473673995...  (6,3) 0.487714949073816...
                       (8,2) 0.489315419948336...  (10,2) 0.488208025989519...  (12,1) 0.492007668233039...   c_all = c(12,1), radius about 4e-77
verdict_unif0.json  overall HOLDS   min d1 = 0.00194645647108885...  at tau = 0, x = 0   (true pull minus log Q - psi(19/2), curve 11a)
```
| output file | sha256 |
|---|---|
| uni/cc/cc_results.json | 54ecb08ce7e3b9b8f1a50480ad6c50a475a77b816ed12250577d79cbfea2ee90 |
| uni/cc/verdict_cc.json | f14f3d76a24547b31aa066dc80c812bda64ba1869e49539aa917ed5bb9cd333d |
| uni/cc_allk/allk_results.json | be8239831e1286f15331cb0bcdbcb0d81ec18b06f084165879af7ea89c89f9c0 |
| uni/cc_allk/verdict_allk.json | fd7ae570c23dc6dffe09d1b01241289934a8353c2f178212ba22528fcf3a76d5 |
| uni/unif0/results_unif0.json | 9f93c1fd2f9925ecd12ae6ba7378aa6d8c935f44d6a15f9d6471945f90e75071 |
| uni/unif0/verdict_unif0.json | a2483d7438f297ef893823a054df7127a4127d652c990edb4f5e65fe6a439fc9 |
| uni/unif0/results_unif0_plant.json (planted-error run; read by verdict_unif0.py) | 3209b3a182c197f71ee95d1f85da0af8ab0a4bf03f1377a6dace268b08a33aca |
| uni/cc/cc_controls.json | 1d568a8e38158a831d66b3d44eb37dec291516afcd5b32cdffff8a571c3ce138 |
| uni/cc_allk/allk_controls.json | 906f3dd92628c47be762b66460030862c339e04cf086fb61472645af63c1dbed |
| uni/cc_allk/allk_controls_PLANT.json | 08ffd0bace346e89575e1de4e5f5fd6ffd55d2a70d7e998f200a96c699eed135 |

Margins: the per-case thresholds sealed in advance were 0.48164, 0.48553, 0.48772, 0.48932, 0.48821, 0.49201. The certified values sit 4.8e-6, 6.5e-6, 5.0e-6, 4.5e-6, 1.9e-6 (smallest, k = 10) and 2.3e-6 below them.
These margins come only from rounding the thresholds to five decimals; the certified radii are about 1e-76.

**Controls that had to respond, and did.**
- Positive control: the all-weight instrument reproduces the sealed weight-2 run string for string (e_G, e_D, e_R, c).
- Negative control: Gamma shift 17/2 (below the proved range) gives a strictly larger e_G than 19/2.
- Planted errors, weight-2 bar: halving the Gaussian exponent B in the error integrals moves every cross-checked value by more than 1 percent.
- Planted errors, all-weight bar: `halfB` flips check B.2 (384 of 384 cells violated at five shifts); `noQ17` (drop the factor Q^-17) flips A.3; `noshift` (psi(19/2) in place of psi(a)) pushes c above threshold in five of six cases (the weight-2 case is unchanged by construction).
- Evidence bar: a null at height 2 (the comparator is not tight there: 100 of 121 points with deviation > 0.1), 600 random coefficient sequences obeying only Deligne's bound (all above the sealed floor -0.02 (minimum -0.00258)), exact toy models, and a planted error (dropping Dirichlet terms: none of 5 points certifies).

### C5. Independent checkers

Three independent second implementations, each working from the written definitions and forbidden from reading the first seat's code and result files. None was fully blind, and each disclosed what it saw: the weight-2 evidence seat saw no target values; the weight-2 constants seat saw the sealed thresholds and canaries; the all-weight seat read the certified weight-2 constants (in the lemma text) and the hand c-values before computing. Their reports open with a disclosure of what they saw.

| seat | covers | formulation | agreement | report sha256 |
|---|---|---|---|---|
| uni/seatB_unif0/REPORT.md | BAR-UNIF0 | coefficients by point counting; Mellin/incomplete-Gamma route and a Taylor-in-heat route, no Fourier kernel | all compared balls overlap, 0 disagreements | 810d4800a3709ee6ee2f02e6fb5089228352d14e7ebd0c2c6ce2900631e6d6a3 |
| uni/seatB_cc/REPORT.md | BAR-CC | own tau grid (720 cells), own quadrature of the error integrals | e_G 0.0034194, e_D 0.0032341, e_R 1.09e-28: each an upper bound for the same supremum, each below the sealed threshold and consistent with the first seat's 0.0034368, 0.0032346, 1.37e-28; c at the budget e_L = 0.01 identical (0.481635173273645...) | 6b04d43e59fe69a7b72050f9428494d99b36b1119812f961e1623c2c4c02f999 |
| uni/seatB_allk/REPORT.md | BAR-ALLK | formulas re-derived independently (no disagreement); polygamma through Hurwitz zeta; monotonicity on 26 heat times x 9 shifts; Delta's true pull from Ramanujan's tau(n) | all six c balls reproduced to about 75 digits; monotonicity in the shift strict at every point; Delta's true pull above the floor at x = 0, 1, 3, 10 (excess +0.00069 at x = 0) | f4ff42db5bf0817b6d3dfb8f118ce2fd398f292e263c599043a0935b4a28ff7c |

Their own planted errors (wrong product index, psi(a-1), doubled p1, tau(2) = -23) each moved the affected output.
What they do not cover: the written proof itself (that is the referee seats' job); the external inputs (Deligne, Atkin-Lehner, de Bruijn's theorem, the LMFDB levels); the independent seats share the library (Arb) with the first seat.
The independent seat also found that an uncertified float table for e_G in a working document sits 0.8 to 7.3 percent above the pointwise values; that table is not used anywhere.

### C6. Known weak points

1. **Atkin-Lehner theory is cited, not opened.** Only |eps| = 1 and real coefficients are used. A reader should check the functional equation in a standard reference.
2. **All weights k >= 12 rest on a monotonicity argument** (psi increasing; error factors decreasing in the Gamma shift), read by one referee seat and spot-checked numerically to shift 201/2. It is short, and it is the step that turns six computations into a statement about infinitely many weights.
3. **The strip bound by the maximum principle** (proof section 7.5(b)) is new in this work; one referee seat read it (holds, with a wording fix now applied) and checked it numerically for Delta (ratio at most 0.18 against the claimed 1).
4. **One substitution, refereed by referee7 (HOLDS):** in Proposition Z' the crude strip bound is now taken from that same maximum-principle claim instead of a contour shift. Only existence of a zero-free region far out is used.
5. **Refereeing is internal.** Six strict internal reports; no external referee.
6. **Prior art is a search floor.** Gate OPEN as of 2026-12-16 for the all-weight bound, for Delta and per weight; that is absence in arXiv, Zenodo and citation trails, not proof of absence.

## Methods and review status

The theorem is a written proof plus certified computation. The proof text, the computation specs, the instruments,
the independent second implementations and the strict referee reports were produced with AI assistance, working under
sealed, pre-registered pass/fail bars and directed by the authors. The proof was read by seven internal strict referee
rounds (six on the mathematics, no item left broken, and one on this release text, whose fixes are applied). It has not
been externally refereed: not yet reviewed by a human expert. No step is kernel-checked in a proof assistant.

## Open doors

- **Is "real coefficients" the true hypothesis, not "trivial character".** The proof uses the character only through real
  coefficients and the functional equation (Part II, sections 11 and 12). Newforms with a quadratic character and real
  coefficients (CM forms, for example) may then be covered by the same argument, in odd weight too. *Status:* open as far as our dated search found (2026-12-17; arXiv and Zenodo, de Bruijn-Newman with
  nebentypus, newform, Hecke character, CM form). *Start here:* Part II, section 11 (where the root number enters) and
  `uni/cc_allk/cc_allk_run.py`, whose section C formulas take a weight and a level. *Ceiling:* a corrected hypothesis and
  a per-weight table for CM forms, with numbers close to the present ones.
- **How much failure of the Ramanujan bound can the method absorb.** The unknown coefficients enter only through
  |lambda(n)| <= d(n) at Re s = 9 (Part II, section 7.3). Allowing d(n) n^theta gives a largest tolerated theta; whether
  the best exponent proved for Maass forms sits below it is the test. A hand estimate for the first level-1
  Maass form gives about 0.4937 (UNTESTED). *Status:* open as far as our dated search found (2026-12-17; arXiv and
  Zenodo, de Bruijn-Newman with Maass). *Start here:* the certified e_D = 0.0032346 in `uni/cc/verdict_cc.json` and the
  sum of Part II, section 7.3. *Ceiling:* a tolerance exponent and a first statement for Maass forms near 0.49.
- **Symmetric powers of level-one forms, and a degree ceiling.** Sym^m of a level-one form has conductor 1; each step in
  m adds a Gamma factor (more pull) but the coefficient bound grows like the (m+1)-fold divisor function (more noise).
  At some degree the noise should win. (Correction, 2026-12-17: true only at a fixed measuring height; with the height rising with the degree the noise did not take over up to m = 20000. See [debruijn-newman-delta-powers](https://github.com/Hashirama1337s/debruijn-newman-delta-powers#a-correction-to-our-earlier-release).) *Status:* open as far as our dated search found (2026-12-17; arXiv and Zenodo,
  de Bruijn-Newman with symmetric power). *Start here:* the tail sums of Part II, section 7.3 with d replaced by
  d_{m+1}. *Ceiling:* a threshold degree and a few small-degree bounds, the first beyond degree 2 by this route.
- **Hilbert modular forms: from a conductor floor to a discriminant floor.** Over a totally real field of degree n the
  L-function has n equal Gamma factors and its conductor carries the field discriminant, which is bounded below. The worst
  case would move from the smallest level to the smallest discriminant. *Status:* open as far as our dated search found
  (2026-12-17; arXiv and Zenodo, de Bruijn-Newman with Hilbert modular). *Start here:* Part II, section 8 (the worst case
  of a family) and the same tail sums with d_n. *Ceiling:* a bound per field degree, certified first for real quadratic
  fields.
- **Complex Dirichlet characters, through the character and its mirror.** For a complex character chi the product
  L(s, chi) L(s, conj chi) has real coefficients bounded by d(n) and sits inside the recipe of this paper; whether a bound
  for the pair bounds each factor is the open step. *Status:* open as far as our dated search found (2026-12-17; arXiv,
  Newman constant with Dirichlet; real characters are done by Freire et al. and by Murphy). *Start here:* Part II,
  sections 6 and 7 with the Gamma factor of a degree-1 pair. *Ceiling:* a bound for every primitive Dirichlet character,
  or a clear statement of what the pair alone gives.

## References

Each entry says how it was read. "Opened" means we read the cited statement at the locator given; "read at abstract
level" means only the abstract or record description was read.

1. N. G. de Bruijn, "The roots of trigonometric integrals", Duke Math. J. 17 (1950) 197-226. Theorem 13, used as stated
   in [3], Theorem 3 (opened there).
2. H. Ki, Y.-O. Kim, J. Lee, "On the de Bruijn-Newman constant", Adv. Math. 222 (2009) 281-306,
   doi:10.1016/j.aim.2009.04.003. Opened: Section 6, pp. 302-303.
3. A. Dobner, "A proof of Newman's conjecture for the extended Selberg class", arXiv:2005.05142. Opened: Theorem 3 and the
   abstract ("all of these constants are nonnegative").
4. D. H. J. Polymath, "Effective approximation of heat flow evolution of the Riemann xi function, and a new upper bound for
   the de Bruijn-Newman constant", arXiv:1904.12438. Opened: Theorem 3.2, Proposition 3.1, equations (29)-(30).
5. M. Planat, "Collective Contraction in the de Bruijn-Newman Heat Flow: Off-Zero Logarithmic Derivatives and Certified
   Barrier Refinements", arXiv:2609.37164 (preprint, 2026). Opened: Theorem 2.1, Corollary 2.2, Proposition 2.3.
6. R. Freire, C. Gonzalez-Riquelme, C. Munoz, F. Poblete, V. Salinas, "Upper Bounds on the de Bruijn-Newman constant for
   Dirichlet L-functions with primitive real-valued characters", arXiv:2610.27343 (preprint, 2026). Opened (v1):
   Lemma 3.3 and its proof (p. 15), Theorem 2.7 (p. 8); v2 read at abstract level.
7. P. W. Murphy, Zenodo record 23931764, version 2.1.0 (2026-11-03). Read at abstract level (record description).
8. P. Deligne, "La conjecture de Weil. I", Publ. Math. IHES 43 (1974) 273-307. Theorem 8.2; statement opened (p. 302).
9. A. O. L. Atkin, J. Lehner, "Hecke operators on Gamma_0(m)", Math. Ann. 185 (1970) 134-160. Cited, not opened; only
   |eps| = 1 and real Hecke eigenvalues are used.
10. C. Breuil, B. Conrad, F. Diamond, R. Taylor, "On the modularity of elliptic curves over Q: wild 3-adic exercises",
    J. Amer. Math. Soc. 14 (2001) 843-939, doi:10.1090/S0894-0347-01-00370-8. Read at abstract level.
11. X.-J. Yang, "Analysis of Hasse-Weil L-function and associated entire functions applied in mathematical physics",
    Int. J. Geom. Methods Mod. Phys. (2024), doi:10.1142/s0219887824503079; and Fractals (2024),
    doi:10.1142/s0218348x23401229. Read at abstract level.
12. B. Liu, arXiv:2612.00545 and arXiv:2612.21460 (preprints, 2026). Read at abstract level.
13. The LMFDB Collaboration, the L-functions and modular forms database, newform data (API query of 2026-12-17): the
    newforms 11.2.a.a, 5.4.a.a, 3.6.a.a, 2.8.a.a, 2.10.a.a. Opened.
14. NIST Digital Library of Mathematical Functions, sections 5.11 (Stirling's formula and its remainder bound) and 5.15.
    Opened (5.11).
15. Moki & Julio, "A heat dial for zeros: a proven de Bruijn-Newman bound below 1/2 for the L-function of the elliptic
    curve 11a", doi:10.5281/zenodo.24668062. Our earlier per-curve bound.
16. Moki & Julio, "Explicit de Bruijn-Newman bounds below 1/2 in degree 2, and a product lemma for Dedekind zeta
    functions", doi:10.5281/zenodo.23794431. Our earlier degree-2 bounds.
