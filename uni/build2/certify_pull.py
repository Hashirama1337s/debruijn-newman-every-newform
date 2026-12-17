"""UNI raid, BUILD seat round 2 (2026-12-16).  certify_pull.py: Arb instrument for DESIGN-UNIFORM.md sections 2-4.

Quantities (all balls; ctx.prec set once below):
 (a) pull   : L_eta(tau, x) = -Im H_tau'/H_tau (x + i eta) for the 11a newform, by TWO independent methods:
              KERNEL    = ../../cert/cert_core_ec.py (trapezoid on the shifted contour, certified quadrature and
                          node-tail bounds; imported read-only, ECDBN_FORM=11a), Block(tau, xb, ymax=eta, K=1);
              DIRICHLET = 2 L_eta = Re (Lambda_tau'/Lambda_tau)(s), s = (1+eta)/2 + i x/2, with
                          Lambda_tau(s)/Q^s = (pi tau)^{-1/2} int e^{-r^2/tau} Q^r Gamma(w+r) L(s+r) dr, w = s+1/2,
                          Lambda_tau'(s)/Q^s = (2/tau) (pi tau)^{-1/2} int r e^{-r^2/tau} (same) dr,
                          main part r in [-R, r_hi], n <= Nm (acb.integral, Dirichlet polynomial inside the integrand),
                          certified bounds for: n > Nm (|lambda(n)| <= d(n), Abel), r > r_hi (real Gamma majorant + Mills),
                          r < -R (the strip-reaching part; see remainder_bound()).  tau = 0: 2L = log Q + Re psi(w) + Re L'/L(s).
              plus the certified x- and tau-Lipschitz data from the zero sum (lipschitz()).
 (b) gamma  : Re M - log Q - psi(a), M = (2/tau) K_1(1)/K_0(1), K_j(1) = (pi tau)^{-1/2} int_{-R}^inf r^j e^{-r^2/tau} Q^r Gamma(a+iT+r) dr.
 (c) consts : G0 = Lcal0/eta0 - 2/(eta0^2-1), c = log(1+2 G0)/(4 G0).
 (d) seq    : random multiplicative |lambda(p)| <= 2 (Chebyshev on prime powers, seeded) and the 11a a_2-flip, through the
              DIRICHLET truncated functional (no functional equation -> no r < -R part; reported as 'truncated').
 (e) toy    : cos z, z^2+1, flowed quartics: exact L, Lemma C1 identity, Lemma C2 inequality.
Run only under memcap:  py -3.11 <MEMCAP> 8 py -3.11 certify_pull.py --points P.json --out R.json
"""
import sys
sys.dont_write_bytecode = True
import os, json, math, time, hashlib, argparse, traceback, random
from fractions import Fraction
from flint import arb, acb, ctx

ctx.prec = 128

SCRIPT = os.path.abspath(__file__)
CERT_DIR = "../../cert"
PI = arb.pi()
ONE, HALF, ZERO = arb(1), arb(1) / 2, arb(0)
ZETA2SQ = (PI ** 2 / 6) ** 2


class NotCertified(Exception):
    pass


def q(s):
    f = Fraction(str(s))
    return arb(f.numerator) / f.denominator


def up(x):
    return arb(x.upper())


def lo(x):
    return arb(x.lower())


def S(x):
    return x.str(radius=True)


def flo(x):
    l = lo(x); f = float(l.mid())
    while arb(f) > l:
        f = math.nextafter(f, -math.inf)
    return f


def fup(x):
    u = up(x); f = float(u.mid())
    while arb(f) < u:
        f = math.nextafter(f, math.inf)
    return f


def errball(radius):
    """complex ball centred at 0 with |re|,|im| <= radius (radius: nonnegative arb)"""
    r = up(radius)
    return acb(arb(0, r), arb(0, r))


def acb_abs_upper(z):
    return up(abs(z))


# ------------------------------------------------------------------------------------------------------------
# coefficients
# ------------------------------------------------------------------------------------------------------------
def coeffs_11a(M):
    """a_n of eta(z)^2 eta(11z)^2 = q prod (1-q^n)^2 (1-q^{11n})^2, n = 1..M (exact integers)"""
    P = [0] * (M + 1)
    P[0] = 1
    def mul_factor(P, m):          # multiply by (1 - q^m), truncated at degree M-1
        for i in range(M, m - 1, -1):
            P[i] -= P[i - m]
    for n in range(1, M + 1):
        for _ in range(2):
            mul_factor(P, n)
        if 11 * n <= M:
            for _ in range(2):
                mul_factor(P, 11 * n)
    return [None] + [P[n - 1] for n in range(1, M + 1)]   # a_n = coefficient of q^n = P[n-1]


def lambdas_11a(M, flip2=False, drop=False):
    a = coeffs_11a(M)
    lam = [None]
    for n in range(1, M + 1):
        v = arb(a[n]) / arb(n).sqrt()
        if flip2:
            m, k = n, 0
            while m % 2 == 0:
                m //= 2; k += 1
            if k % 2:
                v = -v
        if drop and n >= 2:
            v = ZERO
        lam.append(v)
    return lam


def primes_upto(M):
    s = [True] * (M + 1); s[0] = s[1] = False
    for i in range(2, int(M ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = [False] * len(s[i * i::i])
    return [i for i in range(M + 1) if s[i]]


def lambdas_random(M, seed):
    """multiplicative: lambda(p) = uniform[-2,2] (seeded, exact double), lambda(p^k) by the Chebyshev/Hecke rule
    lambda(p^k) = lambda(p) lambda(p^{k-1}) - lambda(p^{k-2}); |lambda(n)| <= d(n)."""
    rng = random.Random(seed)
    lp = {}
    for p in primes_upto(M):
        lp[p] = rng.uniform(-2.0, 2.0)
    lam = [None, ONE]
    record = {str(p): lp[p] for p in sorted(lp)[:10]}
    for n in range(2, M + 1):
        m, v = n, ONE
        for p in sorted(lp):
            if p * p > m:
                break
            if m % p == 0:
                k = 0
                while m % p == 0:
                    m //= p; k += 1
                v = v * cheb(arb(lp[p]), k)
        if m > 1:
            v = v * arb(lp[m])
        lam.append(v)
    return lam, record


def cheb(l, k):
    a0, a1 = ONE, l
    if k == 0:
        return a0
    for _ in range(k - 1):
        a0, a1 = a1, l * a1 - a0
    return a1


# ------------------------------------------------------------------------------------------------------------
# divisor-sum tails (Abel with D(u) <= u(1 + log u))
# ------------------------------------------------------------------------------------------------------------
def tail_d(sig, M):
    """upper bound of sum_{n > M} d(n) n^{-sig}, sig > 1"""
    M = arb(M); lM = M.log(); s1 = sig - 1
    return up(sig * M ** (1 - sig) * ((1 + lM) / s1 + 1 / s1 ** 2))


def tail_dlog(sig, M):
    """upper bound of sum_{n > M} d(n) log(n) n^{-sig}, sig > 1, M >= 3"""
    M = arb(M); lM = M.log(); s1 = sig - 1
    J1 = M ** (1 - sig) * (lM / s1 + 1 / s1 ** 2)
    J2 = M ** (1 - sig) * (lM ** 2 / s1 + 2 * lM / s1 ** 2 + 2 / s1 ** 3)
    return up(sig * (J1 + J2))


# ------------------------------------------------------------------------------------------------------------
# DIRICHLET evaluator
# ------------------------------------------------------------------------------------------------------------
class Dirichlet:
    def __init__(self, lam, logQ, R=7, cell=arb(1) / 20, remainder=True):
        self.lam = lam
        self.M = len(lam) - 1
        self.logn = [None] + [arb(n).log() for n in range(1, self.M + 1)]
        self.logQ = logQ
        self.Q = logQ.exp()
        self.R = R
        self.cell = cell
        self.remainder = remainder    # True only for a genuine L-function with |Lambda(s)| = |Lambda(1-s)| (11a)

    def Dpoly(self, u):
        tot = acb(0)
        for n in range(1, self.M + 1):
            l = self.lam[n]
            if l == 0:
                continue
            tot += l * (-(u * self.logn[n])).exp()
        return tot

    def tau0(self, eta, x):
        sig1 = (1 + eta) / 2
        s = acb(sig1, x / 2)
        w = s + HALF
        Lm = acb(0); Lp = acb(0)
        for n in range(1, self.M + 1):
            t_ = self.lam[n] * (-(s * self.logn[n])).exp()
            Lm += t_
            Lp -= t_ * self.logn[n]
        Lm += errball(tail_d(sig1, self.M))
        Lp += errball(tail_dlog(sig1, self.M))
        twoL = self.logQ + w.digamma().real + (Lp / Lm).real
        return twoL, dict(method="tau=0 Dirichlet: log Q + Re psi(w) + Re L'/L(s)", n_tail_bound_L=S(tail_d(sig1, self.M)))

    def _choose_rhi(self, a, tau, j, rG_abs):
        """r_hi with  (pi tau)^{-1/2} zeta(2)^2 int_{r_hi}^inf r^j e^{-r^2/tau} Q^r Gamma(a+r) dr * |1/Gamma(w)| <= 1e-45.
        Bound: log Gamma(x) <= x log x (x >= 1: Gamma(x) <= x^x); f(r) = (a+r)log(a+r)/r^2 decreasing for r>0 when
        log(a+r) >= 1; r^j Q^r <= e^{beta r}, beta = |log Q| + j; gamma = 1/tau - f(r_hi) > 0, r_hi >= 2 beta/gamma:
        integrand <= e^{-gamma r^2/2}, int_{r_hi}^inf <= e^{-gamma r_hi^2/2}/(gamma r_hi)."""
        beta = abs(self.logQ) + j
        for rh in [10, 14, 20, 28, 40, 56, 80, 112, 160]:
            r = arb(rh)
            if not ((a + r).log() >= 1):
                continue
            f = (a + r) * (a + r).log() / r ** 2
            gam = 1 / tau - f
            if not (gam > 0 and r >= 2 * beta / gam):
                continue
            bound = (PI * tau).rsqrt() * ZETA2SQ * (-(gam * r * r) / 2).exp() / (gam * r) * rG_abs
            if bound <= arb(10) ** -45:
                return rh, up(bound)
        raise NotCertified("r_hi ladder exhausted")

    def remainder_bound(self, sig1, T, tau, j, rG_abs):
        """upper bound of (pi tau)^{-1/2} int_{-inf}^{-R} |r|^j e^{-r^2/tau} |Lambda(s+r)|/Q^{sig1} dr / |Gamma(w)|.
        |Lambda(s')| bounds (11a, |lambda(n)| <= d(n), |Lambda(s)| = |Lambda(1 - s)| (eps = +-1), real coefficients):
         -1 <= Re s' <= 2 : |Lambda(s')| <= Q^2 zeta(2)^2 |Gamma(s' + 7/2)|  (Phragmen-Lindelof for Lambda(s)/Gamma(s+7/2) on the
                           strip; on Re = 2: |Lambda| <= Q^2 zeta(2)^2 |Gamma(5/2+iT)| and |Gamma(11/2+iT)| >= 39.375 |Gamma(5/2+iT)|;
                           on Re = -1: |Lambda(-1+iT)| = |Lambda(2+iT)|, |Gamma(5/2+iT)| exactly; Lambda bounded on the strip).
         Re s' < -1      : |Lambda(s')| = |Lambda(1-s')| <= Q^{1-Re s'} zeta(2)^2 |Gamma(3/2 - Re s' + iT)|.
        Cells of width self.cell on [-R_far, -R] (|Gamma| from acb.gamma on the cell ball); r < -R_far: Gamma(x) <= x^x with
        x <= rho (needs 3/2 - sig1 <= 0), log(rho)/rho decreasing, Mills."""
        R = arb(self.R)
        Q = self.Q
        pref = (PI * tau).rsqrt()
        Tb = arb(T)
        for Rf in [20, 28, 40, 56, 80, 112, 160]:
            rho = arb(Rf)
            if not (arb(3) / 2 - sig1 <= 0 and rho.log() >= 1):
                raise NotCertified("remainder far-tail preconditions")
            gam = 1 / tau - rho.log() / rho
            beta = abs(self.logQ) + j
            if not (gam > 0 and rho >= 2 * beta / gam):
                continue
            # integrand <= Q^{1 - sig1} zeta^2 e^{-rho^2/tau + rho log rho + beta rho} / Q^{sig1}
            far = pref * ZETA2SQ * Q ** (1 - 2 * sig1) * (-(gam * rho * rho) / 2).exp() / (gam * rho) * rG_abs
            if far <= arb(10) ** -45:
                break
        else:
            raise NotCertified("R_far ladder exhausted")
        tot = ZERO
        r = -R
        while r > -rho:
            r0 = r - self.cell
            ball = r0.union(r)
            sp = sig1 + ball                      # Re s' on the cell
            sup_e = up((-(ball * ball) / tau).exp())   # enclosure over the cell (valid also if the cell meets r >= 0)
            sup_rj = up(abs(ball) ** j)
            if sp.upper() >= -1:                  # strip bound (cell may straddle -1: take max of both)
                g1 = acb(sp + arb(7) / 2, Tb).gamma()
                b1 = up(Q ** 2 * ZETA2SQ * acb_abs_upper(g1))
            else:
                b1 = ZERO
            if sp.lower() < -1:
                xx = arb(3) / 2 - sp
                g2 = acb(xx, Tb).gamma()
                b2 = up(Q ** (1 - sp) * ZETA2SQ * acb_abs_upper(g2))
            else:
                b2 = ZERO
            lam_sup = b1.max(b2)
            tot += up(self.cell * sup_rj * sup_e * lam_sup / Q ** sig1)
            r = r0
        return up(pref * tot * rG_abs + far), Rf

    def ntail_bound(self, sig1, T, tau, j, rhi, rG_abs):
        """upper bound of (pi tau)^{-1/2} int_{-R}^{r_hi} |r|^j e^{-r^2/tau} Q^r |Gamma(w+r)| sum_{n > Nm} d(n) n^{-(sig1+r)} dr / |Gamma(w)|"""
        pref = (PI * tau).rsqrt()
        Tb = arb(T)
        a = sig1 + HALF
        tot = ZERO
        r = arb(-self.R)
        rh = arb(rhi)
        while r < rh:
            r1 = r + self.cell
            ball = r.union(r1)
            sup_e = (-(ball * ball) / tau).exp()
            sup_rj = abs(ball) ** j
            g = acb(a + ball, Tb).gamma()
            val = sup_rj * sup_e * (ball * self.logQ).exp() * acb_abs_upper(g) * tail_d(sig1 + r, self.M)
            tot += up(self.cell * val)
            r = r1
        return up(pref * tot * rG_abs)

    def pull(self, eta, x, tau):
        """returns (2 L ball, info)"""
        if tau == 0:
            return self.tau0(eta, x)
        sig1 = (1 + eta) / 2
        if len(self.lam) > 2:
            # main part exactly down to Re(s+r) = 2 (design: R = 7 at eta = 17); strip bound applies below
            self.R = sig1 - 2
        T = x / 2
        s = acb(sig1, T)
        w = s + HALF
        a = sig1 + HALF
        rG = w.rgamma()
        rG_abs = acb_abs_upper(rG)
        logQ = self.logQ
        pref = (PI * tau).rsqrt()
        info = {}
        As = []
        for j in (0, 1):
            rhi, rt = self._choose_rhi(a, tau, j, rG_abs)
            def f(r, analytic, j=j):
                return r ** j * (-(r * r) / tau + r * logQ).exp() * (w + r).gamma() * rG * self.Dpoly(s + r)
            I = pref * acb.integral(f, -self.R, rhi, rel_tol=arb(2) ** -70, abs_tol=arb(2) ** -120)
            if not (I.real.is_finite() and I.imag.is_finite()):
                raise NotCertified("acb.integral not finite")
            nt = self.ntail_bound(sig1, T, tau, j, rhi, rG_abs)
            err = rt + nt
            info["j%d" % j] = dict(r_hi=rhi, r_tail=S(rt), n_tail=S(nt))
            if self.remainder:
                rb, Rf = self.remainder_bound(sig1, T, tau, j, rG_abs)
                err = err + rb
                info["j%d" % j].update(remainder_r_lt_minusR=S(rb), R_far=Rf)
            As.append(I + errball(err))
        twoL = ((2 / tau) * As[1] / As[0]).real
        info["method"] = "Dirichlet+Gaussian (" + ("complete: r < -R bounded" if self.remainder else "TRUNCATED at r >= -R") + ")"
        return twoL, info


# ------------------------------------------------------------------------------------------------------------
# KERNEL evaluator (cert_core_ec.py, read-only import)
# ------------------------------------------------------------------------------------------------------------
_CC = None
_BLOCKS = {}


def cc_module():
    global _CC
    if _CC is None:
        os.environ["ECDBN_FORM"] = "11a"
        sys.path.insert(0, CERT_DIR)
        import cert_core_ec as cc
        _CC = cc
    return _CC


def mp_to_arb(m):
    p, qq = m.as_integer_ratio()
    return arb(int(p)) / arb(int(qq))


def kernel_pull(tau_str, eta, x, xb, conj=False):
    """returns (L ball, |F| upper, info) with F = H'/H at z = x + i eta (or conj z if conj: plant)."""
    cc = cc_module()
    fr = Fraction(str(tau_str))
    key = (fr, xb, eta)
    t0 = time.time()
    if key not in _BLOCKS:
        _BLOCKS[key] = cc.Block(fr.numerator, fr.denominator, float(xb), float(eta), K=2)
    B = _BLOCKS[key]
    tb = time.time() - t0
    from gmpy2 import mpc
    yy = -eta if conj else eta
    out = B.evaluate(cc.ball(mpc(x, yy)))
    def tob(bl):
        m, r = bl
        re, im = mp_to_arb(m.real), mp_to_arb(m.imag)
        rr = arb(r) * (1 + arb(2) ** -40)
        return acb(re + arb(0, up(rr)), im + arb(0, up(rr)))
    H, H1, H2 = tob(out[0]), tob(out[1]), tob(out[2])
    F = H1 / H
    Lb = -F.imag
    info = dict(block=dict(U=B.U, h=B.h, n_nodes=B.n_nodes, delta=B.delta, qerr=B.qerr[:2], terr=B.terr[:2],
                           ymax=eta, xb=xb, build_s=round(tb, 2)),
                tail_conditions="Block() constructed: _choose_U / majorant kappa >= 1 checks passed (they raise otherwise)")
    return Lb, F, H1, H, H2, info


# ------------------------------------------------------------------------------------------------------------
# Lipschitz data from the zero sum (strip |Im rho| <= sqrt(1-2tau) <= 1, PROOF-UNI (1) and I5)
# ------------------------------------------------------------------------------------------------------------
def lipschitz(Lb, Fabs, eta):
    """|dL/dx| <= sum 1/|z-rho|^2 <= L/(eta-1);  |d^2L/dx^2| <= 2 sum 1/|z-rho|^3 <= 2L/(eta-1)^2;
    |dL/dtau| = |Im d/dz(H''/H)| <= |F''| + 2|F||F'| <= 2L/(eta-1)^2 + 2|F| L/(eta-1)   (d_tau H = -H'').
    Grid in x with step h: on [x_i, x_i+h], L >= min(L_i, L_i+1) - (h^2/8) * 2 Lmax e^{h/(eta-1)}/(eta-1)^2."""
    e1 = arb(eta) - 1
    Lu = up(Lb)
    out = dict(dLdx_max=fup(Lu / e1), d2Ldx2_max=fup(2 * Lu / e1 ** 2), dLdtau_max=fup(2 * Lu / e1 ** 2 + 2 * Fabs * Lu / e1))
    for h in [0.25, 0.5, 1.0, 2.0]:
        hb = arb(h)
        loss = hb * hb / 8 * 2 * Lu * (hb / e1).exp() / e1 ** 2
        out["x_grid_loss_h=%g" % h] = fup(loss)
    return out


# ------------------------------------------------------------------------------------------------------------
# Gamma-only function (b)
# ------------------------------------------------------------------------------------------------------------
def gamma_only(logQ, T, tau, a, R=7, plant=False):
    D = Dirichlet([None, ONE], logQ, R=R, remainder=False)
    w = acb(a, T)
    rG = w.rgamma(); rG_abs = acb_abs_upper(rG)
    pref = (PI * tau).rsqrt()
    Ks = []
    for j in (0, 1):
        rhi, rt = D._choose_rhi(a, tau, j, rG_abs)
        jj = 0 if (plant and j == 1) else j
        def f(r, analytic, jj=jj):
            return r ** jj * (-(r * r) / tau + r * logQ).exp() * (w + r).gamma() * rG
        I = pref * acb.integral(f, -R, rhi, rel_tol=arb(2) ** -70, abs_tol=arb(2) ** -120)
        Ks.append(I + errball(rt))
    M = (2 / tau) * Ks[1] / Ks[0]
    return M.real - logQ - arb(a).digamma(), M


# ------------------------------------------------------------------------------------------------------------
# toys (e)
# ------------------------------------------------------------------------------------------------------------
def poly_flow(coef, tau):
    """coef: list c_k of H_0 = sum c_k z^k (arb). H_tau = exp(-tau d^2) H_0 = sum_m (-tau)^m H^{(2m)}/m!"""
    def deriv(c):
        return [c[k] * k for k in range(1, len(c))]
    out = [ZERO] * len(coef)
    cur = list(coef); m = 0; fac = ONE
    while cur:
        for k, ck in enumerate(cur):
            out[k] += (-tau) ** m / fac * ck
        cur = deriv(deriv(cur)) if len(cur) > 2 else []
        m += 1; fac *= m
    return out


def peval(c, z):
    acc = acb(0)
    for ck in reversed(c):
        acc = acc * z + ck
    return acc


def pder(c):
    return [c[k] * k for k in range(1, len(c))]


def quartic_even_roots(c):
    """roots of c4 z^4 + c2 z^2 + c0 (c1 = c3 = 0)"""
    c0, c2, c4 = c[0], c[2], c[4]
    disc = acb(c2 * c2 - 4 * c4 * c0).sqrt()
    Zs = [(-c2 + disc) / (2 * c4), (-c2 - disc) / (2 * c4)]
    rts = []
    for Z in Zs:
        r = acb(Z).sqrt()
        rts += [r, -r]
    return rts


def toy_cos(eta, xs):
    res = []
    e = arb(eta)
    for x in xs:
        z = acb(arb(x), e)
        L = -(-(z.tan())).imag         # H'/H = -tan z for H = e^tau cos z (tau-free)
        closed = (2 * e).sinh() / ((2 * arb(x)).cos() + (2 * e).cosh())
        res.append(dict(x=x, L=S(L), closed_form=S(closed), agree=bool((L - closed).contains(0))))
    tanh = e.tanh()
    return dict(model="cos z", eta=eta, points=res, tanh_eta=S(tanh),
                note="L = tanh(eta) holds at x = 0 (the minimum over x); in general L = sinh 2eta/(cos 2x + cosh 2eta)")


def toy_poly(name, coef0, taus, eta_factors=(arb(5).sqrt(), 2 * arb(5).sqrt(), arb(10))):
    """C1: d(y^2)/dtau (implicit: dz/dtau = H''/H'(z)) vs -2 - 4 y^2 Gcal; C2: Gcal >= L_eta/eta - 2/(eta^2 - y^2)."""
    out = []
    for tau in taus:
        tb = q(tau)
        c = poly_flow(coef0, tb)
        rts = quartic_even_roots(c) if len(c) == 5 else [acb(-c[0] / c[2]).sqrt(), -acb(-c[0] / c[2]).sqrt()]
        # top zero: largest imaginary part, Re >= 0
        top = max(rts, key=lambda r: (float(r.imag.mid()), float(r.real.mid())))
        y = top.imag
        if not (y > 0):
            out.append(dict(tau=tau, note="all zeros real (or top zero not certified above axis)", zeros=[S(r.real) + " + i" + S(r.imag) for r in rts]))
            continue
        d1, d2 = pder(c), pder(pder(c))
        dz = peval(d2, top) / peval(d1, top)
        lhs = 2 * y * dz.imag
        # external zeros: all except top and conj(top)
        ext = []
        for r in rts:
            if abs(r - top).upper() < 1e-20 or abs(r - top.conjugate()).upper() < 1e-20:
                continue
            ext.append(r)
        Gsum = ZERO
        # pair the externals: real ones singly u/(D+u^2); complex: P_y via (u-v)/(D+(u-v)^2) per member (v signed)
        for r in ext:
            D = (top.real - r.real) ** 2
            v = r.imag
            Gsum += (y - v) / (D + (y - v) ** 2)
        Gcal = Gsum / y
        rhs = -2 - 4 * y * y * Gcal
        c1 = dict(lhs_dy2dtau=S(lhs), rhs_C1=S(rhs), C1_holds=bool((lhs - rhs).contains(0)))
        c2 = []
        for fac in eta_factors:
            eta = fac * y
            z = acb(top.real, eta)
            F = peval(d1, z) / peval(c, z)
            Le = -F.imag
            bound = Le / eta - 2 / (eta * eta - y * y)
            sl = Gcal - bound
            c2.append(dict(eta_over_y=fup(fac), L_eta=S(Le), C2_rhs=S(bound), Gcal=S(Gcal), slack=S(sl),
                           C2_strict_certified=bool(sl > 0),
                           C2_not_violated=bool(sl.upper() >= 0),
                           equality_case_no_external_zeros=(len(ext) == 0)))
        out.append(dict(tau=tau, top_zero=S(top.real) + " + i " + S(y), C1=c1, C2=c2))
    return dict(model=name, results=out)


# ------------------------------------------------------------------------------------------------------------
# items
# ------------------------------------------------------------------------------------------------------------
LOGQ_11 = (arb(11).sqrt() / (2 * PI)).log()


def item_key(it):
    return json.dumps(it, sort_keys=True)


def run_item(it, opts):
    t0 = time.time()
    mode = it["mode"]
    plant = opts.plant_error
    if mode == "pull":
        eta, x, tau = int(it["eta"]), q(it["x"]), it["tau"]
        if ((eta == 17 and arb(0) <= x and x <= 400) or (eta == 2 and arb(0) <= x and x <= 60)) and not opts.allow_sealed:
            raise NotCertified("sealed region (eta = 17, x in [0,400] / eta = 2, x in [0,60]) refused in dev build")
        Nm = int(it.get("Nm", 60))
        res = {}
        LD = LK = None
        # DIRICHLET side (primary: no cancellation at large x)
        try:
            lam = lambdas_11a(Nm, flip2=False, drop=(plant == "drop_dirichlet_terms"))
            D = Dirichlet(lam, LOGQ_11, remainder=True)
            t1 = time.time()
            twoL_D, infoD = D.pull(arb(eta), x, q(tau))
            LD = twoL_D / 2
            res.update(L_dirichlet=S(LD), dirichlet_info=infoD, time_dirichlet_s=round(time.time() - t1, 2))
        except Exception as e:
            res["dirichlet_error"] = repr(e)
        # KERNEL side (cert_core_ec contour-shifted trapezoid; independent cross-check, and the only route at small eta)
        Fabs = None
        if it.get("kernel", True):
            try:
                t1 = time.time()
                LK, F, H1, H, H2, infoK = kernel_pull(tau, eta, float(it["x"]), it.get("xb", 600), conj=(plant == "kernel_conj"))
                Fabs = acb_abs_upper(F)
                res.update(L_kernel=S(LK), kernel_info=infoK, time_kernel_s=round(time.time() - t1, 2))
            except Exception as e:
                res["kernel_error"] = repr(e)
        for nm in ("LD", "LK"):
            v = LD if nm == "LD" else LK
            if v is not None and (not v.is_finite() or float(v.rad()) > 1e-6):
                res[nm + "_unusable"] = "ball not finite or radius > 1e-6: " + S(v)
                if nm == "LD":
                    LD = None
                else:
                    LK = None
        if LD is not None and LK is not None:
            agree = bool((LK - LD).contains(0))
            res.update(kernel_dirichlet_overlap=agree, kernel_minus_dirichlet=S(LK - LD))
            if not agree:
                raise NotCertified("kernel and Dirichlet balls disjoint: %s vs %s" % (S(LK), S(LD)))
            L = LK.intersection(LD)
        elif LD is not None or LK is not None:
            L = LD if LD is not None else LK
        else:
            raise NotCertified("no method produced a ball: %s" % res)
        a = (1 + arb(eta)) / 2 + HALF                       # = eta/2 + 1 = (eta+2)/2 ; w = a + i x/2 = s + 1/2
        d1 = 2 * L - (LOGQ_11 + arb(a).digamma())
        d2 = 2 * L - (LOGQ_11 + acb(a, x / 2).digamma().real)
        rad = float(d1.rad())
        res.update(L=S(L), d1=S(d1), d2=S(d2), d1_radius=rad,
                   d1_ge_minus_0_02=bool(d1 >= -arb(2) / 100))
        if Fabs is not None:
            res["lipschitz"] = lipschitz(L, Fabs, eta)
        res["timing_point_s"] = round(time.time() - t0, 2)
        if not (rad <= 1e-6):
            raise NotCertified("d1 ball radius %.3g > 1e-6 (refused); partial: %s" % (rad, json.dumps(res)[:2000]))
        res["certified"] = True
        return res
    if mode == "seq":
        eta, x, tau = int(it["eta"]), q(it["x"]), it["tau"]
        if ((eta == 17 and arb(0) <= x and x <= 400) or (eta == 2 and arb(0) <= x and x <= 60)) and not opts.allow_sealed:
            raise NotCertified("sealed region refused")
        Nm = int(it.get("Nm", 60))
        if "seed" in it:
            if 1 <= int(it["seed"]) <= 100 and not opts.allow_sealed:
                raise NotCertified("sealed seeds 1-100 refused in dev build")
            lam, rec = lambdas_random(Nm, int(it["seed"]))
            label = dict(seed=it["seed"], lambda_p_first=rec)
        else:
            lam = lambdas_11a(Nm, flip2=bool(it.get("flip2", False)))
            label = dict(sequence="11a", flip2=bool(it.get("flip2", False)))
        D = Dirichlet(lam, LOGQ_11, remainder=False)
        twoL, info = D.pull(arb(eta), x, q(tau))
        a = (1 + arb(eta)) / 2 + HALF
        d1 = twoL - (LOGQ_11 + arb(a).digamma())
        d2 = twoL - (LOGQ_11 + acb(a, x / 2).digamma().real)
        if not (float(d1.rad()) <= 1e-6):
            raise NotCertified("d1 ball radius %.3g > 1e-6 (refused)" % float(d1.rad()))
        return dict(label=label, twoL_truncated=S(twoL), info=info, d1=S(d1), d2=S(d2), d1_radius=float(d1.rad()),
                    d1_ge_minus_0_02=bool(d1 >= -arb(2) / 100), timing_point_s=round(time.time() - t0, 2))
    if mode == "gamma":
        g, M = gamma_only(q(it["logQ"]), q(it["T"]), q(it["tau"]), q(it["a"]), plant=(plant == "gamma_drop_r"))
        return dict(ReM_minus_logQ_minus_psi_a=S(g), M=S(M.real) + " + i " + S(M.imag), ge_minus_0_005=bool(g >= -arb(5) / 1000),
                    timing_point_s=round(time.time() - t0, 2))
    if mode == "consts":
        L0, e0 = q(it["Lcal0"]), q(it["eta0"])
        G0 = L0 / e0 - 2 / (e0 * e0 - 1)
        if not (G0 > 0):
            raise NotCertified("G0 not positive")
        c = (1 + 2 * G0).log() / (4 * G0)
        return dict(G0=S(G0), c=S(c), c_upper=fup(c), eta0_gt_sqrt5=bool(e0 > arb(5).sqrt()))
    if mode == "toy":
        nm = it["model"]
        if nm == "cos":
            return toy_cos(it["eta"], it["xs"])
        if nm == "z2p1":
            return toy_poly("z^2+1", [ONE, ZERO, ONE], it["taus"])
        if nm == "quartic":
            # H0 = (z^2 + 1)(z^2 + c) with c given (c < 0: real pair +-sqrt(-c); c > 0: imaginary pair)
            cc_ = q(it["c"])
            coef = [cc_, ZERO, 1 + cc_, ZERO, ONE]
            return toy_poly("(z^2+1)(z^2+%s)" % it["c"], coef, it["taus"])
        if nm == "z4p4":
            return toy_poly("z^4+4 (zeros +-1+-i)", [arb(4), ZERO, ZERO, ZERO, ONE], it["taus"])
    raise NotCertified("unknown mode")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--points", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--allow_sealed", action="store_true", help="lead only: permit eta=17, x in [0,400] and seeds 1-100")
    ap.add_argument("--plant_error", choices=["drop_dirichlet_terms", "kernel_conj", "gamma_drop_r"], default=None)
    ap.add_argument("--stop_after", type=int, default=0, help="(resume test) stop after this many new items")
    opts = ap.parse_args()
    txt = open(opts.points).read().strip()
    items = json.loads(txt) if txt.startswith("[") else [json.loads(l) for l in txt.splitlines() if l.strip()]
    sha = hashlib.sha256(open(SCRIPT, "rb").read()).hexdigest()
    done = {}
    if opts.resume and os.path.exists(opts.out):
        prev = json.load(open(opts.out))
        if prev.get("instrument_sha256") != sha:
            raise SystemExit("resume refused: instrument hash changed")
        for r in prev["results"]:
            done[item_key(r["item"])] = r
    results = []
    new = 0
    for it in items:
        k = item_key(it)
        if k in done:
            results.append(done[k]); continue
        if opts.stop_after and new >= opts.stop_after:
            break
        t0 = time.time()
        try:
            r = dict(item=it, status="ok", result=run_item(it, opts))
        except Exception as e:
            r = dict(item=it, status="not certified", error=repr(e), traceback=traceback.format_exc())
        r["wall_s"] = round(time.time() - t0, 2)
        r["plant_error"] = opts.plant_error
        results.append(r); new += 1
        print(json.dumps(dict(item=it, status=r["status"], wall_s=r["wall_s"], error=r.get("error"))), flush=True)
        json.dump(dict(instrument=SCRIPT, instrument_sha256=sha, prec_bits=ctx.prec, plant_error=opts.plant_error,
                       results=results), open(opts.out, "w"), indent=1)


if __name__ == "__main__":
    main()
