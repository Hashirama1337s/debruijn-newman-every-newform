# cc_run.py -- BAR-CC build seat. Implements CC-SPEC-sealed.md (sealed 0cd958b9d1) in python-flint arb/acb.
# Definitions: ../proof/LEMMA-L-v2.md. Scored by verdict_cc.py (reads cc_results.json).
#
# Modes (exactly one):
#   --controls        write cc_controls.json (canaries, float cross-checks, planted control, timing probe). No scored run.
#   --full            the scored run -> cc_results.json (only on the lead's GO).
#   --plant           (with --controls internally, or standalone with --full for a planted run): EPS uses B/2 instead of B.
#
# Conventions (CC-SPEC section 0): 256 bits; UP(x) = x.upper(), LO(x) = x.lower(); every scored quantity is an arb ball;
# decimals enter as arb("...") strings or fmpq, never Python floats. Integrals via acb.integral(rel_tol=2^-80, abs_tol=2^-160);
# INSTRUMENT FAIL if any returned radius > 1e-20 (then one retry of the whole run at 512 bits).
# No checkpoint / resume path exists (control (d): nothing to test). Flint objects are never pickled.
import sys, json, time, hashlib, traceback, os
from flint import arb, acb, ctx, fmpq, arb_series
ctx.cap = 16  # only series use: arb_series of length 2 for zeta(9), zeta'(9) (control (a))

HERE = os.path.dirname(os.path.abspath(__file__))
SHA = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()

PLANT = "--plant" in sys.argv

def A(s):
    return arb(s)

def S(x):
    """arb ball -> string with radius (outward-rounded by arb)."""
    return x.str(radius=True)

INF = "[+/- inf]"

class Inst:
    """instrument state for one precision pass"""
    def __init__(self):
        self.maxrad = arb(0)
        self.bad = 0
        self.nint = 0

INST = Inst()

def integ(f, a, b):
    r = acb.integral(f, a, b, rel_tol=arb(2) ** -80, abs_tol=arb(2) ** -160)
    INST.nint += 1
    rad = r.real.rad()
    im = abs(r.imag).upper()
    m = rad if rad > im else im
    if m > INST.maxrad:
        INST.maxrad = arb(m)
    if not (rad <= arb("1e-20")) or not (im <= arb("1e-20")) or not r.real.is_finite():
        INST.bad += 1
    return r.real

# ---------------------------------------------------------------- constants (CC-SPEC section 0)
class K:
    pass

def constants():
    k = K()
    k.a = arb(19) / 2
    k.pi = arb.pi()
    k.Q11 = arb(11).sqrt() / (2 * k.pi)
    k.psia = k.a.digamma()
    k.p1 = acb(k.a).polygamma(1).real
    k.p2 = -acb(k.a).polygamma(2).real
    k.UPp1 = arb(k.p1.upper())
    k.UPp2 = arb(k.p2.upper())
    k.aC = acb(k.a)
    k.LGA = k.aC.lgamma()
    k.psiaC = acb(k.psia)
    k.p1C = acb(k.p1)
    k.p2C = acb(k.p2)
    k.omega7 = om(k, acb(7)).real
    k.omega1 = om(k, acb(1)).real
    k.UPom7 = arb(k.omega7.upper())
    k.c1 = (k.UPp2 / 6).max(arb(k.omega1.upper()))  # ball enclosing max(UP(p2)/6, UP(omega1))
    return k

def om(k, t):
    # om(t) := lgamma(a - t) - lgamma(a) + t psi(a) - (t^2/2) p1, 0 <= t <= 7  (omega(-t) = om(t))
    return (k.aC - t).lgamma() - k.LGA + t * k.psiaC - t * t / 2 * k.p1C

# ---------------------------------------------------------------- EPS(j, B) (CC-SPEC section 2)
def EPS(k, j, B):
    """UP of A + Bp + C + D, returned as an exact arb. B >= 0.9 required (checked by caller-visible assert)."""
    if not (B.lower() >= A("0.9")):
        raise ValueError("EPS called with B < 0.9")
    Bc = B / 2 if PLANT else B          # planted control halves B
    BcC = acb(Bc)
    if j == 0:
        fA = lambda t, _: (-BcC * t * t).exp() * om(k, t).expm1()
        fB = lambda r, _: (-BcC * r * r).exp() * (k.p2C * r * r * r / 6).expm1()
    else:
        fA = lambda t, _: t * (-BcC * t * t).exp() * om(k, t).expm1()
        fB = lambda r, _: r * (-BcC * r * r).exp() * (k.p2C * r * r * r / 6).expm1()
    pA = integ(fA, 0, 7)
    pB = integ(fB, 0, 30)
    bc = Bc - A("0.079")
    pC = (-900 * bc).exp() / (2 * bc)
    bd = Bc - A("0.75") / 7
    pD = (-49 * bd).exp() / (2 * bd)
    tot = pA + pB + pC + pD
    return arb(tot.upper())

# ---------------------------------------------------------------- divisor counts, exact
def dcount(n):
    c = 0
    i = 1
    while i * i <= n:
        if n % i == 0:
            c += 1 if i * i == n else 2
        i += 1
    return c

DN = [(n, dcount(n)) for n in range(2, 201)]

def lsum_terms(k):
    out = []
    for n, d in DN:
        Ln = arb(n).log()
        out.append((d * arb(n) ** -9, Ln))
    return out

# ---------------------------------------------------------------- per-cell evaluation (sections 3, 4, 5, 6)
def cell_eval(k, tl, th, LT, want_dir=True):
    """tl, th exact arbs (tl = LO, th = UP). Returns dict of balls."""
    pi = k.pi
    bm = 1 / th - k.UPp1 / 2
    betaM = 1 / tl + k.UPp1 / 2
    Glow = (pi / betaM).sqrt() * (-(pi * pi) / (16 * bm)).exp()
    m0 = (pi / 4) / bm
    twot = 2 / tl
    den = 1 / (1 - k.UPp1 * th / 2)
    e0 = EPS(k, 0, bm)
    e1 = EPS(k, 1, bm)
    r = dict(bm=bm, Glow=Glow, e0=e0, e1=e1)
    r["Glow_minus_e0_pos"] = bool((Glow - e0).lower() > 0)
    EG = twot * (e1 + m0 * e0) / (Glow - e0)
    r["EG"] = EG
    # CC-3.2 constant
    Kk = (pi / bm).sqrt() + 1 / bm + e0 + e1
    r["K"] = Kk
    r["K_rhs"] = A("1.5") * (pi * tl).sqrt()
    r["K_ok"] = bool(Kk.upper() <= r["K_rhs"].lower())
    if not want_dir:
        return r
    EGu = arb(EG.upper())
    h0 = EPS(k, 0, bm / 2)
    h1 = EPS(k, 1, bm / 2)
    kap0 = 1 / (1 - e0 / Glow)
    W = twot * (h1 + m0 * h0) / Glow
    V = h0 / Glow
    main1 = arb(0)
    main0 = arb(0)
    for (w, Ln) in LT:
        L2 = Ln * Ln
        g = (L2 / (4 * bm)).exp()
        kk = (L2 / (2 * bm)).exp()
        main1 += w * (den * Ln * g + W * kk + EGu * (g + V * kk))
        main0 += w * (g + V * kk)
    A1 = 2 * arb(200) ** -4 * (arb(200).log() / 4 + arb(1) / 16)
    A3 = arb(200) ** -4 / 2
    A2 = arb(2) / 3 * arb(200) ** -3 + 2 * (9 * bm + 2) * (-9 * bm).exp()
    bp = bm - A("0.079")
    Ej = (k.UPom7 + A("0.2813") / bp).exp()
    J0 = Ej * (2 * pi / bp).sqrt()
    J1 = Ej * (2 / bp)
    far = 2 * (14 * bm + 2) * (-14 * bm).exp()
    S1 = kap0 * (main1 + den * A1 + W * A2 + EGu * (A3 + V * A2)
                 + twot * (J1 + (m0 + th * EGu / 2) * J0) * far / Glow)
    S0 = kap0 * (main0 + A3 + V * A2 + J0 * far / Glow)
    r.update(h0=h0, h1=h1, kap0=kap0, main1=main1, main0=main0, S1=S1, S0=S0)
    r["exp14_ok"] = bool((14 * bm).exp().lower() >= 200)
    r["S0_lt_1"] = bool(S0.upper() < 1)
    ED = S1 / (1 - S0)
    r["ED"] = ED
    gA = (Glow - e0) * (1 - S0) / (pi * th).sqrt()
    r["gA"] = gA
    r["gA_ok"] = bool(gA.lower() >= A("0.69"))
    return r

def grid():
    q = (arb(2).log() / 64).exp()
    cells = []
    for kk in range(384):
        tl = arb(((arb(1) / 128) * q ** kk).lower())
        if kk == 383:
            th = arb(fmpq(1, 2))
        else:
            th = arb(((arb(1) / 128) * q ** (kk + 1)).upper())
        cells.append((kk, tl, th))
    return cells

# ---------------------------------------------------------------- block S (sections 4, 5, 6)
def blockS_G(k):
    pi = k.pi
    t = arb(1) / 128
    c = A("0.972")
    x0 = c * 128 - 3
    ts0 = arb(128) ** 3 * (-x0).exp() / x0
    gS = (1 + k.UPp1 / 256) ** (-arb(1) / 2) * (-(pi * pi) / (16 * c * 128)).exp()
    G52 = (arb(5) / 2).gamma()
    u = t / c
    e0S = 2 * k.c1 * u * u + t ** 3 * ts0
    e1S = 2 * k.c1 * G52 * u * u * u.sqrt() + t ** 3 * ts0
    m0S = (pi / 4) * t / c
    GlowS = (pi * t).sqrt() * gS
    EG_S = (2 / t) * (e1S + m0S * e0S) / (GlowS - e0S)
    return dict(t=t, ts0=ts0, gS=gS, e0S=e0S, e1S=e1S, m0S=m0S, GlowS=GlowS, EG_S=EG_S,
                denom_pos=bool((GlowS - e0S).lower() > 0))

def blockS_D(k, G, LT):
    # CC-2 block S, substitution written out (CC-SPEC section 5, "Block S"):
    #   t = 1/128, bS = 0.972*128.
    #   e0 -> e0S, e1 -> e1S (section 4 closed forms, B = bS);  m0 -> m0S = (pi/4) t/0.972;
    #   h0 -> h0S := 2 c1 (t/0.486)^2 + t^3 ts0h,  h1 -> h1S := 2 c1 Gamma(5/2) (t/0.486)^(5/2) + t^3 ts0h,
    #         ts0h := 128^3 exp(-(0.486*128 - 3))/(0.486*128 - 3)      (B = bS/2);
    #   Glow -> GlowS = sqrt(pi t) gS;  twot -> 256;  den -> 1/(1 - UP(p1)/256);  bm -> bS in g(n), k(n), A2;  EG -> UP(EG_S);
    #   kap0 = 1/(1 - e0S/GlowS);  W = 256 (h1S + m0S h0S)/GlowS;  V = h0S/GlowS;
    #   far term: the S1 far term  twot (J1 + (m0 + th EG/2) J0) far / Glow  and the S0 far term  J0 far / Glow  are BOTH replaced by
    #         the constant 1e-700, after the check  256 e^2.2 (2.3/128 + 2.7/sqrt128) sqrt(128/pi)/gS * 2 (14.1*128 + 2) exp(-13.6*128) <= 1e-700.
    #         (The S0 far term at the same tau is smaller than the S1 one; the replacement is conservative and its effect is ~1e-700.)
    #   S1_S = kap0 [ main1 + den A1 + W A2 + EG (A3 + V A2) + 1e-700 ];  S0_S = kap0 [ main0 + A3 + V A2 + 1e-700 ];  ED_S = S1_S/(1 - S0_S).
    pi = k.pi
    t = G["t"]
    c = A("0.972")
    ch = A("0.486")
    bS = c * 128
    xh = ch * 128 - 3
    ts0h = arb(128) ** 3 * (-xh).exp() / xh
    G52 = (arb(5) / 2).gamma()
    u = t / ch
    h0S = 2 * k.c1 * u * u + t ** 3 * ts0h
    h1S = 2 * k.c1 * G52 * u * u * u.sqrt() + t ** 3 * ts0h
    GlowS = G["GlowS"]
    gS = G["gS"]
    twot = arb(256)
    den = 1 / (1 - k.UPp1 / 256)
    EGu = arb(G["EG_S"].upper())
    e0S = G["e0S"]
    m0S = G["m0S"]
    kap0 = 1 / (1 - e0S / GlowS)
    W = twot * (h1S + m0S * h0S) / GlowS
    V = h0S / GlowS
    farchk = (256 * A("2.2").exp() * (A("2.3") / 128 + A("2.7") / arb(128).sqrt()) * (arb(128) / pi).sqrt() / gS
              * 2 * (A("14.1") * 128 + 2) * (-A("13.6") * 128).exp())
    farchk_ok = bool(farchk.upper() <= A("1e-700").lower())
    # informational: the actual far terms at t = 1/128 with b = bS (not scored)
    bp = bS - A("0.079")
    Ej = (k.UPom7 + A("0.2813") / bp).exp()
    J0 = Ej * (2 * pi / bp).sqrt()
    J1 = Ej * (2 / bp)
    farv = 2 * (14 * bS + 2) * (-14 * bS).exp()
    far1_actual = twot * (J1 + (m0S + t * EGu / 2) * J0) * farv / GlowS
    far0_actual = J0 * farv / GlowS
    FAR = A("1e-700")
    main1 = arb(0)
    main0 = arb(0)
    for (w, Ln) in LT:
        L2 = Ln * Ln
        g = (L2 / (4 * bS)).exp()
        kk = (L2 / (2 * bS)).exp()
        main1 += w * (den * Ln * g + W * kk + EGu * (g + V * kk))
        main0 += w * (g + V * kk)
    A1 = 2 * arb(200) ** -4 * (arb(200).log() / 4 + arb(1) / 16)
    A3 = arb(200) ** -4 / 2
    A2 = arb(2) / 3 * arb(200) ** -3 + 2 * (9 * bS + 2) * (-9 * bS).exp()
    S1 = kap0 * (main1 + den * A1 + W * A2 + EGu * (A3 + V * A2) + FAR)
    S0 = kap0 * (main0 + A3 + V * A2 + FAR)
    ED = S1 / (1 - S0)
    gA = ((pi).sqrt() * gS - e0S / t.sqrt()) * (1 - S0) / pi.sqrt()
    Kl = (pi * t / c).sqrt() + t / c + e0S + G["e1S"]
    Kr = A("1.5") * (pi * t).sqrt()
    return dict(h0S=h0S, h1S=h1S, kap0=kap0, W=W, V=V, S1=S1, S0=S0, ED=ED, gA=gA, K=Kl, K_rhs=Kr,
                farchk=farchk, farchk_ok=farchk_ok, far1_actual=far1_actual, far0_actual=far0_actual,
                far_actual_le_1e700=bool(far1_actual.upper() <= FAR.lower() and far0_actual.upper() <= FAR.lower()),
                exp14_ok=bool((14 * bS).exp().lower() >= 200), S0_lt_1=bool(S0.upper() < 1),
                gA_ok=bool(gA.lower() >= A("0.69")), K_ok=bool(Kl.upper() <= Kr.lower()))

# ---------------------------------------------------------------- CC-4
def cc4(k):
    det = {}
    ok = {}
    det["4.1_psi"] = S(k.psia)
    ok["4.1"] = bool(k.psia.lower() >= A("2.1977") and k.psia.upper() <= A("2.1979"))
    det["4.2_p1"] = S(k.p1)
    ok["4.2"] = bool(k.p1.upper() <= A("0.1111"))
    det["4.3_p2"] = S(k.p2)
    ok["4.3"] = bool(k.p2.upper() <= A("0.0124"))
    # 4.4: 3040 closed cells [5/2 + i/64, 5/2 + (i+1)/64], x = ball (mid, rad 1/128) covering the cell
    worst = None
    allok = True
    for i in range(3040):
        mid = arb(5) / 2 + (2 * i + 1) * arb(1) / 128
        x = arb(mid, arb(1) / 128)
        v = x * x * (-(acb(x).polygamma(2).real))
        if not (v.upper() <= A("1.5")):
            allok = False
        if worst is None or v.upper() > worst[1].upper():
            worst = (i, v)
    ok["4.4"] = allok
    det["4.4_ncells"] = 3040
    det["4.4_worst_cell"] = worst[0]
    det["4.4_worst_cell_x_range"] = [str(fmpq(5, 2) + fmpq(worst[0], 64)), str(fmpq(5, 2) + fmpq(worst[0] + 1, 64))]
    det["4.4_worst_value"] = S(worst[1])
    det["4.4_worst_UP"] = worst[1].upper().str(12)   # exact upper endpoint (the ball string above is widened by printing)
    det["4.5_omega7"] = S(k.omega7)
    det["4.5_omega1"] = S(k.omega1)
    det["4.5_c1"] = S(k.c1)
    ok["4.5"] = bool(k.omega7.upper() <= A("2.17"))
    v6 = 1 - k.UPp1 / 4
    det["4.6"] = S(v6)
    ok["4.6"] = bool(v6.lower() >= A("0.972"))
    v7 = fmpq(3, 2) / (2 * fmpq(19, 2))
    det["4.7"] = str(v7)
    ok["4.7"] = bool(v7 <= fmpq(79, 1000))
    v8 = k.UPp2 * 30 / 6
    det["4.8"] = S(v8)
    ok["4.8"] = bool(v8.upper() <= A("0.079"))
    return ok, det

# ---------------------------------------------------------------- CC-3 closed parts (3.3 - 3.5)
def cc3_closed(k):
    pi = k.pi
    Z = (acb(arb(3) / 2).zeta().real) ** 2
    Q11 = k.Q11

    f18 = arb(19).gamma()  # 18! = Gamma(19)
    det = {}
    ok = {}
    Ea1 = (Z * Q11 ** -17 / f18 * ((21 + A("9.5") + A("0.815")) / A("8.8")) * (-A("20.98") * 2).exp()
           / (A("0.69") * (pi / 2).sqrt()))
    # pure-rational checks are done exactly in fmpq (3.4_f is an equality 1.5 * 2.4 = 3.6, which decimal balls cannot certify)
    F = lambda s: fmpq(*[int(x) for x in s.split("/")]) if "/" in s else fmpq(int(s.replace(".", "")), 10 ** (len(s.split(".")[1]) if "." in s else 0))
    ok["3.3_a"] = bool(F("0.93") * fmpq(19, 4) ** 2 >= F("20.98"))
    ok["3.3_b"] = bool(F("0.972") - F("0.079") / 2 >= F("0.93"))
    Ea2 = Z * Q11 ** -17 * arb(2) ** 20 * A("3.6") * 19 * (-A("8.5") * 19).exp() / A("0.69")
    ok["3.4_a"] = bool((arb(19) / 2 + arb(19) / 4).upper() <= (A("0.447") * A("9.5").exp()).lower())
    ok["3.4_b"] = bool(F("0.447") ** -17 <= fmpq(2) ** 20)
    ok["3.4_c"] = bool((-A("0.112")).exp().lower() >= A("0.894").upper())
    ok["3.4_d"] = bool((arb(19) / 17).log().upper() <= A("0.112").lower())
    ok["3.4_e"] = bool(fmpq(42, 19) + F("1.63") / 19 <= F("2.4"))
    ok["3.4_f"] = bool(F("1.5") * F("2.4") <= F("3.6"))
    X0 = pi * Q11
    ok["3.5_X0"] = bool(X0.lower() >= A("1.658").upper())
    G95 = (arb(19) / 2).gamma()
    Eb = ((100 * A("26.9") ** 9 * Q11 ** (-arb(1) / 2) / G95) * X0 ** (-arb(11) / 2)
          * (4 * A("9.5") + A("1.028") * X0.log() + A("2.89")) * (arb(1) / 28) * (pi / 2) ** (-arb(1) / 2)
          * (-arb(98)).exp() / A("0.69"))
    v100 = 2 * (arb(1) / 2).exp() * (arb(5) / 2).gamma() * arb(2) ** (arb(5) / 2) * 4
    det["3.5_const100"] = S(v100)
    ok["3.5_a"] = bool(v100.upper() <= 100)
    v269 = pi * A("73.25").sqrt()
    det["3.5_const26.9"] = S(v269)
    ok["3.5_b"] = bool(v269.upper() <= A("26.9").lower())
    eR = (Ea1.max(Ea2) + Eb) / (1 - A("1e-20"))
    det.update(Ea1=S(Ea1), Ea2=S(Ea2), Eb=S(Eb), X0=S(X0), zeta32sq=S(Z))
    return eR, ok, det

# ---------------------------------------------------------------- CC-5
def cc5(k, eL_meas):
    pi = k.pi
    def cnum(eL):
        Lcal0 = (k.Q11.log() + k.psia - eL) / 2
        G0 = Lcal0 / 17 - arb(2) / 288
        c = (1 + 2 * G0).log() / (4 * G0)
        return Lcal0, G0, c
    Lcal0, G0, c = cnum(A("0.01"))
    ok = {}
    det = {}
    ok["eL"] = bool(eL_meas.upper() <= A("0.01").lower()) if eL_meas is not None else False
    ok["G0_pos"] = bool(G0.lower() > 0)
    ok["c_lt_0482"] = bool(c.upper() < A("0.482").lower())
    ok["bridge"] = bool(arb(17) >= arb(5).sqrt().upper())
    det.update(Lcal0=S(Lcal0), G0=S(G0), c=S(c), Lcal0_margin_vs_0351=S(Lcal0 - A("0.351")))
    if eL_meas is not None:
        _, G0m, cm = cnum(arb(eL_meas.upper()))
        det["c_at_measured_eL"] = S(cm)
        det["G0_at_measured_eL"] = S(G0m)
    return c, ok, det

# ---------------------------------------------------------------- full scored run
def full_run(prec):
    global INST
    ctx.prec = prec
    INST = Inst()
    t0 = time.time()
    out = {"precision_bits": prec, "plant": PLANT}
    details = {}
    errors = {}
    k = constants()
    LT = lsum_terms(k)
    # CC-4
    cc4_ok = {}
    try:
        cc4_ok, det4 = cc4(k)
        details["CC4"] = {"checks": cc4_ok, **det4}
        out["CC4_pass"] = all(cc4_ok.values())
    except Exception:
        errors["CC4"] = traceback.format_exc()
        out["CC4_pass"] = False
    print("CC4 done", round(time.time() - t0, 1), "s", flush=True)
    # CC-1 + CC-2 + CC-3 per-cell (sequential dependency: CC-2 needs EG_k, CC-3 needs S0)
    cells = grid()
    recs = []
    cc1_err = cc2_err = None
    G = D = None
    try:
        G = blockS_G(k)
    except Exception:
        cc1_err = traceback.format_exc()
    for (kk, tl, th) in cells:
        rec = {"k": kk, "tl": tl, "th": th}
        try:
            r = cell_eval(k, tl, th, LT, want_dir=True)
            rec.update(r)
        except Exception:
            rec["error"] = traceback.format_exc()
            try:
                r = cell_eval(k, tl, th, LT, want_dir=False)
                rec.update(r)
            except Exception:
                rec["error_G"] = traceback.format_exc()
        recs.append(rec)
        if kk % 32 == 31:
            print("cell", kk, round(time.time() - t0, 1), "s", flush=True)
    # ---- CC-1
    try:
        if cc1_err:
            raise RuntimeError(cc1_err)
        if any("EG" not in r for r in recs):
            raise RuntimeError("cell without EG: " + str([r["k"] for r in recs if "EG" not in r][:5]))
        best = max(recs, key=lambda r: r["EG"].upper())
        eG = G["EG_S"] if G["EG_S"].upper() >= best["EG"].upper() else best["EG"]
        worst = "S" if eG is G["EG_S"] else best["k"]
        allpos = all(r["Glow_minus_e0_pos"] for r in recs) and G["denom_pos"]
        # cross-check (not scored): nondecreasing up to 5 percent jitter
        viol = []
        runmax = arb(0)
        for r in recs:
            u = arb(r["EG"].upper())
            if u * A("1.05") < runmax:
                viol.append(r["k"])
            if u > runmax:
                runmax = u
        req45 = bool(cc4_ok.get("4.5", False))
        cc1 = bool(eG.upper() <= A("0.004").lower()) and allpos and req45
        out["e_G"] = S(eG)
        out["CC1_pass"] = cc1
        details["CC1"] = {"EG_S": S(G["EG_S"]), "e0S": S(G["e0S"]), "e1S": S(G["e1S"]), "gS": S(G["gS"]),
                          "worst_cell": worst, "worst_value": S(eG),
                          "worst_cell_tau": [S(best["tl"]), S(best["th"])],
                          "all_Glow_minus_e0_pos": allpos, "requires_4_5": req45,
                          "monotone_crosscheck_violations_5pct": viol,
                          "EG_cells_UP_every_16th": {r["k"]: S(arb(r["EG"].upper())) for r in recs if r["k"] % 16 == 15 or r["k"] == 0}}
    except Exception:
        errors["CC1"] = traceback.format_exc()
        out["CC1_pass"] = False
        out["e_G"] = INF
    # ---- CC-2
    try:
        if "CC1" in errors:
            raise RuntimeError("CC-1 not certified")
        if any("ED" not in r for r in recs):
            raise RuntimeError("cell without ED")
        D = blockS_D(k, G, LT)
        best = max(recs, key=lambda r: r["ED"].upper())
        eD = D["ED"] if D["ED"].upper() >= best["ED"].upper() else best["ED"]
        worst = "S" if eD is D["ED"] else best["k"]
        bs0 = max(recs, key=lambda r: r["S0"].upper())
        s0max = D["S0"] if D["S0"].upper() >= bs0["S0"].upper() else bs0["S0"]
        s0worst = "S" if s0max is D["S0"] else bs0["k"]
        ex14 = all(r["exp14_ok"] for r in recs) and D["exp14_ok"]
        s0l1 = all(r["S0_lt_1"] for r in recs) and D["S0_lt_1"]
        cc2 = (bool(eD.upper() <= A("0.004").lower()) and bool(s0max.upper() <= A("0.006").lower())
               and ex14 and s0l1 and D["farchk_ok"])
        out["e_D"] = S(eD)
        out["S0max"] = S(s0max)
        out["CC2_pass"] = cc2
        details["CC2"] = {"ED_S": S(D["ED"]), "S0_S": S(D["S0"]), "S1_S": S(D["S1"]), "h0S": S(D["h0S"]), "h1S": S(D["h1S"]),
                          "worst_cell": worst, "worst_value": S(eD), "S0max_cell": s0worst,
                          "all_exp14bm_ge_200": ex14, "all_S0_lt_1": s0l1,
                          "blockS_far_check_value": S(D["farchk"]), "blockS_far_check_ok": D["farchk_ok"],
                          "blockS_far_actual_S1": S(D["far1_actual"]), "blockS_far_actual_S0": S(D["far0_actual"]),
                          "blockS_far_actual_le_1e-700": D["far_actual_le_1e700"],
                          "cell383_tau_half": {"S1": S(recs[383]["S1"]), "S0": S(recs[383]["S0"]), "ED": S(recs[383]["ED"]),
                                               "kap0_main1": S(recs[383]["kap0"] * recs[383]["main1"])},
                          "ED_cells_UP_every_16th": {r["k"]: S(arb(r["ED"].upper())) for r in recs if r["k"] % 16 == 15 or r["k"] == 0}}
    except Exception:
        errors["CC2"] = traceback.format_exc()
        out["CC2_pass"] = False
        out["e_D"] = INF
        out["S0max"] = INF
    # ---- CC-3
    try:
        eR, ok3, det3 = cc3_closed(k)
        out["e_R"] = S(eR)
        gA_ok = K_ok = False
        gaw = Kw = None
        try:
            if "CC2" in errors:
                raise RuntimeError("CC-2 not certified (S0 needed for g_A)")
            gA_ok = all(r["gA_ok"] for r in recs) and D["gA_ok"]
            bg = min(recs, key=lambda r: r["gA"].lower())
            gaw = ("S", S(D["gA"])) if D["gA"].lower() <= bg["gA"].lower() else (bg["k"], S(bg["gA"]))
        except Exception:
            errors["CC3_gA"] = traceback.format_exc()
        try:
            K_ok = all(r["K_ok"] for r in recs) and (D is not None and D["K_ok"])
            if D is None:
                raise RuntimeError("block S K needs CC-1 block S")
            # worst margin: max of UP(K)/LO(rhs)
            bk = max(recs, key=lambda r: (r["K"].upper() / r["K_rhs"].lower()).upper())
            Kw = (bk["k"], S(bk["K"]), S(bk["K_rhs"]))
            details_KS = (S(D["K"]), S(D["K_rhs"]))
        except Exception:
            errors["CC3_K"] = traceback.format_exc()
            details_KS = None
        cc3 = gA_ok and K_ok and all(ok3.values()) and bool(eR.upper() <= A("1e-20").lower())
        out["CC3_pass"] = cc3
        details["CC3"] = {"gA_all_ge_069": gA_ok, "gA_worst": gaw, "K_all_ok": K_ok, "K_worst_ratio_cell": Kw,
                          "K_blockS": details_KS, "closed_checks": ok3, **det3, "e_R": S(eR)}
    except Exception:
        errors["CC3"] = traceback.format_exc()
        out["CC3_pass"] = False
        out["e_R"] = INF
    # ---- CC-5
    try:
        eL = None
        if all(x in out and out[x] != INF for x in ("e_G", "e_D", "e_R")):
            eL = arb(out["e_G"]) + arb(out["e_D"]) + arb(out["e_R"])
        c, ok5, det5 = cc5(k, eL)
        out["e_L"] = S(eL) if eL is not None else INF
        out["c"] = S(c)
        out["c_at_measured_eL"] = det5.get("c_at_measured_eL")
        out["CC5_pass"] = all(ok5.values())
        details["CC5"] = {"checks": ok5, **det5}
    except Exception:
        errors["CC5"] = traceback.format_exc()
        out["CC5_pass"] = False
        out["e_L"] = INF
        out["c"] = INF
    cell_errs = [r["k"] for r in recs if "error" in r or "error_G" in r]
    out["instrument_n_integrals"] = INST.nint
    out["instrument_max_integral_radius"] = S(INST.maxrad)
    out["instrument_radius_violations"] = INST.bad
    out["instrument_ok"] = INST.bad == 0 and INST.nint > 0
    out["null_any_check_exception"] = bool(errors) or bool(cell_errs)
    out["null_cells_with_exception"] = cell_errs
    out["null_plant_active"] = PLANT
    out["null_any_Glow_minus_e0_nonpositive"] = not all(r.get("Glow_minus_e0_pos", False) for r in recs)
    out["null_any_S0_ge_1"] = not all(r.get("S0_lt_1", False) for r in recs)
    out["errors"] = errors
    out["details"] = details
    out["seconds"] = round(time.time() - t0, 1)
    return out

# ---------------------------------------------------------------- controls
def controls():
    global PLANT, INST
    ctx.prec = 256
    INST = Inst()
    t0 = time.time()
    res = {"instrument_sha256": SHA, "precision_bits": 256, "resume_path": "none (no checkpoint/resume code exists)"}
    k = constants()
    LT = lsum_terms(k)
    # (a) toy constants
    zs = arb_series([9, 1], prec=2).zeta()
    zr = 2 * abs(zs[1] / zs[0])
    logQ = k.Q11.log()
    a = {"psi_19_2": S(k.psia), "log_Q11": S(logQ), "two_abs_zetaprime_over_zeta_9": S(zr)}
    a["psi_ok"] = bool(abs(k.psia - A("2.1977379")).upper() < A("1e-7"))
    a["logQ_ok"] = bool(abs(logQ - A("-0.6389294")).upper() < A("1e-7"))
    a["zeta_ok"] = bool(abs(zr - A("0.0028263")).upper() < A("1e-7"))
    a["pass"] = a["psi_ok"] and a["logQ_ok"] and a["zeta_ok"]
    res["a_constants"] = a
    res["constants_info"] = {"p1": S(k.p1), "p2": S(k.p2), "omega7": S(k.omega7), "omega1": S(k.omega1), "c1": S(k.c1)}
    # (b) float cross-check vs referee3 (pointwise tl = th = tau)
    taus = [(fmpq(1, 64), "5.6448e-5"), (fmpq(1, 8), "5.5428e-4"), (fmpq(1, 4), "1.3021e-3"),
            (fmpq(3, 8), "2.2462e-3"), (fmpq(1, 2), "3.4081e-3")]
    def pointwise(dir_too):
        rows = {}
        for tq, ref in taus:
            tt = arb(tq)
            r = cell_eval(k, tt, tt, LT, want_dir=dir_too and tq == fmpq(1, 2))
            rel = (r["EG"] / A(ref) - 1)
            rows[str(tq)] = {"EG": S(r["EG"]), "r3": ref, "rel_diff": rel.str(5), "within_1pct": bool(abs(rel).upper() < A("0.01"))}
            if dir_too and tq == fmpq(1, 2):
                rows["Ldir_tau_half"] = {"kap0_main1": S(r["kap0"] * r["main1"]), "main1": S(r["main1"]), "S1": S(r["S1"]),
                                         "S0": S(r["S0"]), "ED": S(r["ED"]), "r3_main": "0.0031489", "r3_S0": "0.0043273",
                                         "r3_ratio": "0.0031626",
                                         "EPS0_bm": S(r["e0"]), "EPS1_bm": S(r["e1"]), "bm": S(r["bm"])}
        return rows
    t1 = time.time()
    b = pointwise(True)
    b["seconds"] = round(time.time() - t1, 2)
    # EPS canary at B = 1.944
    b["EPS0_1.944"] = S(EPS(k, 0, A("1.944")))
    b["EPS1_1.944"] = S(EPS(k, 1, A("1.944")))
    b["pass_EG_within_1pct"] = all(v["within_1pct"] for kk, v in b.items() if isinstance(v, dict) and "within_1pct" in v)
    # (b') referee3's r3check.py used coarser constants than CC-SPEC: b = 0.972/tau (not 1/tau - p1/2),
    #      |beta| <= (1 + 0.056 tau)/tau, m0 = pi tau/3.8, omega cubic uncapped on rho > 0. Reproduce THOSE formulas in arb
    #      (same EPS routine at B = 0.972/tau) to show the instrument matches the canary; the spec values must sit at or below them.
    r3v = {}
    pi = k.pi
    for tq, ref in taus:
        tt = arb(tq)
        bb = A("0.972") / tt
        bab = (1 + A("0.056") * tt) / tt
        e0 = EPS(k, 0, bb)
        e1 = EPS(k, 1, bb)
        Gl = (pi / bab).sqrt() * (-(pi * pi) / (16 * bb)).exp()
        eg = (2 / tt) * (e1 + pi * tt / A("3.8") * e0) / (Gl - e0)
        rel = eg / A(ref) - 1
        spec = arb(b[str(tq)]["EG"])
        r3v[str(tq)] = {"EG_r3formula": S(eg), "r3": ref, "rel_diff": rel.str(5),
                        "match_5digits": bool(abs(rel).upper() < A("2e-4")), "spec_le_r3formula": bool(spec.upper() <= eg.lower())}
    LD = {}
    bb = A("1.944")
    sD = arb(0)
    s0 = arb(0)
    sDspec = arb(0)
    s0spec = arb(0)
    rr = cell_eval(k, arb(fmpq(1, 2)), arb(fmpq(1, 2)), LT, want_dir=False)
    bmh = rr["bm"]
    denh = 1 / (1 - k.UPp1 / 4)
    for (w, Ln) in LT:
        fac = (Ln * Ln / (4 * bb) + A("0.012") * Ln).exp()
        sD += w * Ln / A("0.972") * fac
        s0 += w * fac
        gh = (Ln * Ln / (4 * bmh)).exp()
        sDspec += w * denh * Ln * gh
        s0spec += w * gh
    LD["r3formula_main"] = S(sD)
    LD["r3formula_S0"] = S(s0)
    LD["r3formula_ratio"] = S(sD / (1 - s0))
    LD["match_5digits"] = bool(abs(sD / A("0.0031489") - 1).upper() < A("2e-4") and abs(s0 / A("0.0043273") - 1).upper() < A("2e-4")
                               and abs(sD / (1 - s0) / A("0.0031626") - 1).upper() < A("2e-4"))
    LD["spec_first_term_only_main"] = S(sDspec)
    LD["spec_g_only_S0"] = S(s0spec)
    LD["note"] = ("spec main1 adds W k(n) + EG (g + V k) terms that r3's main sum omits; r3 adds n^0.012 and uses 1/0.972 for den. "
                  "spec first-term-only sum must be <= r3 main sum")
    LD["spec_first_term_le_r3"] = bool(sDspec.upper() <= sD.lower() and s0spec.upper() <= s0.lower())
    r3v["Ldir_tau_half"] = LD
    r3v["pass"] = all(v["match_5digits"] and v.get("spec_le_r3formula", True) for v in r3v.values() if isinstance(v, dict)) \
        and LD["spec_first_term_le_r3"]
    b["r3formula_reproduction"] = r3v
    res["b_crosscheck"] = b
    # (c) planted: EPS uses B/2
    PLANT = True
    try:
        c = pointwise(False)
    finally:
        PLANT = False
    c["planted_moved_away_all"] = all(not v["within_1pct"] for kk, v in c.items() if isinstance(v, dict) and "within_1pct" in v)
    res["c_planted_halfB"] = c
    # timing probe: three grid cells with full CC-1/CC-2 work
    cells = grid()
    tp = time.time()
    for idx in (0, 191, 383):
        kk, tl, th = cells[idx]
        cell_eval(k, tl, th, LT, want_dir=True)
    per = (time.time() - tp) / 3
    res["timing"] = {"sec_per_cell_full": round(per, 3), "est_cells_384_sec": round(per * 384, 1)}
    res["instrument_max_integral_radius"] = S(INST.maxrad)
    res["instrument_radius_violations"] = INST.bad
    res["instrument_n_integrals"] = INST.nint
    # pass rule: (a) constants; (b') r3 formulas reproduced to 5 digits and spec values <= them; (c) plant moves every value away;
    # instrument radii OK. (The raw spec-vs-r3 1 percent comparison is reported, not required: spec constants are sharper.)
    res["controls_pass"] = a["pass"] and b["r3formula_reproduction"]["pass"] and c["planted_moved_away_all"] and INST.bad == 0
    res["seconds"] = round(time.time() - t0, 1)
    return res

if __name__ == "__main__":
    if "--controls" in sys.argv:
        r = controls()
        json.dump(r, open(os.path.join(HERE, "cc_controls.json"), "w"), indent=1)
        print(json.dumps({k: r[k] for k in ("controls_pass", "timing", "seconds")}))
    elif "--full" in sys.argv:
        out = full_run(256)
        if not out["instrument_ok"] and out["instrument_n_integrals"] > 0:
            first = {k: out[k] for k in ("instrument_max_integral_radius", "instrument_radius_violations")}
            out = full_run(512)
            out["retried_512"] = True
            out["first_pass_256"] = first
        else:
            out["retried_512"] = False
        out["instrument_sha256"] = SHA
        fn = "cc_results_PLANT.json" if PLANT else "cc_results.json"
        json.dump(out, open(os.path.join(HERE, fn), "w"), indent=1)
        print(json.dumps({k: out.get(k) for k in ("CC4_pass", "CC1_pass", "CC2_pass", "CC3_pass", "CC5_pass", "instrument_ok",
                                                  "e_G", "e_D", "e_R", "e_L", "c", "S0max", "seconds")}, indent=1))
    else:
        print("usage: cc_run.py --controls | --full [--plant]")
