# cc_allk_run.py -- BAR-ALLK build seat. Implements CC-SPEC-ALLK-sealed.md (sealed 4dc6ea6148) in python-flint arb/acb, 256 bits.
# Definitions: ../proof/allk/LEMMA-L-ALLK.md, DESIGN-ALLK.md. Scored by verdict_allk.py (reads allk_results.json).
#
# Section A reruns the sealed weight-2 instrument ../cc/cc_run.py (imported read-only, never edited; its sha is checked against the
# pin in ../cc/cc_results.json). Section B reuses cc_run's cell_eval / blockS_G / blockS_D unchanged, fed with an a-specific constants
# object (p1, p2, om, omega7, omega1, c1 at the shift a); the grid, 0.972, 0.079, 3, 0.83 and the tails C, D are cc_run's, unchanged.
#
# Modes (exactly one):
#   --controls                 allk_controls.json (A positive control, generic-instrument identity at 19/2, B.4 negative control, timing)
#                              + allk_controls_PLANT.json (planted errors, each must flip a check). No scored run.
#   --full                     the scored run -> allk_results.json (only on the lead's GO).
#   --full --plant=NAME        planted scored run -> allk_results_PLANT_NAME.json. NAME in {halfB, noQ17, noshift}:
#        halfB   : EPS uses B/2 in the B-section runs at a != 19/2 only (must flip B.2)
#        noQ17   : drops the Q^-17 factor in E_a1 and E_a2 (must flip A.3)
#        noshift : uses psi(19/2) instead of psi(a) in P for every case (must flip C.6 / c_all)
# Conventions: UP(x) = x.upper(), LO(x) = x.lower(); decimals enter as arb("...") strings or fmpq, never Python floats.
# No checkpoint / resume path exists. Flint objects are never pickled. Every check runs under its own exception capture.
import sys, os, json, time, hashlib, traceback, math

if "--plant" in sys.argv:
    # cc_run reads a bare "--plant" at import time and would halve B everywhere; refuse it.
    sys.exit("use --plant=NAME (halfB | noQ17 | noshift)")
PLANT = None
for _x in sys.argv:
    if _x.startswith("--plant="):
        PLANT = _x.split("=", 1)[1]
        if PLANT not in ("halfB", "noQ17", "noshift"):
            sys.exit("unknown plant " + PLANT)

from flint import arb, acb, ctx, fmpq

HERE = os.path.dirname(os.path.abspath(__file__))
CCDIR = os.path.normpath(os.path.join(HERE, "..", "cc"))
SHA = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()
SPEC_SHA = hashlib.sha256(open(os.path.join(HERE, "CC-SPEC-ALLK-sealed.md"), "rb").read()).hexdigest()
CCRUN_PATH = os.path.join(CCDIR, "cc_run.py")
CCRUN_SHA = hashlib.sha256(open(CCRUN_PATH, "rb").read()).hexdigest()
try:
    CCRUN_PIN = json.load(open(os.path.join(CCDIR, "cc_results.json")))["instrument_sha256"]
except Exception:
    CCRUN_PIN = None

sys.dont_write_bytecode = True          # never write __pycache__ into cc/
sys.path.insert(0, CCDIR)
import cc_run as CR                     # noqa: E402  (read-only import of the sealed weight-2 instrument)
sys.path.pop(0)

def A(s):
    return arb(s)

def S(x):
    return x.str(radius=True)

def U(x):
    return arb(x.upper())

def L(x):
    return arb(x.lower())

INF = "[+/- inf]"
AL = [fmpq(21, 2), fmpq(23, 2), fmpq(25, 2), fmpq(27, 2), fmpq(29, 2), fmpq(61, 2), fmpq(201, 2)]
A0 = fmpq(19, 2)
ANEG = fmpq(17, 2)
CASES = [(2, 11), (4, 5), (6, 3), (8, 2), (10, 2), (12, 1)]
TK = {2: "0.48164", 4: "0.48553", 6: "0.48772", 8: "0.48932", 10: "0.48821", 12: "0.49201"}
CAN = {  # float canaries (spec C), information only
    "P": dict(zip([c[0] for c in CASES], ["1.5588084", "1.2698429", "1.1096682", "0.9938922", "1.0738922", "0.8013927"])),
    "c": dict(zip([c[0] for c in CASES], ["0.48163517", "0.48552347", "0.48771495", "0.48931542", "0.48820803", "0.49200767"])),
    "R17": dict(zip([c[0] for c in CASES], ["8.145e-12", "6.978e-10", "8.046e-9", "4.810e-8", "1.093e-8", "1.033e-6"])),
    "E_a1": dict(zip([c[0] for c in CASES], ["1.369e-28", "1.173e-26", "1.352e-25", "8.084e-25", "1.837e-25", "1.735e-23"])),
    "E_b": dict(zip([c[0] for c in CASES], ["4.5e-44", "4.0e-43", "1.4e-42", "3.6e-42", "2.1e-42", "1.8e-41"])),
}

def key(kw, N):
    return "%d,%d" % (kw, N)

def fs(q):
    return str(q)

# ---------------------------------------------------------------- a-specific constants (spec B), same fields as cc_run.constants()
def consts_a(aq):
    k = CR.K()
    k.a = arb(aq)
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
    k.omega7 = CR.om(k, acb(7)).real
    k.omega1 = CR.om(k, acb(1)).real
    k.UPom7 = arb(k.omega7.upper())
    k.c1 = (k.UPp2 / 6).max(arb(k.omega1.upper()))
    return k

FIELDS = ("a", "Q11", "psia", "p1", "p2", "UPp1", "UPp2", "omega7", "omega1", "UPom7", "c1")

# ---------------------------------------------------------------- one CC-1 (+ CC-2) grid at shift a, via cc_run's routines
def grid_run(aq, want_dir, plant_halfB=False):
    t0 = time.time()
    k = consts_a(aq)
    LT = CR.lsum_terms(k)
    old = CR.PLANT
    CR.PLANT = bool(plant_halfB)
    out = {"a": fs(aq), "errors": {}}
    try:
        G = None
        try:
            G = CR.blockS_G(k)
        except Exception:
            out["errors"]["blockS_G"] = traceback.format_exc()
        EG, ED, flags_g, flags_s0, cell_err = [], [], [], [], []
        for (kk, tl, th) in CR.grid():
            try:
                r = CR.cell_eval(k, tl, th, LT, want_dir=want_dir)
                EG.append(r["EG"])
                flags_g.append(r["Glow_minus_e0_pos"])
                if want_dir:
                    ED.append(r["ED"])
                    flags_s0.append(r["S0_lt_1"])
            except Exception:
                cell_err.append(kk)
                out["errors"]["cell_%d" % kk] = traceback.format_exc()
                EG.append(None)
                if want_dir:
                    ED.append(None)
        D = None
        if want_dir and G is not None:
            try:
                D = CR.blockS_D(k, G, LT)
            except Exception:
                out["errors"]["blockS_D"] = traceback.format_exc()
    finally:
        CR.PLANT = old
    out["k"] = k
    out["EG"] = EG
    out["EG_S"] = G["EG_S"] if G is not None else None
    out["cell_errors"] = cell_err
    out["all_Glow_minus_e0_pos"] = all(flags_g) and (G is not None and G["denom_pos"])
    def mx(vals, extra):
        vs = [v for v in vals if v is not None] + ([extra] if extra is not None else [])
        if len(vs) != len(vals) + 1:
            return None
        best = max(vs, key=lambda v: v.upper())
        lo = max(vs, key=lambda v: v.lower())
        return best, arb(lo.lower())
    m = mx(EG, out["EG_S"])
    out["e_G"] = m[0] if m else None
    out["e_G_LO"] = m[1] if m else None
    if want_dir:
        out["ED"] = ED
        out["ED_S"] = D["ED"] if D is not None else None
        out["all_S0_lt_1"] = all(flags_s0) and (D is not None and D["S0_lt_1"])
        m = mx(ED, out["ED_S"])
        out["e_D"] = m[0] if m else None
    out["seconds"] = round(time.time() - t0, 2)
    return out

def grid_summary(g):
    d = {"a": g["a"], "seconds": g["seconds"], "e_G": S(g["e_G"]) if g["e_G"] is not None else INF,
         "EG_S": S(g["EG_S"]) if g["EG_S"] is not None else INF, "cell_errors": g["cell_errors"],
         "all_Glow_minus_e0_pos": g["all_Glow_minus_e0_pos"]}
    if "ED" in g:
        d["e_D"] = S(g["e_D"]) if g["e_D"] is not None else INF
        d["ED_S"] = S(g["ED_S"]) if g["ED_S"] is not None else INF
        d["all_S0_lt_1"] = g["all_S0_lt_1"]
    k = g["k"]
    d["consts"] = {"p1": S(k.p1), "p2": S(k.p2), "omega7": S(k.omega7), "omega1": S(k.omega1), "c1": S(k.c1)}
    return d

# ---------------------------------------------------------------- section C per case
def Zc():
    return (acb(arb(3) / 2).zeta().real) ** 2

def case_eval(kw, N, eG, eD, plant=None):
    """eG, eD exact arbs (UP values from A.2). Returns (values dict of balls, checks dict)."""
    pi = arb.pi()
    aq = fmpq(kw + 17, 2)
    a = arb(aq)
    Q = arb(N).sqrt() / (2 * pi)
    Z = Zc()
    v, ok = {}, {}
    psi = (arb(A0) if plant == "noshift" else a).digamma()
    P = Q.log() + psi
    v["Q"], v["P"] = Q, P
    ok["C.1"] = bool(P.lower() > 0)
    ok["C.2"] = bool(Q.upper() < 1)
    P17q = fmpq(1)
    for j in range(17):
        P17q *= aq - fmpq(15, 2) + j
    P17 = arb(P17q)
    Qm17 = arb(1) if plant == "noQ17" else Q ** -17
    R17 = Qm17 / P17
    E_a1 = Z * R17 * ((21 + A("9.5") + A("0.815")) / A("8.8")) * (-A("41.96")).exp() / (A("0.69") * (pi / 2).sqrt())
    E_a2 = Z * Qm17 * arb(2) ** 20 * A("3.6") * 19 * (-A("161.5")).exp() / A("0.69")
    q = Q ** (-arb(15) / 2)
    P5q = fmpq(1)
    for i in range(1, 6):
        P5q *= aq - i
    P5 = arb(P5q)
    S_b = Z * q / P5
    K_b = Z * (q * ((A("1.028") * A("0.112") + A("1.63")) / P5
                    + A("1.028") * arb(2).sqrt() * a.log() / ((a - 5) ** 4 * (a - 1)))
               + A("1.028") / (7 * arb(1).exp() * P5))
    E_b = (38 * S_b + K_b) * (arb(1) / 28) * (pi / 2) ** (-arb(1) / 2) * (-arb(98)).exp() / A("0.69")
    eR = (E_a1.max(E_a2) + E_b) / (1 - A("1e-20"))
    ok["C.3"] = bool(eR.upper() <= A("1e-20").lower())
    eL = eG + eD + U(eR)
    ok["C.4"] = bool(eL.upper() <= A("0.01").lower())
    Lcal0 = (P - A("0.01")) / 2
    G0 = Lcal0 / 17 - arb(2) / 288
    ok["C.5"] = bool(G0.lower() > 0)
    c = (1 + 2 * G0).log() / (4 * G0)
    if kw in TK:
        ok["C.6"] = bool(c.upper() < A(TK[kw]).lower())
    v.update(P17q=P17q, P17=P17, R17=R17, E_a1=E_a1, E_a2=E_a2, q=q, P5=P5, S_b=S_b, K_b=K_b, E_b=E_b, e_R=eR, e_L=eL,
             Lcal0=Lcal0, G0=G0, c=c)
    return v, ok

def canary_rel(kw, v):
    out = {}
    for name in ("P", "c", "R17", "E_a1", "E_b"):
        if kw in CAN[name]:
            rel = v[name] / A(CAN[name][kw]) - 1
            out[name] = {"canary": CAN[name][kw], "rel_diff": rel.str(4)}
    return out

def case_json(kw, v, ok):
    d = {n: S(v[n]) for n in ("Q", "P", "P17", "R17", "E_a1", "E_a2", "q", "P5", "S_b", "K_b", "E_b", "Lcal0", "G0")}
    d["c"] = S(v["c"])
    d["e_R"] = S(v["e_R"])
    d["e_L"] = S(v["e_L"])
    d["c_UP"] = U(v["c"]).str(20, radius=False)
    d["T_k"] = TK.get(kw)
    d["checks"] = ok
    d["pass"] = all(ok.values())
    d["canaries"] = canary_rel(kw, v)
    return d

# ---------------------------------------------------------------- section A
def section_A(prec, plant=None):
    """A.1 via cc_run.full_run (unchanged); A.2 per-cell arrays via the generic route at 19/2 (must equal A.1's maxima);
    A.3 section C at (2, 11)."""
    res, errs = {}, {}
    t0 = time.time()
    # A.1
    try:
        CR.PLANT = False
        o = CR.full_run(prec)
        ok = {}
        for kk in ("CC4_pass", "CC1_pass", "CC2_pass", "CC3_pass", "CC5_pass", "instrument_ok"):
            ok[kk] = o.get(kk) is True
        eGs, eDs, eRs, cs = (arb(o[x]) for x in ("e_G", "e_D", "e_R", "c"))
        def band(x, lo, hi):
            return bool(x.upper() >= A(lo).upper() and x.upper() <= A(hi).lower())
        ok["band_e_G"] = band(eGs, "0.0034367", "0.0034368")
        ok["band_e_D"] = band(eDs, "0.0032345", "0.0032346")
        ok["band_e_R"] = band(eRs, "1.36e-28", "1.38e-28")
        ok["band_c"] = band(cs, "0.48163517", "0.48163518")
        # also: the sealed verdict items reproduce exactly (same strings as the pinned BAR-CC result)
        try:
            pin = json.load(open(os.path.join(CCDIR, "cc_results.json")))
            same = {x: (o.get(x) == pin.get(x)) for x in ("e_G", "e_D", "e_R", "e_L", "c", "S0max")}
        except Exception:
            same = {"error": traceback.format_exc()}
        res["A1"] = {"checks": ok, "pass": all(ok.values()),
                     "S_out": {x: o.get(x) for x in ("CC4_pass", "CC1_pass", "CC2_pass", "CC3_pass", "CC5_pass", "instrument_ok",
                                                      "e_G", "e_D", "e_R", "e_L", "c", "S0max", "seconds")},
                     "identical_strings_to_pinned_BAR_CC": same,
                     "S_instrument": {x: o.get(x) for x in ("instrument_n_integrals", "instrument_max_integral_radius",
                                                             "instrument_radius_violations")},
                     "S_errors": o.get("errors"), "S_null_any_check_exception": o.get("null_any_check_exception")}
        res["_S_out"] = o
    except Exception:
        errs["A1"] = traceback.format_exc()
        res["A1"] = {"pass": False}
    # A.2
    try:
        CR.INST = CR.Inst()
        g = grid_run(A0, True)
        ref = CR.constants()
        same_consts = {f: S(getattr(ref, f)) == S(getattr(g["k"], f)) for f in FIELDS}
        o = res.get("_S_out", {})
        ok2 = {"consts_identical_to_cc_run": all(same_consts.values()),
               "e_G_identical": g["e_G"] is not None and S(g["e_G"]) == o.get("e_G"),
               "e_D_identical": g["e_D"] is not None and S(g["e_D"]) == o.get("e_D"),
               "no_cell_errors": not g["cell_errors"]}
        res["A2"] = {"checks": ok2, "pass": all(ok2.values()), "grid": grid_summary(g), "consts_identity": same_consts,
                     "inst": {"n": CR.INST.nint, "bad": CR.INST.bad, "maxrad": S(CR.INST.maxrad)}}
        res["_g0"] = g
        res["eG"] = U(g["e_G"])
        res["eD"] = U(g["e_D"])
    except Exception:
        errs["A2"] = traceback.format_exc()
        res["A2"] = {"pass": False}
    # A.3
    try:
        o = res["_S_out"]
        v, okc = case_eval(2, 11, res["eG"], res["eD"], plant=plant)
        Ea1S = arb(o["details"]["CC3"]["Ea1"])
        Ea2S = arb(o["details"]["CC3"]["Ea2"])
        EbS = arb(o["details"]["CC3"]["Eb"])
        r1 = abs(v["E_a1"] / Ea1S - 1)
        r2 = abs(v["E_a2"] / Ea2S - 1)
        ok3 = {"E_a1_rel_1e-30": bool(r1.upper() < A("1e-30").lower()),
               "E_a2_rel_1e-30": bool(r2.upper() < A("1e-30").lower()),
               "e_R_band": bool(v["e_R"].upper() >= A("1.36e-28").upper() and v["e_R"].upper() <= A("1.38e-28").lower()),
               "P17_is_18_factorial": v["P17q"] == fmpq(math.factorial(18))}
        res["A3"] = {"checks": ok3, "pass": all(ok3.values()), "E_a1": S(v["E_a1"]), "E_a2": S(v["E_a2"]), "E_b_new": S(v["E_b"]),
                     "Eb_old_S": S(EbS), "E_b_new_lt_old": bool(v["E_b"].upper() < EbS.lower()),
                     "rel_E_a1": r1.str(3), "rel_E_a2": r2.str(3), "e_R": S(v["e_R"])}
    except Exception:
        errs["A3"] = traceback.format_exc()
        res["A3"] = {"pass": False}
    res["A_pass"] = all(res.get(x, {}).get("pass") is True for x in ("A1", "A2", "A3"))
    res["errors"] = errs
    res["seconds"] = round(time.time() - t0, 1)
    return res

# ---------------------------------------------------------------- section B
def section_B(g0, plant_halfB=False, a_list=None):
    """g0 = grid_run at 19/2 (from A.2)."""
    a_list = AL if a_list is None else a_list
    res, errs = {"per_a": {}}, {}
    t0 = time.time()
    k0 = g0["k"]
    grids = {}
    for aq in a_list:
        try:
            grids[aq] = grid_run(aq, True, plant_halfB=plant_halfB)
            res["per_a"][fs(aq)] = grid_summary(grids[aq])
            print("B a =", fs(aq), grids[aq]["seconds"], "s", flush=True)
        except Exception:
            errs["grid_" + fs(aq)] = traceback.format_exc()
    # B.1
    try:
        b1 = {}
        for aq in a_list:
            k = grids[aq]["k"] if aq in grids else consts_a(aq)
            c = {"p1": bool(k.p1.upper() <= k0.p1.lower()), "p2": bool(k.p2.upper() <= k0.p2.lower())}
            for t in range(1, 8):
                c["om_%d" % t] = bool(CR.om(k, acb(t)).real.upper() <= CR.om(k0, acb(t)).real.lower())
            b1[fs(aq)] = c
        res["B1"] = {"checks": b1, "pass": len(b1) == len(a_list) and all(all(c.values()) for c in b1.values())}
    except Exception:
        errs["B1"] = traceback.format_exc()
        res["B1"] = {"pass": False}
    # B.2
    try:
        b2 = {}
        for aq in a_list:
            g = grids[aq]
            badG = [i for i in range(384) if g["EG"][i] is None or g0["EG"][i] is None or not (g["EG"][i].upper() <= g0["EG"][i].upper())]
            badD = [i for i in range(384) if g["ED"][i] is None or g0["ED"][i] is None or not (g["ED"][i].upper() <= g0["ED"][i].upper())]
            sG = g["EG_S"] is not None and bool(g["EG_S"].upper() <= g0["EG_S"].upper())
            sD = g["ED_S"] is not None and bool(g["ED_S"].upper() <= g0["ED_S"].upper())
            maxratioG = max((U(g["EG"][i]) / U(g0["EG"][i])).upper() for i in range(384) if g["EG"][i] is not None)
            maxratioD = max((U(g["ED"][i]) / U(g0["ED"][i])).upper() for i in range(384) if g["ED"][i] is not None)
            b2[fs(aq)] = {"EG_cells_violating": badG[:20], "n_EG_viol": len(badG), "ED_cells_violating": badD[:20], "n_ED_viol": len(badD),
                          "EG_S_ok": sG, "ED_S_ok": sD, "max_cell_ratio_EG": arb(maxratioG).str(8), "max_cell_ratio_ED": arb(maxratioD).str(8),
                          "pass": (not badG) and (not badD) and sG and sD}
        res["B2"] = {"per_a": b2, "pass": len(b2) == len(a_list) and all(x["pass"] for x in b2.values())}
    except Exception:
        errs["B2"] = traceback.format_exc()
        res["B2"] = {"pass": False}
    # B.3
    try:
        eGs = [grids[aq]["e_G"] for aq in a_list]
        eDs = [grids[aq]["e_D"] for aq in a_list]
        mono = all(eGs[i + 1].upper() <= eGs[i].upper() for i in range(len(a_list) - 1)) and \
            all(eDs[i + 1].upper() <= eDs[i].upper() for i in range(len(a_list) - 1))
        res["B3"] = {"pass": bool(mono), "rule": "UP(e_X(a_{i+1})) <= UP(e_X(a_i)) along AL in listed order, X in {G, D}",
                     "maxima": {fs(aq): {"e_G": S(grids[aq]["e_G"]), "e_D": S(grids[aq]["e_D"])} for aq in a_list},
                     "reference_19_2": {"e_G": S(g0["e_G"]), "e_D": S(g0["e_D"])}}
    except Exception:
        errs["B3"] = traceback.format_exc()
        res["B3"] = {"pass": False}
    res["_grids"] = grids
    res["errors"] = errs
    res["seconds"] = round(time.time() - t0, 1)
    return res

def section_B4(g0):
    t0 = time.time()
    try:
        g = grid_run(ANEG, False)
        lo = g["e_G_LO"]
        ok = bool(lo is not None and lo > U(g0["e_G"]))
        return {"pass": ok, "rule": "LO(e_G(17/2)) > UP(e_G(19/2))", "e_G_17_2": S(g["e_G"]) if g["e_G"] is not None else INF,
                "LO_e_G_17_2": lo.str(12, radius=False) if lo is not None else None, "UP_e_G_19_2": U(g0["e_G"]).str(12, radius=False),
                "grid": grid_summary(g), "seconds": round(time.time() - t0, 1)}
    except Exception:
        return {"pass": False, "error": traceback.format_exc()}

# ---------------------------------------------------------------- section C
def section_C(eG, eD, plant=None):
    res, errs, cases = {}, {}, {}
    vals = {}
    for (kw, N) in CASES:
        try:
            v, ok = case_eval(kw, N, eG, eD, plant=plant)
            vals[key(kw, N)] = v
            cases[key(kw, N)] = case_json(kw, v, ok)
        except Exception:
            errs[key(kw, N)] = traceback.format_exc()
            cases[key(kw, N)] = {"pass": False, "c": INF, "e_R": INF, "e_L": INF}
    res["cases"] = cases
    try:
        best = max(vals.items(), key=lambda kv: kv[1]["c"].upper())
        c_all = U(best[1]["c"])
        res["c_all"] = S(c_all)
        res["c_all_UP"] = c_all.str(20, radius=False)
        res["argmax_case"] = best[0]
        c12 = U(vals["12,1"]["c"])
        res["C_all_pass"] = bool(c_all == c12 and c_all.upper() < A("0.49201").lower())
    except Exception:
        errs["c_all"] = traceback.format_exc()
        res["C_all_pass"] = False
        res["c_all"] = INF
        res["argmax_case"] = None
    res["C_cases_pass"] = len(vals) == 6 and all(c.get("pass") is True for c in cases.values())
    res["C_pass"] = res["C_cases_pass"] and res["C_all_pass"]
    res["errors"] = errs
    return res

# ---------------------------------------------------------------- section D
def section_D(eG, eD):
    ok, det, errs = {}, {}, {}
    def run(name, f):
        try:
            r = f()
            ok[name] = bool(r[0])
            if len(r) > 1:
                det[name] = r[1]
        except Exception:
            errs[name] = traceback.format_exc()
            ok[name] = False
    run("D.1", lambda: (arb(fmpq(3, 2)).digamma().lower() > 0, S(arb(fmpq(3, 2)).digamma())))
    run("D.2", lambda: (fmpq(631, 1000) ** -17 <= fmpq(2) ** 20, str(fmpq(631, 1000) ** -17)))
    def d3():
        e = A("9.5").exp()
        x = A("0.894") * e - fmpq(19, 4) - fmpq(15, 2) - A("0.893") * e
        return (x.lower() >= 0, S(x))
    run("D.3", d3)
    def d4():
        x = (-A("0.112")).exp()
        y = (arb(19) / 17).log()
        return (x.lower() >= A("0.894").upper() and y.upper() <= A("0.112").lower(), {"exp(-0.112)": S(x), "log(19/17)": S(y)})
    run("D.4", d4)
    run("D.5", lambda: (fmpq(38, 37) <= fmpq(1028, 1000), str(fmpq(38, 37))))
    run("D.6", lambda: ((fmpq(3, 2) + fmpq(1, 2)) * (fmpq(5, 2) + fmpq(1, 2)) >= 6,
                        str((fmpq(3, 2) + fmpq(1, 2)) * (fmpq(5, 2) + fmpq(1, 2)))))
    def d7():
        x = (arb.pi() / 2) / A("0.972") + eG + eD
        return (x.upper() <= A("1.63").lower(), S(x))
    run("D.7", d7)
    def d8():
        cs = []
        for kw in range(12, 61, 2):
            v, okc = case_eval(kw, 1, eG, eD)
            cs.append((kw, v["c"], okc))
        mono = all(cs[i + 1][1].upper() <= cs[i][1].lower() for i in range(len(cs) - 1))
        info = {str(kw): S(c) for kw, c, _ in cs}
        can = {"14": {"canary": "0.49104", "value": cs[1][1].str(8)}, "24": {"canary": "0.48705", "value": cs[6][1].str(8)}}
        allC = {str(kw): okc for kw, _, okc in cs}
        return (mono, {"rule": "UP(c(k+2)) <= LO(c(k)), k = 12..58", "c": info, "canaries": can, "C_checks_info": allC})
    run("D.8", d8)
    def d9():
        vals = []
        a = fmpq(29, 2)
        while a <= fmpq(201, 2):
            x = arb(a)
            vals.append((a, x.log() / ((x - 5) ** 4 * (x - 1))))
            a += 1
        dec = all(vals[i + 1][1].upper() < vals[i][1].lower() for i in range(len(vals) - 1))
        return (dec, {"n_points": len(vals), "first": S(vals[0][1]), "last": S(vals[-1][1])})
    run("D.9", d9)
    return {"checks": ok, "details": det, "errors": errs, "D_pass": all(ok.values()) and len(ok) == 9}

# ---------------------------------------------------------------- full scored run
def full(prec):
    ctx.prec = prec
    t0 = time.time()
    out = {"instrument_sha256": SHA, "spec_sha256": SPEC_SHA, "cc_run_sha256": CCRUN_SHA, "cc_run_pin": CCRUN_PIN,
           "cc_run_sha_matches_pin": CCRUN_SHA == CCRUN_PIN, "precision_bits": prec, "plant": PLANT}
    errors = {}
    # A
    Ares = section_A(prec, plant=PLANT if PLANT == "noQ17" else None)
    ctx.prec = prec
    g0 = Ares.pop("_g0", None)
    So = Ares.pop("_S_out", None)
    eG, eD = Ares.pop("eG", None), Ares.pop("eD", None)
    out["A_pass"] = Ares["A_pass"]
    out["A"] = Ares
    out["eG_used"] = S(eG) if eG is not None else INF
    out["eD_used"] = S(eD) if eD is not None else INF
    if Ares["errors"]:
        errors["A"] = Ares["errors"]
    # B (integral bookkeeping on cc_run's INST)
    CR.INST = CR.Inst()
    try:
        if g0 is None:
            raise RuntimeError("A.2 grid missing")
        Bres = section_B(g0, plant_halfB=(PLANT == "halfB"))
        grids = Bres.pop("_grids")
        B4 = section_B4(g0)
        Bres["B4"] = B4
        out["B_pass"] = all(Bres.get(x, {}).get("pass") is True for x in ("B1", "B2", "B3", "B4"))
        out["B"] = Bres
        out["B_maxima"] = Bres["B3"].get("maxima")
        if Bres["errors"]:
            errors["B"] = Bres["errors"]
        null_g = not all(g["all_Glow_minus_e0_pos"] for g in grids.values())
        null_s0 = not all(g["all_S0_lt_1"] for g in grids.values())
        null_cells = {fs(a): g["cell_errors"] for a, g in grids.items() if g["cell_errors"]}
    except Exception:
        errors["B"] = traceback.format_exc()
        out["B_pass"] = False
        null_g = null_s0 = True
        null_cells = {"all": "B failed"}
    instB = {"n": CR.INST.nint, "bad": CR.INST.bad, "maxrad": S(CR.INST.maxrad)}
    # C
    try:
        if eG is None or eD is None:
            raise RuntimeError("eG/eD from A.2 missing")
        Cres = section_C(eG, eD, plant=PLANT if PLANT in ("noQ17", "noshift") else None)
        out["C_pass"] = Cres["C_pass"]
        out["C_all_pass"] = Cres["C_all_pass"]
        out["c_all"] = Cres["c_all"]
        out["c_all_UP"] = Cres.get("c_all_UP")
        out["argmax_case"] = Cres["argmax_case"]
        out["cases"] = Cres["cases"]
        if Cres["errors"]:
            errors["C"] = Cres["errors"]
    except Exception:
        errors["C"] = traceback.format_exc()
        out["C_pass"] = False
    # D
    try:
        Dres = section_D(eG, eD)
        out["D_pass"] = Dres["D_pass"]
        out["D"] = Dres
        if Dres["errors"]:
            errors["D"] = Dres["errors"]
    except Exception:
        errors["D"] = traceback.format_exc()
        out["D_pass"] = False
    # instrument
    instA = (So or {}).get("instrument_ok") is True
    out["instrument_A_S"] = {x: (So or {}).get(x) for x in ("instrument_n_integrals", "instrument_max_integral_radius", "instrument_radius_violations")}
    out["instrument_A2_B"] = {"A2": Ares.get("A2", {}).get("inst"), "B": instB}
    a2i = Ares.get("A2", {}).get("inst") or {"bad": 1, "n": 0}
    out["instrument_ok"] = bool(instA and a2i["bad"] == 0 and a2i["n"] > 0 and instB["bad"] == 0 and instB["n"] > 0
                                and out["cc_run_sha_matches_pin"])
    out["null_any_check_exception"] = bool(errors)
    out["null_plant_active"] = PLANT is not None
    out["null_B_cells_with_exception"] = null_cells
    out["null_B_any_Glow_minus_e0_nonpositive"] = null_g
    out["null_B_any_S0_ge_1"] = null_s0
    out["null_cc_run_sha_mismatch"] = not out["cc_run_sha_matches_pin"]
    out["errors"] = errors
    out["seconds"] = round(time.time() - t0, 1)
    return out

# ---------------------------------------------------------------- controls
def controls():
    global PLANT
    ctx.prec = 256
    t0 = time.time()
    res = {"instrument_sha256": SHA, "spec_sha256": SPEC_SHA, "cc_run_sha256": CCRUN_SHA, "cc_run_pin": CCRUN_PIN,
           "cc_run_sha_matches_pin": CCRUN_SHA == CCRUN_PIN, "precision_bits": 256,
           "resume_path": "none (no checkpoint/resume code exists)"}
    # 1. positive control: section A in full (A.1 [S] rerun, A.2 generic route identity at 19/2, A.3 new formulas at (2, 11))
    Ares = section_A(256)
    ctx.prec = 256
    g0 = Ares.pop("_g0", None)
    Ares.pop("_S_out", None)
    eG, eD = Ares.pop("eG", None), Ares.pop("eD", None)
    res["A_positive_control"] = Ares
    # 2. negative control B.4
    CR.INST = CR.Inst()
    res["B4_negative_control"] = section_B4(g0) if g0 is not None else {"pass": False, "error": "no A.2 grid"}
    res["B4_inst"] = {"n": CR.INST.nint, "bad": CR.INST.bad, "maxrad": S(CR.INST.maxrad)}
    # 3. timing probe for one B grid (a = 21/2 values are NOT written; only time)
    tp = time.time()
    _ = grid_run(AL[0], True)
    res["timing"] = {"A_seconds": Ares["seconds"], "B4_grid_seconds": res["B4_negative_control"].get("seconds"),
                     "one_B_grid_seconds": round(time.time() - tp, 1),
                     "est_full_seconds": round(Ares["seconds"] + 7 * (time.time() - tp) + (res["B4_negative_control"].get("seconds") or 0) + 5, 0)}
    del _
    res["controls_pass"] = bool(Ares["A_pass"] and res["B4_negative_control"].get("pass") is True and res["B4_inst"]["bad"] == 0
                                and res["cc_run_sha_matches_pin"])
    # 4. planted errors (separate output): each must flip its check
    pl = {"instrument_sha256": SHA}
    # (i) halfB: EPS uses B/2 in the B-section grids (a != 19/2 only) -> B.2 must FAIL
    try:
        CR.INST = CR.Inst()
        Bp = section_B(g0, plant_halfB=True)
        Bp.pop("_grids", None)
        pl["halfB"] = {"B1_pass": Bp["B1"]["pass"], "B2_pass": Bp["B2"]["pass"], "B3_pass": Bp["B3"]["pass"],
                       "B2_n_viol_per_a": {a: (v["n_EG_viol"], v["n_ED_viol"]) for a, v in Bp["B2"]["per_a"].items()},
                       "flipped": Bp["B2"]["pass"] is False, "expect": "B2 FAIL (B1 untouched: no EPS in B1)"}
    except Exception:
        pl["halfB"] = {"error": traceback.format_exc(), "flipped": False}
    # (ii) noQ17: Q^-17 dropped in E_a1, E_a2 -> A.3 must FAIL
    try:
        o_pin = json.load(open(os.path.join(CCDIR, "cc_results.json")))
        v, _ok = case_eval(2, 11, eG, eD, plant="noQ17")
        r1 = abs(v["E_a1"] / arb(o_pin["details"]["CC3"]["Ea1"]) - 1)
        a3 = bool(r1.upper() < A("1e-30").lower())
        eRb = bool(v["e_R"].upper() >= A("1.36e-28").upper() and v["e_R"].upper() <= A("1.38e-28").lower())
        pl["noQ17"] = {"A3_E_a1_rel_1e-30": a3, "A3_e_R_band": eRb, "rel_E_a1": r1.str(3), "flipped": (not a3) and (not eRb),
                       "expect": "A.3 FAIL (E_a1 and e_R(2,11) scaled by Q11^17 ~ 1.9e-5)"}
    except Exception:
        pl["noQ17"] = {"error": traceback.format_exc(), "flipped": False}
    # (iii) noshift: psi(19/2) in P for every case -> C.6 / c_all must FAIL. Only P, c and C.5/C.6 are written (no e_R values).
    try:
        cs = {}
        for (kw, N) in CASES:
            v, okc = case_eval(kw, N, eG, eD, plant="noshift")
            cs[key(kw, N)] = {"P_planted": v["P"].str(8), "c_planted": v["c"].str(8), "C.5": okc["C.5"], "C.6": okc["C.6"]}
        c6fail = [kk for kk, x in cs.items() if not x["C.6"]]
        pl["noshift"] = {"cases": cs, "C6_fail_cases": c6fail, "flipped": len(c6fail) > 0,
                         "expect": "C.6 FAIL for every k >= 4 (P drops by psi(a) - psi(19/2)); (2,11) unchanged"}
    except Exception:
        pl["noshift"] = {"error": traceback.format_exc(), "flipped": False}
    pl["all_plants_flipped"] = all(pl[x].get("flipped") is True for x in ("halfB", "noQ17", "noshift"))
    res["plants_all_flipped"] = pl["all_plants_flipped"]
    res["controls_pass"] = res["controls_pass"] and pl["all_plants_flipped"]
    res["seconds"] = round(time.time() - t0, 1)
    return res, pl

if __name__ == "__main__":
    if "--controls" in sys.argv:
        if PLANT is not None:
            sys.exit("--controls runs its own plants; no --plant flag")
        r, pl = controls()
        json.dump(r, open(os.path.join(HERE, "allk_controls.json"), "w"), indent=1)
        json.dump(pl, open(os.path.join(HERE, "allk_controls_PLANT.json"), "w"), indent=1)
        print(json.dumps({"controls_pass": r["controls_pass"], "A_pass": r["A_positive_control"]["A_pass"],
                          "B4": r["B4_negative_control"].get("pass"), "plants": {x: pl[x].get("flipped") for x in ("halfB", "noQ17", "noshift")},
                          "timing": r["timing"], "seconds": r["seconds"], "sha": SHA}, indent=1))
    elif "--full" in sys.argv:
        out = full(256)
        if not out["instrument_ok"] and out["cc_run_sha_matches_pin"]:
            first = {x: out[x] for x in ("instrument_A_S", "instrument_A2_B")}
            out = full(512)
            out["retried_512"] = True
            out["first_pass_256"] = first
        else:
            out["retried_512"] = False
        fn = "allk_results_PLANT_%s.json" % PLANT if PLANT else "allk_results.json"
        json.dump(out, open(os.path.join(HERE, fn), "w"), indent=1)
        print(json.dumps({x: out.get(x) for x in ("A_pass", "B_pass", "C_pass", "C_all_pass", "D_pass", "instrument_ok", "c_all",
                                                  "argmax_case", "seconds", "plant")}, indent=1))
    else:
        print("usage: cc_allk_run.py --controls | --full [--plant=halfB|noQ17|noshift]")
