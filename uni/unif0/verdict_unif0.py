# verdict_unif0.py -- scores BAR-UNIF0 exactly as sealed. Reads results_unif0.json and results_unif0_plant.json
# (outputs of ../build2/certify_pull.py). Prints HOLDS/FAILED per item and writes verdict_unif0.json.
import json, sys
from flint import arb, ctx
ctx.prec = 200

INSTRUMENT_SHA = "ecb3dcc936100e7a8c216968b33f6ff0ec268b409156db6c4ad1bed5b1ac6e2a"
ETA = 17
H = arb(1) / 2            # x grid step on [0, 400]
TAUS = ["0", "0.125", "0.25", "0.375", "0.5"]
MONO_X = ["0", "100", "200", "300", "400"]


def lo(s):
    return arb(s).lower()


def hi(s):
    return arb(s).upper()


def load(p):
    d = json.load(open(p))
    return d


def key(it):
    return (it.get("mode"), it.get("eta"), it.get("x"), it.get("tau"), it.get("seed"), it.get("flip2"),
            it.get("model"), it.get("c"), it.get("a"), it.get("logQ"), it.get("T"))


def main(res_path="results_unif0.json", plant_path="results_unif0_plant.json"):
    R = load(res_path)
    P = load(plant_path)
    out = {"instrument_sha_ok": R.get("instrument_sha256") == INSTRUMENT_SHA and P.get("instrument_sha256") == INSTRUMENT_SHA,
           "plant_flag_ok": P.get("plant_error") == "drop_dirichlet_terms" and R.get("plant_error") in (None, "", "none")}
    rows = R["results"]
    pulls17 = [r for r in rows if r["item"]["mode"] == "pull" and r["item"]["eta"] == ETA]
    items = {}

    # P1: all 4005 eta=17 points certified; grid-adjusted min d1 >= -0.02
    ok_all = len(pulls17) == 4005 and all(r["status"] == "ok" and r["result"].get("certified") is True for r in pulls17)
    Lmax = max(hi(r["result"]["L"]) for r in pulls17 if r["status"] == "ok")
    # certified grid loss on L (zeros of H_tau in |Im| <= 1): (h^2/8) * 2 Lmax * e^{h/(eta-1)} / (eta-1)^2
    lossL = (H * H / 8) * 2 * Lmax * (H / (ETA - 1)).exp() / ((ETA - 1) ** 2)
    lossL_up = lossL.upper()
    d1min = min(lo(r["result"]["d1"]) for r in pulls17 if r["status"] == "ok")
    d1adj = d1min - 2 * lossL_up
    items["P1"] = ok_all and d1adj >= arb("-0.02")
    out["P1"] = {"n": len(pulls17), "all_certified": ok_all, "d1_min_lower": d1min.str(10), "lossL_upper": lossL_up.str(6),
                 "d1_min_grid_adjusted": d1adj.str(10)}

    # P2: global min of d1 (by midpoint) at tau=0, x=0, and its ball inside [0.0005, 0.005]
    best = min(pulls17, key=lambda r: float(arb(r["result"]["d1"]).mid()))
    b = arb(best["result"]["d1"])
    items["P2"] = (best["item"]["tau"] == "0" and best["item"]["x"] == "0" and b.lower() >= arb("0.0005") and b.upper() <= arb("0.005"))
    out["P2"] = {"argmin": best["item"], "d1": best["result"]["d1"]}

    # P3: strictly increasing in tau at x in MONO_X (certified: lower of next > upper of previous)
    by = {(r["item"]["x"], r["item"]["tau"]): r["result"]["d1"] for r in pulls17 if r["status"] == "ok"}
    mono = True
    for x in MONO_X:
        for t0, t1 in zip(TAUS, TAUS[1:]):
            if (x, t0) not in by or (x, t1) not in by or not (lo(by[(x, t1)]) > hi(by[(x, t0)])):
                mono = False
    items["P3"] = mono

    # P4: strict-catch null at eta=2, tau=0, x in [0,60]: some point with certified |d2| > 0.1;
    # P4b contrast: eta=17, tau=0, x in [0,60]: every |d2| upper < 0.01
    n2 = [r for r in rows if r["item"]["mode"] == "pull" and r["item"]["eta"] == 2]
    big = [r for r in n2 if r["status"] == "ok" and r["result"].get("certified") is True and abs(arb(r["result"]["d2"])).lower() > arb("0.1")]
    items["P4"] = len(n2) == 121 and len(big) >= 1
    c17 = [r for r in pulls17 if r["item"]["tau"] == "0" and float(r["item"]["x"]) <= 60]
    items["P4b"] = len(c17) == 121 and all(abs(arb(r["result"]["d2"])).upper() < arb("0.01") for r in c17)
    out["P4"] = {"n_eta2": len(n2), "n_certified_abs_d2_gt_0.1": len(big),
                 "max_abs_d2_eta17_upper": max(abs(arb(r["result"]["d2"])).upper() for r in c17).str(6) if c17 else None}

    # P5: 100 random multiplicative sequences (|lambda(p)| <= 2): every d1 lower >= -0.02 (600 points)
    sq = [r for r in rows if r["item"]["mode"] == "seq" and r["item"].get("seed") is not None]
    items["P5"] = len(sq) == 600 and all(r["status"] == "ok" and lo(r["result"]["d1"]) >= arb("-0.02") for r in sq)
    out["P5"] = {"n": len(sq), "min_d1_lower": min(lo(r["result"]["d1"]) for r in sq if r["status"] == "ok").str(8) if sq else None}
    # P5b: flipping a_2 of 11a moves 2L by a certified amount > 1e-6
    fl = {r["item"].get("flip2"): r for r in rows if r["item"]["mode"] == "seq" and r["item"].get("flip2") is not None}
    if True in fl and False in fl and fl[True]["status"] == "ok" and fl[False]["status"] == "ok":
        dlt = abs(arb(fl[True]["result"]["twoL_truncated"]) - arb(fl[False]["result"]["twoL_truncated"]))
        items["P5b"] = dlt.lower() > arb("1e-6")
        out["P5b"] = dlt.str(8)
    else:
        items["P5b"] = False

    # P6: Gamma-only grid at a = 19/2: every value >= -0.005 (168 points)
    gm = [r for r in rows if r["item"]["mode"] == "gamma"]
    items["P6"] = len(gm) == 168 and all(r["status"] == "ok" and lo(r["result"]["ReM_minus_logQ_minus_psi_a"]) >= arb("-0.005") for r in gm)
    out["P6"] = {"n": len(gm), "min_lower": min(lo(r["result"]["ReM_minus_logQ_minus_psi_a"]) for r in gm if r["status"] == "ok").str(8) if gm else None}

    # P7: toys. cos: every point agrees with the closed form; z2p1 and quartic(c=-4): C1 holds everywhere, C2 never violated
    ty = [r for r in rows if r["item"]["mode"] == "toy"]
    t_ok = len(ty) == 4 and all(r["status"] == "ok" for r in ty)
    for r in ty:
        if r["status"] != "ok":
            continue
        res = r["result"]
        if r["item"]["model"] == "cos":
            t_ok = t_ok and all(p.get("agree") is True for p in res["points"])
        else:
            for row in res["results"]:
                if "C1" in row:
                    t_ok = t_ok and row["C1"].get("C1_holds") is True
                for c2 in row.get("C2", []):
                    t_ok = t_ok and c2.get("C2_not_violated") is True
    items["P7"] = t_ok

    # P8: planted error (drop_dirichlet_terms) at 5 sealed points: every one NOT certified; the same points certified honestly (in P1)
    pr = P["results"]
    honest = {(r["item"]["x"], r["item"]["tau"]): r for r in pulls17}
    items["P8"] = (len(pr) == 5 and all(not (r["status"] == "ok" and r["result"].get("certified") is True) for r in pr)
                   and all(honest.get((r["item"]["x"], r["item"]["tau"]), {}).get("result", {}).get("certified") is True for r in pr))

    # S: uniform constant from the certified minimum. Lcal0 = min L_lower - lossL; G0 = Lcal0/17 - 2/(17^2-1);
    # c = log(1+2 G0)/(4 G0); prediction c_upper <= 0.4820
    Lmin = min(lo(r["result"]["L"]) for r in pulls17 if r["status"] == "ok")
    Lcal0 = arb(Lmin) - lossL_up
    G0 = Lcal0 / ETA - arb(2) / (ETA * ETA - 1)
    c = (1 + 2 * G0).log() / (4 * G0)
    items["S"] = c.upper() <= arb("0.4820")
    out["S"] = {"Lcal0": Lcal0.str(12), "G0": G0.str(12), "c": c.str(12), "c_upper": c.upper().str(10)}

    out["integrity"] = out["instrument_sha_ok"] and out["plant_flag_ok"]
    out["items"] = {k: bool(v) for k, v in items.items()}
    overall = out["integrity"] and all(out["items"].values())
    out["overall"] = "HOLDS" if overall else "FAILED"
    for k, v in out["items"].items():
        print(k, "HOLDS" if v else "FAILED")
    print("integrity", out["integrity"])
    print("OVERALL", out["overall"])
    json.dump(out, open("verdict_unif0.json", "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
