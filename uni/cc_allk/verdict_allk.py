# verdict_allk.py -- scores BAR-ALLK from allk_results.json (written by cc_allk_run.py, built from CC-SPEC-ALLK-sealed.md).
# Required booleans: A_pass, B_pass, C_pass, D_pass, instrument_ok; string ball c_all; string argmax_case ("12,1");
# per-case dict cases["k,N"] with ball strings c, e_R, e_L; "instrument_sha256".
import json, sys
from flint import arb, ctx
ctx.prec = 256
d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "allk_results.json"))
T = {"2,11": "0.48164", "4,5": "0.48553", "6,3": "0.48772", "8,2": "0.48932", "10,2": "0.48821", "12,1": "0.49201"}
items = {}
items["A"] = d.get("A_pass") is True
items["B"] = d.get("B_pass") is True
cs = d.get("cases", {})
cok = d.get("C_pass") is True and set(cs) == set(T)
for k, t in T.items():
    if k in cs:
        cok = cok and arb(cs[k]["c"]).upper() < arb(t) and arb(cs[k]["e_R"]).upper() <= arb("1e-20") and arb(cs[k]["e_L"]).upper() <= arb("0.01")
items["C"] = cok
items["C_all"] = ("c_all" in d) and arb(d["c_all"]).upper() < arb("0.49201") and d.get("argmax_case") == "12,1"
items["D"] = d.get("D_pass") is True
items["instrument"] = d.get("instrument_ok") is True and isinstance(d.get("instrument_sha256"), str)
for k, v in items.items():
    print(k, "HOLDS" if v else "FAILED")
ov = all(items.values())
print("OVERALL", "HOLDS" if ov else "FAILED")
json.dump({"items": {k: bool(v) for k, v in items.items()}, "overall": "HOLDS" if ov else "FAILED", "c_all": d.get("c_all"),
           "cases": {k: cs[k].get("c") for k in cs}}, open("verdict_allk.json", "w"), indent=1)
