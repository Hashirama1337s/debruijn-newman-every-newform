# verdict_cc.py -- scores BAR-CC from cc_results.json (written by cc_run.py, built from CC-SPEC-sealed.md).
# Required top-level keys (booleans): CC4_pass, CC1_pass, CC2_pass, CC3_pass, CC5_pass, instrument_ok;
# required strings (arb balls): e_G, e_D, e_R, e_L, c; required "instrument_sha256".
import json, sys
from flint import arb, ctx
ctx.prec = 256
d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "cc_results.json"))
items = {}
def b(k):
    v = d.get(k)
    return v is True
items["CC4"] = b("CC4_pass")
items["CC1"] = b("CC1_pass") and arb(d["e_G"]).upper() <= arb("0.004")
items["CC2"] = b("CC2_pass") and arb(d["e_D"]).upper() <= arb("0.004")
items["CC3"] = b("CC3_pass") and arb(d["e_R"]).upper() <= arb("1e-20")
items["CC5"] = b("CC5_pass") and arb(d["e_L"]).upper() <= arb("0.01") and arb(d["c"]).upper() < arb("0.482")
items["instrument"] = b("instrument_ok") and isinstance(d.get("instrument_sha256"), str)
for k, v in items.items():
    print(k, "HOLDS" if v else "FAILED")
ov = all(items.values())
print("OVERALL", "HOLDS" if ov else "FAILED")
json.dump({"items": {k: bool(v) for k, v in items.items()}, "overall": "HOLDS" if ov else "FAILED",
           "e_G": d.get("e_G"), "e_D": d.get("e_D"), "e_R": d.get("e_R"), "e_L": d.get("e_L"), "c": d.get("c")},
          open("verdict_cc.json", "w"), indent=1)
