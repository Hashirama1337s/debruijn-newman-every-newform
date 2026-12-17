# Generates the sealed point files for BAR-UNIF0 (deterministic; no randomness).
import json
from fractions import Fraction
TAUS = ["0", "0.125", "0.25", "0.375", "0.5"]
xs = [str(Fraction(k, 2)) if k % 2 else str(k // 2) for k in range(0, 801)]   # 0, 0.5, ..., 400
xs = [x if "/" not in x else str(float(Fraction(x))) for x in xs]
main = [dict(mode="pull", eta=17, x=x, tau=t) for t in TAUS for x in xs]                     # P1-P3
x60 = [x for x in xs if float(x) <= 60]
null = [dict(mode="pull", eta=2, x=x, tau="0") for x in x60]                                  # P4
seqs = [dict(mode="seq", seed=s, eta=17, x=x, tau=t) for s in range(1, 101) for x in ("0", "50", "100") for t in ("0", "0.5")]  # P5
flip = [dict(mode="seq", flip2=f, eta=17, x="0", tau="0") for f in (False, True)]            # P5b
gam = [dict(mode="gamma", a="9.5", logQ=lq, T=T, tau=tau) for lq in ("-0.64", "0", "1", "3", "10", "30")
       for T in ("0", "0.5", "1", "2", "5", "20", "200") for tau in ("0.015625", "0.125", "0.25", "0.5")]  # P6
toys = [dict(mode="toy", model="cos", eta=2, xs=["0", "0.5", "1.5707963267948966", "3"]),
        dict(mode="toy", model="cos", eta=17, xs=["0", "0.5", "1.5707963267948966", "3"]),
        dict(mode="toy", model="z2p1", taus=["0", "0.1", "0.2", "0.3", "0.4", "0.45"]),
        dict(mode="toy", model="quartic", c="-4", taus=["0", "0.1", "0.2", "0.3", "0.4", "0.45"])]   # P7
plant = [dict(mode="pull", eta=17, x=x, tau="0.25") for x in ("0", "100", "200", "300", "400")]  # P8 (run with --plant_error drop_dirichlet_terms)
json.dump(main + null + seqs + flip + gam + toys, open("points_unif0.json", "w"), indent=0)
json.dump(plant, open("points_unif0_plant.json", "w"), indent=0)
print(len(main), len(null), len(seqs), len(flip), len(gam), len(toys), len(plant))
