"""make_figures.py -- draw the release figures from data shipped in this repository (no hand-typed numbers).

Run from anywhere:  python figures/make_figures.py
Writes figures/heat_dial.svg (hero) and figures/true_pull.svg. Python 3.11, matplotlib.

Sources: uni/cc_allk/allk_results.json (the six certified cases, their sealed thresholds), uni/unif0/results_unif0.json (the
true pull of the curve 11a at height 17), uni/seatB_allk/part3_delta.json (the true pull of Delta, independent seat).
Every value is read as the exact ball [mid - rad, mid + rad]; intervals are drawn as intervals (their widths, about 1e-76 and
1e-27, are far below one pixel, so each shows as a short bar).
"""
import json
import logging
import os
import re
from decimal import Decimal, getcontext

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
getcontext().prec = 60

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

BG, BORDER, GRID, AX, TXT = "#1c2026", "#2f353d", "#22272e", "#9aa4ae", "#e8edf2"
ACCENT = "#39ff14"
CAT = ["#3987e5", "#d95926", "#199e70", "#c98500"]
plt.rcParams.update({"svg.fonttype": "none", "font.family": ["Segoe UI", "Helvetica", "Arial", "sans-serif"],
                     "font.size": 11, "text.color": TXT, "axes.labelcolor": TXT, "xtick.color": AX,
                     "ytick.color": AX, "axes.edgecolor": BORDER, "figure.facecolor": BG, "axes.facecolor": BG,
                     "svg.hashsalt": "every-newform"})
BALL = re.compile(r'^\[\s*([-+0-9.e]+)\s*\+/-\s*([0-9.e+-]+)\s*\]$')
CASES = [("2,11", 2, 11), ("4,5", 4, 5), ("6,3", 6, 3), ("8,2", 8, 2), ("10,2", 10, 2), ("12,1", 12, 1)]


def load(rel):
    with open(os.path.join(ROOT, rel), encoding="utf-8") as f:
        return json.load(f)


def ball(s):
    m = BALL.match(s.strip())
    mid, rad = Decimal(m.group(1)), Decimal(m.group(2))
    return float(mid - rad), float(mid + rad)


def style(ax):
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for s in ax.spines.values():
        s.set_color(BORDER)


def save(fig, name):
    fig.savefig(os.path.join(HERE, name), format="svg", facecolor=BG, metadata={"Date": None})
    plt.close(fig)


def heat_dial():
    """Left: the whole dial from 0 to 1/2, one bar per weight. Right: zoom on the certified values and printed bounds."""
    A = load("uni/cc_allk/allk_results.json")
    rows = []
    for key, k, N in CASES:
        c = A["cases"][key]
        lo, hi = ball(c["c"])
        rows.append(("k = %d, N = %d" % (k, N) if k < 12 else "k >= 12 (Delta: k = 12, N = 1)", lo, hi, float(c["T_k"]), c["T_k"]))
    lo_all, hi_all = ball(A["c_all"])
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9, 4.6), gridspec_kw={"width_ratios": [1, 1.25]})
    style(ax)
    style(bx)
    ys = list(range(len(rows)))[::-1]
    for y, (lab, lo, hi, T, Ts) in zip(ys, rows):
        ax.barh(y, hi, height=0.62, color=CAT[0], alpha=0.85, edgecolor=CAT[0])
    ax.axvline(0.5, color=CAT[1], lw=2)
    ax.axvline(0.0, color=CAT[2], lw=2)
    ax.text(0.5, len(rows) - 0.35, "1/2: de Bruijn 1950", color=CAT[1], ha="right", va="bottom", fontsize=10)
    ax.text(0.005, len(rows) - 0.35, "0: if the Riemann\nhypothesis holds for L(s, f)", color=CAT[2], ha="left", va="bottom",
            fontsize=10)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0].split(" (")[0] for r in rows], fontsize=10)
    ax.set_xlim(-0.01, 0.52)
    ax.set_ylim(-0.6, len(rows) + 0.6)
    ax.set_xlabel("heat dial t (the bound on the de Bruijn-Newman constant)")
    ax.set_title("The whole dial", color=TXT, fontsize=12)
    # zoom
    for y, (lab, lo, hi, T, Ts) in zip(ys, rows):
        bx.plot([lo, hi], [y, y], color=ACCENT, lw=3, solid_capstyle="butt", zorder=4)
        bx.plot([(lo + hi) / 2], [y], marker="o", color=ACCENT, ms=9, zorder=5)
        bx.annotate("bound " + Ts, (T, y), xytext=(9, 0), textcoords="offset points", va="center", ha="left", color=TXT,
                    fontsize=10)
    bx.axvline(0.4921, color=AX, lw=1.2, ls="--")
    bx.text(0.4921, len(rows) - 0.35, "0.4921: every weight", color=AX, ha="right", va="bottom", fontsize=10)
    assert hi_all <= 0.4921
    bx.set_yticks(ys)
    bx.set_yticklabels([r[0].split(" (")[0] for r in rows], fontsize=10)
    bx.set_xlim(0.4805, 0.4965)
    bx.set_ylim(-0.6, len(rows) + 0.6)
    bx.set_xlabel("zoom: certified value c(k, N) (interval narrower than a pixel)")
    bx.set_title("Certified values, smallest level per weight", color=TXT, fontsize=12)
    bx.ticklabel_format(axis="x", useOffset=False)
    fig.tight_layout()
    save(fig, "heat_dial.svg")
    return {"c_all_upper": hi_all, "thresholds": [r[4] for r in rows]}


def true_pull():
    """The true pull minus its main term P = log Q + psi(a), against the proved floor -0.01, near x = 0 (heat time 0)."""
    R = load("uni/unif0/results_unif0.json")["results"]
    XMAX = 12
    fig, ax = plt.subplots(figsize=(9, 4.6))
    style(ax)
    out = {}
    for tau, col, lab in (("0", CAT[0], "curve 11a, heat time 0"), ("0.5", CAT[3], "curve 11a, heat time 1/2")):
        pts = sorted((float(r["item"]["x"]), ball(r["result"]["d1"])) for r in R
                     if r["item"]["mode"] == "pull" and r["item"]["eta"] == 17 and r["item"]["tau"] == tau
                     and r["status"] == "ok" and float(r["item"]["x"]) <= XMAX)
        xs = [p[0] for p in pts]
        ax.fill_between(xs, [p[1][0] for p in pts], [p[1][1] for p in pts], color=col, alpha=0.3, lw=1, edgecolor=col)
        ax.plot(xs, [(p[1][0] + p[1][1]) / 2 for p in pts], color=col, lw=2, label=lab + " (%d certified points)" % len(pts))
        out[tau] = len(pts)
    D = load("uni/seatB_allk/part3_delta.json")["400_256"]["pts"]
    dx = sorted((float(Decimal(v["T"])) * 2, ball(v["excess_twoL_minus_P"])) for v in D.values())
    ax.errorbar([p[0] for p in dx], [(p[1][0] + p[1][1]) / 2 for p in dx],
                yerr=[[(p[1][1] - p[1][0]) / 2 for p in dx]] * 2, fmt="D", color=CAT[2], ms=8, mfc=CAT[2], mec=CAT[2],
                label="Delta, heat time 0 (independent seat, 4 points)", zorder=5)
    ax.axhline(-0.01, color=CAT[1], lw=2, ls="--", label="proved floor used in the theorem (P - 0.01)")
    ax.axhline(0, color=AX, lw=1)
    ax.set_xlim(0, XMAX)
    ax.set_ylim(-0.02, None)
    ax.set_xlabel("x (horizontal position at height 17)")
    ax.set_ylabel("true pull 2L minus (log Q + psi(a))")
    ax.legend(loc="upper left", frameon=False, fontsize=10)
    fig.tight_layout()
    save(fig, "true_pull.svg")
    out["delta_x"] = [p[0] for p in dx]
    return out


if __name__ == "__main__":
    print("heat_dial.svg", heat_dial())
    print("true_pull.svg", true_pull())
