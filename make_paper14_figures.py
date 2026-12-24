# -*- coding: utf-8 -*-
"""make_paper14_figures.py -- three vector figures for Paper 14 (reads twin_chen_lp.json and
verify_twin_enclosure.json)."""
import os, json
import numpy as np
import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
LP = json.load(open(os.path.join(HERE, "twin_chen_lp.json"), encoding="utf-8"))
VE = json.load(open(os.path.join(HERE, "verify_twin_enclosure.json"), encoding="utf-8"))
plt.rcParams.update({"font.size": 9, "font.family": "serif", "axes.linewidth": 0.7, "pdf.fonttype": 42})
INK, BLUE, RED, GREY = "#1a1a1a", "#2a5fa5", "#c0392b", "#8a8a8a"

# ---------------------------------------------------------------- figure 1: history
hist = [(1973, 0.335, "Chen"), (1975, 0.3445, "Halberstam"), (1978, 0.3772, "Chen"), (1978.6, 0.405, "Chen"),
        (1986, 0.71, "Fouvry--Grupp"), (1990, 1.015, "Liu"), (1990.6, 1.05, "Wu"), (2002, 1.0974, "Cai"),
        (2004, 1.104, "Wu"), (2008, 1.123, "Cai"), (2008.6, 1.13, "Cai")]
lo = VE["results"]["TWIN-PUB"]["Lambda"][0]
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1.5, 1]})
a = ax[0]
a.step([h[0] for h in hist] + [2026.9], [h[1] for h in hist] + [hist[-1][1]], where="post", color=BLUE, lw=1.1)
a.plot([h[0] for h in hist], [h[1] for h in hist], "o", color=BLUE, ms=3.5)
LAB = {0: (1.5, -0.05), 3: (1.5, 0.0), 4: (1.5, -0.03), 5: (-10.5, 0.0), 8: (-4, -0.10), 10: (-1, -0.16)}
for k, (yr, c, nm) in enumerate(hist):
    if k in LAB:
        dx, dy = LAB[k]
        a.annotate("%s %g" % (nm.replace("--", "\u2013"), c), (yr, c), (yr + dx, c + dy), fontsize=6.8, color=INK)
a.plot([2026.9], [lo], "s", color=RED, ms=5)
a.annotate("this paper %.3f" % (np.floor(lo * 1000) / 1000), (2026.9, lo), (2011, 1.19), fontsize=7.5, color=RED,
           arrowprops={"arrowstyle": "-", "color": RED, "lw": 0.6})
a.plot([2025], [1.2759], "o", mfc="white", mec=GREY, ms=4.5)
a.annotate("R. Li 1.2759 (preprint)", (2025, 1.2759), (1996, 1.29), fontsize=6.8, color=GREY,
           arrowprops={"arrowstyle": "-", "color": GREY, "lw": 0.5})
a.set_xlim(1970, 2030); a.set_ylim(0.25, 1.36)
a.set_xlabel("year"); a.set_ylabel(r"constant $C$ in $\pi_{1,2}(x)\geq C\,C_2x/\log^2x$")
a.grid(True, lw=0.3, color="#dddddd")
b = ax[1]
vals = [("Wu 2004", 1.104, BLUE), ("Cai 2008a", 1.123, BLUE), ("Cai 2008b", 1.13, BLUE)]
for k, (nm, c, col) in enumerate(vals):
    b.barh(k, c - 1.09, left=1.09, color=col, height=0.55, alpha=0.75)
    b.text(c + 0.001, k, "%g" % c, va="center", fontsize=7.5)
pub = VE["results"]["TWIN-PUB"]["Lambda"]; ml = VE["results"]["TWIN-ML"]["Lambda"]
b.barh(3, pub[0] - 1.09, left=1.09, color=RED, height=0.55, alpha=0.8)
b.plot(pub, [3, 3], "-", color=INK, lw=2.2)
b.text(pub[1] + 0.001, 3, "[%.4f, %.4f]" % (pub[0], pub[1]), va="center", fontsize=6.8)
b.barh(4, ml[0] - 1.09, left=1.09, color=RED, height=0.55, alpha=0.3, hatch="///", edgecolor=RED)
b.plot(ml, [4, 4], "-", color=INK, lw=2.2)
b.text(ml[1] + 0.001, 4, "[%.4f, %.4f]" % (ml[0], ml[1]), va="center", fontsize=6.8)
b.set_yticks(range(5)); b.set_yticklabels([v[0] for v in vals] + [r"$\Lambda(W_{\rm tw})$", r"same, Hyp. L"], fontsize=7.5)
b.set_xlim(1.09, 1.175); b.set_xlabel("constant (enclosures in black)")
b.grid(True, axis="x", lw=0.3, color="#dddddd")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig1_twin_constant_history.pdf"))
plt.close(fig)

# ---------------------------------------------------------------- figure 2: level data
def theta_sw(nu):
    c = [(1 / 15, (6 - 5 * nu) / 10), (1 / 10, 0.5 + nu), (3 / 14, (5 - 2 * nu) / 8), (1 / 4, (3 + 2 * nu) / 6),
         (2 / 7, (2 - nu) / 3), (2 / 5, (2 + nu) / 4), (1 / 2, 1 - nu)]
    for brk, v in c:
        if nu <= brk:
            return v
    return 0.5

def th_pub(t):
    return 4 / 7 if t <= 2 / 7 else (2 - 5 * t if t <= 0.29 else (11 / 20 if t <= 1 / 3 else 0.5))

def th_ml(t, a0=1 / 12):
    v = th_pub(t)
    if t <= 1 / 5:
        v = max(v, (3 - a0) / 5)
        if t >= 1 / 7:
            v = max(v, (1 + t) / 2)
    elif t <= 2 / 7:
        v = max(v, (2 - t) / 3)
    return v

fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.7))
a = ax[0]
t = np.linspace(1 / 12, 0.36, 800)
a.plot(t, [th_pub(x) for x in t], color=BLUE, lw=1.3, label="published (BFI, Fouvry\u2013Grupp)")
a.plot(t, [th_ml(x) for x in t], color=RED, lw=1.1, ls="--", label="Hypothesis L (Maynard\u2013Lichtman)")
a.axhline(0.5, color=GREY, lw=0.6, ls=":")
for xx in (1 / 7, 1 / 5, 2 / 7, 1 / 3):
    a.axvline(xx, color="#cccccc", lw=0.5)
a.set_xticks([1 / 12, 1 / 7, 1 / 5, 2 / 7, 1 / 3]); a.set_xticklabels(["1/12", "1/7", "1/5", "2/7", "1/3"])
a.set_ylim(0.49, 0.61); a.set_xlabel(r"$t$ (single mark at $x^{t}$)"); a.set_ylabel(r"level $\vartheta_1(t)$")
a.legend(fontsize=6.8, loc="lower left", frameon=False)
b = ax[1]
nu = np.linspace(0.005, 0.6, 1200)
b.plot(nu, [theta_sw(x) for x in nu], color=BLUE, lw=1.3)
b.axhline(4 / 7, color=GREY, lw=0.6, ls=":"); b.text(0.505, 4 / 7 + 0.002, "4/7", fontsize=7, color=GREY)
b.axhline(0.5, color=GREY, lw=0.6, ls=":")
for xx in (1 / 15, 1 / 10, 3 / 14, 1 / 4, 2 / 7, 2 / 5, 1 / 2):
    b.axvline(xx, color="#cccccc", lw=0.5)
b.set_xticks([1 / 10, 3 / 14, 2 / 7, 2 / 5, 1 / 2]); b.set_xticklabels(["1/10", "3/14", "2/7", "2/5", "1/2"], fontsize=7.5)
b.set_ylim(0.49, 0.61); b.set_xlabel(r"$\nu$ (sub-product of size $x^{\nu}$)"); b.set_ylabel(r"level $\theta(\nu)$ of the switched sums")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig2_level_data.pdf"))
plt.close(fig)

# ---------------------------------------------------------------- figure 3: weights and alpha0 scan
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
a = ax[0]
op = LP["optimum"]["PUB"]
e = op["edges"]; M = op["M"]
a.step(e[:M + 1], op["phi"] + [op["phi"][-1]], where="post", color=BLUE, lw=1.2, label="optimum of the programme")
ex = LP["explicit"]["PUB"]
ee = ex["edges"]; Mx = len(ex["phi"])
a.step(ee[:Mx + 1], ex["phi"] + [ex["phi"][-1]], where="post", color=RED, lw=1.0, ls="--", label=r"explicit weight $W_{\rm tw}$")
a.set_xlabel(r"$t$"); a.set_ylabel(r"single-mark coefficient $\varphi$")
a.set_xticks([1 / 12, 1 / 7, 1 / 5, 2 / 7, 1 / 3]); a.set_xticklabels(["1/12", "1/7", "1/5", "2/7", "1/3"])
a.set_ylim(0, 0.75); a.legend(fontsize=7, frameon=False, loc="lower left"); a.grid(True, lw=0.3, color="#dddddd")
b = ax[1]
for prof, col, ls, lab in (("PUB", BLUE, "-", "published levels"), ("ML", RED, "--", "Hypothesis L")):
    sc = LP["scan"][prof]
    b.plot([1 / s["alpha0"] for s in sc], [s["C"] for s in sc], "o" + ls, color=col, ms=3.5, lw=1.0, label=lab)
    b.plot([1 / s["alpha0"] for s in sc], [s["C_nopairs"] for s in sc], "s:", color=col, ms=2.5, lw=0.7, alpha=0.6)
b.axhline(1.13, color=GREY, lw=0.7, ls=":"); b.text(9.95, 1.134, "Cai 1.13", fontsize=7, color=GREY)
b.axhline(1.104, color=GREY, lw=0.7, ls=":"); b.text(12.3, 1.092, "Wu 1.104", fontsize=7, color=GREY)
b.set_xlabel(r"$1/\alpha_0$"); b.set_ylabel(r"value of the programme")
b.set_ylim(0.7, 1.2); b.legend(fontsize=7, frameon=False, loc="lower left")
b.text(11.6, 0.80, "dotted: no pair marks", fontsize=6.8, color=INK)
b.grid(True, lw=0.3, color="#dddddd")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig3_weights_and_scan.pdf"))
plt.close(fig)
print("figures written")
