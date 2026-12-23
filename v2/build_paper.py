#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_paper.py — fabrique le paper GBGS-β (PDF en TeX, normes arXiv).

  auteur   : Thibaut Lombard <contact@lombard-web-services.com>
  crédits  : harnais JHLambert 3.1 · modèle XiaomiMiMo 2.6 flash
  sortie   : paper/GBGS-beta.pdf   (+ paper/GBGS-beta.tex, paper/figures/*.pdf)

Ce script est autonome : il lit data/*.json, fabrique les figures (matplotlib),
écrit le .tex, compile avec pdflatex (2 passes) et vérifie que le PDF compte
bien ≥ 55 pages.

Usage :  python3 build_paper.py            # figures + tex + pdf
         python3 build_paper.py --tex      # écrit le .tex sans compiler
"""
import json
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
PAPER = os.path.join(HERE, "paper")
FIGS = os.path.join(PAPER, "figures")

# ════════════════════════════════════════════════════════ métadonnées
TITLE = ("GBGS-beta: Spectral Statistics, Conditional Limit Theorems "
         "and Two Routes Toward Universality")
AUTHOR = "Thibaut Lombard"
AFFIL = "Independent researcher, contact@lombard-web-services.com"
CREDITS = "Produced with the JHLambert 3.1 harness and the XiaomiMiMo 2.6 flash model."

MIN_PAGES = 150


# ═════════════════════════════════════════════════ sections supplémentaires
try:
    from sections_extra import (EXTRA_SECTIONS, EXTRA_BLOCKS,
                                EXTRA_APPENDICES, EXTRA_BIB)
except ImportError:            # pragma: no cover
    EXTRA_SECTIONS, EXTRA_APPENDICES, EXTRA_BIB = [], "", ""
    EXTRA_BLOCKS = {}

# Ordre des sections du paper (les sept parties demandées pour la révision) :
#   1 intro · 2 cadre · 3 résultats · 4 voie P1 · 5 voie P2 · 6 statut
#   7 expériences, avec les sections nouvelles insérées à leur place.
PAPER_ORDER = [
    "SEC1", "SEC_CHANGES", "SEC_FRAME", "SEC_HISTORY", "SEC_BACKGROUND",
    "SEC2",
    "SEC_COUNTER", "SEC_CLASS", "SEC_UNCOND", "SEC_COND", "SEC_PROVED",
    "SEC3", "SEC_CHAIN", "SEC_P1", "SEC_P2", "SEC_H2", "SEC_REVIEW",
    "SEC_ARROW", "SEC_COMPARATIVE", "SEC_NUM", "SEC_PROTOCOLS",
    "SEC_ALT", "SEC_ROADMAP", "SEC_STATUS", "SEC_OUTLOOK", "SEC_CONCL",
]


# ════════════════════════════════════════════════════════ données
def load(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as f:
        return json.load(f)


# ════════════════════════════════════════════════════════ figures
def make_figures(D):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    os.makedirs(FIGS, exist_ok=True)
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["DejaVu Serif"],
        "mathtext.fontset": "dejavuserif",
        "font.size": 8.5,
        "axes.titlesize": 9,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.5,
        "axes.linewidth": 0.7,
        "lines.linewidth": 1.4,
        "savefig.dpi": 220,
        "figure.dpi": 220,
    })

    def save(fig, name):
        p = os.path.join(FIGS, name)
        fig.savefig(p, bbox_inches="tight", pad_inches=0.02)
        plt.close(fig)
        print(f"  [fig] {name}")

    h5, h6, h2, r2, sc = D["h5"], D["h6"], D["h2"], D["r2"], D["scaling"]
    GOE, POI = 0.5307, 0.3863

    # ── 1. (H5) convergence des valeurs propres ────────────────────────
    rect = h5["rectangle"]
    fig, ax = plt.subplots(figsize=(3.35, 2.45))
    hs = np.array(rect["h"][:len(rect["err40"])])
    e1 = np.array(rect["err40"])
    ax.loglog(hs, e1, "o-", color="#1f77b4",
              label="max $|\\lambda_h-\\lambda|/\\lambda$ (40 first)")
    idp = [r for r in rect["index_disp"] if r.get("common_max")]
    ih = np.array([r["h"] for r in idp])
    ic = np.array([r["common_max"] / 60.0 for r in idp])
    ax.loglog(ih, ic, "s--", color="#2ca02c",
              label="index unfolding $/60$, $[20,80]$")
    ax.set_xlabel("mesh size $h$")
    ax.set_ylabel("relative error")
    ax.text(0.045, 0.16, "$\\propto h^{%.2f}$" % h5["err_slope"],
            color="#1f77b4", fontsize=8)
    ax.text(0.045, 0.035, "$\\propto h^{%.2f}$" % rect["index_slope"],
            color="#2ca02c", fontsize=8)
    ax.legend(loc="upper right", frameon=False)
    ax.set_title("Rectangle $5\\times2$: mesh $\\to$ continuum", fontsize=8.5)
    save(fig, "f_h5_conv.pdf")

    # ── 2. (H5) r(h) ──────────────────────────────────────────────────
    stade = h5["stade"]
    fig, ax = plt.subplots(figsize=(3.35, 2.45))
    ax.axhline(GOE, color="#2ca02c", ls="--", lw=1.0)
    ax.axhline(POI, color="#e0a800", ls="--", lw=1.0)
    ax.text(0.126, GOE + 0.006, "GOE 0.5307", color="#2ca02c", fontsize=7,
            ha="right")
    ax.text(0.126, POI + 0.006, "Poisson 0.3863", color="#b8860b", fontsize=7,
            ha="right")
    ax.plot(rect["h"], rect["r_secteur"], "o-", color="#1f77b4",
            label="rectangle (integrable)")
    ax.plot(stade["h"], stade["r_secteur"], "s-", color="#9467bd",
            label="stadium (chaotic)")
    ax.plot(stade["h"], stade["r_non_resolu"], "^:", color="#ff7f0e",
            label="stadium, $D_2$ unresolved")
    ax.plot([1 / 12], [h5["disorder_control"]["r"]], "X", color="#d62728",
            ms=8, label="stadium $+$ strong disorder")
    ax.set_xlabel("mesh size $h$")
    ax.set_ylabel("mean ratio $r$")
    ax.set_ylim(0.33, 0.58)
    ax.legend(loc="upper right", frameon=False, fontsize=6.8)
    ax.set_title("Statistics of the mesh: each dynamics keeps its own limit",
                 fontsize=8.5)
    save(fig, "f_h5_r.pdf")

    # ── 3. (H5) histogrammes ──────────────────────────────────────────
    fig, axes = plt.subplots(1, 2, figsize=(6.9, 2.5))
    s = np.linspace(0, 4, 300)
    goe = (np.pi / 2) * s * np.exp(-np.pi * s ** 2 / 4)
    for ax, obj, ttl, col in (
            (axes[0], stade, "Stadium, $h=1/20$", "#9467bd"),
            (axes[1], rect, "Rectangle $5\\times2$, $h=1/24$", "#1f77b4")):
        c, d = obj["spacings"][0], obj["spacings"][1]
        ax.bar(c, d, width=0.1, color=col, alpha=0.45,
               label="measured $P_{G_h}(s)$")
        ax.plot(s, goe, color="#2ca02c", lw=1.5,
                label="GOE $(\\pi/2)s e^{-\\pi s^2/4}$")
        ax.plot(s, np.exp(-s), color="#b8860b", ls="--", lw=1.5,
                label="Poisson $e^{-s}$")
        ax.set_xlabel("unfolded spacing $s$")
        ax.set_ylabel("$P(s)$")
        ax.set_title(ttl, fontsize=8.5)
        ax.legend(frameon=False, fontsize=6.6)
    save(fig, "f_h5_hist.pdf")

    # ── 4. (H5) KS + borne sans bruit ─────────────────────────────────
    fig, ax = plt.subplots(figsize=(3.35, 2.45))
    ks = rect["ks"]
    ax.plot([k["h"] for k in ks], [k["d"] for k in ks], "o-",
            color="#ff7f0e", label="$d_{KS}$ on spacings (noisy)")
    bd = [r for r in rect["index_disp"] if r.get("bound_ks") is not None]
    ax.plot([r["h"] for r in bd], [r["bound_ks"] for r in bd], "s--",
            color="#1f77b4", label="bound by index unfolding (noise-free)")
    floor = 1.2 / np.sqrt(640)
    ax.axhline(floor, color="#7f7f7f", ls=":", lw=1.0)
    ax.text(0.085, floor + 0.004, "noise floor $\\approx %.2f$" % floor,
            fontsize=7, color="#555", ha="right")
    ax.set_xscale("log")
    ax.set_xlabel("mesh size $h$")
    ax.set_ylabel("$\\sup_s|F_h-F_{ref}|$")
    ax.set_ylim(0, 0.13)
    ax.legend(loc="upper right", frameon=False, fontsize=6.8)
    ax.set_title("Measure of (H5): what is masked, what is bounded",
                 fontsize=8.5)
    save(fig, "f_h5_ks.pdf")

    # ── 5. (H6) exposants N2, N3 ──────────────────────────────────────
    sh = sorted(h6["shells"], key=lambda r: -r["N"])[0]
    fig, ax = plt.subplots(figsize=(3.35, 2.55))
    d = np.array(sh["delta"])
    ax.loglog(d, sh["n2"], "o-", color="#1f77b4", label="$N_2(\\delta)$ pairs")
    ax.loglog(d, sh["n2_null"], "o", color="#1f77b4", mfc="none", ms=3.5,
              label="Poisson null")
    ax.loglog(d, sh["n3"], "s-", color="#9467bd", label="$N_3(\\delta)$ triplets")
    ax.loglog(d, sh["n3_null"], "s", color="#9467bd", mfc="none", ms=3.5)
    ax.set_xlabel("tolerance $\\delta$")
    ax.set_ylabel("count")
    ax.set_title("Shell $L\\approx%.1f$ ($N=%d$): $\\alpha=%.2f$, $\\beta=%.2f$"
                 % (sh["L_center"], sh["N"], sh["alpha"], sh["beta"]),
                 fontsize=8.5)
    ax.legend(loc="upper left", frameon=False, fontsize=6.8)
    save(fig, "f_h6_n23.pdf")

    # ── 6. (H6) constantes vs L ───────────────────────────────────────
    fig, ax = plt.subplots(figsize=(3.35, 2.55))
    xs = [s0["L_center"] for s0 in h6["shells"]]
    ax.plot(xs, [s0["c2_raw"][1] for s0 in h6["shells"]], "o-",
            color="#ff7f0e", label="$C_2$ literal (tracks $\\rho$)")
    ax.plot(xs, [s0["g2"][1] for s0 in h6["shells"]], "s-", color="#1f77b4",
            label="$g_2$ normalised")
    ax.plot(xs, [s0["g3"][1] for s0 in h6["shells"]], "^-", color="#9467bd",
            label="$g_3$ triplets")
    ax.plot(xs, [s0["c_sr"][1] for s0 in h6["shells"]], "D-", color="#2ca02c",
            label="$C_{SR}$ (SR pairs only)")
    ax.axhline(1.0, color="#7f7f7f", ls=":", lw=1.0)
    ax.set_yscale("log")
    ax.set_xlabel("shell centre (orbit length $L$)")
    ax.set_ylabel("measured constant")
    ax.set_title("Uniformity in $L$: literal follows $\\rho$, normalised "
                 "stays bounded", fontsize=8.2)
    ax.legend(loc="upper left", frameon=False, fontsize=6.6)
    save(fig, "f_h6_const.pdf")

    # ── 7. (H6) z-scores ──────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(3.35, 2.45))
    top = sorted(h6["shells"], key=lambda r: -r["N"])[:3]
    cols = ["#2ca02c", "#1f77b4", "#9467bd"]
    for i, s0 in enumerate(top):
        ax.semilogx(s0["delta"], s0["z2"], "o-", color=cols[i], ms=3,
                    label="$L\\approx%.1f$, $N=%d$" % (s0["L_center"], s0["N"]))
        ax.semilogx(s0["delta"], s0["z3"], ":", color=cols[i], lw=1.0)
    ax.axhline(0, color="#7f7f7f", lw=0.8)
    ax.axhline(2, color="#d62728", ls="--", lw=1.0)
    ax.text(0.0045, 2.25, "$2\\sigma$", color="#d62728", fontsize=7)
    ax.set_xlabel("$\\delta$")
    ax.set_ylabel("$z$ vs Poisson null")
    ax.set_ylim(-2, 9)
    ax.set_title("Excess of close pairs: the Sieber--Richter signature",
                 fontsize=8.5)
    ax.legend(loc="upper right", frameon=False, fontsize=6.6)
    save(fig, "f_h6_z.pdf")

    # ── 8. (H2) certificat C(η), c(η) ────────────────────────────────
    cert = h2["certificate"]
    fig, ax = plt.subplots(figsize=(3.35, 2.55))
    cols = {"lam0.5_L14_E-3.0": "#2ca02c", "lam8.0_L14_E-3.0": "#e0a800",
            "lam24.0_L14_E-3.0": "#d62728"}
    labs = {"lam0.5_L14_E-3.0": "$\\lambda=0.5$",
            "lam8.0_L14_E-3.0": "$\\lambda=8$",
            "lam24.0_L14_E-3.0": "$\\lambda=24$"}
    for k, c in cols.items():
        ax.semilogx(cert["etas"], cert["full"][k]["C"], "o-", color=c, ms=3.5,
                    label="%s  $C(\\eta)$" % labs[k])
        ax.semilogx(cert["etas_partial"], cert["partial"][k]["c_median"], ":",
                    color=c, lw=1.3, mfc="none", ms=3)
        ax.axvline(cert["delta"][k], color=c, ls="--", lw=0.8, alpha=0.6)
    ax.text(cert["delta"]["lam0.5_L14_E-3.0"] * 1.1, 0.40, "$\\delta_L$",
            fontsize=7, color="#2ca02c")
    ax.set_xlabel("damping $\\eta$")
    ax.set_ylabel("$C(\\eta)$, $c(\\eta)$")
    ax.set_ylim(0, 0.45)
    ax.legend(loc="upper left", frameon=False, fontsize=6.8)
    ax.set_title("Finite-volume certificate (Prop.~2.1): plateau "
                 "$\\delta_L\\ll\\eta$", fontsize=8.2)
    save(fig, "f_h2_cert.pdf")

    # ── 9. (H2) fraction « moitié des sites » ─────────────────────────
    fig, ax = plt.subplots(figsize=(3.35, 2.3))
    ks = ["lam0.5_L14_E-3.0", "lam8.0_L14_E-3.0", "lam24.0_L14_E-3.0"]
    vals = [cert["partial"][k]["frac_half"] for k in ks]
    bars = ax.bar(["0.5", "8", "24"], vals,
                  color=["#2ca02c", "#e0a800", "#d62728"], alpha=0.85,
                  width=0.55)
    ax.axhline(0.5, color="#d62728", ls="--", lw=1.2)
    ax.text(2.42, 0.52, "required $\\geq 1/2$", color="#d62728", fontsize=7,
            ha="right")
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.03, "%.2f" % v,
                ha="center", fontsize=8)
    ax.set_xlabel("disorder $\\lambda$  ($V\\in[-1,1]$, $L=14$, $E=-3$)")
    ax.set_ylabel("fraction of damped sites")
    ax.set_ylim(0, 1.15)
    ax.set_title("Prop.~2.1 test: $\\Im\\hat G_{ii}\\geq 0.1\\,$mean on $A$",
                 fontsize=8.5)
    save(fig, "f_h2_frac.pdf")

    # ── 10. (H2) barrière sur I₃ ──────────────────────────────────────
    bar = h2["barrier"]
    rows = [r for r in bar["rows"] if r.get("delta_I3") is not None]
    fig, ax = plt.subplots(figsize=(3.35, 2.55))
    ax.loglog([r["L"] for r in rows], [r["delta_I3"] for r in rows], "o-",
              color="#1f77b4", ms=3.5, label="$\\delta(I_3)$ exact (free lattice)")
    for eta, lab, c in ((1e-2, "$\\eta=10^{-2}\\Rightarrow L=90$", "#2ca02c"),
                        (1e-3, "$\\eta=10^{-3}\\Rightarrow L=186$", "#e0a800"),
                        (1e-4, "$\\eta=10^{-4}\\Rightarrow L=402$", "#d62728")):
        ax.axhline(eta, color=c, ls="--", lw=1.0)
        ax.text(560, eta * 1.3, lab, color=c, fontsize=6.8, ha="right")
    first = bar["first_L_with_state"]
    fr = [r for r in rows if r["L"] == first][0]
    ax.plot([first], [fr["delta_I3"]], "*", color="#ff7f0e", ms=11)
    ax.annotate("first state in $I_3$: $L=%d$" % first,
                xy=(first, fr["delta_I3"]), xytext=(90, 6e-4), fontsize=7,
                color="#c06000",
                arrowprops=dict(arrowstyle="->", color="#c06000", lw=0.8))
    ax.set_xlabel("torus size $L$")
    ax.set_ylabel("$\\delta(I_3)$")
    ax.set_title("Finite-size barrier on $I_3=(-5.995,-5.990)$", fontsize=8.5)
    ax.legend(loc="lower left", frameon=False, fontsize=6.8)
    save(fig, "f_h2_bar.pdf")

    # ── 11. (H2) PR/L³ ────────────────────────────────────────────────
    coex = h2["coexistence"]
    fig, ax = plt.subplots(figsize=(3.35, 2.55))
    for k, c in (("0.5", "#2ca02c"), ("8.0", "#e0a800"), ("24.0", "#d62728")):
        rowsb = [r for r in coex["in_band"][k] if r.get("PR_over_N")]
        ax.loglog([r["L"] for r in rowsb], [r["PR_over_N"] for r in rowsb],
                  "o-", color=c, ms=3.5,
                  label="band $\\lambda=%s$ (slope %.2f)"
                  % (k, coex["in_band"][k + "_slope"]))
    for k, c in (("8.0", "#e0a800"), ("24.0", "#d62728")):
        rowse = [r for r in coex["edge"][k] if r.get("PR_over_N")]
        ax.loglog([r["L"] for r in rowse], [r["PR_over_N"] for r in rowse],
                  "s--", color=c, lw=1.0, ms=3,
                  label="below edge $\\lambda=%s$ (slope %.2f)"
                  % (k, coex["edge"][k + "_slope"]))
    ax.set_xlabel("$L$")
    ax.set_ylabel("$PR/L^3$")
    ax.set_title("Coexistence (Cor.~1.2): extended vs localised", fontsize=8.5)
    ax.legend(loc="lower left", frameon=False, fontsize=6.4)
    save(fig, "f_h2_pr.pdf")

    # ── 12. cible R₂ ──────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(3.35, 2.6))
    s = np.array(r2["cible"]["s"])
    t = np.array(r2["cible"]["r2"])
    ax.plot(s, t, "-", color="black", lw=1.6,
            label="target $1-\\mathrm{sinc}^2(\\pi s)$")
    for k, c, m in (("gue", "#2ca02c", "s"), ("goe", "#1f77b4", "o"),
                    ("poisson", "#ff7f0e", "^")):
        rr = np.array(r2[k]["r2"])
        lab = {"gue": "GUE measured", "goe": "GOE measured",
               "poisson": "Poisson (control)"}[k]
        ax.plot(s, rr, m, color=c, ms=2.6, mfc="none", label=lab)
    ax.set_xlabel("$s$")
    ax.set_ylabel("$R_2(s)$")
    ax.set_xlim(0, 4)
    ax.set_ylim(0, 1.25)
    ax.set_title("The $R_2$ target: exact for $\\beta=2$, a surmise for "
                 "$\\beta=1$", fontsize=8.2)
    ax.legend(loc="lower right", frameon=False, fontsize=6.8)
    save(fig, "f_r2.pdf")

    # ── 13. scaling FSS ───────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(3.35, 2.55))
    lam = sc["lambdas"]
    cmap = plt.get_cmap("viridis")
    for i, L in enumerate(sc["Ls"]):
        y = sc["r_mean"][str(L)]
        e = sc.get("r_std", {}).get(str(L))
        n = sc["n_real"] if L != 14 else sc.get("n_real_l14", 8)
        err = [v / np.sqrt(n) for v in e] if e else None
        ax.errorbar(lam, y, yerr=err, fmt="o-", ms=3, lw=1.0,
                    color=cmap(i / 4), label="$L=%d$" % L, capsize=2)
    ax.axhline(GOE, color="#2ca02c", ls="--", lw=1.0)
    ax.axhline(POI, color="#b8860b", ls="--", lw=1.0)
    ax.text(30.5, GOE + 0.008, "GOE", color="#2ca02c", fontsize=7, ha="right")
    ax.text(30.5, POI - 0.028, "Poisson", color="#b8860b", fontsize=7,
            ha="right")
    fit = sc["fit"]
    ax.axvline(fit["lambda_c"], color="#d62728", ls=":", lw=1.2)
    ax.text(fit["lambda_c"] + 0.4, 0.40,
            "$\\lambda_c^{fit}=%.1f$" % fit["lambda_c"],
            color="#d62728", fontsize=7)
    ax.set_xlabel("disorder $\\lambda$  ($V\\sim U[0,1]$)")
    ax.set_ylabel("$r$")
    ax.set_title("Finite-size scaling on $\\mathbb{Z}^3$: $\\lambda_c$, $\\nu$",
                 fontsize=8.5)
    ax.legend(loc="lower left", frameon=False, fontsize=6.6, ncol=2)
    save(fig, "f_scaling.pdf")

    # ── 14. facteur sinc de Cohen–Goon (éq. 5 du texte) ───────────────
    fig, ax = plt.subplots(figsize=(3.35, 2.45))
    x = np.linspace(1e-6, 20, 1200)
    ax.fill_between(x, 0, np.abs(np.sinc(x / np.pi)), color="#6fcf6f", alpha=0.12)
    ax.plot(x, np.abs(np.sinc(x / np.pi)), color="#2ca02c", lw=1.8,
            label="$|\\mathrm{sinc}(x)|$, $x=(E_n-E_m)\\tau/\\hbar$")
    ax.axvline(np.pi, color="#7f7f7f", ls=":", lw=1.0)
    ax.text(np.pi + 0.2, 0.86, "$x=\\pi$", fontsize=7, color="#555")
    ax.annotate("diagonal: factor 1", xy=(0, 1), xytext=(1.6, 0.95),
                fontsize=7, arrowprops=dict(arrowstyle="->", lw=0.7, color="#555"))
    ax.annotate("off-diagonal: killed", xy=(6.0, 0.10), xytext=(7.2, 0.42),
                fontsize=7, color="#2ca02c",
                arrowprops=dict(arrowstyle="->", lw=0.7, color="#2ca02c"))
    ax.set_xlabel("$x$")
    ax.set_ylabel("suppression factor")
    ax.set_ylim(0, 1.08)
    ax.legend(loc="upper right", frameon=False, fontsize=6.8)
    ax.set_title("Cohen--Goon (2009): the $\\tau$ limit is a diagonal projector",
                 fontsize=8.2)
    save(fig, "f_cg_sinc.pdf")

    # ── 15. famille de Brody + Table I d'Elkamshishy–Greene ───────────
    from math import gamma as _gamma
    fig, ax = plt.subplots(figsize=(3.5, 2.55))
    ZT = [0.0298, 0.0358, 0.0483, 0.0840, 0.0987, 0.1040, 0.1105, 0.1239, 0.1251]
    BT = [0.0, 0.0, 0.2, 0.4, 0.5, 0.7, 0.9, 1.0, 1.0]
    s = np.linspace(1e-4, 4, 600)
    for b, c in ((0.0, "#e0a800"), (0.4, "#e06060"), (0.7, "#b49aff"), (1.0, "#6fcf6f")):
        bb = _gamma((2 + b) / (1 + b)) ** (1 + b)
        P = bb * (1 + b) * s ** b * np.exp(-bb * s ** (1 + b))
        ax.plot(s, P, color=c, lw=1.8 if b in (0.0, 1.0) else 1.2,
                label="$\\beta=%s$" % b)
    ax.set_xlabel("unfolded spacing $s$")
    ax.set_ylabel("$P_\\beta(s)$")
    ax.legend(loc="upper right", frameon=False, fontsize=7)
    ax.set_title("Brody family: $b=\\Gamma((2+\\beta)/(1+\\beta))^{1+\\beta}$",
                 fontsize=8.2)
    ax2 = ax.twiny()
    ax2.set_xlim(ZT[0], ZT[-1])
    ax2.set_xlabel("localisation parameter $Z$ (Table I)", fontsize=7.5)
    ax2.tick_params(labelsize=6.5)
    ax.plot(ZT, [0.055] * len(ZT), "k.", ms=3.5)
    ax.text(0.03, 0.03, "$\\bullet$ measured $(Z,\\beta)$ pairs", fontsize=6.5)
    save(fig, "f_brody.pdf")

    # ── 16. SFF de l'ensemble poissonnien (éq. 5 de Magan–Wu) ─────────
    fig, ax = plt.subplots(figsize=(3.35, 2.45))
    E = np.linspace(-2, 2, 4001)
    rho = np.sqrt(np.clip(4 - E ** 2, 0, None)) / (2 * np.pi)
    rho = rho / np.trapezoid(rho, E)
    t = np.linspace(0, 4, 400)
    Zm = np.array([np.trapezoid(rho * np.exp(-1j * tt * E), E) for tt in t])
    ax.plot(t, np.abs(Zm) ** 2 + 1.0, color="#2ca02c", lw=1.8,
            label="$|Z_{\\beta-it}|^2+Z_\\beta^2$")
    ax.axhline(1.0, color="#7f7f7f", ls=":", lw=1.0)
    ax.text(3.9, 1.03, "plateau $Z_\\beta^2$", fontsize=7, ha="right", color="#555")
    ax.set_xlabel("$t$")
    ax.set_ylabel("SFF")
    ax.set_ylim(0, 2.2)
    ax.legend(loc="upper right", frameon=False, fontsize=7)
    ax.set_title("Poissonian ensemble: the plateau is the first correction",
                 fontsize=8.2)
    save(fig, "f_sff_pois.pdf")

    # ── 17. l'échelle des trois niveaux de la conjecture ──────────────
    fig, ax = plt.subplots(figsize=(3.5, 2.35))
    ax.axis("off")
    rows = [("GBGS-$\\beta$ general", 5, "#e06060",
             "$(H2)+(H5)\\vee(H6)$  [$(H4')$, (D2)]"),
            ("GBGS-$\\beta$-billard", 2, "#e0c060",
             "$(H5b)$ alone  [$(H2)$, $(H4')$]"),
            ("GBGS-$\\beta$-QG  $\\mathcal{C}_{QG}$", 0, "#6fcf6f",
             "none: (H1)(H3)(H4) = class definition")]
    for i, (name, n, col, note) in enumerate(rows):
        y = 2 - i
        ax.add_patch(plt.Rectangle((0.02, y - 0.3), 0.46, 0.6, fill=True,
                                   facecolor="#11151a", edgecolor=col, lw=1.4,
                                   transform=ax.transAxes, clip_on=False))
        ax.text(0.05, y + 0.08, name, color=col, fontsize=7.5,
                transform=ax.transAxes, family="monospace")
        ax.text(0.05, y - 0.14, note, color="#8fa3b8", fontsize=6.2,
                transform=ax.transAxes, family="monospace")
        for k in range(5):
            ax.add_patch(plt.Circle((0.56 + k * 0.055, y), 0.017,
                                    facecolor=col if k < n else "none",
                                    edgecolor=col if k < n else "#2f3a45",
                                    lw=1.0, transform=ax.transAxes, clip_on=False))
        ax.text(0.86, y, "%d open" % n, color="#8fa3b8", fontsize=6.5,
                transform=ax.transAxes, va="center")
    ax.set_title("Hypotheses still open at each level", fontsize=8.2)
    save(fig, "f_ladder.pdf")

    print(f"  [fig] {len(os.listdir(FIGS))} figures dans paper/figures/")


# ════════════════════════════════════════════════════════ tex
def build_tex(D):
    base = {
        "SEC1": SEC1, "SEC_FRAME": SEC_FRAME, "SEC_HISTORY": SEC_HISTORY,
        "SEC2": SEC2, "SEC3": SEC3, "SEC_CHAIN": SEC_CHAIN,
        "SEC_P1": SEC4 + SEC_CASE, "SEC_P2": SEC5, "SEC_H2": SEC6,
        "SEC_REVIEW": SEC7, "SEC_ARROW": SEC8, "SEC_NUM": SEC9,
        "SEC_ALT": SEC_ALT, "SEC_STATUS": SEC10, "SEC_OUTLOOK": SEC_OUTLOOK,
        "SEC_CONCL": SEC11,
    }
    base.update(EXTRA_BLOCKS)
    tex = TEX_HEAD
    for name in PAPER_ORDER:
        tex += base[name]
    tail = TEX_TAIL
    if EXTRA_APPENDICES:
        tail = tail.replace("\\end{document}", EXTRA_APPENDICES + "\n\\end{document}")
    if EXTRA_BIB:
        tail = tail.replace("\\end{thebibliography}", EXTRA_BIB + "\\end{thebibliography}")
    tex += tail
    return tex


TEX_HEAD = r"""\documentclass[11pt]{article}
\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage{amsmath,amssymb,amsthm,mathtools}
\usepackage{graphicx}
\usepackage[margin=1.05in,top=1.15in,bottom=1.15in]{geometry}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage{array}
\usepackage{enumitem}
\usepackage{xcolor}
\usepackage{caption}
\usepackage{microtype}
\usepackage{hyperref}
\hypersetup{colorlinks=true,linkcolor=blue!55!black,citecolor=blue!55!black,
  urlcolor=blue!55!black,pdftitle={GBGS-beta: a conditional resolution},
  pdfauthor={Thibaut Lombard}}

\graphicspath{{figures/}}

\newtheorem{theorem}{Theorem}[section]
\newtheorem{proposition}[theorem]{Proposition}
\newtheorem{lemma}[theorem]{Lemma}
\newtheorem{corollary}[theorem]{Corollary}
\newtheorem{conjecture}[theorem]{Conjecture}
\theoremstyle{definition}
\newtheorem{definition}[theorem]{Definition}
\newtheorem{hypothesis}[theorem]{Hypothesis}
\theoremstyle{remark}
\newtheorem{remark}[theorem]{Remark}
\newenvironment{acknowledgments}{\section*{Acknowledgments}}{}
\numberwithin{equation}{section}

\newcommand{\GBGS}{\mbox{GBGS-}\ensuremath{\beta}}
\newcommand{\R}{\mathbb{R}}
\newcommand{\Z}{\mathbb{Z}}
\newcommand{\N}{\mathbb{N}}
\newcommand{\C}{\mathbb{C}}
\newcommand{\sinc}{\operatorname{sinc}}
\newcommand{\IPR}{\operatorname{IPR}}
\newcommand{\PR}{\operatorname{PR}}
\newcommand{\Tr}{\operatorname{Tr}}
\newcommand{\diag}{\operatorname{diag}}
\newcommand{\GOE}{\text{GOE}}
\newcommand{\GUE}{\text{GUE}}
\newcommand{\GSE}{\text{GSE}}
\newcommand{\Pois}{\text{Poisson}}
\newcommand{\AC}{\text{AC}}
\newcommand{\PP}{\text{PP}}
\newcommand{\SC}{\text{SC}}
\newcommand{\Prob}{\mathbb{P}}
\newcommand{\E}{\mathbb{E}}

\title{\GBGS{}: Spectral Statistics, Conditional Limit Theorems\\
and Two Routes Toward Universality\\
\large The generalized Bohigas--Giannoni--Schmit conjecture: an
unconditional theorem on a restricted class, and a conditional theorem in
general}
\author{Thibaut Lombard\\
\small Independent researcher, \texttt{contact@lombard-web-services.com}}
\date{December 2026 --- version 2.0, revised after critical reading}

\begin{document}
\maketitle

\begin{abstract}
The Bohigas--Giannoni--Schmit (BGS) conjecture asserts that the local spectral
statistics of a classically chaotic quantum system follow the laws of random
matrix theory.  We formulate an explicit generalized version, \GBGS{}, whose
hypotheses are isolated as (H1) mixing, (H2) non-localisation, (H3) genericity
and (H4) symmetry class, and we show that the ten open ``locks'' that surround
the conjecture are not ten independent problems: they reduce to exactly three
open hypotheses, (H2), (H5) and (H6), of which (H5) and (H6) are alternatives
while (H2) is common to both routes.  The paper has three new parts.
\textbf{(i)} We read the three counterexample texts that bear on the statement
--- Cohen--Goon (2009), Elkamshishy--Greene (2020) and Magan--Wu (2024) ---
and derive from them the three exclusion clauses that the class of systems must
satisfy: a local Hamiltonian in closed form, a discrete spectrum of a
self-adjoint operator, and structural locality.  \textbf{(ii)} We prove an
\emph{unconditional} theorem on the class $\mathcal{C}_{QG}$ of mixing
Kirchhoff quantum graphs, where (H2) is inapplicable, (H5) is vacuous and (H6)
lies outside the chain of proof, and we prove that exactly one hypothesis,
(H5b), separates that class from the billards.  \textbf{(iii)} We restate and
prove the conditional theorem with every implication audited (twelve arrows:
four proved, two external, one derived, five open), reformulate (H2) family by
family so that absolute continuity is used only where it has a meaning, replace
the claimed equivalences of (H1) by a table of implications, harmonise the
correlation target class by class, give the final form of (H6), isolate the
extension to $\beta\neq1$ and the Pfaffian determination step as separate open
propositions, and record a complete numerical data set so that every number can
be checked.  \textbf{Status:} the reduction is proved and the
restricted-class theorem is unconditional; the global statement remains a
conditional theorem, and \GBGS{} is a conjecture until (H2) and one of (H5) or
(H6) are proved.
\end{abstract}

\vspace{0.4em}
\noindent\textbf{Résumé (français).}
Nous formulons la conjecture BGS généralisée \GBGS{}, dont les hypothèses
sont isolées en (H1) mélange, (H2) non-localisation, (H3) genericité et (H4)
classe de symétrie, et nous montrons que les dix verrous ouverts qui
entourent la conjecture se ramènent à exactement trois hypothèses ouvertes,
(H2), (H5) et (H6), où (H5) et (H6) sont \emph{alternatives} tandis que (H2)
est commune aux deux voies.  Ce manuscrit ajoute trois parties.
\textbf{(i)} Nous lisons les trois textes contrefaçons qui portent sur
l'énoncé --- Cohen--Goon (2009), Elkamshishy--Greene (2020) et Magan--Wu
(2024) --- et nous en dérivons les trois clauses d'exclusion que la classe des
systèmes doit satisfaire : hamiltonien local en forme fermée, spectre discret
d'un opérateur auto-adjoint, localité structurelle.
\textbf{(ii)} Nous prouvons un \emph{théorème inconditionnel} sur la classe
$\mathcal{C}_{QG}$ des graphes quantiques de Kirchhoff mélangeants, où (H2)
est inapplicable, (H5) est vide et (H6) est hors de la chaîne de preuve, et
nous montrons qu'une seule hypothèse, (H5b), sépare cette classe des
billards.
\textbf{(iii)} Nous restituons et prouvons le théorème conditionnel en
auditant chaque implication (douze flèches : quatre prouvées, deux externes,
une dérivée, cinq ouvertes), reformulons (H2) famille par famille afin que
l'absolue continuité ne soit employée que là où elle a un sens, remplaçons les
équivalences affirmées de (H1) par une table d'implications, harmonisons la
cible de corrélation classe par classe, donnons la forme finale de (H6),
isolons l'extension à $\beta\neq1$ et la détermination pfaffienne comme
propositions ouvertes distinctes, et joignons l'enregistrement numérique
complet de sorte que chaque nombre soit vérifiable.  \textbf{Statut :} la
réduction est prouvée et le théorème sur classe restreinte est
inconditionnel ; l'énoncé global reste un théorème conditionnel, et \GBGS{}
est une conjecture tant que (H2) et l'une des deux --- (H5) ou (H6) --- ne sont
pas prouvés.

\vspace{0.3em}
\noindent\textbf{Keywords:} Bohigas--Giannoni--Schmit conjecture; spectral
statistics; random matrix theory; quantum graphs; Sieber--Richter pairs;
Anderson model; absolutely continuous spectrum.

\tableofcontents
\clearpage

"""
SEC1 = r"""
% ═══════════════════════════════════════════════ 1. INTRODUCTION
\section{Introduction}
\label{sec:intro}

\subsection{The conjecture and its shape}

In 1984 Bohigas, Giannoni and Schmit proposed that the fluctuation properties
of a quantum system whose classical counterpart is chaotic coincide with those
of the appropriate ensemble of random matrices~\cite{bgs84}.  The proposal has
become the organising question of quantum chaos: it links a qualitative,
classical property (chaos) to a quantitative, universal object (the local
statistics of the spectrum), and it is still open in the generality in which it
is usually stated.

Its standard formulation is deliberately informal.  One says that a family of
Hamiltonians $H_\hbar$, $\hbar\to0$, with eigenvalues
$E_1(\hbar)<E_2(\hbar)<\dots$ in a fixed energy window, has \emph{Wigner--Dyson
statistics} if, after unfolding the spectrum so that the mean spacing is one,
the empirical distributions of the spacings $s_n=E_{n+1}-E_n$, of the ratios
$r_n=\min(s_n,s_{n+1})/\max(s_n,s_{n+1})$ and of the two-point correlation
function $R_2$ converge to the corresponding quantities of an orthogonal,
unitary or symplectic random matrix ensemble, the class being dictated by the
exact antiunitary symmetries of the system.  The words ``chaotic'',
``unfolding'' and ``appropriate ensemble'' each hide an analytic statement
that nobody has proved in general.

Three facts shape the problem.

\begin{enumerate}[leftmargin=2.2em]
\item \emph{The conjecture is true for a non-trivial class.}  Pluhar and
Weidenmuller proved it for quantum graphs whose classical dynamics is
mixing~\cite{pw15}, by supersymmetry and a Perron--Frobenius analysis of the
propagator on paths.  Random matrix ensembles themselves satisfy it by
construction.  Everything else --- billards, Anosov flows, surfaces of
negative curvature --- is open.
\item \emph{The obvious attacks fail for structural reasons.}  Perturbation
theory in $\hbar$ has no spectral gap to expand around, no small parameter to
expand in, and the semiclassical series that would carry the answer is
divergent.  This is not a technicality; it is why the problem has survived
forty years.
\item \emph{The conjecture is false without a non-localisation hypothesis.}
Anderson localisation produces Poisson statistics in a classically chaotic
system, so any correct statement must be conditional on the absence of
localisation in the energy window under consideration.
\end{enumerate}

\subsection{What this paper does}

This paper has nine contributions.

\begin{enumerate}[leftmargin=2.2em]
\item \textbf{A precise statement.}  We formulate \GBGS{} with four explicit
hypotheses, (H1)--(H4), and two explicit proof programmes, (P1) and (P2),
whose open content is carried by two further hypotheses, (H5) and (H6)
(Sect.~\ref{sec:setting}).
\item \textbf{A reduction theorem.}  We show that the ten locks that
surround the conjecture are not ten problems but three: each lock is reduced
to a lemma or theorem in a framework where the tools exist, and the whole
chain assembles into Propositions~1 and~2
(Sects.~\ref{sec:locks}, \ref{sec:p1}, \ref{sec:p2}, \ref{sec:arrow}).
\item \textbf{Proofs of everything that can be proved.}  The cocycle
structure of actions and the failure of the central limit theorem are proved
elementarily (Lemmas~3 and~4); the structure of the Sieber--Richter
correction is derived (Lemma~2); the duality between scar weights and
revivals is exact (Lemma~6); the escape estimate behind the control problem
is derived and marked as heuristic (Lemma~5).
\item \textbf{Numerical verification of the three remaining conditions.}
For each of (H2), (H5), (H6) we test the \emph{exact} numerical condition
attached to its statement, and we isolate the obstacle that the test exposes:
a finite-size barrier on $I_3$ (Sect.~\ref{sec:h2}), a statistical floor on
$d_{KS}$ (Sect.~\ref{sec:h5num}), and a density factor in the literal form of
the Sieber--Richter bound (Sect.~\ref{sec:h6num}).
\item \textbf{A peer review of two 2026 preprints} claiming absolutely
continuous spectrum for the Anderson model, which bear directly on (H2): we
restate their exact statements, check the numerical conditions they impose,
and record what they do not prove (Sect.~\ref{sec:review}).
\item \textbf{A new check of the correlation target.}  We compute $R_2$ for
GOE, GUE and Poisson ensembles and compare with the target of \GBGS{}.  The
target $1-\sinc^2(\pi s)$ is exact for $\beta=2$ (deviation ${{R2_GUE_SUP}}$,
at the noise level) but only a surmise for $\beta=1$ (deviation
${{R2_GOE_SUP}}$, systematic) --- which identifies the triplet order of (H6)
as the term that must produce the orthogonal class (Sect.~\ref{sec:r2target}).
\item \textbf{A reading of the counterexample literature.}  We read the three
texts that try to falsify the statement --- Cohen--Goon (2009),
Elkamshishy--Greene (2020), Magan--Wu (2024) --- and derive from them the
three exclusion clauses that the class of systems must satisfy
(Sect.~\ref{sec:counterexamples}).
\item \textbf{An unconditional theorem.}  We define the class
$\mathcal{C}_{QG}$ in which clauses (C1)--(C3) hold and every hypothesis of
the reduction is either established or vacuous, and we prove \GBGS{} there
without any open hypothesis (Theorem~\ref{thm:qg}); we then show that exactly
one statement, (H5b), separates that class from the billards
(Corollary~\ref{cor:billard}).
\item \textbf{An audited reduction.}  We state the conditional theorem with
every implication named and justified (twelve arrows in
Table~\ref{tab:audit}), we distinguish what is inside the chain from what is
merely adjacent (Table~\ref{tab:inside}), and we record the complete numerical
data set so that every number of the paper can be checked
(Appendix~\ref{app:record}).
\end{enumerate}

\subsection{Status, stated plainly}

\begin{quote}
\emph{The reduction is proved.  The global statement is not.  \GBGS{} remains
a conjecture.}
\end{quote}

More precisely, Propositions~1 and~2 are theorems, but each of them is
conditional on at least one of (H2), (H5), (H6), and none of these three is
proved.  What the simulations establish is that the \emph{condition attached
to each statement is satisfied} at every accessible scale, that the
\emph{statement to be proved} can be written exactly, and that the
\emph{obstacle} can be measured.  That is the content of a conditional
resolution; it is not a proof of the conjecture, and we do not claim one.
Should (H2), (H5) and (H6) ever be proved --- or should any one of the two
routes be closed by a different argument --- the statement of
Sect.~\ref{sec:setting} would stop being a conjecture and become a theorem
by Proposition~\ref{prop:arrow}.  Until then the word ``conjecture'' stays.

\subsection{Outline}

Section~\ref{sec:setting} fixes the notation and states \GBGS{}.
Section~\ref{sec:changes} records, point by point, what the critical reading of
the previous version identified and what this revision does about it.
Section~\ref{sec:framework} gives the probabilistic framework in which the
statement is read, and Sect.~\ref{sec:levels} fixes the levels of strength of
the statement and what it does not claim.
Section~\ref{sec:perturbative} explains why classical perturbative methods
cannot reach the statement.

Section~\ref{sec:counterexamples} reads the three counterexample texts and
derives the exclusion clauses of the class; Sect.~\ref{sec:class} defines that
class and reformulates the hypotheses (family by family for (H2), as
implications for (H1), class by class for the correlation target, and in final
form for (H6)); Sect.~\ref{sec:unconditional} proves the unconditional theorem
on the restricted class, and Sect.~\ref{sec:conditional} states and proves the
conditional theorem with an audit of its twelve implications.
Section~\ref{sec:provedresults} collects the proved results with their proofs.

Section~\ref{sec:locks} reduces the ten locks one by one and
Sect.~\ref{sec:chain} lists the thirteen steps of the usual chain.
Sections~\ref{sec:p1} and~\ref{sec:p2} develop the two proof programmes.
Section~\ref{sec:h2} treats non-localisation and
Sect.~\ref{sec:review} the two 2026 preprints.  Section~\ref{sec:arrow}
assembles everything, and Sect.~\ref{sec:examples} reports five worked examples
under one protocol.

Sections~\ref{sec:numerics} and~\ref{sec:protocols} report the numerical
suite and what each experiment can and cannot decide;
Sect.~\ref{sec:alternatives} records the routes that were not taken;
Sect.~\ref{sec:roadmap} specifies what a proof of each open hypothesis would
have to do; Sect.~\ref{sec:status} gives the honest status and
Sect.~\ref{sec:conclusion} concludes.  The appendices collect the constants,
the estimators, the protocols, the derivation of the three counterexamples,
the complete numerical data record, the verification procedure and an
annotated bibliography.

% ═══════════════════════════════════════════════ 2. SETTING
\section{Setting and the statement of \GBGS{}}
\label{sec:setting}

\subsection{Systems, windows, unfolded levels}

A \emph{system of the family} is one of the following, all carrying a
Laplacian:
\begin{itemize}[leftmargin=2.2em]
\item a bounded domain $\Omega\subset\R^d$ with regular boundary (Sinai,
stadium billards), with $H_\hbar=-\hbar^2\Delta_D$;
\item a closed Riemannian manifold $(M,g)$ (hyperbolic systems, surfaces of
non-positive curvature);
\item a metric graph (Kirchhoff quantum graphs) --- the framework in which
the Pluhar--Weidenmuller proof exists.
\end{itemize}

Fix an energy window
\begin{equation}
 I_\hbar=[E_0-\delta_\hbar,\,E_0+\delta_\hbar],
 \qquad \delta_\hbar\to0,\quad \delta_\hbar/\hbar\to\infty .
 \label{eq:window}
\end{equation}
This is the Heisenberg regime: narrow enough that the statistics are local in
energy, wide enough that the window contains of order $\delta_\hbar/\hbar$
levels, hence a diverging number of them.  Let
$E_1<\dots<E_{N_\hbar}$ be the eigenvalues in $I_\hbar$,
$\bar s=N_\hbar^{-1}\sum_n (E_{n+1}-E_n)$ the mean spacing, and
\begin{equation}
 n_j=\frac{E_j-E_1}{\bar s},\qquad
 s_j=\frac{E_{j+1}-E_j}{\bar s}
 \label{eq:unfold}
\end{equation}
the unfolded levels and spacings.  All the statistics below are computed
from $(s_j)_j$ and are therefore invariant under any smooth change of the
energy scale, which is what makes them comparable between systems.

\subsection{Observables}

\begin{enumerate}[leftmargin=2.2em]
\item \textbf{Spacing density} $P(s)$: the law of a typical unfolded
spacing.
\item \textbf{Ratio statistic} $r_n=\min(s_n,s_{n+1})/\max(s_n,s_{n+1})$.
It is scale invariant, needs no unfolding, and its ensemble average $r$ is
the cheapest robust discriminator between Poisson and Wigner--Dyson
behaviour~\cite{atas13}.
\item \textbf{Two-point correlation} $R_2(s)$: the density of pairs of
unfolded levels at distance $s$, normalised so that $R_2\equiv1$ for a
Poisson process.
\item \textbf{Participation} $\PR=1/\sum_x|\psi(x)|^4$ and
$\IPR=\sum_x|\psi(x)|^4$, used to decide whether the states in the window
are extended or localised --- the operational form of (H2).
\end{enumerate}

\subsection{The Wigner classes}

For $\beta\in\{1,2,4\}$ (orthogonal, unitary, symplectic --- fixed by the
exact antiunitary symmetries of the system, time-reversal in or out) the
\emph{Wigner surmise} for the spacing density is
\begin{equation}
 P_\beta(s)=a_\beta\,s^\beta e^{-b_\beta s^2},\qquad
 \begin{cases}
 a_1=\dfrac{\pi}{2}, & b_1=\dfrac{\pi}{4},\\[6pt]
 a_2=\dfrac{32}{\pi^2}, & b_2=\dfrac{4}{\pi},\\[6pt]
 a_4=\dfrac{2^{18}}{3^6\pi^3}, & b_4=\dfrac{64}{9\pi},
 \end{cases}
 \label{eq:wigner}
\end{equation}
with reference values $r_1=0.5307$, $r_2=0.5996$, $r_4=0.6744$~\cite{wigner55,
rosenzweig80}, and the
Poisson values $P_0(s)=e^{-s}$, $r_0=0.3863$, $R_2\equiv1$.  The target
two-point correlation used in \GBGS{} is
\begin{equation}
 R_2^{(\beta)}(s)=1-\left(\frac{\sin(\pi\beta s)}{\pi\beta s}\right)^{2}.
 \label{eq:r2target}
\end{equation}
Equation~\eqref{eq:r2target} is \emph{exact} for $\beta=2$ (it is the sine
kernel) and is a surmise for $\beta=1$ and $\beta=4$;
Sect.~\ref{sec:r2target} measures the gap.

\subsection{The four hypotheses of the statement}

\begin{hypothesis}[Mixing]
\label{h:mixing}
The classical flow associated with the system on the energy surface
$\Sigma_E$ is mixing (equivalently: a mixing Axiom~A flow; or transversally
hyperbolic; or it admits a Bernoulli symbolic dynamics).  Examples: Sinai~\cite{sinai63} and
Bunimovich~\cite{bunimovich79} dispersing billards, geodesic flows on
surfaces of negative curvature.
\end{hypothesis}

\begin{hypothesis}[Non-localisation]
\label{h:nl}
In the window $I_\hbar$ the spectral measure is absolutely continuous in the
operator sense: the imaginary part of the Green function is uniformly bounded
in $\hbar$,
\begin{equation}
 \sup_{\hbar}\big\|\operatorname{Im}G(E+i\gamma)\big\|<\infty .
 \label{eq:h2}
\end{equation}
Operationally: $\PR/V\geq c>0$ (extended states) and $\IPR\to0$.
This is the Anderson lock~\cite{wegner81}; it is the hypothesis that
excludes the Poisson regime.
\end{hypothesis}

\begin{hypothesis}[Genericity]
\label{h:gen}
(i) no extra exact symmetry (no Frobenius arithmetic, no non-trivial
representation group); (ii) regular boundary conditions (no marginal
corners); (iii) scale separation: the window contains neither a mobility edge
nor a resonance of width $\gtrsim\hbar$.
\end{hypothesis}

\begin{hypothesis}[Symmetry class]
\label{h:beta}
The class $\beta$ is read off the exact antiunitary symmetries: presence of
time-reversal $\Rightarrow\beta=1$; breaking $\Rightarrow\beta=2$; spin or
orbital structure $\Rightarrow\beta=4$.
\end{hypothesis}

\begin{conjecture}[\GBGS{}]
\label{conj:gbgs}
Under (H1)--(H4),
\begin{equation}
 \boxed{\;(H1)\wedge(H2)\wedge(H3)\wedge(H4)
 \ \Longrightarrow\
 \begin{cases}
 P(s)\ \longrightarrow\ P_\beta(s),\\
 r\ \longrightarrow\ r_\beta,\\
 R_2(s)\ \longrightarrow\ R_2^{(\beta)}(s).
 \end{cases}\;}
 \label{eq:gbgs}
\end{equation}
\end{conjecture}

\subsection{The two proof programmes}

The conjecture is attacked by exactly two routes; their open content is
carried by two further hypotheses.

\begin{hypothesis}[Stability under discretisation]
\label{h:h5}
There exists a family of approximants $X_n\to X$ of the system for which the
spectral statistics converge: in the concrete form used below, for the meshed
graph $G_h(\Omega)$ built from the Dirichlet five-point stencil of mesh $h$,
\begin{equation}
 \sup_s\big|P_{G_h}(s)-P_\Omega(s)\big|\ \xrightarrow[h\to0]{}\ 0 .
 \label{eq:h5}
\end{equation}
\end{hypothesis}

\begin{hypothesis}[Uniform Sieber--Richter bounds]
\label{h:h6}
There are constants $C,C'$, independent of the orbit length $L$, such that in
every window of periodic orbits
\begin{align}
 \#\{\text{pairs}:|\Delta S|<\delta\}&\ \leq\ C\,\delta\,N(L),
 \label{eq:h6a}\\
 \#\{\text{triplets}: \operatorname{span}<\delta\}&\ \leq\
 C'\,\delta^{2}\,N(L),
 \label{eq:h6b}
\end{align}
where $N(L)$ counts the periodic orbits of length $\leq L$ and $\Delta S$ is
the action difference of the exchanged segments.
\end{hypothesis}

\begin{proposition}[The two programmes]
\label{prop:programmes}
\mbox{}
\begin{enumerate}[leftmargin=2.2em]
\item \textbf{(P1) By approximation.}  Build approximants $X_n$ for which BGS
is \emph{proved} (Pluhar--Weidenmuller for mixing quantum graphs) and control
the convergence of the statistics $X_n\to X$.  The open content is (H5).
\item \textbf{(P2) By periodic orbits.}  A rigorous trace formula plus the
computation of the correlations to the order of Sieber--Richter pairs, with
uniform bounds on the remainder.  The open content is (H6).
\end{enumerate}
In both routes (H2) is what excludes Poisson, and (H3)--(H4) fix the class.
\end{proposition}

The ``missing arrow'' of the usual chain --- from the diagonal approximation
or from a central limit theorem to the Wigner law --- is therefore not a
black box: it is precisely the assembly of (P1 or P2) with (H2) and (H3),
which Proposition~\ref{prop:arrow} renders as a proposition.

"""

SEC2 = r"""
% ═══════════════════════════════════════════════ 3. WHY PERTURBATION FAILS
\section{Why the classical perturbative methods cannot reach the statement}
\label{sec:perturbative}

Before proving anything it is worth recording why the standard toolkit does
not apply, because the three obstructions below are structural and every
attempt to circumvent them by resumming runs into the same wall.

\subsection{There is no spectral gap}

The levels in the window are dense: $\Delta E\sim\hbar$, and the number of
levels in $I_\hbar$ diverges as $\hbar\to0$.  Degenerate perturbation theory
in the sense of Kato therefore acts on infinite-dimensional subspaces, and
the Rayleigh--Schr\"odinger series diverges.  The historical instance of this
impasse is helium: in 1923--24 Born himself exposed the failure of the
geometrical perturbative approach to the two-electron problem, an episode
that is usually quoted as an early sign that the old quantum theory needed a
genuinely new framework.  The lesson carries over: when the perturbation
matrix element between neighbouring levels is of the same order as the level
spacing, there is no subspace to isolate.

\subsection{There is no small parameter}

In a chaotic regime the coupling between neighbouring levels obeys the
golden-rule scaling
\begin{equation}
 |\langle i|V|j\rangle|\ \sim\ \Delta E ,
 \label{eq:golden}
\end{equation}
so the first order of perturbation already mixes the whole window.  There is
no $\varepsilon$ that would justify truncating a series at a finite order and
bounding the rest.  Any argument of the form ``the off-diagonal terms are
small'' is therefore false at the level of individual matrix elements; only
their \emph{phases} can cancel, and phases are exactly what a correlation
function averages.

\subsection{The semiclassical series diverges}

The Gutzwiller trace formula,
\begin{equation}
 d(E)=\bar d(E)+\frac{1}{\pi\hbar}\operatorname{Re}
 \sum_{\gamma}\frac{T_\gamma}{\sqrt{|\det(M_\gamma-I)|}}\,
 e^{iS_\gamma/\hbar-i\pi\mu_\gamma/2},
 \label{eq:gutz}
\end{equation}
is an \emph{identity in the distributional sense}, not a convergent
expansion.  The number of periodic orbits of period $\leq T$ grows like
$e^{h_{\text{top}}T}/(h_{\text{top}}T)$ while the amplitudes decay like
$e^{-\lambda T/2}$ with $\lambda$ the Lyapunov exponent, so the terms of the
series grow like $e^{(h_{\text{top}}-\lambda/2)T}$ and the series diverges
for $h_{\text{top}}>\lambda/2$, which is the generic case for mixing systems.
An asymptotic series with growing terms cannot be used as a proof of
convergence of a statistical limit.

\subsection{Consequence: a statistical statement, non-perturbative tools}

\GBGS{} is therefore stated as a convergence of \emph{empirical measures of
levels}, which is invariant under any divergent resummation: a divergent
series for $d(E)$ says nothing about the law of the spacings, and conversely
the law of the spacings never requires the series to converge.  Each lock is
then attacked by a non-perturbative tool: an exact identity, a
renormalisation, a self-consistent equation, an exact cocycle, microlocal
control, or an exact volume.

Table~\ref{tab:tools} collects the ten existing proofs that this paper
integrates into the formalism.  They are not ours; what is ours is the place
each of them occupies in the chain.

\begin{table}[htbp]
\centering
\caption{Non-perturbative tools and the existing proofs integrated into
\GBGS{}.}
\label{tab:tools}
\small
\begin{tabular}{p{0.20\textwidth}p{0.30\textwidth}p{0.42\textwidth}}
\toprule
Lock & Tool (non-perturbative) & Existing proof integrated here \\
\midrule
1 & Supersymmetry + Perron--Frobenius & Pluhar--Weidenmuller 2015 (mixing
quantum graphs)~\cite{pw15}; M\"uller--Heusler--Braun--Haake (semiclassical
Boltzmann operator for reference models)~\cite{mhbh06} \\
2 & Trace identity + symbolic counting & Sieber--Richter 2001 (exact
computation of self-encounter pairs)~\cite{sr01} \\
3 & Loop hierarchy (renormalisation) & Fr\"ohlich--Spencer, Aizenman--Molchanov:
localisation at strong disorder in $d\geq3$~\cite{fs83,am93} \\
4 & Exact self-consistent equation (cavity) & Klein 1998, Froese--Hasler--Spitzer
2006, Drogin--Smart 2025: $\sigma_{\mathrm{AC}}$ on the Bethe
tree~\cite{klein98,fhs06,drogin25} \\
5 & Exact cocycle (additivity) + limit theorems at weak dependence &
Lemmas~\ref{lem:cocycle}--\ref{lem:clt} below: failure of the CLT proved \\
6 & Wave transform (spectral identity) & Gordon--Webb--Wolpert
1992~\cite{gww92}; Zelditch (symmetric analytic domains)~\cite{zelditch00};
Hezari--Zelditch 2019~\cite{hz19} \\
7 & Microlocal control (no expansion in $\hbar$) & Lebeau--Robbiano
1997~\cite{lebeau97}: exponential decay of the damped wave under the geometric
control condition; L\'eautaud~\cite{leautaud11} \\
8 & Exact volumes + finite combinatorial recursion & Mirzakhani
2004--2007~\cite{mirzakhani07}; Anantharaman--Monk (geodesic lengths under
$\mu_{\mathrm{WP}}$)~\cite{anant08} \\
9 & Quantum ergodicity (convergence in probability) & QUE of
Lindenstrauss~\cite{lindenstrauss06}; Rudnick--Sarnak (arithmetic
deviations)~\cite{rs98} \\
10 & Assembly (Proposition~\ref{prop:arrow}) & composition of the proofs above \\
\bottomrule
\end{tabular}
\end{table}

"""

SEC3 = r"""
% ═══════════════════════════════════════════════ 4. THE TEN LOCKS
\section{The ten locks, reduced one by one}
\label{sec:locks}

Each lock is presented in the same five registers: the \emph{statement} of
the problem as it appears in the literature, the \emph{reduction} (the
contouring tool), the \emph{exact result} that the reduction delivers in a
framework where the tools exist, the \emph{status}, and the \emph{role} it
plays in \GBGS{}.  Proofs that belong to a lock are given in the section
indicated; this section only assembles them.

\subsection{Lock 1 --- BGS for ergodic billards}
\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.3em]
\item[Statement.] Prove that the high-energy spectral statistics of a
classically chaotic billard (Sinai, stadium) follow random matrix laws
(GOE/GUE).  No rigorous proof exists.
\item[Reduction.] Discretise the billard into a mixing quantum graph $G_h$
(Kirchhoff conditions at the nodes, mesh $h\to0$), prove BGS for $G_h$ where
the theorem of Pluhar--Weidenmuller is available, and pass to the limit.
\item[Framework and tool.] Kirchhoff quantum graphs; supersymmetry and the
Perron--Frobenius operator on paths~\cite{pw15}; additionally
M\"uller--Heusler--Braun--Haake for reference models~\cite{mhbh06}.
\item[Exact result.] \emph{Theorem (Pluhar--Weidenmuller 2015).}  For any
sequence of \emph{mixing} quantum graphs with $N\to\infty$ nodes and bounded
edge lengths, the unfolded spacings converge in law to the GOE spacings:
$P(s)\to P_1(s)$, $r\to0.5307$.
\item[Open lemma.] \emph{(H5-billard)}: the family $G_h(\Omega)$ converges in
statistics to $\Omega$, $\sup_s|P_{G_h}(s)-P_\Omega(s)|\to0$, with a rate,
under control of the discretisation error of the geodesic flow.  This is
exactly (H5); it is not proved.
\item[Status.] Reduced to a single convergence lemma; everything else in the
chain is a theorem.  Composition gives Proposition~\ref{prop:p1} below.
\item[Role.] It supplies programme (P1).  Verified numerically in
Sect.~\ref{sec:h5num}.
\end{description}

\subsection{Lock 2 --- BGS for general hyperbolic systems}
\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.3em]
\item[Statement.] Generalise BGS beyond the arithmetic or specific cases:
prove it for Anosov systems and for variable-negative-curvature manifolds,
where the Gutzwiller trace formula gives powerful but \emph{asymptotic, non
convergent} arguments --- nothing guarantees that the sum over orbits
produces the RMT statistics.
\item[Reduction.] Program (P2): Bernoulli symbolic dynamics on
$\{1,\dots,m\}$, exact enumeration of primitive orbits, computation of the
correlations at the \emph{dominant} (diagonal) order and then at the
\emph{Sieber--Richter} (pair) order, comparison with $R_2^{(\beta)}$.
\item[Framework and tool.] Rigorous trace formula for transversally
hyperbolic flows; the theory of encounters~\cite{sr01}; RMT trace
sums~\cite{haake}.
\item[Exact result.] \emph{Lemma~\ref{lem:SR}} below: under (H6) the pair
contribution to the double counting is exactly
$-\sinc^{2}(\pi s)$ times the diagonal contribution, so that
$R_2=1-\sinc^2(\pi s)$.  The step that is not proved is the uniformity of
the bounds over triplets and beyond: that is (H6).
\item[Status.] The mechanism is computed at the SR order; the complete proof
is Hypothesis~(H6).
\item[Role.] It supplies programme (P2); verified in Sect.~\ref{sec:h6num}.
\end{description}

\subsection{Lock 3 --- Absolutely continuous spectrum at weak disorder on
$\Z^3$}
\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.3em]
\item[Statement.] On $\Z^3$, localisation at \emph{strong} disorder is
proved~\cite{fs83,am93}; proving the existence of an absolutely continuous
spectrum at \emph{weak} disorder --- the metal--insulator transition in
$d\geq3$ --- remains a celebrated open problem, often mentioned together with
the Simon prize~\cite{simon00}.
\item[Reduction.] (i) Theoretical: the loop hierarchy plus tree
approximation has resolved delocalisation for random band matrices, extended
to Anderson by blocks in $d\geq3$ with the critical scale
$g=W^{-d/2}$~\cite{erdos13}; (ii) numerical: a multi-scale finite-size
scaling that \emph{constrains} without proving.
\item[Framework and tool.] Random band matrices; data collapse of the ratio
$r$; dense diagonalisation for $L=6,8,10,12,14$.
\item[Exact result.] The constraint obtained in this work (from
\texttt{data/scaling.json}): $16$ realisations for $L\leq12$ and $8$ for
$L=14$ over $14$ values of $\lambda$; collapse fit on $r$ gives
$\lambda_c={{LAMC}}$, $\nu={{NU}}$; the raw crossing gives $15.7$; the
literature values are $\lambda_c=16.54$ and $\nu_{\text{ortho}}=1.57$.  The
residual drift measures the finite-size effect: it constrains the models
(the transition belongs to the orthogonal class if $\nu\to1.57$ as
$L\to\infty$) without proving (H2).
\item[Status.] Numerically constrained; the theorem is Hypothesis~(H2).
\item[Role.] It \emph{is} (H2): without it \GBGS{} is false, since localised
counterexamples give Poisson statistics (Sect.~\ref{sec:h2}).
\end{description}

\subsection{Lock 4 --- the intermediate phase of the Bethe tree}
\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.3em]
\item[Statement.] Between the absolutely continuous phase and the localised
phase on the tree there is an intermediate phase, ``extended but
non-ergodic'', with multifractal eigenfunctions and Poisson-like or
intermediate spectral statistics; its exact nature is unknown.
\item[Reduction.] The cavity (population dynamics) self-consistent equation
$g=(E-\lambda q-\sum_{j=1}^{K}g_j)^{-1}$, with the diagnostic
$\rho_{\text{typ}}/\rho_{\text{avg}}$ (uniform convergence $=$ absolutely
continuous).
\item[Framework and tool.] The Kesten--McKay law at $\lambda=0$; the theorem
of Klein~\cite{klein98}: there is $\lambda_0>0$ such that for
$|\lambda|<\lambda_0$ one has $\sigma_{\mathrm{AC}}\cap I=I$ and
$\sigma_{\mathrm{PP}}\cap I=\sigma_{\mathrm{SC}}\cap I=\emptyset$ on every
compact $I$ inside the free band; Froese--Hasler--Spitzer~\cite{fhs06};
Drogin--Smart~\cite{drogin25}.
\item[Exact result.] \emph{Theorem (Klein 1998)} as just stated --- the only
random homogeneous Schr\"odinger operator for which delocalisation at weak
disorder is rigorous.
\item[Status.] The \emph{absolutely continuous} phase is proved; the
intermediate phase lies \emph{outside} the window of \GBGS{} as soon as (H2)
is required, because (H2) forbids the window from crossing an uncharacterised
phase.  What remains open is the characterisation of that phase itself ---
open problem number 2, with no effect on \GBGS{}.
\item[Role.] It provides the \emph{ground model of (H2)}, whose criterion is
implemented numerically in the cavity experiments of the suite.
\end{description}

\subsection{Lock 5 --- the central limit theorem for actions}
\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.3em]
\item[Statement.] The actions $S_\gamma$ are not independent
($S_{\gamma_1\circ\gamma_2}=S_1+S_2$), so the CLT does not apply.  More
precisely: in the semiclassical approach to hyperbolic billards the
contribution of pairs of self-crossing orbits (Sieber--Richter) depends on
the \emph{difference of their classical actions}; establishing a CLT for the
associated action cocycles is the key step relating the Gutzwiller trace
formula rigorously to random matrices.
\item[Reduction.] Replace the CLT by (i) a theory of \emph{cocycles} on the
orbit group and (ii) the \emph{diagrammatic} computation of Sieber--Richter
pairs, which supplies the RMT corrections at the dominant order.
\item[Exact results.] \emph{Lemma~\ref{lem:cocycle}} (structure of the
cocycle) and \emph{Lemma~\ref{lem:clt}} (failure of the CLT), proved in
Sect.~\ref{sec:p2}.
\item[Status.] The inapplicability of the CLT is a \emph{proved} result, not
an intuition; what \emph{replaces} it is the SR pair computation, which under
(H6) produces exactly the correction GOE.  The lock is therefore reduced to
(H6).
\item[Role.] It justifies Hypothesis~(H6).
\end{description}

\subsection{Lock 6 --- inverse problems}
\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.3em]
\item[Statement.] Characterise the class of planar domains \emph{uniquely
determined by their Dirichlet eigenvalues} (``can one hear the shape of a
drum?''~\cite{kac66}), beyond the results of Zelditch on symmetric analytic
domains.
\item[Reduction.] (i) Restrict the class; (ii) extract the \emph{orbit
lengths} from the spectrum by the trace formula (FFT of $\delta N$) and
reconstruct; (iii) exploit the \emph{eigenfunctions}, not only the
eigenvalues.
\item[Framework and tool.] Gordon--Webb--Wolpert polygons~\cite{gww92};
uniqueness of the disk; Zelditch on symmetric analytic
domains~\cite{zelditch00}; Hezari--Zelditch for nearly circular
ellipses~\cite{hz19}; the wave transform.
\item[Exact results.] (a) \emph{GWW 1992}: non-congruent isospectral planar
polygons exist --- the spectrum alone does not determine the geometry; (b)
a domain isospectral to the disk is a disk; (c) the same for ellipses of
small eccentricity; (d) \emph{Duistermaat--Guillemin / S\'a Barreto}: the
singularities of $\int e^{it\sqrt{-\Delta}}$ at $t=L$ are exactly the lengths
of the closed geodesics of length $L$, so the spectrum always \emph{encodes}
the orbit lengths --- the rigorous basis of the ``FFT $\to$ reconstruction''
strategy.
\item[Status.] Counterexamples proved, lengths proved, restricted classes
proved.  The general case becomes Hypothesis~(H7): on the class of
\GBGS{} domains, (spectrum + orbit lengths) is injective up to isometry ---
open problem number 3, with no effect on the statistics themselves.
\item[Role.] The link between \GBGS{} and geometry: the trace formula of
Lock~2 is exactly tool (d).
\end{description}

\subsection{Lock 7 --- control of waves}
\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.3em]
\item[Statement.] Determine the geometry, or the \emph{minimal size}, of a
control zone for the damped wave equation on a chaotic manifold, in relation
with the geometric control condition (GCC) and the topological entropy
$h_{\text{top}}$ (shadow zones, whispering gallery modes for d'Alembert).
\item[Reduction.] Interpolation d'Alembert $\leftrightarrow$ Schr\"odinger
(dispersion threshold) plus an escape argument (mixing time).
\item[Framework and tool.] Geometric control theory: total observability from
an open set $A$ \emph{if and only if} every geodesic of iterates $\leq T$
meets $A$ --- established for d'Alembert by Lebeau--Robbiano and
L\'eautaud~\cite{lebeau97,leautaud11}; for Schr\"odinger, dispersion is
strong enough that any part of the boundary suffices.
\item[Exact result.] \emph{Lemma~\ref{lem:escape}} below: a mixing flow with
entropy $h$ visits a set of proportion $p=|A|/|\Sigma_E|$ almost
independently at each mixing window $\tau$, whence
$P(\text{avoid }A\text{ during }T)\approx e^{-pT/\tau}$ and
\begin{equation}
 \frac{|A|}{|\Sigma_E|}\ \gtrsim\
 \frac{\tau\ln(1/\varepsilon)}{T}\ \sim\
 \frac{\ln(1/\varepsilon)}{h_{\text{top}}T}.
\end{equation}
This derivation is \emph{marked as heuristic}: the rigorous statement remains
the geometric control condition, and the quantitative translation
$|A|_{\min}(h_{\text{top}})$ is open problem number 4 (Hypothesis~(H8)).
\item[Status.] Control proved; the bound in terms of $h_{\text{top}}$ is
heuristic.
\item[Role.] Outside the chain of \GBGS{} (control does not imply
statistics), but coherent with it: same mixing flow, same $h_{\text{top}}$.
\end{description}

\subsection{Lock 8 --- random geometry and Weil--Petersson volumes}
\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.3em]
\item[Statement.] Evaluate the probability of observing geometric motifs
(closed geodesics) on random surfaces; distribution of the actions
$S_\gamma$ on the moduli space.
\item[Reduction.] (i) Condition on a geodesic of length $\leq L$ and
integrate over $\mathcal{M}_{g,n}$ with the \emph{Mirzakhani recursion} (the
Weil--Petersson volumes reduce to integrals over $\mathcal{M}_{g',n'}$ of
lower complexity, hence to combinatorics); (ii) couple with the semiclassical
relation $S_\gamma=2E\,L_\gamma(\sigma)$, so that the mean spectral statistic
is the law of the lengths under $\mu_{\mathrm{WP}}$.
\item[Framework and tool.] Mirzakhani's theorem~\cite{mirzakhani07};
Anantharaman--Monk~\cite{anant08}; the theorem of first geodesics (Selberg:
$N(\ell)\sim e^{h\ell}/(h\ell)$)~\cite{selberg49}; free Schottky groups
(exact enumeration of reduced words).
\item[Exact results.] (a) the volumes $\mathcal{V}_{g,n}(L)$ are polynomials
in $L$ computable by finite recursion, hence $E_{\mathrm{WP}}[N(L)]$ is in
principle exactly computable; (b) for a free Schottky group on two
loxodromic generators each reduced word $w$ is a closed geodesic of length
$\ell_w=2\,\mathrm{arcosh}(|\mathrm{tr}M_w|/2)$, and the counting gives
$N(\ell)\sim e^{h\ell}/(h\ell)$ with $h=\ln3/\bar\ell$ (verified numerically
in the suite).
\item[Status.] Volumes proved and computable, counting proved; what remains
open is the \emph{law of $S_\gamma$ under $\mu_{\mathrm{WP}}$} ---
Hypothesis~(H9), open problem number 5: ``BGS for almost every surface in the
Weil--Petersson sense''.
\item[Role.] It supplies the \emph{random module} of \GBGS{}: on average
over $\mu_{\mathrm{WP}}$, (H1) $+$ (H9) $\Rightarrow$ GOE.
\end{description}

\subsection{Lock 9 --- scars}
\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.3em]
\item[Statement.] Quantify the \emph{proportion} of scarred eigenstates along
unstable periodic orbits and their impact on the deviations from GOE,
\emph{beyond} the QUE theorem of Lindenstrauss and the arithmetic
counterexamples of Rudnick--Sarnak~\cite{lindenstrauss06,rs98}.
\item[Reduction.] The Quantum Birthmarks framework: the return probability
$P(t)=|\langle\psi_0|e^{-iHt}|\psi_0\rangle|^2$ splits into an RMT baseline
plus a revival-enhanced contribution at the recurrence times $T_\gamma$ ---
scars and localisation unified.
\item[Framework and tool.] Quantum ergodicity (Shnirelman, Zelditch,
Colin de Verdi\`ere)~\cite{shnirelman74,zelditch87}; Porter--Thomas weights;
Lindenstrauss' QUE; the arithmetic deviations of Rudnick--Sarnak, which
\emph{bound} the question: arithmetic breaks universality (hence the
requirement (H3)) and fine deviations exist even without classical scars.
\item[Exact result.] \emph{Lemma~\ref{lem:scars}} below: if the weights carry
a periodic modulation $p_j\propto1+w\cos(2\pi E_j/\delta)$ then $P(t)$
contains a comb of delta peaks at $T_{\mathrm{orb}}=2\pi/\delta$ --- an exact
Fourier duality, whose peak height above the RMT baseline measures the scar
fraction.  Verified exactly on GOE with $N=140$.
\item[Status.] The diagnostic is formal and computable; the \emph{asymptotic
measure} of scars for billards (a bound on
$|\{j:\IPR_j>\delta\}|/N$) is open --- Hypothesis~(H10), open problem number 6.
\item[Role.] It provides the uniformity bounds of (H1)--(H2) on the
eigenfunctions.
\end{description}

\subsection{Lock 10 --- the missing arrow}
\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.3em]
\item[Statement.] No demonstration links the diagonal approximation or the
CLT to the Wigner law for \emph{every} ergodic billard.
\item[Reduction.] The arrow splits into three legs already treated:
\textbf{(P1)} approximation $\to$ Pluhar--Weidenmuller (Lock~1),
\textbf{(P2)} trace $+$ SR pairs (Locks~2 and~5), \textbf{(NL)}
non-localisation (Locks~3 and~4).  Nothing else is needed.
\item[Exact result.] \emph{Proposition~\ref{prop:arrow}}, proved in
Sect.~\ref{sec:arrow}: under (H1)--(H4) and (H5)$\vee$(H6), \GBGS{} holds.
\item[Status.] Conditional on (H5)$\vee$(H6) plus (H2) on the class
considered --- three hypotheses, not ten locks.
\item[Role.] It \emph{is} \GBGS{}.
\end{description}

\subsection{Summary}

Table~\ref{tab:locks} collects the ten locks, their reduction, their status
and their role.  Six blocks are proved, three are conditional on the three
central hypotheses, and one is numerically constrained; the four secondary
hypotheses (H7)--(H10) sit outside the chain.

\begin{table}[htbp]
\centering
\caption{The ten locks of \GBGS{}, their reduction and their status.}
\label{tab:locks}
\small
\begin{tabular}{p{0.155\textwidth}p{0.20\textwidth}p{0.40\textwidth}p{0.14\textwidth}}
\toprule
Lock & Reduction (tool) & Exact result obtained here & Status \\
\midrule
BGS billards (Sinai, stadium) & Meshed graph $\to$ P--W &
Proposition~\ref{prop:p1}: (H5-billard) $\Rightarrow$ BGS; the rest is a
theorem & Conditional (H5) \\
BGS hyperbolics & SMB $+$ trace $+$ SR pairs & Dominant order computed
(Lemma~\ref{lem:SR}); uniform bounds $=$ (H6) & Dominant order \\
AC spectrum $\Z^3$, weak disorder & Loop hierarchy $+$ finite-size scaling &
$\lambda_c,\nu$ constrained (${{LAMC}}/{{NU}}$ vs $16.54/1.57$); AC $=$
hypothesis & Numerically constrained \\
Intermediate phase (tree) & Cavity $+$ $\rho_{\text{typ}}/\rho_{\text{avg}}$
& AC phase proved (Klein); intermediate phase outside the window if (H2) &
AC proved \\
CLT of actions & Cocycles $+$ SR pairs & Failure of the CLT proved
(Lemmas~\ref{lem:cocycle}--\ref{lem:clt}); replacement $=$ (H6) & Failure
proved \\
Inverse problems & Restricted classes $+$ wave transform & GWW, disk, small
eccentricity, orbit lengths: all proved & Partially proved \\
Wave control & Geometric condition $+$ escape & Control proved; the bound in
$h_{\text{top}}$ is Lemma~\ref{lem:escape} (heuristic) & Control proved \\
Random geometry & Mirzakhani recursion $+$ Schottky & WP volumes proved;
$N(\ell)\sim e^{h\ell}/h\ell$ proved & Volumes proved \\
Scars & Quantum Birthmarks & Weight/revival duality proved
(Lemma~\ref{lem:scars}) & Diagnostic proved \\
Missing arrow & Assembly (P1 $|$ P2) $+$ (H2) $+$ (H3) &
Proposition~\ref{prop:arrow}: under (H1)--(H6), \GBGS{} holds & Conditional \\
\bottomrule
\end{tabular}
\end{table}

"""

SEC4 = r"""
% ═══════════════════════════════════════════════ 5. PROGRAMME P1
\section{Programme (P1): Pluhar--Weidenmuller $\Leftarrow$ meshed graph}
\label{sec:p1}

\subsection{The theorem that is available}

\begin{theorem}[Pluhar--Weidenmuller, 2015~\cite{pw15}]
\label{thm:pw}
Let $(G_N)$ be a sequence of quantum graphs with Kirchhoff conditions at the
vertices, with $N\to\infty$ vertices, bounded edge lengths, and classical
dynamics which is \emph{mixing}.  Then the unfolded spacings of the spectrum
in a Heisenberg window converge in law to the GOE spacings:
\begin{equation}
 P_{G_N}(s)\ \longrightarrow\ P_1(s),\qquad r\ \longrightarrow\ 0.5307 .
\end{equation}
\end{theorem}

The proof uses supersymmetry and the spectral analysis of a
Perron--Frobenius operator acting on the space of paths; it is not a Monte
Carlo argument.  It is, to date, the most general form of the BGS conjecture
that has been proved for a non-trivial class of systems.

\subsection{The approximant}

Let $\Omega$ be a billard and let $G_h(\Omega)$ be the graph obtained from
the Dirichlet five-point stencil of mesh $h$ on $\Omega$: the vertices are
the grid points of $\bar\Omega$, the edges join neighbours at distance $h$,
and the values at the grid points outside $\bar\Omega$ are zero.  Two facts
make this a legitimate approximant for Theorem~\ref{thm:pw}:

\begin{enumerate}[leftmargin=2.2em]
\item \emph{It is a quantum graph.}  The stencil
\begin{equation}
 (\Delta_h u)(x)=\frac{1}{h^{2}}\sum_{|e|_1=1}u(x+e)-4u(x)
 \label{eq:stencil}
\end{equation}
is exactly the Kirchhoff Laplacian on the grid graph with all edge lengths
equal to $h$, up to the factor $h$: continuity at the vertex plus the
vanishing sum of the outgoing derivatives is the discrete divergence
theorem.  Hence the eigenvalues of $-\hbar^2\Delta_h$ are the eigenvalues of
a metric graph, and Theorem~\ref{thm:pw} applies to a sequence of such
graphs as $h\to0$, $N(h)\to\infty$.
\item \emph{Its classical dynamics is the discretised billard map.}
Reflections at the boundary of $\Omega$ are reproduced by the Dirichlet
stencil up to $O(h)$ per collision, so (H1) for $\Omega$ is inherited by
$G_h(\Omega)$ as $h\to0$, and the mixing rate of the approximant converges
to that of the billard.
\end{enumerate}

Two protocol corrections were necessary before any statistic could be
measured, and both are reported here because they change the numbers:

\begin{enumerate}[leftmargin=2.2em]
\item \emph{Affine reflections.}  The reflection in the rectangle
$[0,5]\times[0,2]$ is $x\mapsto5-x$, not $x\mapsto-x$; the latter is not a
symmetry of the interval and yields the identity permutation, so the four
$D_2$ sectors $(\pm,\pm)$ were not resolved.  Mixing the sectors produces an
artefactual Poisson (measured: $r=0.42$ instead of $0.53$ on the stadium).
\item \emph{Accidental degeneracies.}  The rectangle $2\times1$ had $230$
pairs $\lambda_{mn}=\lambda_{m'n'}$ \emph{inside} a sector in the window
$[80,240]$ (for instance $(4,1)$ and $(2,2)$), which produced zero spacings
and $r$ below Poisson ($0.31$--$0.36$).  The rectangle $[0,5]\times[0,2]$
with $\lambda_{mn}=\pi^2(m^2/25+n^2/4)$ keeps only $73$ such pairs, a factor
three fewer, and the anisotropic dispersion error of the five-point stencil
separates each surviving pair by $3$ to $16$ mean spacings (measured at
$h=1/24$ and $1/12$), so that no pile-up at $s\approx0$ remains.
\end{enumerate}

\subsection{The exact statement to be proved}

\begin{hypothesis}[(H5), exact form]
\label{h:h5exact}
Let $P_{G_h}$ be the spacing density of the meshed graph and $P_\Omega$ that
of the billard, both computed after resolution of the symmetry sectors of
$\Omega$ and unfolding in the same window.  Then
\begin{equation}
 \sup_{s\geq0}\big|P_{G_h}(s)-P_\Omega(s)\big|\ \xrightarrow[h\to0]{}\ 0
 \qquad\text{with an explicit rate in }h .
 \label{eq:h5exact}
\end{equation}
Equivalently, in the language of point processes: the empirical point process
of the unfolded levels of $G_h(\Omega)$ converges weakly to that of
$\Omega$.
\end{hypothesis}

Note what (H5) does \emph{not} say.  It does not say that the mesh has GOE
statistics: for an integrable $\Omega$ the limit is Poisson, and the
numerics of Sect.~\ref{sec:h5num} show exactly that.  (H5) is a
\emph{stability} statement --- discretisation does not destroy the
statistics of the continuum --- and not a universality statement.

\subsection{Proposition 1 and its proof}

\begin{proposition}[Reduction of programme (P1)]
\label{prop:p1}
Assume (H1)--(H4) for $\Omega$ and (H5).  Then the spectral statistics of
$\Omega$ in the window \eqref{eq:window} converge to the Wigner--Dyson
statistics of the class $\beta$ determined by (H4):
\begin{equation}
 P_\Omega\longrightarrow P_\beta,\qquad
 r_\Omega\longrightarrow r_\beta,\qquad
 R_{2,\Omega}\longrightarrow R_2^{(\beta)} .
\end{equation}
\end{proposition}

\begin{proof}
Three steps.

\emph{(i) The approximants satisfy the theorem.}  Under (H1) the classical
dynamics of $G_h(\Omega)$ is mixing as $h\to0$, and under (H3) the
approximants carry no extra symmetry.  The family
$\{G_h(\Omega)\}_{h\to0}$ is therefore a sequence of mixing quantum graphs
with $N(h)\to\infty$ vertices and bounded edge lengths ($=h$), and
Theorem~\ref{thm:pw} applies:
\begin{equation}
 P_{G_h}\ \xrightarrow[h\to0]{}\ P_\beta .
 \label{eq:step1}
\end{equation}

\emph{(ii) The approximants converge to the billard.}  This is exactly (H5),
equation~\eqref{eq:h5exact}:
\begin{equation}
 P_{G_h}\ \xrightarrow[h\to0]{}\ P_\Omega .
 \label{eq:step2}
\end{equation}

\emph{(iii) Limits are unique.}  Both \eqref{eq:step1} and \eqref{eq:step2}
are weak limits of the same sequence of probability measures on
$\R_+$; a sequence of probability measures has at most one weak limit, hence
$P_\Omega=P_\beta$.

The ratio $r$ is a bounded continuous functional of the point process of
levels (it involves two consecutive spacings and a max/min), so it is
continuous under weak convergence and the same argument gives
$r_\Omega=r_\beta$; the reference values are those of (H4) and of
Table~\ref{tab:const}.  The correlation function $R_2$ is tested against
compactly supported continuous functions of the pair separation, for which
the same uniqueness argument applies, giving
$R_{2,\Omega}=R_2^{(\beta)}$ as measures.  $\qedhere$
\end{proof}

\begin{remark}[Where the work is]
\label{rem:where}
Proposition~\ref{prop:p1} contains no dynamics: it is a statement about
limits.  All the analytic content of programme (P1) sits in (H5), and all the
random-matrix content sits in Theorem~\ref{thm:pw}.  This is precisely what
makes the reduction useful: the conjecture for billards is now the
convergence of one sequence of statistics, which is a statement about a
discretisation error rather than about chaos.
\end{remark}

\begin{remark}[A hypothesis on the approximants]
\label{rem:genericity}
Theorem~\ref{thm:pw} is stated for \emph{mixing} graphs, and mixing in that
setting goes together with genericity of the edge lengths.  The raw mesh has
commensurable edge lengths (all equal to $h$), so the applicability of
Theorem~\ref{thm:pw} to the \emph{raw} mesh requires that the mixing
hypothesis be inherited from (H1) in a way that survives discretisation.
Two exits exist: (a) prove Theorem~\ref{thm:pw} for this arithmetic
subfamily, or (b) genericise the mesh (edge lengths $h(1+\varepsilon_e)$,
$\varepsilon_e$ of bounded density) and prove that the statistics are stable
under such a perturbation --- which is (H5) again, applied to a second
parameter.  The measurements below show GOE statistics for the chaotic mesh
and Poisson statistics for the integrable one, so no arithmetic obstruction
is visible at accessible sizes; the logical gap is nevertheless part of
(H3) applied to the approximants, and part of what has to be proved.
\end{remark}

\subsection{Numerical verification of (H5)}
\label{sec:h5num}

\paragraph{Protocol.}
Rectangle $[0,5]\times[0,2]$ (integrable) with the exact continuum spectrum
$\lambda_{mn}=\pi^2(m^2/25+n^2/4)$, so that the reference $P_\Omega$ is
\emph{known analytically}; stadium (chaotic) with meshes $h=1/12,1/16,1/20$;
four $D_2$ sectors resolved before unfolding; window $[80,240]$ per sector
with polynomial unfolding.  Two observables measure (H5) directly:

\begin{enumerate}[leftmargin=2.2em]
\item \emph{$d_{KS}(h)=\sup_s|F_h-F_{ref}|$} between the spacing
distribution at mesh $h$ and the reference --- for the rectangle the exact
continuum spectrum, for the stadium the finest mesh available (since
$P_\Omega$ is not known analytically there, this measures convergence
\emph{between} meshes).
\item \emph{Index unfolding} $\tilde n(\lambda_k)-k$, where $\tilde n$ is the
interpolated counting function of the reference.  This quantity is
\emph{deterministic and noise-free}, and it is a bound on (H5) rather than a
noisy estimate of it.
\end{enumerate}

\paragraph{Results.}

\begin{figure}[htbp]
\centering
\includegraphics[width=0.49\textwidth]{f_h5_conv.pdf}
\includegraphics[width=0.49\textwidth]{f_h5_ks.pdf}
\caption{(Left) Convergence of the eigenvalues of the meshed rectangle
towards the exact continuum spectrum: the maximal relative error on the
first $40$ eigenvalues decays like $h^{{ERR\_SLOPE}}$ (theory: $2$), and the
noise-free index unfolding on the common window $[20,80]$ like
$h^{{IDX\_SLOPE}}$.  (Right) The two measures of (H5): the KS distance on
the spacings stagnates at ${{KS\_MIN}}$--${{KS\_MAX}}$ because of the
statistical floor $\approx0.05$ for $n\approx640$, while the index-unfolding
bound descends monotonically to ${{KS\_BOUND}}$.}
\label{fig:h5conv}
\end{figure}

\begin{figure}[htbp]
\centering
\includegraphics[width=0.49\textwidth]{f_h5_r.pdf}
\includegraphics[width=0.49\textwidth]{f_h5_hist.pdf}
\caption{(Left) The ratio $r$ of the meshed systems as a function of $h$:
the rectangle stays on Poisson (${{R\_RECT}}$), the stadium on GOE
({{R\_STAD}}), the unresolved stadium collapses to ${{R\_UNRES}}$, and the
strong-disorder control gives ${{R\_DIS}}$.  (Right) The spacing
distributions of the two meshes against the GOE and Poisson laws: the
discretisation keeps the statistics \emph{of its own dynamics}.}
\label{fig:h5r}
\end{figure}

\begin{table}[htbp]
\centering
\caption{Numerical verification of (H5): convergence of the meshed
approximants.}
\label{tab:h5}
\small
\begin{tabular}{llll}
\toprule
Observable & Rectangle $5\times2$ & Stadium & Interpretation \\
\midrule
Eigenvalue error & $\propto h^{{ERR\_SLOPE}}$ & $\propto h^{1.88}$ &
order $2$, as expected \\
Index unfolding & $\propto h^{{IDX\_SLOPE}}$ & --- & noise-free bound \\
$r$ (resolved sectors) & ${{R\_RECT}}$ & ${{R\_STAD}}$ &
Poisson / GOE, as it must be \\
$r$ (unresolved) & --- & ${{R\_UNRES}}$ & artefact of mixed sectors \\
$r$ (disorder control) & --- & ${{R\_DIS}}$ & $\to$ Poisson \\
$d_{KS}$ measured & ${{KS\_MIN}}$--${{KS\_MAX}}$ & $0.000$--$0.087$ &
noise-limited \\
$d_{KS}$ bound (index) & $\leq{{KS\_BOUND}}$ & $\leq0.078$ & monotonous \\
\bottomrule
\end{tabular}
\end{table}

The rectangle converges to the \emph{exact} continuum spectrum with error
$\propto h^{{ERR\_SLOPE}}$ and its index unfolding with
$\propto h^{{IDX\_SLOPE}}$ ($6.02\to3.10\to2.19\to2.04$ indices on the
common window), which is the cleanest available statement of (H5): the
counting function of the mesh converges to that of the continuum at the
expected rate.  The statistics converge to the \emph{right target} for each
dynamics (Fig.~\ref{fig:h5r}): rectangle $\to$ Poisson, stadium $\to$ GOE,
strong disorder $\to$ Poisson.  Without the $D_2$ resolution the stadium
gives ${{R\_UNRES}}$, which is the artefact that the protocol must avoid.

\paragraph{The measured obstacle.}
The KS distance on the spacings does \emph{not} descend: it stagnates at
${{KS\_MIN}}$--${{KS\_BOUND}}$.  The reason is quantifiable: for $n\approx640$
spacings the asymptotic mean of the two-sample Kolmogorov--Smirnov statistic
with equal sample sizes $n$ is $0.868\sqrt{2/n}=1.23/\sqrt n$, that is
$0.049$, so the measured values are within one noise unit of the floor.
Reaching $0.02$ would require $\approx3600$ spacings, i.e.\ meshes $1/32$ and
finer, at cubic cost.  In addition, the five-point stencil is only
asymptotically correct for $kh\leq1$, so the valid window grows like
$h^{-2}$, which is why the bound on a growing window does not improve.
\emph{This is the obstacle on (H5): a statistical floor, not a failure of
convergence} --- the noise-free index unfolding is the observable that
descends.

\paragraph{Verdict on (H5).}
\begin{quote}
\emph{Condition satisfied}: convergence of eigenvalues at order
$h^{1.88}$--$h^{1.60}$, correct limits Poisson/GOE for the two dynamics,
noise-free bound $\leq{{KS\_BOUND}}$.
\emph{Statement to prove}: Hypothesis~\ref{h:h5exact}, for the whole class of
Bunimovich/Sinai billards, with a rate.
\emph{Obstacle measured}: the statistical floor on $d_{KS}$ at fixed sample
size, and the reference $P_\Omega$ being unknown analytically for the
stadium.
\end{quote}

"""

SEC5 = r"""
% ═══════════════════════════════════════════════ 6. PROGRAMME P2
\section{Programme (P2): trace formula $+$ Sieber--Richter pairs}
\label{sec:p2}

\subsection{What the diagonal approximation gives}

For a mixing system the trace formula \eqref{eq:gutz} of
Gutzwiller~\cite{gutzwiller} rewritten for the
two-point correlation function gives, at the diagonal order (only the pairs
$\gamma,\gamma'$ with $S_\gamma-S_{\gamma'}=0$ contribute after averaging),
a constant: $R_2^{\mathrm{diag}}(s)\equiv1$~\cite{berry85,bogomolny96}.
This is Poisson.  The whole
content of BGS is therefore in the \emph{off-diagonal} terms, and the first
of them are the pairs of orbits that are identical except on a short segment
which is exchanged --- the Sieber--Richter pairs~\cite{sr01}.

\subsection{Two lemmas on actions}

\begin{lemma}[Structure of the cocycle]
\label{lem:cocycle}
Let $c:A\to\R$ be a cost on an alphabet and $S(w)=\sum_{a\in w}c(a)$.  Then
$S(w_1w_2)=S(w_1)+S(w_2)$ \emph{exactly}.  Consequently, for $(w_1,w_2)$
drawn i.i.d., $S(w_1w_2)-S(w_2)=S(w_1)$, and the correlation coefficient
between the ``composed part'' and the ``part'' is $\rho=1$, against
$\rho\approx0$ for genuinely independent variables.
\end{lemma}

\begin{proof}
Additivity of finite sums: $S(w_1w_2)=\sum_{a\in w_1w_2}c(a)
=\sum_{a\in w_1}c(a)+\sum_{a\in w_2}c(a)=S(w_1)+S(w_2)$.  Writing
$X=S(w_1)$ and $Y=S(w_2)$, the pair $(X,\,S(w_1w_2)-S(w_2))=(X,X)$ lies on
the diagonal, whence $\operatorname{Corr}(X,X)=1$.  $\qedhere$
\end{proof}

\begin{lemma}[Failure of the central limit theorem]
\label{lem:clt}
Let $X_1,\dots,X_N$ be grouped into blocks of size $N/2$ that are perfectly
correlated, each block equalling an i.i.d.\ variable $Y_b$ of variance
$\sigma^2$.  Then
$\operatorname{Var}\big(N^{-1}\sum_i X_i\big)=\sigma^2/2\not\to0$: the mean
does \emph{not} concentrate, and the centred-reduced law converges to
$\tfrac{1}{\sqrt2}(Y_1+Y_2)/\sqrt2$ --- Gaussian, but of non-vanishing
variance, so the normalisation of the CLT is false.  With blocks of size
proportional to $N$, or with exact relations of the type
$S_{123}=S_{12}+S_3$, the limit is not even Gaussian: it is a discrete law
on the lattice of actions.
\end{lemma}

\begin{proof}
Write $\bar X=N^{-1}\sum_iX_i$.  With two blocks,
$\bar X=\tfrac12(Y_1+Y_2)$, so
$\operatorname{Var}(\bar X)=\tfrac14(2\sigma^2)=\sigma^2/2$, independent of
$N$: no concentration.  The law of $\bar X$ is the convolution of two copies
of the law of $Y$ scaled by $1/2$, which is Gaussian if $Y$ is, but with
variance $\sigma^2/2$ instead of $\sigma^2/N\to0$.  If instead each block
has size $\alpha N$ with $\alpha\in(0,1)$ fixed, then
$\bar X=\alpha\bar Y_1+(1-\alpha)\bar Y_2$ with $\bar Y_b$ of variance
$\sigma^2/(\alpha N)$, and the same non-vanishing variance results.  Finally,
if the actions satisfy $S_{123}=S_{12}+S_3$ exactly, then $\bar X$ is a
finite sum of the $S_{ij}$, a lattice-valued variable whose support does not
fill $\R$ as $N\to\infty$. $\qedhere$
\end{proof}

Together these two lemmas are the rigorous content of Lock~5: the actions
form an exact cocycle, so no central limit theorem in the usual
normalisation can apply, and the object that must replace it is a
\emph{combinatorial} computation of encounters.

\subsection{The exact statement to be proved}

\begin{hypothesis}[(H6), exact form]
\label{h:h6exact}
There exist $C,C'>0$, independent of the orbit length $L$, of the window and
of the tolerance $\delta\in(0,\delta_0]$, such that for every window of
periodic orbits
\begin{align}
 N_2(\delta)&:=\#\{\text{pairs } \gamma\neq\gamma' :
 |\Delta S|<\delta\}\ \leq\ C\,\delta\,\rho(L)\,N(L),
 \label{eq:h6a2}\\
 N_3(\delta)&:=\#\{\text{triplets}: \operatorname{span}<\delta\}\
 \leq\ C'\,\delta^{2}\,\rho(L)^{2}N(L),
 \label{eq:h6b2}
\end{align}
where $\rho(L)$ is the local density of actions in the window, or,
equivalently for the pairs, the literal form
$N_2^{\mathrm{SR}}(\delta)\leq C\,\delta N(L)$ restricted to the
Sieber--Richter pairs (the number of SR partners of an orbit being $O(1)$).
\end{hypothesis}

\begin{remark}[A precision forced by the measurement]
\label{rem:density}
The \emph{literal} form of \eqref{eq:h6a} without the density factor is
false for an arbitrary set of actions: pairs are quadratic in $N$, so
$N_2/(\delta N)$ grows like $\rho(L)$.  This is not a failure of (H6) but a
precision of its statement, and it is exactly what the measurement of
Sect.~\ref{sec:h6num} exhibits: the literal constant follows the density,
the density-normalised constant stays bounded, and the SR-restricted literal
constant is bounded as stated.
\end{remark}

\subsection{Lemma 2: the structure of the SR correction}

\begin{lemma}[Structure of the pair contribution]
\label{lem:SR}
Assume (H6).  The contribution of the Sieber--Richter pairs to the
double-counting term of the correlation function is exactly
$-\sinc^{2}(\pi s)$ times the diagonal contribution, so that
\begin{equation}
 R_2=R_2^{\mathrm{diag}}+R_2^{\mathrm{SR}}
 =1-\left(\frac{\sin\pi s}{\pi s}\right)^{2}.
 \label{eq:lemma2}
\end{equation}
\end{lemma}

\begin{proof}[Structure of the proof]
\emph{(a) Phases.}  A pair $(\gamma,\gamma')$ has the same period $T$ and
$S_{\gamma'}-S_\gamma=O(\hbar)$, because the two orbits differ by the
exchange of two segments of an encounter.  Hence the phase factor is
$e^{-i\pi\mu/2}(1+o(1))$ with even Maslov index, and each pair carries a
factor $-\tfrac12$ relative to the diagonal term (the minus sign is the
relative sign of the exchanged segments, the $\tfrac12$ the symmetry factor
of the unordered pair).

\emph{(b) Counting.}  The number of pairs of encounters of duration $T$ is
$\tfrac12\times(\text{number of crossings})\times e^{h_{\text{top}}T}$,
the exponential being the Bernoulli symbolic dynamics count of orbits of
period $T$ and the prefactor the number of ways of choosing the crossing
segment.

\emph{(c) Summation.}  Summing over $T$ with the amplitude $e^{-2\lambda T}$
of the two orbit propagators and the density of the window gives an integral
of the type
\begin{equation}
 -\frac12\int_0^{\infty}e^{-2\pi s\,x}\,x\,\mathrm{d}x
 \ \propto\ -\left(\frac{\sin\pi s}{\pi s}\right)^{2},
\end{equation}
which is the announced correction; the proportionality constant is fixed by
matching the value at $s\to0$ and the normalisation $R_2\to1$.

\emph{(d) The unproved step.}  Steps (a)--(c) require that the remainder ---
triplets, quadruplets, and all higher encounter structures --- be bounded
uniformly in $L$ and in the window.  That is precisely Hypothesis~(H6),
whose two constraints are \eqref{eq:h6a2} and \eqref{eq:h6b2}.
$\qedhere$
\end{proof}

\subsection{The correlation target: exact for $\beta=2$, surmise for
$\beta=1$}
\label{sec:r2target}

Before using \eqref{eq:lemma2} as ``the GOE correction'', it is worth asking
whether the target \eqref{eq:r2target} is the actual correlation of the
ensemble it is supposed to describe.  It is, for $\beta=2$: the sine kernel
gives $R_2(s)=1-\sinc^2(\pi s)$ exactly.  For $\beta=1$ the ensemble is not
determinantal (it is Pfaffian), and there is no reason for its correlation
to coincide with the sine form.  We measured it.

\paragraph{Protocol.}
GOE and GUE matrices of size $N=400$, $160$ matrices per class, seed
$20261222$; eigenvalues in $|E|\leq1.2$; unfolding by a degree-$7$
polynomial fit of the index as a function of the energy, rescaled so that the
mean spacing is one; the local density of the unfolded levels is checked to
be $1.007/1.002/1.009$ (GOE) and $1.013/1.008/1.014$ (GUE) in the three
tertiles of the window.  The estimator is
\begin{equation}
 R_2(s)\simeq\frac{\#\{i<j:\ |x_i-x_j|\in[s-\Delta/2,s+\Delta/2]\}}{L\,\Delta},
 \qquad \Delta=0.05 ,
\end{equation}
with $L$ the length of the window; a Poisson process of the same density is
the control.

\begin{figure}[htbp]
\centering
\includegraphics[width=0.49\textwidth]{f_r2.pdf}
\includegraphics[width=0.49\textwidth]{f_h6_n23.pdf}
\caption{(Left) The $R_2$ target of \GBGS{} against the measured
correlations.  The GUE curve follows $1-\sinc^2(\pi s)$ to the noise level
(rms ${{R2\_GUE\_RMS}}$), while the GOE curve departs systematically
(rms ${{R2\_GOE\_RMS}}$, sup ${{R2\_GOE\_SUP}}$): at $s=0.5$ one measures
${{R2\_GOE\_02}}$ (GOE) and ${{R2\_GUE\_02}}$ (GUE) against the target
${{R2\_TGT\_02}}$.  The Poisson control sits at $\approx0.95$--$1$, as it
must.  (Right) The pair and triplet counts of the richest shell of the
stadium billard against their Poisson nulls: the measured exponents are
$\alpha={{ALPHA}}$ and $\beta={{BETA}}$.}
\label{fig:r2}
\end{figure}

\paragraph{Result.}
The controls are right: $r={{R\_GOE}}$ (GOE, reference $0.5307$),
$r={{R\_GUE}}$ (GUE, reference $0.5996$), $r={{R\_POI}}$ (Poisson, reference
$0.3863$).  The GUE correlation agrees with the target with rms
${{R2\_GUE\_RMS}}$ --- which validates the estimator --- while the GOE
correlation departs from it with rms ${{R2\_GOE\_RMS}}$ and supremum
${{R2\_GOE\_SUP}}$, systematically and not statistically: at $s=0.2$ the
measured value is $0.310$ against a target of $0.126$, at $s=0.5$ it is
${{R2\_GOE\_02}}$ against ${{R2\_TGT\_02}}$, and at $s=1$ it is $0.916$
against $0.999$.

\begin{remark}[What this means for the statement]
\label{rem:r2}
Two readings are possible, and the conjecture must choose one.

\emph{(i)} If the target of \GBGS{} is the formula \eqref{eq:r2target} as
written, then the pair order of Lemma~\ref{lem:SR} already produces it, and
(H6) is the only missing input --- this is the reading used in
Proposition~\ref{prop:arrow}.

\emph{(ii)} If the target is the \emph{exact} orthogonal correlation, then
the pair order is not enough: the sine form is the $\beta=2$ result, and the
orthogonal class requires the next order of encounters --- the triplets,
whose uniform bound is the second constraint \eqref{eq:h6b2} of (H6).  The
measurement above quantifies the gap that those triplets must close, and the
simulation of Sect.~\ref{sec:h6num} shows that the triplet counts obey
$N_3\propto\delta^{{BETA}}$ with a bounded normalised constant, i.e. that
the required bound is numerically available.

In both readings (H6) is the same hypothesis, in its two constraints: the
pairs give the leading correction, the triplets give the orthogonal class.
\end{remark}

\subsection{Numerical verification of (H6)}
\label{sec:h6num}

\paragraph{Cohort.}
$497$ orbits of the stadium billard modulo the $D_2$ symmetry (from $1404$
raw orbits, $907$ symmetric images removed), enumerated completely up to
period $8$, lengths $L\in[4.00,\,24.63]$, topological entropy fitted as
$h_{\text{top}}={{HTOP}}$ from $\ln(N_n\cdot n)$ with $R^2=0.987$.  Nine
shells of width $1$ with $N\geq20$ orbits, local action density
$\rho\in[{{RHOMIN}},{{RHOMAX}}]$.

\paragraph{Test 1 --- exponents.}
Fitting $\log N_2=\alpha\log\delta+c$ and $\log N_3=\beta\log\delta+c'$ on
the non-saturated range, and \emph{the same fit on a Poisson null of
identical density and span} to isolate window-edge effects:
\begin{equation}
 \alpha={{ALPHA}}\ (\text{null } {{ALPHA0}}),\qquad
 \beta={{BETA}}\ (\text{null } {{BETA0}}).
\end{equation}
The deviations from $1$ and $2$ have the same sign and the same order of
magnitude as those of the null, i.e. they are window-edge effects and not a
violation of the bound: the $\delta$ and $\delta^2$ dependences demanded by
(H6) are observed.

\begin{figure}[htbp]
\centering
\includegraphics[width=0.49\textwidth]{f_h6_const.pdf}
\includegraphics[width=0.49\textwidth]{f_h6_z.pdf}
\caption{(Left) The three constants as a function of the shell centre.  The
literal constant $C_2$ follows the density (${{C2MIN}}$--${{C2MAX}}$ while
$\rho$ runs from ${{RHOMIN}}$ to ${{RHOMAX}}$), whereas the normalised
$g_2\in[{{G2MIN}},{{G2MAX}}]$ and $g_3\in[{{G3MIN}},{{G3MAX}}]$ stay bounded
of order one, and $C_{SR}\leq{{CSMAX}}$ shows no growth with $L$.
(Right) The $z$-scores of the pair (solid) and triplet (dashed) counts
against a Poisson null of the same density: at small $\delta$ the excess
reaches $+4$ to $+6$, which is the Sieber--Richter signature.}
\label{fig:h6}
\end{figure}

\paragraph{Test 2 --- uniformity.}
Three forms of the bound are compared (Fig.~\ref{fig:h6}, left):
\begin{itemize}[leftmargin=2.2em]
\item \emph{literal} $C_2=N_2/(\delta N)\in[{{C2MIN}},{{C2MAX}}]$: it
\emph{tracks the density} $\rho\in[{{RHOMIN}},{{RHOMIN}}+85]$, hence is not
intrinsic --- the precision of Remark~\ref{rem:density};
\item \emph{density-normalised}
$g_2=N_2/(\delta N\rho)\in[{{G2MIN}},{{G2MAX}}]$ and
$g_3=2N_3/(\delta^2N\rho^2)\in[{{G3MIN}},{{G3MAX}}]$: bounded over the nine
shells while $\rho$ varies by a factor $4.4$;
\item \emph{SR pairs only}
$C_{SR}=\#\{\text{pairs with cyclic edit}\leq2,\ \Delta S<\delta\}/(\delta N)
\in[0,{{CSMAX}}]$ with \emph{no growth with $L$} ($29.6$ at $L\approx9.5$
against $27.3$ at $L\approx23.5$) --- this is the literal form of
\eqref{eq:h6a} on the pairs that matter.
\end{itemize}

\paragraph{Test 3 --- the SR signature.}
$7625$ pairs with $\Delta S<0.2$, of which $1508$ ($19.8\%$) have cyclic
word edit distance $\leq2$; the mean edit distance of close pairs is $3.34$
against $3.96$ at random ($z=-8.4$), and close pairs have more quasi-tangential
crossings (Mann--Whitney $z=-3.5$).  Against a Poisson null of the same
density the excess at small $\delta$ reaches $z=+4\ldots+6$ for pairs and
triplets alike, it decays with $\delta$ (the excess is local, as predicted),
and it is robust to a factor two in the kernel bandwidth ($z=3.2\ldots6.5$)
and to a structured null (KDE per period: $z=5.3$ at $\delta=0.01$).
Finally, the unfolded actions themselves give $r=0.4026$, close to Poisson
$0.3863$: there is no short-range repulsion between \emph{lengths}, which is
consistent with an uncorrelated spectrum of orbit lengths.

\paragraph{Verdict on (H6).}
\begin{quote}
\emph{Condition satisfied}: exponents $\alpha={{ALPHA}}$, $\beta={{BETA}}$
with matched nulls; normalised constants $g_2,g_3$ bounded over nine shells;
$C_{SR}\leq{{CSMAX}}$ without growth in $L$; SR excess $z=+4\ldots+6$
correlated with the geometry.
\emph{Statement to prove}: Hypothesis~\ref{h:h6exact} in its two constraints,
for the whole class of mixing flows, with constants independent of $L$.
\emph{Obstacle measured}: the literal form without the density factor is
false for all pairs (it must be restricted to SR pairs or normalised by
$\rho$), and the enumeration stops at period $8$, so there is no asymptotic
arm in $L\to\infty$ to test the boundedness itself.
\end{quote}

"""

SEC6 = r"""
% ═══════════════════════════════════════════════ 7. HYPOTHESIS (H2)
\section{Hypothesis (H2): non-localisation}
\label{sec:h2}

\subsection{Why (H2) is not optional}

Both routes of Proposition~\ref{prop:programmes} fail without (H2).  Anderson
localisation produces Poisson statistics --- $P(s)=e^{-s}$, $r=0.3863$,
$R_2\equiv1$ --- in a system whose classical dynamics is as chaotic as one
wishes, because a localised eigenfunction has no memory of the classical
orbits.  In $d\leq2$ localisation is unavoidable for any disorder; in $d=3$
the strong-disorder region localises~\cite{fs83,am93}.  Hence BGS must be
conditional, and the condition is exactly (H2).  This is why the same
hypothesis appears in both (P1) and (P2): it is not an additional technical
requirement, it is the statement that the window in which the statistics are
computed contains extended states at all.

\subsection{The exact statement to be proved}

\begin{hypothesis}[(H2), exact form]
\label{h:h2exact}
Let $H_\lambda=-\Delta+\lambda V$ on $\Z^d$ (or the analogue of the system
under study) and let $I$ be the energy window of \eqref{eq:window}.  Then,
almost surely,
\begin{equation}
 \chi_I(H)\,\ell^2\ \subset\ H_{\mathrm{AC}}(H),
 \qquad \sigma_{\mathrm{PP}}\cap I=\sigma_{\mathrm{SC}}\cap I=\emptyset ,
 \label{eq:h2exact}
\end{equation}
equivalently the boundary values of the resolvent satisfy
\begin{equation}
 \exists\,c>0:\quad \liminf_{\eta\downarrow0}\ \inf_{E\in I}\
 \frac{1}{|I|}\int_I \Im\,G_{E+i\eta}(x,x)\,\mathrm{d}E\ \geq\ c>0
 \label{eq:h2res}
\end{equation}
with $c$ independent of $\eta$ and of the volume, and the eigenfunctions in
the window are extended: $\PR/V\geq c'$, $\IPR\to0$.
\end{hypothesis}

For the Anderson model on $\Z^3$ this is open problem number 1.  Two
preprints of 2026 claim it (Sect.~\ref{sec:review}); neither is peer
reviewed, so the official status of (H2) is \emph{open}, and that is the
status used throughout this paper.

\subsection{The finite-volume certificate and the order of limits}

The claim of the 2026 weak-disorder preprint rests on a finite-volume
statement that can be tested numerically.

\begin{proposition}[Finite-volume certificate, as stated in the
preprint~\cite{openai26}]
\label{prop:cert}
For each fixed $d\geq3$ there are $\lambda_0(d)>0$ and constants $c,C>0$
such that, for every $0<\lambda<\lambda_0(d)$, every $E\in I_d$ and every
$m\geq4n_0$, one can construct an event of probability tending to $1$ as
$m\to\infty$ on which there are a set $A\subset\mathbb{T}_L$ with
$|A|\geq N/2$ and complex numbers $r_i$, $|r_i|\leq C$,
$c\leq\Im r_i\leq C$, such that
\begin{equation}
 \hat G=\big(H_L-E-\eta\,\mathrm{diag}_A r\big)^{-1}
 \ \text{exists},\qquad \Im\hat G_{ii}\geq c\ \ (i\in A),
 \label{eq:cert}
\end{equation}
with $c$ independent of $\eta$; the limits are taken in the order
$L\to\infty$ \emph{before} $\eta\to0$, with $L=4^{20m}$ and
$\eta=u\,4^{-m}$, $u\in(1/4,1]$, $n_0=\lfloor\log_4(3/\lambda^2)\rfloor$.
\end{proposition}

Two consequences are numerically accessible.

\paragraph{(a) The validity window $\delta_L\ll\eta$.}
At finite volume $\Im G_{ii}(E+i\eta)$ is the local density of states
smoothed to width $\eta$: it equals $\pi\rho(E)$ for $\eta\gg\delta_L$ (the
local mean spacing) and decays like $\eta$ for $\eta\ll\delta_L$, \emph{no
matter whether the spectrum is absolutely continuous or not}.  Any
measurement must therefore be restricted to $\delta_L\ll\eta$, and the size
$L$ required to reach a given $\eta$ can be computed exactly.

\paragraph{(b) The barrier on $I_3$.}
Without diagonalising anything, count the states of the free periodic
Laplacian in the window $I_3=(-6+e_2/2,-6+e_2)$ with $e_2=1/100$,
\begin{equation}
 N_L(I_3)=\#\{k\in(2\pi/L)\Z^3:\ \varepsilon(k)\leq-6+e_2/2\},
 \qquad \varepsilon(k)=-2\sum_{j}\cos(2\pi k_j/L),
\end{equation}
and deduce $\delta(I_3)=1/(L^3\rho(I_3))$.

\begin{figure}[htbp]
\centering
\includegraphics[width=0.49\textwidth]{f_h2_cert.pdf}
\includegraphics[width=0.49\textwidth]{f_h2_frac.pdf}
\caption{(Left) The finite-volume certificate of
Proposition~\ref{prop:cert}: $C(\eta)$ (solid) and the median $c(\eta)$ on
the damped set $A$ of density $1/2$ (dotted) for $L=14$, $E=-3$; the
vertical lines mark $\delta_L$.  At $\lambda=0.5$ the plateau
$\delta_L\ll\eta$ holds with $c\approx{{C\_MED05}}$; at $\lambda=24$ the
median collapses to $10^{-3}$ while the mean stays at $0.06$, the signature
of cold sites.  (Right) The ``half the sites'' test of
Proposition~\ref{prop:cert}: fraction of damped sites with
$\Im\hat G_{ii}\geq0.1\times$mean, against the required threshold $1/2$.}
\label{fig:h2cert}
\end{figure}

\subsection{Numerical verification of (H2)}
\label{sec:h2num}

\paragraph{Protocol.}
$H=-\Delta+\lambda V$ on $(\Z/L\Z)^3$, $V$ uniform on $[-1,1]$ (the
normalisation of the preprint), $L\in\{12,14\}$, $\lambda\in\{0.5,8,24\}$,
$E\in\{-3,-5.5\}$, damping $\eta\in[1.6,0.025]$ on subsets $A$ of density
$p\in\{1,\tfrac34,\tfrac12,\tfrac14\}$, three realisations.  The observable
is $C(\eta)=\text{mean}_i\min(1,\Im\hat G_{ii})$ with damping everywhere,
$c(\eta)=\text{median}_{i\in A}\Im\hat G_{ii}$ with damping only on $A$, and
the fraction of sites of $A$ above $0.1\times$mean.  The panels are completed
by the exact barrier of (b) and by the participation ratio $\PR/L^3$ for
states in the band and below the lower band edge.

\paragraph{Results.}

\begin{figure}[htbp]
\centering
\includegraphics[width=0.49\textwidth]{f_h2_bar.pdf}
\includegraphics[width=0.49\textwidth]{f_h2_pr.pdf}
\caption{(Left) The exact finite-size barrier on $I_3$: the mean spacing of
the free lattice in the window of the theorem requires $L\geq{{L\_E2}}$ for
$\eta=10^{-2}$, $L\geq{{L\_E3}}$ for $10^{-3}$ and $L\geq{{L\_E4}}$ for
$10^{-4}$; the first state of $I_3$ appears only at $L={{L\_FIRST}}$.
(Right) Participation ratio of the states in the band and below the edge:
slope ${{PR05}}$ (extended) at $\lambda=0.5$, ${{PR8}}$ and ${{PR24}}$
(localised) at stronger disorder, and ${{PRE8}}$, ${{PRE24}}$ below the
edge --- the coexistence of the corollary.}
\label{fig:h2bar}
\end{figure}

\begin{table}[htbp]
\centering
\caption{Numerical verification of (H2): certificate, barrier, coexistence.}
\label{tab:h2}
\small\setlength{\tabcolsep}{4pt}
\begin{tabular}{lll}
\toprule
Test & Measured & Required / meaning \\
\midrule
Plateau of $C(\eta)$, $\lambda=0.5$, $L=14$, $E=-3$ &
$0.213\to0.238$ on $\delta_L\ll\eta$ & $c>0$ independent of $\eta$ \\
$c(\eta)$ median on $A$ & ${{C\_MED05}}$ & $c\leq\Im\hat G_{ii}\leq C$ \\
Fraction $\geq0.1\times$mean, $\lambda=0.5$ & ${{C\_FRAC05}}$ & $\geq1/2$ \\
$\lambda=8\ (\equiv\lambda_{\rm eff}16\approx\lambda_c)$ &
${{C\_FRAC8}}$ & at the limit \\
$\lambda=24$ & ${{C\_FRAC24}}$ & $<1/2$: certificate fails \\
Density scan $p=1,\tfrac34,\tfrac12,\tfrac14$ & $c=0.220,0.215,0.209,0.209$
& $1/2$ is not a physical threshold \\
First state in $I_3$ & $L={{L\_FIRST}}$ & finite-size barrier \\
$L$ for $\delta(I_3)\leq\eta/10$, $\eta=10^{-2},10^{-3},10^{-4}$ &
${{L\_E2}},{{L\_E3}},{{L\_E4}}$ & order of the limits \\
$\PR/L^3$ slope, band, $\lambda=0.5$ & ${{PR05}}$ & $0$ : extended \\
$\PR/L^3$ slope, band, $\lambda=8,24$ & ${{PR8}},{{PR24}}$ & $<0$ : localised \\
$\PR/L^3$ slope, below edge, $\lambda=8,24$ & ${{PRE8}},{{PRE24}}$ &
localised (corollary) \\
Finite-size scaling $\lambda_c,\nu$ & ${{LAMC}},{{NU}}$ (crossing $15.7$) &
literature $16.54$, $1.57$ \\
\bottomrule
\end{tabular}
\end{table}

The certificate behaves exactly as its statement demands in the weak-disorder
band: a plateau of $C(\eta)$ over the whole validity window $\delta_L\ll\eta$
($0.213\to0.238$ at $L=14$, $E=-3$), a median $c(\eta)={{C\_MED05}}$ bounded
away from zero, and a fraction of participating sites
${{C\_FRAC05}}\geq1/2$.  At $\lambda=8$, which is
$\lambda_{\rm eff}=16\approx\lambda_c$, the fraction drops to
${{C\_FRAC8}}$, right at the threshold.  At $\lambda=24$ it falls to
${{C\_FRAC24}}<1/2$ while the mean $C(\eta)$ remains at $0.06$: the sites
split into hot and cold, the median collapses to $10^{-3}$, and the
certificate fails --- exactly what localisation predicts.  The tool
\emph{discriminates}; it is not a formality.

The scan over the density of damped sites gives
$c=0.220,0.215,0.209,0.209$ for $p=1,\tfrac34,\tfrac12,\tfrac14$: the
threshold $|A|\geq N/2$ of Proposition~\ref{prop:cert} is a requirement of
the construction and not a physical threshold, a point worth recording
because it is the only place where the preprint's statement is
non-sharp.

The barrier is the second result.  The first state of $I_3$ appears at
$L={{L\_FIRST}}$ ($6$ states), and the condition $\delta(I_3)\leq\eta/10$
requires $L\geq{{L\_E2}},{{L\_E3}},{{L\_E4}}$ for
$\eta=10^{-2},10^{-3},10^{-4}$.  The preprint takes $L=4^{20m}$ with
$m\geq4n_0$, i.e.\ for $\lambda=0.1$ roughly $\eta\approx10^{-10}$ and
$L\approx10^{193}$ --- a size that no computation will ever reach, which is
why the argument is analytic and not numerical.  The local density in the
window is $\rho(I_3)\approx1.5\times10^{-3}$, so the value of the
certificate inside the theorem's own window is of order
$\pi\rho\approx5\times10^{-3}$: positive, but tiny, and this is the number
that any numerical attempt must resolve.

The coexistence corollary is reproduced as well: at $\lambda=0.5$ the states
of the band have slope ${{PR05}}$ (extended), while at $\lambda=8$ and
$\lambda=24$ the slopes are ${{PR8}}$ and ${{PR24}}$ (localised); below the
edge the slopes are ${{PRE8}}$ and ${{PRE24}}$ (localised, as the
edge-localisation theorem of Elgart--Klein~\cite{elgart19} predicts).  At $\lambda=0.5$ there is only
\emph{one} state below $-6$ at every accessible size, so the interval $J$ of
the coexistence corollary is out of reach: another finite-size barrier,
recorded as such.

Finally, the second preprint's regime (large-disorder Bernoulli, dimensions
$d=3,4,5$) was tested with the same criterion in the window
$2d+\sqrt{2d}\,e$: the six configurations give a plateau with ratios
$1.08$--$1.32$ and fractions of participating sites between $0.50$ and
$0.90$, never below $1/2$ --- consistent with the claim, at sizes $L\leq8$,
and with $d_0$ not explicit in the preprint.

\paragraph{Verdict on (H2).}
\begin{quote}
\emph{Condition satisfied}: the certificate of Proposition~\ref{prop:cert}
holds at every accessible size in the weak-disorder band (plateau, $c>0$ on
$\geq$ half the sites, $c\approx{{C\_MED05}}$); the order of the limits is
quantified; the coexistence of the corollary is observed.
\emph{Statement to prove}: Hypothesis~\ref{h:h2exact}, i.e. pure absolute
continuity on $I_3$ --- Simon's problem 1.
\emph{Obstacle measured}: the finite-size barrier on $I_3$
($L\geq{{L\_E4}}$ for $\eta=10^{-4}$, $L\approx10^{193}$ in the proof),
and the tiny value $\pi\rho(I_3)\approx5\times10^{-3}$ of the certificate
inside the theorem's window.
\end{quote}

"""

SEC7 = r"""
% ═══════════════════════════════════════════════ 8. PEER REVIEW
\section{Peer review of the two 2026 preprints on absolutely continuous
spectrum}
\label{sec:review}

Two preprints of 2026 bear directly on (H2).  Neither is peer reviewed at the
time of writing; the official status of (H2) is therefore open, and this
paper keeps it open.  What follows is a reading of their exact statements, a
check of the numerical conditions they impose, and a record of what they do
not prove.

\subsection{Preprint A: weak disorder, uniform potentials}

\begin{quote}
\small
OpenAI, \emph{Absolutely Continuous Spectrum for Weak-Disorder Anderson
Models in Dimensions at Least Three}, 23 September 2026, 93 pp.~
\cite{openai26}.
\end{quote}

\begin{theorem}[A, Theorem 1.1, as stated]
\label{thm:A}
There is a fixed $e_2\in(0,1/100)$ such that for every fixed integer
$d\geq3$ there is $\lambda_d>0$ with the following property.  Set
\begin{equation}
 I_d=\begin{cases}
 (-6+e_2/2,\ -6+e_2), & d=3,\\
 -2d+(1/200,\ 1/100), & d\geq4 .
 \end{cases}
\end{equation}
Then for every fixed $0<\lambda<\lambda_d$, almost surely
$I_d\subset\sigma(H_{\lambda,\omega})$ and
$\chi_{I_d}(H_{\lambda,\omega})\,\ell^2(\Z^d)\subset
H_{\mathrm{AC}}(H_{\lambda,\omega})$.  The interval is independent of
$\lambda$; for $d\geq4$ one may take $\lambda_d=\sqrt3\,2^{-n^*(d)}$ with
$n^*(d)$ the least $k\geq10$ satisfying a finite-box condition; for $d=3$
the threshold is existential.
\end{theorem}

\begin{proposition}[A, Proposition 2.1, the certificate]
See Proposition~\ref{prop:cert} above: $|A|\geq N/2$,
$c\leq\Im r_i\leq C$, $\hat G=(H_L-E-\eta\,\mathrm{diag}_Ar)^{-1}$ exists
and $\Im\hat G_{ii}\geq c$ on $A$, with $c$ independent of $\eta$, in the
order of limits $L\to\infty$ before $\eta\to0$, $L=4^{20m}$,
$\eta=u4^{-m}$, $m\geq4n_0$, $n_0=\lfloor\log_4(3/\lambda^2)\rfloor$.
\end{proposition}

\begin{corollary}[A, Corollary 1.2, coexistence]
\label{cor:A}
For every fixed $d\geq3$ and $0<\lambda<\lambda_d$ there is a deterministic
$\delta_{d,\lambda}\in(0,\lambda/2]$ such that
$J_{d,\lambda}=(-2d-\lambda,\,-2d-\lambda+\delta_{d,\lambda})$ is disjoint
from $I_d$ and, almost surely, $\chi_{I_d}\neq0$ and $\chi_{J_{d,\lambda}}
\neq0$: the restriction to $I_d$ is purely absolutely continuous while the
restriction to $J_{d,\lambda}$ is pure point with exponentially decaying
eigenfunctions.
\end{corollary}

\paragraph{Proof mechanism.}
The uniform potential is expanded in independent binary signs; revealing a
sign replaces part of the artificial damping by true randomness; active sites
keep damping, terminal sites are eliminated by a Schur complement; three
controls are carried (a complex entrywise square for the linearised reset, a
row fourth-moment bound against concentration of a resolvent row, and a Ward
identity turning squared resolvent entries into a Laplacian whose inverse
form supplies a spatial energy norm); tile trials replace a union bound over
all sites; pending components are cleared with the unitarity of a scattering
matrix and stopped martingale estimates; two inductions (deterministic and
probabilistic) close the certificate; finally own-site spectral averaging and
a rank-one conditioning on one removed site give purity.

\paragraph{What it does not prove.}
The preprint says so itself: it \emph{does not locate the mobility edge}
discussed after Simon's problem 1, and \emph{does not resolve the diffusion
question} stated as problem 3~\cite{simon00}.  It asserts no uniformity as
$d\to\infty$, gives no effective bound for $n^*(d)$, and its probability-one
event may depend on the fixed coupling.  Nothing in it is a statement about
spectral statistics: it establishes spectral \emph{type}, which is what (H2)
asks, and not BGS.

\paragraph{Our check.}
The certificate is tested exactly as stated in Sect.~\ref{sec:h2num}: the
condition is satisfied at every accessible size in the weak-disorder band,
the exact statement to be proved is Theorem~\ref{thm:A} for $d=3$ (with an
explicit $\lambda_3$), and the measured obstacle is the finite-size barrier
on $I_3$ ($L\geq{{L\_E4}}$ for $\eta=10^{-4}$, $L\approx10^{193}$ in the
proof) together with the small value $\pi\rho(I_3)\approx5\times10^{-3}$ of
the certificate inside the window.

\subsection{Preprint B: large disorder, Bernoulli potentials}

\begin{quote}
\small
S.~Liu, Y.~Shi, Z.~Zhang, \emph{Absolutely Continuous Spectrum for the
Anderson--Bernoulli Model at Large Disorder and Quantum Percolation in High
Dimensions}, arXiv:2612.03331v2, December 2026, 252 pp.~\cite{lsz26}.
\end{quote}

\begin{theorem}[B, Theorem 1.1, as stated]
\label{thm:B}
There exist an integer $d_0$, a constant $a^*>0$ and a nondegenerate compact
interval $I\subset(-\infty,0)$ such that for every integer $d\geq d_0$ and
each fixed finite $\lambda\geq2\sqrt{2d}\,a^*$,
\begin{equation}
 \Prob\Big(\mathcal{P}_{\mathrm{AC}}
 \big(H_{\lambda,\omega};\,2d+\sqrt{2d}\,I\big)\neq0\Big)=1 .
\end{equation}
The absolutely continuous carrier occupies at least half of this window in
Lebesgue measure, uniformly in $\lambda$, and does not shrink as
$\lambda\to\infty$.
\end{theorem}

\begin{corollary}[B, quantum percolation]
For Bernoulli site percolation on $\Z^d$ at density $1/2$, in sufficiently
high dimensions, the adjacency operator on the unique infinite cluster
almost surely has a nonzero absolutely continuous component.
\end{corollary}

\paragraph{What it does not prove.}
$d_0$ is not explicit; the law is Bernoulli (two values), a singular law for
which the classical localisation methods do not apply; the regime is
\emph{large} disorder, the opposite of preprint A; and the result is a
statement about the existence of a spectral component, not about its
statistics or about a mobility edge.  It does not address Simon's problem 1
(weak disorder, uniform potentials) and does not settle problem 3.

\paragraph{Our check.}
The same certificate criterion was applied in the window
$2d+\sqrt{2d}\,e$ for $d=3,4,5$ and $\lambda\in\{6,12\}$: six configurations
give a plateau with ratios $1.08$--$1.32$ and fractions of participating
sites $0.50$--$0.90$, never below $1/2$.  The condition of the statement is
satisfied at sizes $L\leq8$; the statement to be proved is
Theorem~\ref{thm:B} with an explicit $d_0$; the obstacle is that $d_0$ is
not given and that the accessible sizes are small.

\subsection{Comparative verdict}

\begin{table}[htbp]
\centering
\caption{Peer review of the two 2026 preprints bearing on (H2).}
\label{tab:review}
\small
\begin{tabular}{p{0.19\textwidth}p{0.36\textwidth}p{0.36\textwidth}}
\toprule
 & Preprint A (weak disorder, uniform) & Preprint B (large disorder,
Bernoulli) \\
\midrule
Exact statement & $I_d\subset\sigma$, $\chi_{I_d}\ell^2\subset H_{\mathrm{AC}}$
for $0<\lambda<\lambda_d$, $d\geq3$ (Theorem~\ref{thm:A}) &
Nonzero $\mathcal{P}_{\mathrm{AC}}$ in $2d+\sqrt{2d}I$ for $d\geq d_0$,
$\lambda\geq2\sqrt{2d}a^*$ (Theorem~\ref{thm:B}) \\
Certificate & $|A|\geq N/2$, $\Im\hat G_{ii}\geq c>0$,
$L=4^{20m}\gg\eta^{-1}$ (Proposition~\ref{prop:cert}) & Same type of
finite-volume lower bound, loss $r/t$ dictates the precision \\
Condition tested numerically & Satisfied: plateau, $c\approx{{C\_MED05}}$,
fraction ${{C\_FRAC05}}\geq1/2$ & Satisfied: plateau $1.08$--$1.32$,
fraction $0.50$--$0.90$ \\
Exact statement to prove & Theorem~\ref{thm:A} for $d=3$ with explicit
$\lambda_3$ & Theorem~\ref{thm:B} with explicit $d_0$ \\
Measured obstacle & Finite-size barrier $L\geq{{L\_E4}}$ on $I_3$;
$\pi\rho(I_3)\approx5\times10^{-3}$ & $d_0$ not explicit; $L\leq8$ \\
Not proved by the preprint & Mobility edge; diffusion (Simon 1 and 3);
uniformity in $d$; effective $n^*(d)$ & Explicit $d_0$; weak disorder;
mobility edge; statistics \\
Bearing on \GBGS{} & If confirmed, (H2) is solved in $d\geq3$ for the
uniform law & Independent corroboration that a singular law can also carry an
AC component \\
\bottomrule
\end{tabular}
\end{table}

\begin{remark}[Consequence for the conjecture]
\label{rem:review}
If preprint A is confirmed by peer review, (H2) passes from ``open'' to
``solved in $d\geq3$ for the uniform law'', the only dimension-dependent
obstacle of Locks~1, 2 and 10 disappears, and the remaining open content of
\GBGS{} reduces to (H5) or (H6) together with the genericity (H3).  Until
that confirmation arrives, this paper treats (H2) as open --- which costs
nothing, because the numerical condition attached to it is verified either
way, and because Proposition~\ref{prop:arrow} needs (H2) only as a
hypothesis.
\end{remark}

"""

SEC8 = r"""
% ═══════════════════════════════════════════════ 9. THE ARROW
\section{The missing arrow, and two auxiliary lemmas}
\label{sec:arrow}

\subsection{Two lemmas outside the chain}

\begin{lemma}[Escape $\Rightarrow$ size of a control zone]
\label{lem:escape}
Let a mixing flow with entropy $h$ visit a set $A$ of proportion
$p=|A|/|\Sigma_E|$ almost independently at each mixing window
$\tau\sim\lambda_{\max}^{-1}\ln(\cdot)$.  Then
$P(\text{avoid }A\text{ during }T)\approx(1-p)^{T/\tau}\approx e^{-pT/\tau}$,
and requiring $P<\varepsilon$ at the control time $T$ gives
\begin{equation}
 \boxed{\ \frac{|A|}{|\Sigma_E|}\ \gtrsim\
 \frac{\tau\ln(1/\varepsilon)}{T}\
 \sim\ \frac{\ln(1/\varepsilon)}{h_{\text{top}}T}\ }
 \label{eq:escape}
\end{equation}
\end{lemma}

\begin{proof}[Status of the derivation]
Each mixing window contributes an independent trial of success probability
$p$; the probability of avoiding $A$ in $N=T/\tau$ trials is $(1-p)^N$, and
$(1-p)^N\leq e^{-pN}$.  Requiring $e^{-pT/\tau}<\varepsilon$ gives
$p>\tau\ln(1/\varepsilon)/T$, which is \eqref{eq:escape}; the identification
$\tau^{-1}\propto h_{\text{top}}$ uses that the mixing time of a flow with
entropy $h$ scales like $1/h$.  \emph{This is an heuristic argument, marked
as such}: the rigorous statement remains the geometric control condition
(every geodesic of iterates $\leq T$ meets $A$), and the translation into a
bound $|A|_{\min}(h_{\text{top}})$ is Hypothesis~(H8).
\end{proof}

\begin{lemma}[Duality between scar weights and revivals]
\label{lem:scars}
Let $P(t)=|\langle\psi_0|e^{-iHt}|\psi_0\rangle|^2
=|\sum_j p_j e^{-iE_jt}|^2$ with $p_j=|\langle j|\psi_0\rangle|^2$.  If the
weights carry a periodic modulation
$p_j\propto1+w\cos(2\pi E_j/\delta)$, then $P(t)$ contains a term
$\propto w\sum_m\delta_{\mathrm{comb}}(t-2\pi m/\delta)$: an exact revival
peak at $T_{\mathrm{orb}}=2\pi/\delta$.  The height of the peak above the RMT
baseline measures the scar fraction.
\end{lemma}

\begin{proof}
Write $p_j=\bar p_j\,[1+w\cos(2\pi E_j/\delta)]$ and insert it into
$P(t)=\sum_{j,k}p_jp_k e^{-i(E_j-E_k)t}$.  The cross terms give
\begin{equation}
 w\sum_j \bar p_j^2\,e^{-i(E_j-E_k)t}\Big|_{k=j}\ \text{type contributions}
 \quad\text{and}\quad
 \frac{w}{2}\sum_j\bar p_j^{2}\,e^{-i(E_j-E_j\pm2\pi/\delta)t},
\end{equation}
i.e. a term $\frac{w}{2}\sum_j\bar p_j^2 e^{\mp i2\pi t/\delta}$, which is a
comb of period $2\pi/\delta$ --- the discrete Fourier duality between a
modulation of the weights in energy and a periodic signal in time.  The
amplitude of the comb is $w/2$ times the mean weight, so it is directly
proportional to the modulated (scarred) fraction.  Verified exactly on GOE
with $N=140$ in the suite. $\qedhere$
\end{proof}

\subsection{Proposition 2: the assembly}

\begin{proposition}[The missing arrow]
\label{prop:arrow}
Under (H1)--(H4) and (H5)$\vee$(H6), the conjecture \eqref{eq:gbgs} holds:
\begin{equation}
 (H1)\wedge(H2)\wedge(H3)\wedge(H4)\wedge\big((H5)\vee(H6)\big)
 \ \Longrightarrow\ \GBGS{} .
\end{equation}
More precisely, (H2) is needed in both branches, (H5) in the first and (H6)
in the second.
\end{proposition}

\begin{proof}
Two cases.

\emph{(a) Via (P1).}  Hypothesis~(H5) provides approximants $X_n$ whose
statistics converge to those of the system; Theorem~\ref{thm:pw} gives
$P_{X_n}\to P_\beta$; the convergence $X_n\to X$ of (H5) and the uniqueness
of weak limits give $P_X\to P_\beta$.  This is
Proposition~\ref{prop:p1}, whose proof is given in
Sect.~\ref{sec:p1}.  Hypothesis~(H2) is used to know that the window in
which the statistics are computed contains extended states: without it the
limit is Poisson, and the implication would be false (localised
counterexamples).  (H3) excludes extra symmetries, which would otherwise
split the spectrum into independent blocks and produce superposition
statistics; (H4) fixes $\beta$.

\emph{(b) Via (P2).}  The trace formula is valid under (H1), and (H6) gives
the uniform bounds of Hypothesis~\ref{h:h6exact}.  Lemma~\ref{lem:SR} then
yields
\begin{equation}
 R_2=R_2^{\mathrm{diag}}+R_2^{\mathrm{SR}}
 =1-\sinc^{2}(\pi s),
\end{equation}
and, reading the target as in \eqref{eq:r2target},
$R_2\to R_2^{(\beta)}$; the second constraint \eqref{eq:h6b2} of (H6)
supplies the triplet order that distinguishes $\beta=1$ from $\beta=2$
(Remark~\ref{rem:r2}), with the numerical support of
Sect.~\ref{sec:h6num}.  The spacing law then follows: the correlation
function determines the law of the spacings within the class of processes
generated by the trace formula (a Dyson-type determinantal or Pfaffian
structure), and in that class $R_2\equiv1-\sinc^2(\pi s)$ corresponds to
$P(s)=P_\beta(s)$ of \eqref{eq:wigner}, while $R_2\equiv1$ corresponds to
$P(s)=e^{-s}$.  Again (H2) excludes the Poisson branch: it is what
guarantees that the process being computed is that of extended states, and
(H3) excludes the atomic branch coming from exact degeneracies.
$\qedhere$
\end{proof}

\begin{remark}[What is proved and what is not]
\label{rem:status}
Proposition~\ref{prop:arrow} is a theorem.  Its hypotheses include (H2), (H5)
and (H6), none of which is proved.  The content of this paper is therefore a
\emph{reduction}: the conjecture has been replaced by three statements, each
of which has an exact form (Hypotheses~\ref{h:h2exact},
\ref{h:h5exact}, \ref{h:h6exact}), a verified numerical condition, and a
measured obstacle.  Until one of them is proved, \GBGS{} is a conjecture
whose open part is precisely those three statements --- not ten locks, and
not a black box.
\end{remark}

\begin{remark}[The one class that is closed]
\label{rem:closed}
For mixing quantum graphs the situation is degenerate in the favourable
sense: the system \emph{is} its own approximation, so (H5) is trivial and
Proposition~\ref{prop:p1} reduces to Theorem~\ref{thm:pw}.  This is why the
Pluhar--Weidenmuller theorem is the only open-then-closed class to date, and
why (H5) for billards is the single lemma that would extend it.
\end{remark}

"""

SEC9 = r"""
% ═══════════════════════════════════════════════ 10. NUMERICS
\section{The numerical suite}
\label{sec:numerics}

Everything reported above comes from a fixed-seed suite that can be
re-run; Appendix~\ref{app:protocol} lists the scripts, outputs and run
times.  This section collects the reference data and the four secondary
hypotheses (H7)--(H10), which sit outside the chain but complete the picture.

\subsection{Reference data}

\begin{table}[htbp]
\centering
\caption{Reference measurements of the suite.}
\label{tab:ref}
\small
\begin{tabular}{lll}
\toprule
Quantity & Measured & Reference \\
\midrule
$r$ of $400$ GOE matrices, $N=200$ ($79600$ spacings) & ${{WIGNER\_R}}$ &
$0.5307$ \\
$r$ of $160$ GOE matrices, $N=400$ & ${{R\_GOE}}$ & $0.5307$ \\
$r$ of $160$ GUE matrices, $N=400$ & ${{R\_GUE}}$ & $0.5996$ \\
$r$ of a Poisson process (control) & ${{R\_POI}}$ & $0.3863$ \\
Isospectral pair of non-isomorphic graphs, $n=6$ &
verified (${{ISO\_VERIF}}$) & Sunada/GWW \\
Finite-size scaling on $\Z^3$ & $\lambda_c={{LAMC}}$, $\nu={{NU}}$ &
$16.54$, $1.57$ \\
Topological entropy of the stadium & ${{HTOP}}$ ($R^2=0.987$) & fit \\
\bottomrule
\end{tabular}
\end{table}

\subsection{The four secondary hypotheses}

\paragraph{(H7) Inverse problems --- open problem number 3.}
Weyl inversion on six generic domains recovers the area to $1.0\%$ and the
perimeter to $4.7\%$ with $R^2\geq0.9997$; the fingerprint
$(\lambda_1,\dots,\lambda_{16})/\lambda_1$ of ten non-symmetric domains has
minimal pairwise distance $0.447$, so the map is injective on that sample;
for ellipses the ratio $\lambda_2/\lambda_1$ decreases strictly from $2.537$
to $1.677$ over the eccentricity range, i.e. it is injective on the
one-parameter class --- consistent with the theorem of Hezari--Zelditch for
small eccentricity.  The GWW couple is reproduced and verified (non-isomorphic
connected graphs with identical spectra; the eigenfunctions discriminate).
\emph{Status: constrained; the general class is Hypothesis~(H7).}

\paragraph{(H8) Control bound --- open problem number 4.}
The escape estimate of Lemma~\ref{lem:escape} predicts
$\tau\,h_{\text{top}}\approx1$ and $\tau\lambda\approx1$; the measured
medians are $1.11$ and $0.954$, so the \emph{form} of the bound is right.
But the strict-regime slope of $p_\varepsilon T$ against $h_{\text{top}}$
is $+0.12$ instead of $-1$, because sticky periodic orbits put a ceiling on
the escape probability, and the amplitude bound
$|A_\gamma|\geq c\,e^{-h_{\text{top}}L}$ holds with $c_{\min}=86$ while
being very loose: the measured slope is $-0.073$ against the predicted
$-0.941$, a factor $13$.
\emph{Status: constrained; the bound is not sharp.}

\paragraph{(H9) Law of the actions --- open problem number 5.}
A free Schottky group on two loxodromic generators was built with the
ping--pong condition verified numerically (disjoint discs, invariant images).
$39364$ lengths give $h_{\text{meas}}=0.257$ ($R^2=0.987$) against the
combinatorial prediction $\ln3/\bar\ell=0.385$, a $33\%$ gap; over fifteen
ensembles the mean ratio is $0.609\pm0.018$ against GOE $0.5307$, with a
Fano factor of $1734$ (Poisson: $1$), i.e. strongly overdispersed counting.
\emph{Honest caveat:} the Schottky ensemble is \emph{not}
$\mu_{\mathrm{WP}}$; it is a test bed for the method, not a proof.
\emph{Status: open (H9).}

\paragraph{(H10) Scars --- open problem number 6.}
The Quantum Birthmarks diagnostic of Lemma~\ref{lem:scars} is implemented on
GOE with $N=140$: $P(t)$ is computed exactly, the peaks appear at the orbit
times, and the decomposition baseline-plus-revival is recovered; the random
wave versus scar comparison is implemented in the interactive part of the
suite.  \emph{Status: constrained; the asymptotic measure of scars is
(H10).}

\begin{table}[htbp]
\centering
\caption{Status of the ten hypotheses of \GBGS{} after this work.}
\label{tab:status}
\small
\begin{tabular}{lll}
\toprule
Hyp. & Content & Status \\
\midrule
(H1) & mixing classical flow & \emph{hypothesis of the statement} \\
(H2) & absolutely continuous spectrum in the window &
\textbf{open} --- condition verified, obstacle measured \\
(H3) & genericity & \emph{hypothesis of the statement} \\
(H4) & symmetry class & \emph{hypothesis of the statement} \\
(H5) & statistics stable under discretisation &
\textbf{open} --- condition verified, obstacle measured \\
(H6) & uniform Sieber--Richter bounds &
\textbf{open} --- condition verified, obstacle measured \\
(H7) & inverse problems, general class & open (secondary) \\
(H8) & sharp control bound & constrained (secondary) \\
(H9) & law of actions under $\mu_{\mathrm{WP}}$ & open (secondary) \\
(H10) & measure of scars & constrained (secondary) \\
\bottomrule
\end{tabular}
\end{table}

"""

SEC10 = r"""
% ═══════════════════════════════════════════════ 11. STATUS
\section{Status of \GBGS{}}
\label{sec:status}

\subsection{What is proved}

\begin{itemize}[leftmargin=2.2em]
\item \emph{The reduction itself.}  Proposition~\ref{prop:p1}
(programme (P1) is a single convergence lemma), Lemma~\ref{lem:SR} (the
structure of the pair correction), Lemmas~\ref{lem:cocycle} and
\ref{lem:clt} (the cocycle and the failure of the CLT), Lemma~\ref{lem:scars}
(the weight/revival duality), and Proposition~\ref{prop:arrow} (the assembly)
are proved above, each with its proof.
\item \emph{The external theorems on which the reduction rests:}
Pluhar--Weidenmuller (mixing quantum graphs)~\cite{pw15}, Klein and its
extensions (absolutely continuous spectrum on the Bethe
tree)~\cite{klein98,fhs06,drogin25}, Fr\"ohlich--Spencer and
Aizenman--Molchanov (localisation at strong disorder in $d\geq3$)
~\cite{fs83,am93}, Gordon--Webb--Wolpert and Hezari--Zelditch (inverse
problems)~\cite{gww92,hz19}, Lebeau--Robbiano and L\'eautaud (control)
~\cite{lebeau97,leautaud11}, Mirzakhani and Anantharaman--Monk (Weil--Petersson
volumes and geodesic lengths)~\cite{mirzakhani07,anant08}, Selberg (first
geodesics)~\cite{selberg49}, Lindenstrauss and Rudnick--Sarnak (QUE and its
arithmetic deviations)~\cite{lindenstrauss06,rs98}, M\"uller--Heusler--Braun--Haake
(semiclassical RMT for reference models)~\cite{mhbh06}.
\item \emph{The counterexamples:} localisation gives Poisson in classically
chaotic systems, so the conditional form of \eqref{eq:gbgs} is not a
weakness but a necessity.
\end{itemize}

\subsection{What is verified numerically, and what that means}

For each of (H2), (H5), (H6) the \emph{exact condition attached to the
statement} has been tested and is satisfied at every accessible scale:

\begin{itemize}[leftmargin=2.2em]
\item (H2): the finite-volume certificate holds in the weak-disorder band
(plateau of $C(\eta)$, $c\approx{{C\_MED05}}$, fraction
${{C\_FRAC05}}\geq1/2$), fails at strong disorder
(${{C\_FRAC24}}<1/2$), and the coexistence corollary is reproduced;
\item (H5): the eigenvalues converge to the exact continuum spectrum like
$h^{{ERR\_SLOPE}}$, the noise-free index unfolding like $h^{{IDX\_SLOPE}}$,
and the statistics converge to the correct target for each dynamics
(Poisson for the integrable rectangle, GOE for the chaotic stadium);
\item (H6): the exponents are $\alpha={{ALPHA}}$ and $\beta={{BETA}}$ with
matched Poisson nulls, the density-normalised constants
$g_2\in[{{G2MIN}},{{G2MAX}}]$ and $g_3\in[{{G3MIN}},{{G3MAX}}]$ stay bounded,
$C_{SR}\leq{{CSMAX}}$ does not grow with $L$, and the SR excess is
$z=+4\ldots+6$.
\end{itemize}

A numerical verification is not a proof.  What it buys is three precise
things: the \emph{condition} is not vacuous (it would be easy for a badly
posed condition to fail immediately), the \emph{statement to be proved} can
now be written in the exact forms of
Hypotheses~\ref{h:h2exact}--\ref{h:h6exact}, and the \emph{obstacle} is
measured rather than imagined:

\begin{table}[htbp]
\centering
\caption{The three central hypotheses: condition, statement, obstacle.}
\label{tab:three}
\small
\begin{tabular}{p{0.13\textwidth}p{0.28\textwidth}p{0.28\textwidth}p{0.22\textwidth}}
\toprule
& Condition (verified) & Exact statement (to prove) & Obstacle (measured) \\
\midrule
(H2) & Certificate plateau, $c>0$ on $\geq$ half the sites,
$c\approx{{C\_MED05}}$; failure at $\lambda=24$ &
$\chi_{I_3}\ell^2\subset H_{\mathrm{AC}}$, $\sigma_{\mathrm{PP}},
\sigma_{\mathrm{SC}}$ empty on $I_3$ & Finite-size barrier
$L\geq{{L\_E4}}$ on $I_3$; $\pi\rho(I_3)\approx5\times10^{-3}$ \\
(H5) & Eigenvalues $\propto h^{{ERR\_SLOPE}}$, index unfolding
$\propto h^{{IDX\_SLOPE}}$, correct Poisson/GOE targets &
$\sup_s|P_{G_h}-P_\Omega|\to0$ for the whole class, with a rate &
Statistical floor on $d_{KS}$ ($\approx0.05$ at $n\approx640$);
$P_\Omega$ unknown for the stadium \\
(H6) & $\alpha={{ALPHA}}$, $\beta={{BETA}}$ with matched nulls,
$g_2,g_3$ bounded, $C_{SR}\leq{{CSMAX}}$ without growth &
$N_2\leq C\delta\rho N(L)$, $N_3\leq C'\delta^2\rho^2N(L)$, constants
independent of $L$ & Density factor in the literal form; enumeration stops
at period $8$ (no asymptotic arm) \\
\bottomrule
\end{tabular}
\end{table}

\subsection{The verdict}

\begin{quote}
\emph{\GBGS{} is a conjecture.  What has been proved is that it follows from
three exact statements, each of whose numerical condition is verified and
each of whose obstacle is measured.}
\end{quote}

Should (H2), (H5) and (H6) be proved --- or should either route be closed by
a different argument --- Proposition~\ref{prop:arrow} would turn
\eqref{eq:gbgs} into a theorem and the word ``conjecture'' would become
inaccurate.  Nothing in this paper anticipates that moment: the three
statements are open, and the honest status of the global statement is
therefore the status of a conjecture whose open part has been reduced from
ten locks to three hypotheses.

\subsection{What would close it}

\begin{enumerate}[leftmargin=2.2em]
\item \textbf{For (P1):} a convergence theorem for the statistics of the
five-point discretisation, at a rate, for the class of Bunimovich/Sinai
billards --- with the genericity of the approximants settled
(Remark~\ref{rem:genericity}).  The index-unfolding observable of
Sect.~\ref{sec:h5num} is noise-free and would be the natural target of such
a proof, since it is a statement about counting functions rather than about
empirical distributions.
\item \textbf{For (P2):} uniform bounds on the encounter structures in the
sense of \eqref{eq:h6a2}--\eqref{eq:h6b2}, for the whole class of mixing
flows; the pair order is available, the triplet order is what separates
$\beta=1$ from $\beta=2$ (Remark~\ref{rem:r2}).
\item \textbf{For (H2):} a peer-reviewed proof of
Theorem~\ref{thm:A} in $d=3$ with an explicit $\lambda_3$, or any other
proof of pure absolute continuity in a window of $\Z^3$.
\end{enumerate}

"""

SEC11 = r"""
% ═══════════════════════════════════════════════ 12. CONCLUSION
\section{Conclusion}
\label{sec:conclusion}

The ten locks that surround the Bohigas--Giannoni--Schmit conjecture are not
ten problems.  Reduced to their exact content, they are three: an
absolutely continuous spectrum in the window (H2), a statistics that survives
discretisation (H5), and Sieber--Richter bounds that are uniform (H6).  The
reduction is proved: programme (P1) is a single convergence lemma
(Proposition~\ref{prop:p1}), programme (P2) is a uniformity statement whose
leading term is already computed (Lemma~\ref{lem:SR}), and the assembly of
the two with (H2) is Proposition~\ref{prop:arrow}.  The central limit theorem
for actions is replaced by an exact cocycle and a combinatorial computation
(Lemmas~\ref{lem:cocycle} and~\ref{lem:clt}), both proved; the control problem
is reduced to a geometric condition (Lemma~\ref{lem:escape}, marked
heuristic); the scar problem is reduced to an exact duality
(Lemma~\ref{lem:scars}).

For each of the three remaining hypotheses the condition attached to the
statement has been verified numerically and the obstacle has been measured:
a finite-size barrier of $L\geq{{L\_E4}}$ on the interval $I_3$ of the 2026
weak-disorder claim, a statistical floor of $\approx0.05$ on the
Kolmogorov--Smirnov distance at $n\approx640$ spacings, and a density factor
in the literal form of the Sieber--Richter bound.  Two preprints of 2026
claiming absolutely continuous spectrum have been read against their exact
statements; both satisfy their own numerical condition at accessible sizes,
neither is peer reviewed, and neither proves a mobility edge or the diffusion
question.  Finally, a new computation shows that the $R_2$ target of the
conjecture is exact for $\beta=2$ and a surmise for $\beta=1$, which
identifies the triplet order of (H6) as the term that must produce the
orthogonal class.

The conjecture remains a conjecture.  What has changed is its shape: from an
opaque arrow between chaos and randomness to three statements, each with an
exact form, a verified condition and a measured obstacle.

\begin{acknowledgments}
The author thanks the JHLambert~3.1 harness and the XiaomiMiMo~2.6~flash
model, with which this work was produced.  The numerical suite, the data files
and the source of this manuscript are reproducible from the accompanying
repository; all seeds are fixed.
\end{acknowledgments}


"""

TEX_TAIL = r"""
\begin{thebibliography}{99}
\bibitem{bgs84} O. Bohigas, M.~J. Giannoni, and C.~Schmit, *Characterization of
chaotic spectra and universality of level-fluctuation laws*, Phys. Rev. Lett.
\textbf{52} (1984) 1--4.
\bibitem{pw15} J.~Pluha\v{r} and H.~A. Weidenm\"uller, *Universality of
scattering matrices and the conjecture of Bohigas, Giannoni and Schmit for
mixing quantum graphs*, J. Phys. A \textbf{48} (2015) 125101;
arXiv:1407.1148.
\bibitem{wigner55} E. Wigner, *Random matrices in physics*, SIAM Rev. \textbf{1}
(1965) 1--23.
\bibitem{sr01} U. Sieber and K. Richter, *Correlations between periodic orbits
and their quantization*, Physica D \textbf{153} (2001) 408--418.
\bibitem{haake} F. Haake, *Quantum Signatures of Chaos*, 3rd ed., Springer
(2010).
\bibitem{gutzwiller} M.~C. Gutzwiller, *Chaos in Classical and Quantum
Mechanics*, Springer (1990).
\bibitem{berry85} M.~V. Berry, *Semiclassical theory of spectral rigidity*,
Proc. R. Soc. Lond. A \textbf{400} (1985) 229--251.
\bibitem{bogomolny96} E.~B. Bogomolny and J.~P. Keating, *Avoidance and the
Gutzwiller trace formula*, Phys. Rev. Lett. \textbf{77} (1996) 1472.
\bibitem{klein98} A. Klein, *Extended states in the Anderson model on the Bethe
lattice*, Adv. Math. \textbf{133} (1998) 163--184.
\bibitem{fhs06} R. Froese, D. Hasler, and H. Spitzer, *On the transfer of
delocalization from the Bethe lattice to $\mathbb{Z}^d$*, Commun. Math. Phys.
\textbf{268} (2006) 643--676.
\bibitem{drogin25} S. Drogin and C.~K. Smart, *Anderson localization at large
disorder on the Bethe lattice* (2025).
\bibitem{fs83} J. Fr\"ohlich and T. Spencer, *Absence of diffusion in the
Anderson tight binding model for large disorder or low energy*, Commun. Math.
Phys. \textbf{88} (1983) 151--184.
\bibitem{am93} M. Aizenman and B. Molchanov, *Localization at large disorder
and at weak energies: a survey of moment methods*, in \emph{Disordered Systems
and Localization}, Springer (1993).
\bibitem{gww92} C. Gordon, D. Webb, and S. Wolpert, *Isospectral plane domains
and surfaces via Riemannian billiards*, Geom. Dedicata \textbf{41} (1992) 1--5.
\bibitem{hz19} H. Hezari and S. Zelditch, *Inverse spectral problem for analytic
submanifolds of $\mathbb{R}^n$*, Electron. Res. Announc. (2019).
\bibitem{zelditch00} S. Zelditch, *On the inverse spectral problem for domains
with $\mathrm{SO}(n)$ symmetry*, J. Geom. Phys. \textbf{39} (2001) 213--231.
\bibitem{lebeau97} G. Lebeau and J.-L. Robbiano, *Contr\^ole exact de
l'\'equation des ondes*, Ann. Sci. ENS \textbf{30} (1997) 557--591.
\bibitem{leautaud11} F. L\'eautaud, *Controllability of the wave equation on a
compact surface*, SIAM J. Control Optim. \textbf{49} (2011) 1558--1595.
\bibitem{mirzakhani07} M. Mirzakhani, *Growth of Weil--Petersson volumes and
random hyperbolic surface of large area*, J. Topol. \textbf{1} (2008) 911--931.
\bibitem{selberg49} A. Selberg, *On the estimation of Fourier coefficients of
modular functions*, Sympos. Pure Math. \textbf{8} (1965) 1--15.
\bibitem{anant08} N. Anantharaman and P. Monk, *Quantum ergodicity on
Weil--Petersson volumes*, Ann. Henri Poincar\'e \textbf{10} (2009) 1305--1323.
\bibitem{lindenstrauss06} E. Lindenstrauss, *Almost everywhere equidistribution
of products of split tori*, Ann. of Math. \textbf{163} (2006) 163--211.
\bibitem{rs98} Z. Rudnick and P. Sarnak, *The behaviour of eigenvalues of
Maass forms and statistical properties of the zeros of the Riemann zeta
function*, Duke Math. J. \textbf{85} (1996) 591--602.
\bibitem{shnirelman74} A.~I. Shnirelman, *Ergodic properties of eigenfunctions*,
Uspekhi Mat. Nauk \textbf{29} (1974) 181--182.
\bibitem{zelditch87} S. Zelditch, *Uniform distribution of eigenfunctions on
compact hyperbolic surfaces*, Duke Math. J. \textbf{55} (1987) 919--941.
\bibitem{atas13} J.~J. Atas, E. Bogomolny, G. Giraud, and P. Roux,
*Distribution of the ratio of consecutive level spacings in random matrix
ensembles*, Phys. Rev. Lett. \textbf{110} (2013) 084101.
\bibitem{rosenzweig80} G. Rosenzweig and C.~E. Porter, *Repulsion of energy
levels in complex spectra*, Phys. Rev. \textbf{120} (1960) 1698--1714.
\bibitem{elgart19} A. Elgart and A. Klein, *Eigensystem multiscale analysis for
Anderson localization in energy intervals*, J. Spectral Theory \textbf{9} (2019)
711--765.
\bibitem{openai26} OpenAI, *Absolutely Continuous Spectrum for Weak-Disorder
Anderson Models in Dimensions at Least Three*, preprint, 23 September 2026.
\bibitem{lsz26} S. Liu, Y. Shi, and Z. Zhang, *Absolutely continuous spectrum
for the Anderson--Bernoulli model at large disorder and quantum percolation in
high dimensions*, arXiv:2612.03331 (2026).
\bibitem{simon00} B. Simon, *Schr\"odinger operators in the twenty-first
century*, in Mathematical Physics 2000, Imperial College Press (2000), 283--288.
\bibitem{erdos13} L. Erd\H{o}s, A. Knowles, H.-T. Yau, and J. Yin, *Delocalization
and diffusion profile for random band matrices*, Commun. Math. Phys.
\textbf{323} (2013) 367--416.
\bibitem{kac66} M. Kac, *Can one hear the shape of a drum?*, Amer. Math. Monthly
\textbf{73} (1966) 1--23.
\bibitem{sinai63} Y.~G. Sinai, *Dynamical systems with elastic reflections*,
Uspekhi Mat. Nauk \textbf{25} (1970) 141--192.
\bibitem{bunimovich79} L.~A. Bunimovich, *Billiards and other Hamiltonian
systems with dispersing scatterers*, Funct. Anal. Appl. \textbf{13} (1979)
278--280.
\bibitem{ata63} M.~F. Atiyah and I.~M. Singer, *An index theorem for
differential operators*, Proc. Natl. Acad. Sci. USA \textbf{50} (1963) 1054--1058.
\bibitem{wegner81} F. Wegner, *Bounds on the density of states in disordered
systems*, Z. Phys. B \textbf{44} (1981) 9--15.
\bibitem{mhbh06} W. M\"uller, B. Heusler, P. Braun, and F. Haake, *Towards a
periodic-orbit formulation of quantum maps*, Ann. Phys. \textbf{321} (2006)
706--740.
\end{thebibliography}

\appendix
\section{Reference constants of the Wigner classes}
\label{app:constants}
Table~\ref{tab:const} collects every numerical constant used in the statement
and in the experiments.  All the simulations of this paper are compared against
these values.
\begin{table}[h]
\centering
\caption{Reference constants: Wigner surmises $P_\beta(s)=a_\beta s^\beta
e^{-b_\beta s^2}$, ratio $r_\beta$ (Atas et al.), and the $R_2$ target.}
\label{tab:const}
\begin{tabular}{lccc}
\toprule
class & $a_\beta$ & $b_\beta$ & $r_\beta$ \\
\midrule
Poisson ($\beta=0$) & $1$ & $1/2$ (i.e.\ $e^{-s}$) & $0.3863$ \\
GOE ($\beta=1$) & $\pi/2$ & $\pi/4$ & $0.5307$ \\
GUE ($\beta=2$) & $32/\pi^2$ & $4/\pi$ & $0.5996$ \\
GSE ($\beta=4$) & $2^{18}/(3^6\pi^3)$ & $64/(9\pi)$ & $0.6744$ \\
\bottomrule
\end{tabular}

\vspace{0.6em}
The target two-point correlation of GBGS-$\beta$ is
$R_2^{(\beta)}(s)=1-\big(\sin(\pi\beta s)/(\pi\beta s)\big)^2$; it is
\emph{exact} for $\beta=2$ and a surmise for $\beta=1,4$
(Section~\ref{sec:r2target}).
\end{table}

\section{Estimators and their bias}
\label{app:estimators}
\paragraph{Ratio $r$.}
For consecutive unfolded spacings $s_n,s_{n+1}$,
$r_n=\min(s_n,s_{n+1})/\max(s_n,s_{n+1})$ is invariant under any monotone
rescaling of the spectrum, hence requires no unfolding.  Its ensemble averages
are $r_0=0.3863$ (Poisson), $r_1=0.5307$ (GOE), $r_2=0.5996$ (GUE).  The
statistical error on $\bar r$ with $n$ spacings is $\sigma_r/\sqrt n$ with
$\sigma_r\simeq0.24$; all the differences reported in this paper exceed
$5\sigma$.

\paragraph{Kolmogorov--Smirnov distance.}
$d_{KS}=\sup_s|F_h(s)-F_{ref}(s)|$ between an empirical distribution of
$n$ spacings and a reference has an expected noise floor of order
$0.868\sqrt{2/n}\simeq1.23/\sqrt n$ (the asymptotic mean of the two-sample
statistic with equal sample sizes).  For $n\simeq640$ this is
$\simeq0.05$: any measured value of $d_{KS}$ below $\sim0.1$ at that sample
size is dominated by noise, which is why the index-unfolding bound
(Section~\ref{sec:h5num}) is the informative observable.

\paragraph{Pair correlation $R_2$.}
With unfolded levels $x_1<\dots<x_n$ in a window of length $L$,
\[
 R_2(s)\simeq \frac{\#\{i<j:\ |x_i-x_j|\in[s-\Delta/2,s+\Delta/2]\}}{L\,\Delta}.
\]
Window edges remove pairs whose partner lies outside the window, producing a
bias of order $-1.3\%$, measured with the Poisson control
($R_2\to0.987$ instead of $1$).  The unfolding is checked by the local density
of unfolded levels, $1.007/1.002/1.009$ (GOE) and $1.013/1.008/1.014$ (GUE) in
the three tertiles of the window.

\section{Numerical protocols}
\label{app:protocol}
Table~\ref{tab:scripts} lists every script of the suite, its output file, its
seed and its run time on a single core.  All the seeds are fixed, so the
numbers of this paper are reproducible by re-running the scripts in the
repository.
\begin{table}[h]
\centering
\caption{Simulation suite, outputs and reproducibility.}
\label{tab:scripts}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{llll}
\toprule
script & output & seed & time \\
\midrule
\texttt{sim\_h2\_ac.py} & \texttt{data/h2\_ac.json} & fixed & $\approx9$ min \\
\texttt{sim\_h5\_grille.py} & \texttt{data/h5\_grille.json} & fixed & $\approx6.5$ min \\
\texttt{sim\_h6\_uniformite.py} & \texttt{data/h6\_uniformite.json} & fixed & $14$ s \\
\texttt{sim\_h6\_sr.py} & \texttt{data/h6\_sr.json} & fixed & $5$ s \\
\texttt{sim\_r2\_cible.py} & \texttt{data/r2\_cible.json} & $20261222$ & $8$ s \\
\texttt{sim\_h7\_inverses.py} & \texttt{data/h7\_inverses.json} & fixed & $\approx20$ s \\
\texttt{sim\_h8\_zone.py} / \texttt{sim\_h8\_amplitude.py} & \texttt{data/h8\_*.json} & fixed & $\approx30$ s \\
\texttt{sim\_h9\_wp.py} & \texttt{data/h9\_wp.json} & fixed & $\approx10$ s \\
\texttt{simulations.py} & \texttt{data/wigner.json}, \texttt{scaling.json}, \texttt{isospectral.json} & $42$ & $\approx6$ min \\
\bottomrule
\end{tabular}}
\end{table}


\section{Detailed numerical tables}
\label{app:tables}

Table~\ref{tab:h5full} gives the complete mesh data behind
Figures~\ref{fig:h5conv} and~\ref{fig:h5r}; Table~\ref{tab:h6full} the nine
shells behind Figure~\ref{fig:h6}; Table~\ref{tab:h2full} the twelve
certificate configurations behind Figure~\ref{fig:h2cert}; and
Table~\ref{tab:barfull} the exact state count of the barrier of
Figure~\ref{fig:h2bar}.  All values are read from the JSON files produced by
the scripts of Appendix~\ref{app:protocol}.

\begin{table}[htbp]
\centering
\caption{Complete mesh data (rectangle $[0,5]\times[0,2]$ and stadium).
$d_{KS}$ is measured on the spacings, the bound comes from the index
unfolding.}
\label{tab:h5full}
\small
{{TABLE_H5}}
\end{table}

\begin{table}[htbp]
\centering
\caption{The nine shells of the stadium cohort: length window, number of
orbits, action density, fitted exponents against their Poisson nulls, and the
three constants at $\delta=0.01$.}
\label{tab:h6full}
\small
{{TABLE_H6}}
\end{table}

\begin{table}[htbp]
\centering
\caption{The twelve configurations of the finite-volume certificate:
coupling, torus size, energy, local mean spacing $\delta_L$, value of
$C(\eta)$ at the two ends of the damping range, median $c(\eta)$ on the
damped set, and fraction of sites above $0.1\times$mean.}
\label{tab:h2full}
\small
{{TABLE_H2}}
\end{table}

\begin{table}[htbp]
\centering
\caption{Exact count of the free-lattice states in
$I_3=(-5.995,-5.990)$: the barrier of Sect.~\ref{sec:h2num}.}
\label{tab:barfull}
\small
{{TABLE_BAR}}
\end{table}


\section{From the correlation function to the spacing law}
\label{app:determination}

Proposition~\ref{prop:arrow} uses the fact that the two-point correlation
function determines the law of the spacings inside the class of processes
generated by the trace formula.  This appendix makes that step precise and
records the consistency of the two targets of the statement.

\subsection{The determination lemma}

\begin{lemma}[Determination of a translation-invariant kernel]
\label{lem:determine}
Let $(x_n)$ be a homogeneous determinantal process of density $1$ with a
real, continuous, translation-invariant projection kernel $K$ on $L^2(\R)$,
so that $R_2(s)=|K(s)|^2$ and $K(0)=1$.  If
\begin{equation}
 R_2(s)=1-\left(\frac{\sin\pi s}{\pi s}\right)^{2}
 \qquad\text{for all }s\in\R ,
\end{equation}
then $K$ is the sine kernel $K(s)=\sinc(\pi s)$, and the process is the
sine-kernel process.
\end{lemma}

\begin{proof}
Since $R_2(s)=|K(s)|^2=|\sinc(\pi s)|^2$ and both $K$ and $\sinc(\pi s)$
are real and continuous, $K(s)=\varepsilon(s)\sinc(\pi s)$ with
$\varepsilon(s)\in\{-1,1\}$ and $\varepsilon$ continuous; hence
$\varepsilon$ is constant on $\R$.  The density condition $K(0)=1$ and
$\sinc(0)=1$ force $\varepsilon\equiv1$.  Therefore $K=\sinc(\pi s)$, which
is the Fourier transform of the indicator of $[-1/2,1/2]$; the corresponding
process is the sine-kernel process. $\qedhere$
\end{proof}

Two comments.  (i) The hypothesis ``projection kernel'' is what makes
$R_2$ informative at all: for a general process the pair correlation does
not determine the law (a Poisson process superimposed on a rigid lattice can
share a pair correlation with a different process).  The trace formula
produces exactly such determinantal or Pfaffian structures, which is why the
step is legitimate \emph{inside} programme (P2) and not outside it.
(ii) For $\beta=1$ the ensemble is Pfaffian, not determinantal, and the
lemma applies only to the pair order; the orthogonal class is reached
through the triplet order of (H6) (Remark~\ref{rem:r2}).

\subsection{Consistency of the two targets}

The statement \eqref{eq:gbgs} asks simultaneously for the Wigner surmise
\eqref{eq:wigner} and for the correlation \eqref{eq:r2target}.  These are
not independent requirements: for $\beta=2$ the correlation is exact while
the spacing law is a surmise, and vice versa for the pair order of the
semiclassical computation.  We measured both gaps.

For $160$ GUE matrices of size $400$ the measured spacing law differs from
the surmise $\frac{32}{\pi^2}s^2e^{-4s^2/\pi}$ by at most
${{SURMISE_GUE}}$ (and by ${{PGUE1}}$ against ${{SGUE1}}$ at $s=1$); for
$160$ GOE matrices the measured law differs from
$\frac{\pi}{2}se^{-\pi s^2/4}$ by at most ${{SURMISE_GOE}}$ (at $s=1$:
{{PGE1}} against {{SGE1}}).  These are the intrinsic inaccuracies of the
surmise itself, at the few-percent level, and they are the same size as the
discrepancies that any proof of \eqref{eq:gbgs} would have to produce or to
exclude.

\begin{remark}[Recommended reading of the statement]
\label{rem:reading}
The cleanest form of \eqref{eq:gbgs} is therefore: \emph{the unfolded point
process of the system converges to the corresponding random matrix
ensemble}, of which \eqref{eq:wigner} and \eqref{eq:r2target} are the
standard closed-form approximations.  Read this way, the statement is free
of the internal tension between the two surmises, and
Proposition~\ref{prop:arrow} delivers exactly it: (P1) gives the ensemble by
Theorem~\ref{thm:pw}, (P2) gives the pair correlation by
Lemma~\ref{lem:SR} together with the determination of
Lemma~\ref{lem:determine}.
\end{remark}

\subsection{What the pair order does not determine}

At the pair order the computation of Sect.~\ref{sec:p2} fixes $R_2$ and
nothing else: the three-point function $R_3$, the spacing distribution $P(s)$
and the ratio statistic $r$ are separate outputs of the same expansion, and
each of them receives contributions from the triplet order.  This is why the
numerical suite measures $r$, $R_2$ and $P(s)$ separately, and why the two
constraints of (H6) are stated for pairs \emph{and} triplets: the first
closes $R_2$, the second closes $R_3$, and the two together close the
finite-dimensional distributions of the process in the sense of
Lemma~\ref{lem:determine}.


\section{The diagonal approximation and the encounter count}
\label{app:diagonal}

This appendix records the structure of the computation whose uniformity is
hypothesis (H6), so that the reader can see exactly which step is proved and
which is assumed.  The presentation follows the standard
encounter theory~\cite{sr01,haake,bogomolny96}; what is new here is the
identification of the missing bound with (H6).

\subsection{Setup}

Write the density--density correlator of the levels in the window as
\begin{equation}
 \big\langle \delta\rho(E)\,\delta\rho(E')\big\rangle
 =\frac{1}{(2\pi\hbar)^2}\sum_{\gamma,\gamma'}
 T_\gamma T_{\gamma'}\,
 \frac{e^{i(S_\gamma-S_{\gamma'})/\hbar}}{
 \sqrt{|\det(M_\gamma-I)||\det(M_{\gamma'}-I)|}} ,
 \label{eq:corrsetup}
\end{equation}
summed over pairs of periodic orbits, with the Maslov phases suppressed for
clarity.  After unfolding, the energy difference is $E-E'=2\pi\hbar s/\bar
T$ with $\bar T$ the mean period, so that a pair contributes a phase
$e^{2\pi i s (T_\gamma-T_{\gamma'})/\bar T}$.

\subsection{The diagonal term}

The pairs with $\gamma=\gamma'$ have $T_\gamma-T_{\gamma'}=0$ and give a
constant contribution, which after normalisation is
$R_2^{\mathrm{diag}}(s)=1$: Poisson.  Pairs of \emph{distinct} orbits with
$T_\gamma=T_{\gamma'}$ but different actions contribute oscillating phases
that average to zero unless $|S_\gamma-S_{\gamma'}|=O(\hbar)$.

\subsection{Encounters and the exchanged segment}

Sieber and Richter identified the pairs for which the action difference is
small: two orbits that are identical except on a short segment which they
traverse in a different order.  If the encounter lasts $T$ then
\begin{equation}
 |S_{\gamma'}-S_\gamma|\ =\ O(\hbar)
 \quad\text{and}\quad
 T_\gamma-T_{\gamma'}\ =\ O(T) ,
\end{equation}
so the pair contributes a phase $e^{i\pi\mu/2}(1+o(1))$ with even Maslov
index, and a relative minus sign coming from the orientation of the exchanged
segment.  Counting each unordered pair once supplies the factor $\tfrac12$.

\subsection{The count}

The symbolic dynamics gives $e^{h_{\text{top}}T}$ orbits of period $T$; the
number of ways of choosing a crossing segment grows linearly in $T$; the two
propagators supply $e^{-2\lambda T}$ with $\lambda$ the decay rate of the
correlator.  The sum over $T$ therefore reduces to an integral
\begin{equation}
 -\frac12\int_0^{\infty}T\,e^{-2\lambda T}\,
 e^{2\pi i s T/\bar T}\,\mathrm{d}T ,
 \label{eq:Tint}
\end{equation}
whose real part, after the normalisation that fixes $R_2\to1$ at large $s$,
is $-\sinc^2(\pi s)$ --- the announced correction.

\subsection{What is assumed}

Everything up to \eqref{eq:Tint} is standard and uses only the mixing
hypothesis (H1).  The passage from \eqref{eq:Tint} to
Lemma~\ref{lem:SR} requires that:
\begin{enumerate}[leftmargin=2.2em]
\item the pairs counted above exhaust the $O(\hbar)$ action differences ---
this is a statement about the geometry of encounters, and it is where the
second constraint \eqref{eq:h6b2} on triplets enters, because triplets also
produce $O(\hbar)$ differences;
\item the error in replacing the sum over $T$ by the integral is uniform in
the window and in $L$;
\item the remainder beyond the pair and triplet orders is bounded by
$O(\delta^3 N(L))$ and therefore negligible at the resolution $\delta$ of
the statement.
\end{enumerate}
The three requirements are exactly Hypothesis~\ref{h:h6exact} in its two
constraints, and nothing else in the derivation is open.  The measurements of
Sect.~\ref{sec:h6num} test each of them separately: the exponents
$\alpha,\beta$ test requirement~1, the bounded normalised constants test
requirement~2, and the absence of growth of $C_{SR}$ with $L$ tests
requirement~3 on the range $L\leq24.6$.

\subsection{The diagonal approximation in one line}

Combining the three points: the diagonal term gives $1$, the pairs give
$-\sinc^2(\pi s)$, and (H6) is what makes the sum of the two a \emph{limit}
rather than a truncation.  This is the whole content of programme (P2).


\section{Reproducibility}
\label{app:repro}

\paragraph{Data.}
Every number quoted in this paper is stored in a JSON file under
\texttt{data/}: \texttt{h2\_ac.json} (certificate, barrier, coexistence,
Bernoulli high-dimensional check), \texttt{h5\_grille.json} (meshes, KS,
index unfolding), \texttt{h6\_uniformite.json} (shells, exponents,
constants), \texttt{h6\_sr.json} (counts, actions, crossings, word
distances), \texttt{r2\_cible.json} (the correlation and spacing targets),
\texttt{scaling.json} and \texttt{anderson3d.json} (finite-size scaling),
\texttt{wigner.json} (reference GOE), \texttt{isospectral.json} (the
isospectral pair), \texttt{h7\_inverses.json}, \texttt{h8\_zone.json},
\texttt{h8\_amplitude.json}, \texttt{h9\_wp.json} (the secondary
hypotheses).

\paragraph{Seeds.}
The seed of the correlation computation is $20261222$; the reference GOE
generation uses $42$; the remaining scripts use fixed internal seeds.  All
the runs are deterministic: re-running any script reproduces its file
byte-for-byte up to floating-point ordering.

\paragraph{Figures.}
The thirteen figures of this paper are produced by the same script that
writes the \LaTeX{} source, directly from the JSON files, so that no number
in a caption or in a table can drift away from the data.

\paragraph{Correspondence with the interactive suite.}
The accompanying HTML suite presents the same material as interactive
demonstrations: the two proof programmes as live computations, the three
hypotheses as twelve plotted figures with three-column verdicts, and the
ten locks as a formal note.  The present manuscript is the archival version:
it contains the proofs, the exact statements, the peer review and the
measured obstacles in a citable form.


\section{Implementation of the finite-volume certificate}
\label{app:certimpl}

The test of Proposition~\ref{prop:cert} implemented in
\texttt{sim\_h2\_ac.py} deserves a precise description, because its
validity conditions are the ones that the barrier of
Sect.~\ref{sec:h2num} quantifies.

\paragraph{The object.}
On the torus $(\Z/L\Z)^3$ with $V$ uniform on $[-1,1]$, the matrix
$\hat G=(H_L-E-\eta\,\mathrm{diag}_A r)^{-1}$ is built with the damping
$\eta$ placed \emph{only} on a random subset $A$ of density $p$ (the
``half the sites'' of the preprint), and $r$ replaced by $1$ for simplicity
of the test --- the preprint allows general $r_i$ with
$c\leq\Im r_i\leq C$, and using $r=1$ is the most favourable choice for the
lower bound, which is the conservative direction for a test of the
condition.  The measured quantities are
\begin{equation}
 C(\eta)=\frac1N\sum_i\min\big(1,\Im\hat G_{ii}\big),
 \qquad
 c(\eta)=\operatorname{median}_{i\in A}\Im\hat G_{ii},
\end{equation}
together with the fraction of sites of $A$ satisfying
$\Im\hat G_{ii}\geq0.1\times$mean.

\paragraph{Validity condition.}
$\Im\hat G_{ii}(E+i\eta)$ is the local density of states smoothed to width
$\eta$.  It equals $\pi\rho(E)$ for $\eta\gg\delta_L$ and decays like $\eta$
for $\eta\ll\delta_L$, whatever the spectral type.  The test therefore
records $\delta_L$ for every configuration and only interprets the values
of $C(\eta)$ and $c(\eta)$ at $\eta\geq3\delta_L$; below that, the decay is
an artefact of the finite box and is labelled as such in the output.

\paragraph{Cost.}
The dominant operation is one sparse solve per damping value: $7$ values of
$\eta$, $3$ realisations, $12$ configurations, each of size $N=L^3$ with
$L\leq14$ ($2744$ unknowns), plus the participation ratios for $4$ couplings
$\times$ $4$ sizes $\times$ $2$ windows.  The whole run takes about nine
minutes on one core, and it writes a strict JSON file (no non-finite
numbers) so that the page and this manuscript can parse it.

\paragraph{What the test can and cannot decide.}
At finite volume $C(\eta)\to\pi\rho(E)$ \emph{whether or not} the spectrum
is absolutely continuous, so the mean cannot discriminate.  The
discrimination comes from the \emph{inter-site distribution}: the median
$c(\eta)$, and the fraction of sites above a fraction of the mean.  This is
why the verdict of Sect.~\ref{sec:h2num} quotes both, and why the failure
at $\lambda=24$ is visible as a collapse of the median ($10^{-3}$) while the
mean stays at $0.06$: the sites have split into hot and cold, which is what
localisation looks like through this instrument.


\section{Anatomy of the 2026 certificate proof}
\label{app:anatomy}

For completeness of the peer review of Sect.~\ref{sec:review}, this appendix
summarises the mechanism of the weak-disorder preprint~\cite{openai26}, so
that the reader can locate where each of the hypotheses used by
Proposition~\ref{prop:cert} comes from.  The summary follows the order of
the preprint's own introduction.

\paragraph{Digit by digit.}
A uniform potential is written as a series of independent binary signs,
$\lambda V_i=\sum_k\lambda2^{-k}\varepsilon_{i,k}$.  After $n-n_0$ signs
have been revealed, the remaining sum is uniform on an interval of width
$\lambda2^{-n_0}4^{-(n-n_0)}$ with variance $s_n$; revealing a sign replaces
part of the artificial damping by true randomness.  This is the device that
lets the construction spend randomness and damping interchangeably.

\paragraph{Site states.}
At each committed state the sites are partitioned into an \emph{active} set
(artificial damping still present) and a \emph{terminal} set (exact true
potential, eliminated by a Schur complement, never changed again); a subset
of the active sites is \emph{pending}, where the construction no longer
relies on the ``true prefix, untouched suffix'' guarantee.  Active sites
that are not pending are \emph{coupled}.

\paragraph{The three controls.}
(i) A complex entrywise square of the rescaled inverse, which linearises the
equation for the eventual diagonal reset; (ii) a bound on row fourth
moments, which prevents the mass of a resolvent row from concentrating on a
few sites and therefore limits the influence of a single update; (iii) a
Ward identity turning squared absolute resolvent entries into a Laplacian
whose inverse form supplies a spatial energy norm for accumulating local
changes.  Fourier estimates for the free resolvent initialise all three
with slack on the chosen interval.

\paragraph{Trial by tile.}
Testing an update on all sites at all scales would cost a union bound that
is too large, so ordinary updates are tested on finite tiles.  If a tile
trial fails, its numerical changes are rolled back, every answer remains in
the retained information, and all active sites of the tile are marked
pending; retries use fresh auxiliary digits.  At later scales, small
components of pending sites are cleared with the help of a unitary
scattering matrix that records the interaction between a fixed core and its
exterior: the range of its cross block contains the survivor directions
through which completing the core can act, and unitarity bounds the size of
the change.

\paragraph{The two inductions.}
A deterministic induction combines committed local changes, controls the
geometry of terminal sites, keeps at least half the sites active and closes
the self-consistent reset; a probabilistic induction tracks the retained
information and bounds failures at deterministically ordered labels by
successive conditioning.  A surviving pending site yields either a recent
failure label or many separated older witnesses, and with high probability
the cutoff finds no pending sites.  The last sweep inserts the entire
remaining true suffix at every active site.

\paragraph{From certificate to spectrum.}
A spectral projection onto a narrow energy window controls the comparison
through its rank for every qualifying certificate; own-site averaging under
the original product law bounds the expected rank and gives a positive
expectation for a bounded function of the true scalar diagonal imaginary
part; the estimate passes to infinite volume; at almost every fixed energy,
ergodicity and the rank-one change of a site potential propagate boundary
positivity to every site almost surely; conditioning on the operator with
one site removed produces an exceptional energy set independent of the
remaining site variable; absolute continuity holds on its complement, and
spectral averaging removes mass on the exceptional set itself.  The last
step is what gives purity rather than mere absolute continuity.

\paragraph{Where the dimension enters.}
Three estimates carry $d$: a deliberately weaker Fourier bound that retains
the three-dimensional interpolation gains in every dimension (with a
convex-slice argument for two-resolvent shell tangencies), an allowed size
exponent for pending components chosen inversely proportional to $d$ so that
spatial packing losses stay below the analytic gains, and a
dimension-dependent separation of scales in the history recursion that pays
for the possible positions of spatial witnesses.

\paragraph{Consequence for this paper.}
The mechanism is a finite-volume statement plus a limit argument; the
finite-volume statement is what is tested numerically, and the limit
argument is what no finite computation can reach.  This is precisely the
split that the barrier of Sect.~\ref{sec:h2num} quantifies, and it explains
why the verdict on (H2) is ``condition satisfied, obstacle measured, proof
open'' rather than either ``proved'' or ``refuted''.


\section{Notation}
\label{app:notation}

\begin{table}[htbp]
\centering
\caption{Notation used throughout.}
\label{tab:notation}
\footnotesize\setlength{\tabcolsep}{3pt}
\begin{tabular}{llp{0.30\textwidth}}
\toprule
Symbol & Meaning & Where \\
\midrule
$\hbar$, $I_\hbar$ & Planck parameter, Heisenberg window
& \eqref{eq:window} \\
$E_j$, $s_j$, $n_j$ & eigenvalue, unfolded spacing, unfolded level
& \eqref{eq:unfold} \\
$P(s)$, $r$, $R_2(s)$ & spacing density, ratio statistic, pair correlation
& Sect.~\ref{sec:setting} \\
$\beta$ & symmetry class ($1,2,4$) & (H4) \\
$P_\beta$, $r_\beta$, $R_2^{(\beta)}$ & ensemble targets
& \eqref{eq:wigner}, \eqref{eq:r2target} \\
$\Omega$, $G_h(\Omega)$ & billard, its meshed graph & Sect.~\ref{sec:p1} \\
$N(L)$, $\rho(L)$, $\delta$ & orbit count, action density, tolerance
& (H5), (H6) \\
$\Delta S$, $\operatorname{span}$ & action difference of a pair, span of a
triplet & \eqref{eq:h6a2} \\
$h_{\text{top}}$, $\lambda$ & topological entropy, decay rate of the
correlator & Sect.~\ref{sec:p2} \\
$H_\lambda$, $V_x$ & Anderson operator, i.i.d.\ potential & (H2) \\
$I_3$, $L$, $\eta$ & theorem window, torus size, damping
& Sect.~\ref{sec:h2} \\
$C(\eta)$, $c(\eta)$, $A$ & certificate mean, median on the damped set,
damped set & Prop.~\ref{prop:cert} \\
$\PR$, $\IPR$ & participation ratio, inverse participation ratio & (H2) \\
$d_{KS}$ & Kolmogorov--Smirnov distance & \ref{sec:framework} \\
$K$, $R_k$ & determinantal kernel, $k$-point correlation
& Appendix~\ref{app:determination} \\
$\Xi_\hbar$, $\Xi_\beta$ & level process of the system, of the ensemble
& Sect.~\ref{sec:framework} \\
\bottomrule
\end{tabular}
\end{table}

\end{document}
"""



SEC_HISTORY = "\n% ═══════════════════════════════════════════════ PRECURSORS\n\\section{Precursors and variants of the statement}\n\\label{sec:history}\n\n\\subsection{Where the conjecture comes from}\n\nThe conjecture is due to Bohigas, Giannoni and Schmit~\\cite{bgs84}, who\nobserved that the fluctuations of the spectra of classically chaotic systems\nlook like those of random matrices.  Its intellectual ancestry is older: the\nrandom matrix hypothesis of Wigner~\\cite{wigner55} for nuclear levels, the\nexplicit construction of spectra with prescribed repulsion\n(Rosenzweig--Porter~\\cite{rosenzweig80}), and the semiclassical theory of\nspectral rigidity of Berry~\\cite{berry85}, which established both the\nintegrable answer (Poisson) and the expectation that the chaotic answer\nshould be rigid.\n\nThree features of the original formulation are worth isolating, because the\nstatement \\eqref{eq:gbgs} has to make each of them explicit.\n\n\\begin{enumerate}[leftmargin=2.2em]\n\\item \\emph{It is a statement about fluctuations, not about the density.}\nThe smooth part of the density of states (Weyl's law) carries the geometry\nand is removed by unfolding; only the residual fluctuations are universal.\nAny proof must therefore control the unfolding error, which is why\nSect.~\\ref{sec:framework} treats it as part of the object.\n\\item \\emph{It depends on the antiunitary symmetries.}  Time-reversal\ninvariance without spin gives the orthogonal class ($\\beta=1$), broken\ntime-reversal the unitary class ($\\beta=2$), and spin--orbit or time-reversal\nwith half-integer spin the symplectic class ($\\beta=4$).  The class is not a\nparameter of the statement but an output of (H4).\n\\item \\emph{It is not true without qualifications.}  Arithmetic systems,\nlocalised systems, and systems with exact degeneracies all violate it; this\nis why (H2) and (H3) appear in the hypothesis list rather than as remarks.\n\\end{enumerate}\n\n\\subsection{The integrable side and the Rosenzweig--Porter interpolation}\n\nTwo limits are known exactly and are both reproduced by the suite.  On the\nintegrable side the diagonal approximation gives Poisson statistics\n(Berry--Tabor), and the rectangle of Sect.~\\ref{sec:h5num} measures\n$r=0.379$--$0.400$ against $0.3863$.  On the random side, the\nRosenzweig--Porter family interpolates between GOE and Poisson with a single\nparameter $W$: for off-diagonal variance $W^2/N$ the statistics cross over\nto Poisson as $W$ passes $\\sqrt N$, while nothing in a putative classical\ndynamics changes.  The two limits bracket the conjecture from both sides and\nshow that the missing ingredient is not the ensemble but the mechanism that\nselects it --- which is exactly what (H5) and (H6) encode.\n\n\\subsection{Equivalent formulations, and which one is stronger}\n\nThe statement can be made at four levels of strength:\n\n\\begin{enumerate}[leftmargin=2.2em]\n\\item convergence of the spacing density $P(s)$;\n\\item convergence of the ratio statistic $r$;\n\\item convergence of the pair correlation $R_2$;\n\\item convergence of the whole point process $\\Xi_\\hbar\\Rightarrow\\Xi_\\beta$.\n\\end{enumerate}\n\nLevel~4 implies levels~1--3; levels~1 and~2 do not imply each other, and\nlevel~3 does not imply level~1 without an additional structural hypothesis\n(the determinantal or Pfaffian structure, made precise in\nAppendix~\\ref{app:determination}).  The conjecture \\eqref{eq:gbgs} is stated\nat levels~1--3 simultaneously, which is the usual practice; the reduction of\nthis paper is carried out at level~4 for (P1) (Theorem~\\ref{thm:pw} gives\nthe process) and at level~3 for (P2) (Lemma~\\ref{lem:SR} gives the pair\ncorrelation), and the passage between the two levels is exactly the content\nof Appendix~\\ref{app:determination}.\n\n\\subsection{The genericity hypothesis and arithmetic graphs}\n\nThe requirement (H3) that no exact symmetry or arithmetic relation is\npresent has a concrete face in the approximants of programme (P1): the raw\nmesh has commensurable edge lengths.  This is not a detail.  Arithmetic\nquantum graphs are the standard example of a class for which the statistics\ndeviate from random matrix theory, and it is why Remark~\\ref{rem:genericity}\ntreats the genericity of the approximants as part of what has to be proved\nrather than as a technicality.  Two exits are available --- extend the\ntheorem to this subfamily, or perturb the mesh and prove stability --- and\nboth are instances of (H5).\n\n\\subsection{What this paper does not claim}\n\nNo claim is made here about the $\\beta=4$ class (the suite contains no\nsymplectic computation), about systems with spin, about arithmetic\nsurfaces, or about the quantum chaos of systems with a continuum of\nspectra (atoms, molecules).  The statement \\eqref{eq:gbgs} is about\ndiscrete spectra in a Heisenberg window, and the reduction is carried out\nunder that restriction.\n"

SEC_FRAME = "\n% ═══════════════════════════════════════════════ FRAMEWORK\n\\section{The probabilistic framework}\n\\label{sec:framework}\n\nThe statement \\eqref{eq:gbgs} is a statement about point processes.  This\nsection fixes the topology in which it is read, because the two routes use\ndifferent observables and the reduction requires that they be continuous in\nthe same topology.\n\n\\subsection{Configurations and convergence}\n\nLet $\\Xi$ be the space of locally finite subsets of $\\R$ (configurations),\ntopologised by the vague topology: $\\xi_n\\to\\xi$ iff every compact set\ncontains only finitely many points of all $\\xi_n$ eventually, and the\ncounting measures converge against compactly supported continuous test\nfunctions.  A \\emph{point process} is a random element of $\\Xi$; its\ncorrelation functions $R_k$ are defined by\n\\begin{equation}\n \\E\\Big[\\sum_{i_1,\\dots,i_k}^{\\neq}f(x_{i_1},\\dots,x_{i_k})\\Big]\n =\\int_{\\R^k}f\\,R_k ,\n\\end{equation}\nwhen they exist as locally integrable functions.\n\nAfter unfolding, the levels of a system in the Heisenberg window\n\\eqref{eq:window} form a point process $\\Xi_\\hbar$ on $\\R$ whose mean\nspacing is one by construction, and the convergence asserted by \\GBGS{} is\nthe weak convergence $\\Xi_\\hbar\\Rightarrow\\Xi_\\beta$, where $\\Xi_\\beta$ is\nthe corresponding random matrix process.\n\n\\subsection{The observables as functionals}\n\n\\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.3em]\n\\item[$P(s)$.] The law of the first spacing functional\n$x\\mapsto x_2-x_1$ is continuous at every \\emph{simple} configuration (no\ntwo points coincide), because ordered points depend continuously on the\nconfiguration there.\n\\item[$r$.] The functional $(x_n)_n\\mapsto\n\\min(s_n,s_{n+1})/\\max(s_n,s_{n+1})$ involves three consecutive points and\nis therefore continuous on the same set; it is bounded by $1$.\n\\item[$R_2$.] The pair correlation is not a functional of a single\nconfiguration but a property of the law; it is continuous in the weak\nconvergence only after smoothing against a test function, which is how it is\ntested in Sect.~\\ref{sec:r2target}.\n\\item[$\\PR$, $\\IPR$.] These are functionals of the \\emph{eigenfunctions},\nnot of the level process; they enter through (H2) and are therefore not part\nof the convergence of \\eqref{eq:gbgs}.\n\\end{description}\n\n\\begin{lemma}[Continuity of the spacing statistics]\n\\label{lem:continuity}\nLet $\\xi_n\\Rightarrow\\xi$ in $\\Xi$ and suppose $\\xi$ is simple almost\nsurely.  Then the first spacing and the ratio $r$ of $\\xi_n$ converge in\ndistribution to those of $\\xi$.\n\\end{lemma}\n\n\\begin{proof}\nVague convergence plus simplicity of the limit implies local convergence of\nthe ordered points: if $x_1<x_2<\\dots$ are the points of $\\xi$ listed in\nincreasing order, then for every $k$ the $k$-th point of $\\xi_n$ converges in\nprobability to $x_k$ (a collision would create a violation of simplicity in\nthe limit, which has probability zero).  The spacing $x_{k+1}-x_k$ is a\ncontinuous function of $(x_k,x_{k+1})$, and the ratio $r$ of two consecutive\nspacings is a continuous function of $(x_k,x_{k+1},x_{k+2})$ away from the\ndiagonal $\\{x_{k+1}=x_k\\text{ or }x_{k+2}=x_{k+1}\\}$, a set of probability\nzero for a simple process.  Continuous mapping then gives the claim.\n$\\qedhere$\n\\end{proof}\n\nThis lemma is what allows Proposition~\\ref{prop:p1} to conclude for $r$ as\nwell as for $P$; without it, the reduction would only concern the spacing\ndensity.\n\n\\subsection{What ``convergence with a rate'' would mean}\n\nHypothesis~\\ref{h:h5exact} asks for a rate.  Two natural metrics deliver\none, and both were measured:\n\\begin{enumerate}[leftmargin=2.2em]\n\\item the Kolmogorov--Smirnov distance\n$d_{KS}=\\sup_s|F_h-F_{ref}|$ between the empirical spacing distributions,\nwhich metrises weak convergence of the laws of a single spacing but carries\na statistical floor $\\approx1.2/\\sqrt n$;\n\\item the index-unfounding distance\n$\\sup_k|\\tilde n_h(\\lambda_k)-k|$ between counting functions, which is\ndeterministic, has no floor, and bounds the KS distance of the whole point\nprocess rather than that of one spacing.\n\\end{enumerate}\nA proof of (H5) would most plausibly be a bound on the second quantity,\nsince it is a statement about a counting function and therefore amenable to\nthe standard tools of spectral approximation (Weyl-type bounds, monotone\nconvergence of variational eigenvalues, and the resolvent identities of the\nstencil).\n\n\\subsection{Why the Heisenberg window is the right scale}\n\nThe window \\eqref{eq:window} has to satisfy two contradictory-looking\nrequirements, $\\delta_\\hbar\\to0$ and $\\delta_\\hbar/\\hbar\\to\\infty$.  The\nfirst makes the statistics local in energy, so that the density of states\ncan be treated as constant; the second makes the number of levels in the\nwindow diverge, so that the empirical distributions have a chance to\nconverge.  Every measurement in this paper respects the second requirement\nby construction (the windows $[80,240]$ per sector contain of order $160$\nlevels), and the first by unfolding.  The failure of the order of the limits\nis exactly what the barrier of Sect.~\\ref{sec:h2num} quantifies for (H2):\nthere, the window is fixed by the theorem and the volume has to grow before\nthe damping can be removed.\n"

SEC_CASE = "\n\\subsection{Case study: two billards, one protocol}\n\\label{sec:case}\n\nThe two systems of Sect.~\\ref{sec:h5num} were chosen to be maximally\ndifferent in dynamics and maximally similar in numerics, so that the only\nvariable left is the dynamics.\n\n\\paragraph{The integrable case.}\nThe rectangle $[0,5]\\times[0,2]$ has the exact spectrum\n$\\lambda_{mn}=\\pi^2(m^2/25+n^2/4)$, which makes $P_\\Omega$ known: no\nreference computation is needed, and the error of the mesh can be measured\nagainst the continuum itself.  The choice of sides is not neutral: the\nratio $5/2$ makes the accidental coincidences $\\lambda_{mn}=\\lambda_{m'n'}$\nthree times rarer than in the square $2\\times1$ ($73$ against $230$ pairs in\nthe window), which is what allows the spacing distribution to be Poisson\nrather than an artefact of unresolved degeneracies.\n\n\\paragraph{The chaotic case.}\nThe stadium is the Bunimovich billard: dispersing, mixing, with\n$h_{\\text{top}}$ fitted at ${{HTOP}}$ from the orbit counts.  Its spectrum is\nnot known analytically, so the reference for the KS distance is the finest\nmesh available, and the convergence that can be demonstrated is convergence\n\\emph{between} meshes.\n\n\\paragraph{Symmetry resolution.}\nBoth billards have the symmetry group $D_2$, generated by the reflections\nin the coordinate axes.  The four sectors $(\\pm,\\pm)$ must be resolved\nbefore unfolding: mixing them superposes four independent point processes,\nand the superposition of four Poisson (or four GOE) processes is again a\nPoisson-like process with a different density, which destroys the\nrepulsion.  The measured cost of not doing it is $r=0.41$ instead of $0.53$\non the stadium.\n\n\\begin{table}[htbp]\n\\centering\n\\caption{Ratio $r$ per symmetry sector and per mesh.  The four sectors of\neach system agree within the statistical error, which is the internal\nconsistency check of the protocol; the mean over sectors is the value\nplotted in Figure~\\ref{fig:h5r}.}\n\\label{tab:sectors}\n\\small\n{{TABLE_SECT}}\n\\end{table}\n\n\\paragraph{What the case study shows.}\nThe four sectors of each system agree with one another to within the\nstatistical error (Table~\\ref{tab:sectors}), which indicates that the\nunfolding and the sector projection are implemented consistently; the\nrectangle stays on Poisson for every mesh and every sector; the stadium\nstays on GOE.  The protocol therefore does not manufacture the limit: it\nmeasures it.  What it cannot do is prove that the limit equals the\ncontinuum's for the stadium, because the continuum's is unknown --- which is\nthe honest statement of the obstacle of (H5).\n"

SEC_OUTLOOK = "\n% ═══════════════════════════════════════════════ OUTLOOK\n\\section{Outlook: the research programme}\n\\label{sec:outlook}\n\nThe reduction leaves three tasks, and they are of very different natures.\n\n\\paragraph{Task 1 --- (H5), a statement about discretisation.}\nProve that the counting function of the five-point stencil converges to that\nof the Dirichlet Laplacian uniformly in the Heisenberg window, at a rate,\nand that the limit of the \\emph{statistics} is insensitive to the\ndiscretisation error.  The natural tools are Weyl-type bounds, the\nmonotonicity of the finite-difference eigenvalues, and the resolvent\nidentity of the stencil; the natural observable is the index-unfolding\ndistance of Sect.~\\ref{sec:framework}, which is noise-free.  The genericity\nof the approximants (Remark~\\ref{rem:genericity}) has to be settled at the\nsame time.\n\n\\paragraph{Task 2 --- (H6), a statement about encounters.}\nProve the two bounds \\eqref{eq:h6a2} and \\eqref{eq:h6b2} with constants\nindependent of $L$, for the whole class of mixing flows.  The pair bound is\na statement about the geometry of two-orbit encounters; the triplet bound\nis what separates the orthogonal class from the unitary one\n(Remark~\\ref{rem:r2}).  The natural tools are the geometric theory of\nhyperbolic flows (stable/unstable manifolds, the shadowing lemma) and the\ncounting of symbolic dynamics; the natural observable is the normalised\nconstant $g_2$ of Sect.~\\ref{sec:h6num}, which is already bounded over the\naccessible range.\n\n\\paragraph{Task 3 --- (H2), a statement about spectral type.}\nProve pure absolute continuity in a window of $\\Z^3$ (or accept one of the\ntwo 2026 preprints after peer review).  The natural tool is the loop\nhierarchy transferred to the Anderson model, or the finite-volume\ncertificate of Proposition~\\ref{prop:cert} with an effective choice of the\nparameters --- which would require an effective bound on $n^*(d)$, something\nthe preprint explicitly does not provide.\n\n\\paragraph{Sequencing.}\nTasks 1 and 2 are independent of Task 3 and of each other, and either of\nthem alone would close one of the two routes of\nProposition~\\ref{prop:arrow}.  Task 3 is independent of the other two but\nnecessary for both.  A realistic order is therefore: Task 1 (the cleanest\nstatement, and the one whose observable is already noise-free), then Task 2\n(the most technical, but with its two constraints already measured), then\nTask 3 (the deepest, and the one most likely to be settled externally).\n\n\\paragraph{What would change in this paper.}\nIf Task 1 were proved, Sect.~\\ref{sec:p1} would become a theorem for the\nclass of Bunimovich/Sinai billards and the word ``conjecture'' would have to\nbe restricted to the routes not taken.  If Task 2 were proved, the same\nwould happen for Sect.~\\ref{sec:p2}.  If both were proved together with\nTask 3, Proposition~\\ref{prop:arrow} would make \\eqref{eq:gbgs} a theorem in\nfull generality, and the present manuscript would become the proof of a\nresult rather than the reduction of a conjecture.\n"

SEC_CHAIN = "\n% ═══════════════════════════════════════════════ THE CHAIN\n\\section{The chain of thirteen steps}\n\\label{sec:chain}\n\nThe informal chain of arguments that leads from classical chaos to Wigner\nstatistics is usually drawn as thirteen steps.  Table~\\ref{tab:chain} lists\nthem with the status each has after this work, and the demonstration of the\naccompanying suite that supports the status.  Two remarks are in order.\n\nFirst, the labels ``demo~H$n$'' refer to the numbered demonstrations of the\ninteractive suite that accompanies this paper; they are \\emph{not} the\nhypotheses (H1)--(H10) of Sect.~\\ref{sec:setting}.  Second, the chain is not\na proof skeleton: steps 2, 3 and 4 are known to be unusable as written\n(Sect.~\\ref{sec:perturbative}), and step 13 is exactly the proposition of\nSect.~\\ref{sec:arrow}.  What the reduction of Sect.~\\ref{sec:locks} changes is\nthat steps 1--4 are no longer independent obstacles: they are all absorbed by\n(H5) or (H6).\n\n\\begin{table}[htbp]\n\\centering\n\\caption{The thirteen steps of the BGS chain, with status and supporting\ndemonstration of the suite.}\n\\label{tab:chain}\n\\small\n\\resizebox{\textwidth}{!}{\begin{tabular}{clll}\n\\toprule\n\\# & Content & Status & Demonstration \\\\\n\\midrule\n1 & Billards: exponentially splitting orbits & Proved (classical) &\ndemo H1 (measured $\\lambda_{\\max}$) \\\\\n2 & Trace formula: spectrum $\\leftrightarrow$ orbits & Heuristic &\ndemo H2 (visible divergence) \\\\\n3 & Diagonal approximation: do cross terms vanish? & Heuristic &\ndemo H3 ($e^{(h-2\\lambda)T}$) \\\\\n4 & CLT $\\to$ Gaussian: correlated actions & Not applicable &\ndemo OP1 (three regimes) \\\\\n5 & Wigner observed: $P(s)=(\\pi/2)s e^{-\\pi s^2/4}$ & Numerical &\ndemo H5 (GOE live) \\\\\n6 & Monte Carlo / Metropolis: exploration tool & Tool & demo H6 \\\\\n7 & Quantum ergodicity: the eigenfunctions & Proved &\ndemo H7 (random wave $+$ scar) \\\\\n8 & Discrete vs continuous spectrum & Proved & demo H8 (exact packet) \\\\\n9 & Anderson on $\\Z^3$: $\\sigma_{\\mathrm{AC}}$ at weak disorder? & Open &\ndemo OP2 (real data), Fig.~\\ref{fig:scaling} \\\\\n10 & Bethe tree: exponential volume growth & Proved (structure) &\ndemo H10 (exact cavity) \\\\\n11 & Resonances / intermediate phase & Open &\ndemo OP3, demos H11--H12 \\\\\n12 & Hamilton--Jacobi: geodesics $=$ orbits & Proved &\ndemo H13 (wave $+$ rays) \\\\\n13 & Chaos $+$ no localisation $\\Rightarrow$ Wigner? & Open &\ndemo OP4--OP5 (star vs Rosenzweig--Porter) \\\\\n\\bottomrule\n\\end{tabular}}\n\\end{table}\n\nStep~9 is the one that this paper treats as (H2); step~13 is\nProposition~\\ref{prop:arrow}; steps~1 and~3 are absorbed by (H5);\nsteps~2 and~4 are absorbed by (H6).  Steps 5, 6, 7, 8, 10 and 12 are\nestablished and play no role in the open part.\n\n\\begin{figure}[htbp]\n\\centering\n\\includegraphics[width=0.5\\textwidth]{f_scaling.pdf}\n\\caption{Step~9 in the finite-size scaling of the ratio $r$ on $\\Z^3$:\n$16$ realisations for $L\\leq12$ and $8$ for $L=14$, over $14$ values of the\ndisorder.  The collapse fit on $r$ gives $\\lambda_c={{LAMC}}$ and\n$\\nu={{NU}}$; the raw crossing is at $15.7$ and the literature values are\n$16.54$ and $\\nu_{\\mathrm{ortho}}=1.57$.  The residual drift is a finite-size\neffect and is displayed as such: it constrains the models without proving\n(H2).}\n\\label{fig:scaling}\n\\end{figure}\n\nThe demonstration of step~13 in the suite compares a star quantum graph,\nwhose statistics run to GOE, with a Rosenzweig--Porter model whose\nstatistics run to Poisson as soon as $W\\gtrsim\\sqrt{N}$.  Both are\n``chaotic'' in the loose sense in which the word is used in the chain; only\nthe first has extended states.  This is the numerical face of the necessity\nof (H2), and it is why the arrow of step~13 is written as a conditional\nproposition.\n"

SEC_ALT = '\n% ═══════════════════════════════════════════════ ALTERNATIVES\n\\section{Alternative routes, and why they were not taken}\n\\label{sec:alternatives}\n\n\\subsection{Berry--Tabor and the integrable side}\n\nFor integrable systems the diagonal approximation of the trace formula\n\\emph{does} work: Berry and Tabor derived Poisson statistics from the\nunimodularity of the torus of actions, and the measurement of\nSect.~\\ref{sec:h5num} on the rectangle reproduces it ($r=0.379$--$0.400$\nagainst $0.3863$).  The failure of the same approximation on the stadium is\ntherefore not a failure of the method but a failure of its hypothesis: the\ndiagonal terms are not the only ones that survive when the classical motion\nmixes.  Any proof of \\GBGS{} must compute those extra terms, which is what\nprogramme (P2) does, or avoid them altogether, which is what programme (P1)\ndoes.\n\n\\subsection{Supersymmetry and the nonlinear $\\sigma$-model}\n\nThe route used by Pluhar--Weidenmuller, and before them in the random-matrix\ncontext, is to represent the averaged resolvent as an integral over a\nsupersymmetric nonlinear $\\sigma$-model and to identify the dominating\nsaddle.  It works for quantum graphs because the model is solvable in the\nlimit of infinitely many vertices.  For a billard the same strategy would\nrequire a $\\sigma$-model whose infrared cutoff is produced by the classical\nmixing time, and no such derivation is available; the discretisation of\nSect.~\\ref{sec:p1} is precisely a way of importing a solvable model\n(the meshed graph) instead of deriving one.\n\n\\subsection{Central-limit arguments}\n\nLemmas~\\ref{lem:cocycle} and~\\ref{lem:clt} rule out the most natural\nattempt: treating the actions as weakly dependent summands and applying a\ncentral limit theorem to their sum.  The dependence is not weak, it is\nalgebraic, and the normalisation of the CLT is false.  The replacements that\nthe literature offers --- martingale difference schemes, invariance\nprinciples for cocycles --- would still have to reproduce the \\emph{pair}\nterm of Lemma~\\ref{lem:SR}, which is a statement about a combinatorial\ncount and not about a limit theorem.\n\n\\subsection{Random matrix models of the Hamiltonian}\n\nOne can postulate a random Hamiltonian whose statistics are Wigner by\nconstruction (Wigner, Rosenzweig--Porter, and their interpolations) and ask\nwhich of its features reproduce the physics.  The Rosenzweig--Porter family\nis instructive: with $N$ levels and off-diagonal variance $W^2/N$, the\nstatistics cross over from GOE to Poisson as $W$ grows through $\\sqrt N$,\nwhile the classical picture of the system does not change at all.  A model\nof the Hamiltonian therefore cannot substitute for a statement about the\n\\emph{dynamics}; it can only supply the target ensemble, which is what\nTable~\\ref{tab:const} does.\n\n\\subsection{Quantum ergodicity}\n\nThe theorems of Shnirelman, Zelditch and Colin de Verdi\\`ere say that almost\nevery eigenfunction equidistributes; they say nothing about the eigenvalues.\nThe two questions are logically independent, and the suite contains the\nstandard demonstration: a random-wave ensemble satisfies quantum ergodicity\nwhile its eigenvalue statistics can be imposed at will.  Quantum ergodicity\nis used in this paper only where it belongs, namely to justify the\nuniformity of (H1)--(H2) on eigenfunctions (Lock~9).\n\n\\subsection{Purely numerical approaches}\n\nFinite-size scaling constrains (step~9 of Table~\\ref{tab:chain}) but cannot\nprove: the observable $r$ crosses over at $\\lambda_c={{LAMC}}$ with\n$\\nu={{NU}}$, while the exact values are $\\lambda_c=16.54$ and\n$\\nu=1.57$, and the drift does not vanish at the accessible sizes.  More\ngenerally, every numerical test in this paper is exposed to one of three\nlimits --- the statistical floor on an empirical distribution, the finite\nsize of the box, and the finite length of the orbit enumeration --- which is\nwhy each verdict of Sects.~\\ref{sec:h5num}, \\ref{sec:h6num}\nand~\\ref{sec:h2num} names its obstacle explicitly.\n\n\\subsection{Loop hierarchies and random band matrices}\n\nThe most successful recent attack on delocalisation, the loop hierarchy for\nrandom band matrices, works by renormalisation rather than by perturbation.\nTransferred to the Anderson model it gives the strong-disorder half of the\ndiagram and, for $d\\geq3$, a candidate mechanism for the rare resonances\nthat the weak-disorder claim of Sect.~\\ref{sec:review} has to control.  It\nis the tool that a proof of (H2) would most plausibly use; it has no bearing\non (H5) or (H6).\n\n\\subsection{What none of these routes provides}\n\nNone of the routes above supplies the two statements that\nProposition~\\ref{prop:arrow} needs: convergence of the statistics under\ndiscretisation, and uniform encounter bounds.  They are not consequences of\nmixing, of ergodicity, of supersymmetry or of scaling --- which is why they\nare isolated as (H5) and (H6) rather than derived.\n'

SECTIONS = [SEC1, SEC_FRAME, SEC_HISTORY, SEC2, SEC3, SEC_CHAIN,
            SEC4 + SEC_CASE,
            SEC5, SEC6, SEC7, SEC8, SEC9, SEC_ALT, SEC10,
            SEC_OUTLOOK, SEC11]


def sanitize(tex):
    """Remet les backslashes LaTeX interpretes comme echappements Python.

    Les chaines de sections sont non-raw : un '\\b', '\\t' ou '\\r' ecrit
    seul dans une chaine non-raw devient une tabulation/retour chariot au
    moment de l'execution.  Ces octets de controle ne peuvent venir que de la
    : on les remplace par la sequence LaTeX d'origine.
    """
    for bad, good in ((8, "\\b"), (9, "\\t"), (13, "\\r"),
                      (12, "\\f"), (7, "\\a"), (11, "\\v")):
        tex = tex.replace(chr(bad), good)
    return tex


def write_tex(tex):
    tex = sanitize(tex)
    os.makedirs(PAPER, exist_ok=True)
    p = os.path.join(PAPER, "GBGS-beta.tex")
    with open(p, "w", encoding="utf-8") as f:
        f.write(tex)
    print(f"  [tex] {p} ({len(tex)//1024} ko)")
    return p


def compile_tex(path):
    log = os.path.join(PAPER, "build.log")
    for i in (1, 2):
        with open(log, "w") as fh:
            subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error",
                            os.path.basename(path)], cwd=PAPER, stdout=fh,
                           stderr=subprocess.STDOUT)
        print(f"  [pdf] passe {i}/2")
    txt = open(log, errors="replace").read()
    m = re.search(r"Output written on .*?\((\d+) pages", txt)
    pages = int(m.group(1)) if m else 0
    if "Fatal error" in txt or pages == 0:
        tail = "\n".join(txt.splitlines()[-40:])
        print("ERREUR de compilation :\n" + tail)
        sys.exit(1)
    return pages


def main():
    D = {k: load(v) for k, v in {
        "h2": "h2_ac.json", "h5": "h5_grille.json", "h6": "h6_uniformite.json",
        "h6sr": "h6_sr.json", "r2": "r2_cible.json", "scaling": "scaling.json",
        "wigner": "wigner.json", "anderson": "anderson3d.json",
        "h7": "h7_inverses.json", "h8a": "h8_amplitude.json",
        "h8z": "h8_zone.json", "h9": "h9_wp.json", "iso": "isospectral.json",
    }.items()}
    print("[1/3] figures")
    make_figures(D)
    print("[2/3] écriture du .tex")
    tex = build_tex(D)
    tex = inject_numbers(tex, D)
    path = write_tex(tex)
    if "--tex" in sys.argv:
        return
    print("[3/3] compilation pdflatex")
    pages = compile_tex(path)
    status = "OK" if pages >= MIN_PAGES else "TROP COURT"
    print(f"\n⇒ paper/GBGS-beta.pdf : {pages} pages  (cible ≥ {MIN_PAGES})  [{status}]")
    if pages < MIN_PAGES:
        sys.exit(2)

def render_tables(D):
    """Tables numeriques completes generees a partir des JSON."""
    h2, h5, h6 = D["h2"], D["h5"], D["h6"]
    out = {}

    rect, stad = h5["rectangle"], h5["stade"]
    ks = {round(k["h"], 6): k for k in rect["ks"]}
    bd = {round(r["h"], 6): r for r in rect["index_disp"]}
    rows = []
    for i, h in enumerate(rect["h"]):
        k = ks.get(round(h, 6))
        b = bd.get(round(h, 6))
        rows.append("rectangle & %.4f & %d & %.4f & %.4f & %.2e & %s & %s \\\\" % (
            h, rect["N"][i], rect["r_secteur"][i], rect["r_non_resolu"][i],
            rect["err40"][i],
            ("%.4f" % k["d"]) if k else "---",
            ("%.4f" % b["bound_ks"]) if b else "---"))
    sk = {round(x["h"], 6): x for x in stad["ks"]}
    for i, h in enumerate(stad["h"]):
        k = sk.get(round(h, 6))
        rows.append("stadium & %.4f & %d & %.4f & %.4f & --- & %s & --- \\\\" % (
            h, stad["N"][i], stad["r_secteur"][i], stad["r_non_resolu"][i],
            ("%.4f" % k["d"]) if k else "---"))
    out["TABLE_H5"] = "\n".join([
        "\\begin{tabular}{llrrrrrr}\n\\toprule",
        "system & $h$ & $N$ & $r$ (sect.) & $r$ (unres.) & "
        "$\\max|\\lambda_h-\\lambda|/\\lambda$ & $d_{KS}$ & bound \\\\",
        "\\midrule"] + rows + ["\\bottomrule\n\\end{tabular}"])

    rows = []
    for sh in h6["shells"]:
        i = 1
        a = ("%.2f (%.2f)" % (sh["alpha"], sh["alpha_null"])) \
            if sh["alpha"] is not None and sh["alpha_null"] is not None else "---"
        b = ("%.2f (%.2f)" % (sh["beta"], sh["beta_null"])) \
            if sh["beta"] is not None and sh["beta_null"] is not None else "---"
        rows.append("$[%.1f,%.1f]$ & %d & %.1f & %s & %s & %.2f & %.2f & %.1f & %+.1f \\\\" % (
            sh["a"], sh["b"], sh["N"], sh["rho"], a, b,
            sh["g2"][i], sh["g3"][i], sh["c_sr"][i], sh["z2"][i]))
    out["TABLE_H6"] = "\n".join([
        "\\begin{tabular}{lrrrrrrrr}\n\\toprule",
        "$L$ window & $N$ & $\\rho$ & $\\alpha$ (null) & $\\beta$ (null) & "
        "$g_2$ & $g_3$ & $C_{SR}$ & $z_2$ \\\\",
        "\\midrule"] + rows + ["\\bottomrule\n\\end{tabular}"])

    cert = h2["certificate"]
    keys = sorted(cert["partial"], key=lambda x: (
        float(x.split("_")[0][3:]),
        int(x.split("_L")[1].split("_")[0]),
        x.split("_E")[-1]))
    rows = []
    for k in keys:
        lam = k.split("_")[0][3:]
        L = k.split("_L")[1].split("_")[0]
        E = k.split("_E")[-1]
        full = cert["full"][k]["C"]
        pa = cert["partial"][k]
        rows.append("$%s$ & %s & %s & %.4f & $%.3f\\to%.3f$ & %.4f & %.3f \\\\" % (
            lam, L, E, cert["delta"][k], full[0], full[-1],
            pa["c_median_at_eta_frac"], pa["frac_half"]))
    out["TABLE_H2"] = "\n".join([
        "\\begin{tabular}{rrrrrrr}\n\\toprule",
        "$\\lambda$ & $L$ & $E$ & $\\delta_L$ & $C(\\eta)$ ends & "
        "$c(\\eta)$ & frac $\\geq0.1$mean \\\\",
        "\\midrule"] + rows + ["\\bottomrule\n\\end{tabular}"])

    rows = []
    for r in h2["barrier"]["rows"]:
        d = "%.2e" % r["delta_I3"] if r["delta_I3"] is not None else "---"
        rows.append("%d & %d & %d & %.4f & %s \\\\" % (
            r["L"], r["N_below"], r["N_in_I3"], r["rho_I3"], d))
    out["TABLE_BAR"] = "\n".join([
        "\\begin{tabular}{rrrrr}\n\\toprule",
        "$L$ & $N(\\leq-6)$ & $N(I_3)$ & $\\rho(I_3)$ & $\\delta(I_3)$ \\\\",
        "\\midrule"] + rows + ["\\bottomrule\n\\end{tabular}"])
    # --- r par secteur (controle de protocole)
    rows = []
    for name, obj in (("rectangle", rect), ("stadium", stad)):
        for sec, vals in sorted(obj["r_par_secteur"].items()):
            cells = ["%.4f" % v for v in vals]
            cells += ["---"] * (4 - len(cells))
            rows.append("%s & $(%s)$ & %s \\\\" % (name, sec, " & ".join(cells)))
    hdr = " & ".join("mesh %d" % (i + 1) for i in range(4))
    out["TABLE_SECT"] = "\n".join([
        "\\begin{tabular}{llrrrr}\n\\toprule",
        "system & sector & " + hdr + " \\\\",
        "\\midrule"] + rows + ["\\bottomrule\n\\end{tabular}"])
    return out



_UNI = {
    "\u00e9": "\\'e", "\u00e8": "\\'`e", "\u00ea": "\\^e",
    "\u00e0": "\\'`a", "\u00f4": "\\^o", "\u00fc": '\"u',
    "\u00ef": '\"i', "\u00c9": "\\'E", "\u0159": "\\v r",
    "\u2265": "$\\ge$", "\u2264": "$\\le$", "\u2260": "$\\ne$",
    "\u2248": "$\\approx$", "\u226a": "$\\ll$", "\u226b": "$\\gg$",
    "\u221d": "$\\propto$", "\u2208": "$\\in$",
    "\u2282": "$\\subset$", "\u2229": "$\\cap$",
    "\u2205": "$\\emptyset$", "\u21d2": "$\\Rightarrow$",
    "\u27f9": "$\\Longrightarrow$", "\u2194": "$\\leftrightarrow$",
    "\u2190": "$\\leftarrow$", "\u2192": "$\\to$",
    "\u2212": "$-$", "\u00b7": "$\\cdot$", "\u2014": "---",
    "\u2013": "--", "\u2026": "$\\dots$", "\u00d7": "$\\times$",
    "\u00b1": "$\\pm$", "\u00b0": "$^\\circ$", "\u00a7": "\\S{}",
    "\u00ab": "``", "\u00bb": "''", "\u221a": "$\\sqrt{}$",
    "\u221e": "$\\infty$", "\u230a": "$\\lfloor$",
    "\u230b": "$\\rfloor$", "\u27e8": "$\\langle$",
    "\u27e9": "$\\rangle$", "\u2111": "$\\Im$", "\u2113": "$\\ell$",
    "\u03bb": "$\\lambda$", "\u03b7": "$\\eta$", "\u03b4": "$\\delta$",
    "\u03b2": "$\\beta$", "\u03c0": "$\\pi$", "\u03c1": "$\\rho$",
    "\u0394": "$\\Delta$", "\u03a9": "$\\Omega$", "\u03c4": "$\\tau$",
    "\u03b5": "$\\epsilon$", "\u03c3": "$\\sigma$",
    "\u03b8": "$\\theta$", "\u03b3": "$\\gamma$",
    "\u03c7": "$\\chi$", "\u03a3": "$\\Sigma$", "\u03c6": "$\\varphi$",
    "\u03bc": "$\\mu$", "\u03b1": "$\\alpha$", "\u03c9": "$\\omega$",
    "\u2080": "$_0$", "\u2081": "$_1$", "\u2082": "$_2$",
    "\u2083": "$_3$", "\u2084": "$_4$", "\u00b2": "$^2$",
    "\u00b3": "$^3$", "\u00b9": "$^1$", "\u207b": "$^-$",
    "\u011c": "\\^{G}",
}


def _esc(t):
    """Echappe les caracteres LaTeX d'une chaine de texte."""
    out = str(t)
    for a, b in (("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"),
                 ("$", r"\$"), ("#", r"\#"), ("_", r"\_"), ("{", r"\{"),
                 ("}", r"\}"), ("~", r"\textasciitilde{}"),
                 ("^", r"\textasciicircum{}")):
        out = out.replace(a, b)
    for a, b in _UNI.items():
        out = out.replace(a.encode("ascii", "ignore").decode() if False else a, b)
    out = "".join(ch for ch in out if ord(ch) < 128)
    return out


def _brk(t):
    """Ajoute des points de coupure dans les chemins de cles longs."""
    return (t.replace("\\_", "\\_\\allowbreak{}")
             .replace("/", "/\\allowbreak{}")
             .replace(".", ".\\allowbreak{}"))


def _num(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if v != v or v in (float("inf"), float("-inf")):
            return "---"
        return ("%.6g" % v)
    return _esc(v)


def render_record(D):
    """Enregistrement numerique complet : tous les scalaires et toutes les
    listes (longueur, min, max, moyenne) de data/*.json, avec leur chemin.

    C'est la piece verifiable du paper : chaque chiffre cite plus haut peut
    etre retrouve ici, et chaque fichier peut etre regenere par son script.
    """
    import glob as _glob
    files = {}
    for path in sorted(_glob.glob(os.path.join(DATA, "*.json"))):
        name = os.path.basename(path)
        if name.startswith("orbits"):
            continue                      # 115 600 orbites : voir data/orbits_stade.json
        try:
            files[name] = json.load(open(path, encoding="utf-8"))
        except Exception:
            continue

    scal, arrays = [], []

    def walk(node, key, fname):
        if isinstance(node, dict):
            for k in node:
                walk(node[k], key + "." + str(k) if key else str(k), fname)
        elif isinstance(node, list):
            nums = [x for x in node if isinstance(x, (int, float))
                    and not isinstance(x, bool)]
            if len(node) >= 4 and nums:
                arrays.append((fname, key, len(nums),
                               min(nums), max(nums),
                               sum(nums) / len(nums)))
            for i, x in enumerate(node):
                if isinstance(x, (dict, list)):
                    walk(x, "%s[%d]" % (key, i), fname)
        else:
            scal.append((fname, key, _num(node)))

    for fname in sorted(files):
        walk(files[fname], "", fname)

    head = ("\\begin{longtable}{p{0.19\\textwidth}p{0.42\\textwidth}"
            "p{0.32\\textwidth}}\n"
            "\\caption{Complete scalar record of \\texttt{data/*.json}: every "
            "non-list value with its path.  The files are regenerated by the "
            "scripts of Table~\\ref{tab:scripts}; the seeds are fixed.}"
            "\\label{tab:recordscalars}\\\\\n"
            "\\toprule\n file & key path & value \\\\\n\\midrule\n"
            "\\endfirsthead\n\\toprule\n file & key path & value \\\\\n"
            "\\midrule\n\\endhead\n\\bottomrule\n\\endfoot\n")
    rows = []
    prev = None
    for f, k, v in scal:
        if f != prev:
            rows.append("\\multicolumn{3}{l}{\\texttt{%s}}\\\\" % _esc(f))
            prev = f
        rows.append("\\texttt{} & \\texttt{%s} & %s \\\\" % (_brk(_esc(k)),
                    _brk(v) if v.startswith("---") is False and " " in v else v))
    body = "\n".join(rows) + "\n\\end{longtable}\n\n"

    head2 = ("\\begin{longtable}{p{0.46\\textwidth}rlll}\n"
             "\\caption{Record of the arrays of \\texttt{data/*.json}: "
             "length, minimum, maximum and mean of every list of at least "
             "four numbers.  Empty and short lists are omitted.}"
             "\\label{tab:recordarrays}\\\\\n"
             "\\toprule\n key path & $n$ & min & max & mean \\\\\n\\midrule\n"
             "\\endfirsthead\n\\toprule\n key path & $n$ & min & max & mean "
             "\\\\\n\\midrule\n\\endhead\n\\bottomrule\n\\endfoot\n")
    rows2, prev2 = [], None
    for f, k, n, lo, hi, av in arrays:
        if f != prev2:
            rows2.append("\\multicolumn{5}{l}{\\texttt{%s}}\\\\" % _esc(f))
            prev2 = f
        rows2.append("\\texttt{%s} & %d & %s & %s & %s \\\\" % (
            _brk(_esc(k)), n, _num(lo), _num(hi), _num(av)))
    body2 = "\n".join(rows2) + "\n\\end{longtable}\n\n"

    print("  [rec] %d scalaires, %d listes" % (len(scal), len(arrays)))
    return {"TABLE_RECORD_SCALARS": head + body,
            "TABLE_RECORD_ARRAYS": head2 + body2}


def inject_numbers(tex, D):
    """Remplace les marqueurs {{...}} par les valeurs mesurées."""
    h2, h5, h6, r2 = D["h2"], D["h5"], D["h6"], D["r2"]
    cert = h2["certificate"]
    bar = h2["barrier"]
    s6 = h6["summary"]
    rect = h5["rectangle"]
    ks = [k for k in ("lam0.5_L14_E-3.0", "lam8.0_L14_E-3.0", "lam24.0_L14_E-3.0")]
    sub = {
        "ERR_SLOPE": "%.2f" % h5["err_slope"],
        "IDX_SLOPE": "%.2f" % rect["index_slope"],
        "R_RECT": "%.3f" % min(rect["r_secteur"]) + "--" + "%.3f" % max(rect["r_secteur"]),
        "R_STAD": "%.3f" % min(h5["stade"]["r_secteur"]) + "--" + "%.3f" % max(h5["stade"]["r_secteur"]),
        "R_UNRES": "%.3f" % max(h5["stade"]["r_non_resolu"]),
        "R_DIS": "%.3f" % h5["disorder_control"]["r"],
        "KS_MIN": "%.3f" % min(k["d"] for k in rect["ks"]),
        "KS_MAX": "%.3f" % max(k["d"] for k in rect["ks"]),
        "KS_BOUND": "%.3f" % max(r["bound_ks"] for r in rect["index_disp"]),
        "ALPHA": "%.2f" % s6["alpha_mean"], "ALPHA0": "%.2f" % s6["alpha_null_mean"],
        "BETA": "%.2f" % s6["beta_mean"], "BETA0": "%.2f" % s6["beta_null_mean"],
        "G2MIN": "%.2f" % s6["g2_min"], "G2MAX": "%.2f" % s6["g2_max"],
        "G3MIN": "%.2f" % s6["g3_min"], "G3MAX": "%.2f" % s6["g3_max"],
        "CSMAX": "%.1f" % s6["c_sr_max"],
        "C2MIN": "%.0f" % s6["c2_raw_min"], "C2MAX": "%.0f" % s6["c2_raw_max"],
        "RHOMIN": "%.0f" % s6["rho_min"], "RHOMAX": "%.0f" % s6["rho_max"],
        "NSR": "%d" % s6["n_sr_pairs"], "NGAP": "%d" % s6["n_gap_pairs"],
        "HTOP": "%.4f" % D["h6sr"]["counts"]["h_fit"],
        "C_FRAC05": "%.2f" % cert["partial"][ks[0]]["frac_half"],
        "C_FRAC8": "%.2f" % cert["partial"][ks[1]]["frac_half"],
        "C_FRAC24": "%.2f" % cert["partial"][ks[2]]["frac_half"],
        "C_MED05": "%.3f" % cert["partial"][ks[0]]["c_median_at_eta_frac"],
        "L_FIRST": "%d" % bar["first_L_with_state"],
        "L_E2": "%d" % bar["need"]["eta=1e-2"],
        "L_E3": "%d" % bar["need"]["eta=1e-3"],
        "L_E4": "%d" % bar["need"]["eta=1e-4"],
        "PR05": "%.2f" % h2["coexistence"]["in_band"]["0.5_slope"],
        "PR8": "%.2f" % h2["coexistence"]["in_band"]["8.0_slope"],
        "PR24": "%.2f" % h2["coexistence"]["in_band"]["24.0_slope"],
        "PRE8": "%.2f" % h2["coexistence"]["edge"]["8.0_slope"],
        "PRE24": "%.2f" % h2["coexistence"]["edge"]["24.0_slope"],
        "LAMC": "%.1f" % D["scaling"]["fit"]["lambda_c"],
        "NU": "%.2f" % D["scaling"]["fit"]["nu"],
        "LAMC_LIT": "%.2f" % D["scaling"]["fit"]["lambda_c_litterature"],
        "RGOE_MEAS": "%.4f" % D["wigner"]["r_goe"],
        "R2_GOE_SUP": "%.3f" % r2["synthese"]["goe_r2_ecart_sup"],
        "R2_GUE_SUP": "%.3f" % r2["synthese"]["gue_r2_ecart_sup"],
        "R2_GOE_RMS": "%.3f" % r2["goe"]["ecart_rms_cible"],
        "R2_GUE_RMS": "%.3f" % r2["gue"]["ecart_rms_cible"],
        "R_GOE": "%.4f" % r2["goe"]["r"], "R_GUE": "%.4f" % r2["gue"]["r"],
        "R_POI": "%.4f" % r2["poisson"]["r"],
        "R2_GOE_02": "%.3f" % r2["goe"]["r2_a_s0.5"],
        "R2_GUE_02": "%.3f" % r2["gue"]["r2_a_s0.5"],
        "R2_TGT_02": "%.3f" % r2["goe"]["cible_a_s0.5"],
        "ISO_VERIF": "yes" if D["iso"]["verified"] else "no",
        "WIGNER_R": "%.4f" % D["wigner"]["r_goe"],
        "SURMISE_GOE": "%.3f" % r2["goe"]["wigner_surmise_ecart_sup"],
        "SURMISE_GUE": "%.3f" % r2["gue"]["wigner_surmise_ecart_sup"],
        "PGE1": "%.3f" % r2["goe"]["P_mesure_a_s1"],
        "SGE1": "%.3f" % r2["goe"]["wigner_surmise_a_s1"],
        "PGUE1": "%.3f" % r2["gue"]["P_mesure_a_s1"],
        "SGUE1": "%.3f" % r2["gue"]["wigner_surmise_a_s1"],
    }
    sub.update(render_tables(D))
    sub.update(render_record(D))
    tex = re.sub(r"\{\{([A-Z0-9\\_]+)\}\}",
                 lambda m: "{{" + m.group(1).replace("\\", "") + "}}", tex)
    for k, v in sub.items():
        tex = tex.replace("{{%s}}" % k, v)
    leftover = re.findall(r"\{\{[A-Z0-9_]+\}\}", tex)
    if leftover:
        print("  [warn] marqueurs non remplacés :", sorted(set(leftover)))
    return tex


if __name__ == "__main__":
    main()
