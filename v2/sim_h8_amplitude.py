#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sim_h8_amplitude.py — Verrou H8 : borne |A|_min(h_top) sur les amplitudes.

Question (GBGS-β, reste n°4) : l'heuristique du verrou 7 — la borne minimale
d'une zone de contrôle décroît comme 1/h_top — repose sur une affirmation
non prouvée sur les AMPLITUDES de Gutzwiller :

    |A_γ|  ≥  c · e^{-h_top · L_γ}        (borne uniforme en γ, c > 0)

où A_γ = L_γ / √|det(M_γ − I)| est l'amplitude de l'orbite γ (M = matrice de
monodromie du retour). Sans cette borne, la somme de Gutzwiller n'est pas
contrôlée et le lien « trace → corrélation » reste heuristique.

Test (mesure, pas preuve)
  1. A_γ exact pour chaque orbite du stade (monodromie par différences
     centrales sur la carte de retour) ;
  2. h_top mesuré indépendamment (comptage N_n ~ e^{h n}/n) ;
  3. λ_max mesuré (valeur propre de M, par unité de longueur) ;
  4. min sur fenêtres de L de  A_γ·e^{h L_γ}  → la borne tient-elle
     (plateau) ou décroît-elle (borne fausse) ?
  5. ajustement log A vs L : pente mesurée  vs  -h_top  vs  -λ_max/2.

Usage : python3 sim_h8_amplitude.py     (≈ 10 s, requis : numpy)
"""
import json
import os
import time

import numpy as np

import billard
from sim_h6_sr_lib import d2_key

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
T0 = time.time()


def log(m):
    print(f"[h8] {m}  ({time.time()-T0:.0f}s)", flush=True)


def main():
    raw = json.load(open(os.path.join(DATA, "orbits_stade.json")))
    orbs = [o for o in raw["orbits"] if not o["degen"]]
    # quotient D2 (une représentante par classe de symétrie)
    seen = {}
    for o in orbs:
        k = d2_key(o["pts"])
        if k not in seen:
            seen[k] = o
    orbs = list(seen.values())
    log(f"{len(orbs)} orbites (mod symétrie, non dégénérées)")

    L = np.array([o["L"] for o in orbs])
    det = np.array([abs(o["det"]) for o in orbs])
    n_arr = np.array([o["n"] for o in orbs])

    # ---- h_top (comptes n ≤ 8, énumération complète) ----------------------
    ns_fit = [n for n in sorted(set(int(x) for x in n_arr)) if n <= 8]
    cnt = np.array([int(np.sum(n_arr == n)) for n in ns_fit], float)
    A_mat = np.vstack([ns_fit, np.ones(len(ns_fit))]).T
    y = np.log(cnt * np.array(ns_fit))
    h, lnC = np.linalg.lstsq(A_mat, y, rcond=None)[0]
    log(f"h_top = {h:.4f}")

    # ---- amplitudes de Gutzwiller ----------------------------------------
    ok = det > 1e-12
    Amp = np.where(ok, L / np.sqrt(np.maximum(det, 1e-300)), np.nan)
    log(f"|A| : médiane {np.nanmedian(Amp):.3g}  min {np.nanmin(Amp):.3g}  "
        f"max {np.nanmax(Amp):.3g}")

    # ---- λ_max (par unité de longueur) depuis la monodromie ---------------
    lam = []
    for o in orbs:
        M, _ = billard.monodromy(o["s"], o["u"], o["n"], h=1e-7)
        ev = np.linalg.eigvals(M)
        r = np.max(np.abs(ev))
        if r > 1:
            lam.append(np.log(r) / o["L"])
    lam = np.array(lam)
    log(f"λ_max moyen = {lam.mean():.4f} (écart-type {lam.std():.4f}) ; "
        f"λ_max/2 = {lam.mean()/2:.4f}  vs  h_top = {h:.4f}")

    # ---- 4. borne : min sur fenêtres de A·e^{h L} -------------------------
    order = np.argsort(L)
    windows = []
    for lo in np.arange(0, len(order) - 30, 30):
        idx = order[lo:lo + 40]
        Lw = L[idx]; Aw = Amp[idx]
        m = np.isfinite(Aw)
        if m.sum() < 10:
            continue
        windows.append({
            "L_min": round(float(Lw.min()), 3), "L_max": round(float(Lw.max()), 3),
            "n": int(m.sum()),
            "min_A_e_hL": float(np.nanmin(Aw[m] * np.exp(h * Lw[m]))),
            "med_A_e_hL": float(np.nanmedian(Aw[m] * np.exp(h * Lw[m]))),
            "min_A": float(np.nanmin(Aw[m])),
            "max_Ldet": float(np.nanmax(Lw[m])),
        })
    for w in windows:
        log(f"  L∈[{w['L_min']:5.2f},{w['L_max']:5.2f}] n={w['n']:3d} : "
            f"min(A·e^hL)={w['min_A_e_hL']:.4g}  méd={w['med_A_e_hL']:.4g}")

    # ---- 5. ajustement log A vs L ----------------------------------------
    m = np.isfinite(Amp) & (Amp > 0)
    sl, ic = np.polyfit(L[m], np.log(Amp[m]), 1)
    pred = sl * L[m] + ic
    r2 = 1 - np.sum((np.log(Amp[m]) - pred) ** 2) / \
        np.sum((np.log(Amp[m]) - np.log(Amp[m]).mean()) ** 2)
    log(f"ajustement log|A| = {sl:.4f}·L + {ic:.3f}  (R²={r2:.3f}) ; "
        f"pente vs -h_top({-h:.4f}) et -λ/2({-lam.mean()/2:.4f})")

    # borne empirique : c_min = min A·e^{h L} sur l'ensemble complet
    c_emp = float(np.nanmin(Amp[m] * np.exp(h * L[m])))
    c_emp_q = float(np.nanpercentile(Amp[m] * np.exp(h * L[m]), 5))
    log(f"borne empirique : c_min = {c_emp:.4g} ; 5% = {c_emp_q:.4g}")

    out = {
        "meta": {"systeme": "billard du stade", "n_orbits": int(len(orbs)),
                 "formule": "A = L/sqrt(|det(M-I)|) ; M = dT^n (diff. centrales)",
                 "hypothese": "|A| >= c·e^{-h_top·L} (verrou 7, heuristique)"},
        "h_top": float(h), "lambda_max": float(lam.mean()),
        "lambda_max_sd": float(lam.std()),
        "fit": {"slope": float(sl), "intercept": float(ic), "r2": float(r2),
                "slope_vs_-h": float(sl + h),
                "slope_vs_-lam2": float(sl + lam.mean() / 2)},
        "bound": {"c_min": c_emp, "c_p5": c_emp_q,
                  "holds": bool(c_emp > 0),
                  "windows": windows},
        "amplitudes": {
            "L": [round(float(x), 4) for x in L],
            "A": [float(x) if np.isfinite(x) else None for x in Amp],
            "n": [int(x) for x in n_arr]},
    }
    path = os.path.join(DATA, "h8_amplitude.json")
    json.dump(out, open(path, "w"))
    log(f"écrit {path} ({os.path.getsize(path)//1024} ko)")


if __name__ == "__main__":
    main()
