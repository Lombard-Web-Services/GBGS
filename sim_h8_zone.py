#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sim_h8_zone.py — Verrou H8 : borne rigoureuse |A|_min(h_top) sur la zone de
contrôle minimale (verrou 7 du note GBGS-β, reste ouvert n°4).

Énoncé mesuré (heuristique du note, Lemme 5) :
    « la borne minimale |A|_min décroît comme 1/h_top »
    plus précisément  |A|_min(T,ε) ≈ τ·ln(1/ε)/T  avec  τ ~ 1/λ_max.

Expérience (deux systèmes, même protocole « tout trajet de durée ≤ T touche A »)
  A. Cartes du chat  A_a = [[a,1],[1,1]] (a = 2,3,4,5 et [[5,2],[2,1]]) :
     h_top = ln valeur propre dominante ∈ [0.88, 1.93] — on fait varier h_top
     À SYSTÈME FIXE (grille N=512, zone = bande verticale [0,p]×[0,1]).
     p_GCC(T) = plus petit p tel que CHAQUE point de grille est touché en ≤ T pas.
     Grâce à  u(x) = min_{k≤T} frac(x_k)  → un seul passage donne tout le scan.
  B. Billard du stade (h_top = 0.941 mesuré, sim_h6) :
     zone = arc du contour de longueur fraction p ; grille (s,u) = 20×100 ;
     p_GCC(T) = min sur 24 ancres du p touchant tous les trajets.

Sorties : p_GCC(T), p_GCC·T, f_évit(p,T), τ(T) (fit ln f = -pT/τ),
régression log-log  C(h) = p_GCC·T  vs  h_top  → pente mesurée vs -1.

Usage : python3 sim_h8_zone.py       (≈ 1 min, requis : numpy)
"""
import json
import math
import os
import time

import numpy as np

import billard

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
T0 = time.time()


def log(m):
    print(f"[h8z] {m}  ({time.time()-T0:.0f}s)", flush=True)


# ------------------------------------------------------------ A. cartes chat
CAT_MAPS = [
    # famille SL(2,Z) hyperbolique, det = 1, traces 3,4,5,6,7 → h croissant
    ("[[2,1],[1,1]] t=3", np.array([[2, 1], [1, 1]])),
    ("[[3,2],[1,1]] t=4", np.array([[3, 2], [1, 1]])),
    ("[[4,3],[1,1]] t=5", np.array([[4, 3], [1, 1]])),
    ("[[5,2],[2,1]] t=6", np.array([[5, 2], [2, 1]])),
    ("[[6,5],[1,1]] t=7", np.array([[6, 5], [1, 1]])),
]


def cat_experiment(N=512, Ts=(4, 6, 8, 10, 14, 18, 24, 30, 36, 42)):
    grid = np.arange(N) / N
    X, Y = np.meshgrid(grid, grid, indexing="ij")
    x = X.ravel().copy(); y = Y.ravel().copy()
    out = []
    for name, A in CAT_MAPS:
        ev = np.linalg.eigvals(A.astype(float))
        h = float(np.log(np.max(np.abs(ev))))
        rec = {"map": name, "h_top": h, "T": [], "p_GCC": [], "p_GCC_x_T": [],
               "f_avoid_curves": []}
        for T in Ts:
            u_min = np.full(N * N, 1.0)
            xx, yy = x.copy(), y.copy()
            a11, a12, a21, a22 = A[0, 0], A[0, 1], A[1, 0], A[1, 1]
            for k in range(T + 1):
                np.minimum(u_min, xx, out=u_min)     # frac(x) ∈ [0,1)
                xx, yy = (a11 * xx + a12 * yy) % 1.0, (a21 * xx + a22 * yy) % 1.0
            pGCC = float(u_min.max())
            # f_avoid(p) : fraction des points non touchés
            ps = np.array([0.005, 0.01, 0.02, 0.04, 0.07, 0.1, 0.15, 0.2, 0.3])
            fav = [float(np.mean(u_min >= p)) for p in ps]
            rec["T"].append(int(T)); rec["p_GCC"].append(pGCC)
            rec["p_GCC_x_T"].append(pGCC * T)
            rec["f_avoid_curves"].append({"p": ps.tolist(), "f": fav})
        out.append(rec)
        log(f"  chat {name}: h={h:.3f}  p_GCC·T = "
            + " ".join(f"{v:.3f}" for v in rec["p_GCC_x_T"]))
    return out


# --------------------------------------------------------------- B. le stade
def stadium_experiment(nu=100, ns=200, Ts=(4, 6, 8, 10, 14, 18, 24, 30, 36, 42),
                       n_ancres=24):
    S = np.linspace(0, billard.PERIM, ns, endpoint=False)
    U = np.linspace(-1.35, 1.35, nu)
    SS, UU = np.meshgrid(S, U, indexing="ij")
    s0 = SS.ravel().copy(); u0 = UU.ravel().copy()
    ancres = np.linspace(0, billard.PERIM, n_ancres, endpoint=False)
    rec = {"T": [], "p_GCC": [], "p_GCC_x_T": [], "f_avoid": [],
           "tau": [], "tau_x_lambda": []}
    # λ par rebond (monodromie typique)
    orbs = json.load(open(os.path.join(DATA, "orbits_stade.json")))["orbits"]
    lam_b = []
    for o in orbs:
        if o["degen"]:
            continue
        M, _ = billard.monodromy(o["s"], o["u"], o["n"])
        r = np.max(np.abs(np.linalg.eigvals(M)))
        if r > 1:
            lam_b.append(np.log(r) / o["n"])
    lam_b = float(np.mean(lam_b))
    log(f"  stade : λ par rebond = {lam_b:.3f}  (1/λ = {1/lam_b:.3f})")

    for T in Ts:
        s = s0.copy(); u = u0.copy()
        traj = np.empty((T + 1, s.size))
        for k in range(T + 1):
            traj[k] = s
            s, u = billard.section_map_batch(s, u)
        # pour chaque ancre : u(x) = min_k distance (mod) à l'arc [a, a+len]
        best = None
        for a in ancres:
            d = (traj - a) % billard.PERIM          # (T+1, N)
            umin = d.min(axis=0)
            pGCC = float(umin.max()) / billard.PERIM
            if best is None or pGCC < best[0]:
                best = (pGCC, umin)
        pGCC, umin = best
        ps = np.array([0.01, 0.02, 0.04, 0.07, 0.1, 0.15, 0.2, 0.3, 0.4])
        fav = np.array([float(np.mean(umin / billard.PERIM >= p)) for p in ps])
        # fit ln f = -p·T/τ sur la partie informative
        m = (fav > 1e-4) & (fav < 0.6) & (ps < 0.3)
        tau = None
        if m.sum() >= 3:
            sl = np.polyfit(ps[m], np.log(fav[m]), 1)[0]
            if sl < 0:
                tau = float(-T / sl)
        rec["T"].append(int(T)); rec["p_GCC"].append(pGCC)
        rec["p_GCC_x_T"].append(pGCC * T)
        rec["f_avoid"].append({"p": ps.tolist(), "f": fav.tolist()})
        rec["tau"].append(tau)
        rec["tau_x_lambda"].append(tau * lam_b if tau else None)
        log(f"  stade T={T:3d}: p_GCC={pGCC:.4f}  p·T={pGCC*T:.3f}  "
            f"τ={tau if tau is None else round(tau,2)}")
    rec["lambda_bounce"] = lam_b
    return rec


def main():
    log("A. cartes du chat (h_top variable)…")
    cats = cat_experiment()
    log("B. billard du stade…")
    stad = stadium_experiment()

    # ---- régression log-log  C = p_GCC·T  vs  h --------------------------
    # (régime strict GCC : plafonné par les orbites périodiques collantes)
    hs, Cs = [], []
    for r in cats:
        vals = [v for t, v in zip(r["T"], r["p_GCC_x_T"]) if t >= 10]
        hs.append(r["h_top"]); Cs.append(float(np.median(vals)))
    try:
        h6 = json.load(open(os.path.join(DATA, "h6_sr.json")))
        h_stad = h6["counts"]["h_fit"]
        vals = [v for t, v in zip(stad["T"], stad["p_GCC_x_T"]) if t >= 10]
        hs.append(h_stad); Cs.append(float(np.median(vals)))
        log(f"  stade : h_top(H6) = {h_stad:.3f}, C = {Cs[-1]:.3f}")
    except Exception as e:
        h_stad = None
        log(f"  (point stade absent : {e})")

    hs = np.array(hs); Cs = np.array(Cs)
    mC = Cs > 0
    sl, ic = np.polyfit(np.log(hs[mC]), np.log(Cs[mC]), 1)
    pred = sl * np.log(hs[mC]) + ic
    r2 = 1 - np.sum((np.log(Cs[mC]) - pred) ** 2) / \
        np.sum((np.log(Cs[mC]) - np.log(Cs[mC]).mean()) ** 2)
    log(f"GCC strict : C ∝ h^{sl:.2f}  (R²={r2:.3f}) — plafond des orbites "
        f"périodiques, pas le régime de l'heuristique")

    # ---- contrôle probabiliste : τ(T) et p_ε(T)  ------------------------
    # τ vient du fit ln f_évit = -p·T/τ  (déjà calculé pour le stade ;
    # pour les cartes on le refit à partir des courbes enregistrées)
    def tau_from_curve(curve, T):
        p = np.array(curve["p"]); f = np.array(curve["f"])
        m = (f > 1e-4) & (f < 0.6)
        if m.sum() < 3:
            return None
        s = np.polyfit(p[m], np.log(f[m]), 1)[0]
        return float(-T / s) if s < 0 else None

    def p_eps(curve, eps=0.01):
        """plus petit p tel que f_évit(p) ≤ eps (interpolation log-lin)"""
        p = np.array(curve["p"]); f = np.array(curve["f"])
        idx = np.where(f <= eps)[0]
        if len(idx) == 0:
            return None            # jamais atteint jusqu'au plus grand p testé
        i = int(idx[0])
        if i == 0:
            return float(p[0])     # déjà sous eps au plus petit p
        y0, y1 = np.log(max(f[i - 1], 1e-300)), np.log(max(f[i], 1e-300))
        if y0 == y1:
            return float(p[i])
        t = (np.log(eps) - y0) / (y1 - y0)
        return float(p[i - 1] + t * (p[i] - p[i - 1]))

    cat_tau, cat_peps = [], []
    for r in cats:
        taus = [tau_from_curve(c, T) for c, T in zip(r["f_avoid_curves"], r["T"])]
        taus = [t for t in taus if t and 0.05 < t < 50]
        peps = [(p_eps(c), T) for c, T in zip(r["f_avoid_curves"], r["T"])]
        peps = [(p, T) for p, T in peps if p]
        med_tau = float(np.median(taus)) if taus else None
        med_pt = float(np.median([p * T for p, T in peps])) if peps else None
        cat_tau.append(med_tau); cat_peps.append(med_pt)
        log(f"  {r['map']}: h={r['h_top']:.3f}  τ méd={med_tau and round(med_tau,3)} "
            f"→ τ·h={med_tau and round(med_tau*r['h_top'],3)}  "
            f"p_0.01·T méd={med_pt and round(med_pt,2)}")

    stad_taus = [t for t in stad["tau"] if t and 0.05 < t < 50]
    stad_tau = float(np.median(stad_taus)) if stad_taus else None
    stad_peps = [(p_eps(c), T) for c, T in zip(stad["f_avoid"], stad["T"])]
    stad_peps = [(p, T) for p, T in stad_peps if p]
    stad_pt = float(np.median([p * T for p, T in stad_peps])) if stad_peps else None
    if h_stad:
        cat_tau.append(stad_tau); cat_peps.append(stad_pt)
        log(f"  stade: τ méd={stad_tau and round(stad_tau,3)} → τ·h="
            f"{stad_tau and round(stad_tau*h_stad,3)}  p_0.01·T méd="
            f"{stad_pt and round(stad_pt,2)}")

    # régression  τ·h  (heuristique τ ~ 1/h → τ·h ≈ 1)
    hh = [r["h_top"] for r in cats] + ([h_stad] if h_stad else [])
    tau_h = [t * h for t, h in zip(cat_tau, hh) if t]
    peps_h = [(p, h) for p, h in zip(cat_peps, hh) if p]
    slope_p, ic_p, r2_p = None, None, None
    if len(peps_h) >= 3:
        ph = np.array([h for _, h in peps_h]); pv = np.array([p for p, _ in peps_h])
        slope_p, ic_p = np.polyfit(np.log(ph), np.log(pv), 1)
        pr = slope_p * np.log(ph) + ic_p
        r2_p = 1 - np.sum((np.log(pv) - pr) ** 2) / np.sum((np.log(pv) - np.log(pv).mean()) ** 2)
        log(f"régression p_0.01·T ∝ h^{slope_p:.2f} (R²={r2_p:.3f}) — "
            f"heuristique |A|_min ∝ 1/h → pente -1")
    log(f"τ·h médian = {np.median(tau_h):.3f} (prédiction ≈ 1)")

    # ---- contrôle τ ~ 1/λ (Lemme 5) --------------------------------------
    tau_ok = [t for t in stad["tau_x_lambda"] if t]
    tau_med = float(np.median(tau_ok)) if tau_ok else None
    log(f"τ·λ_moyen (stade) = {tau_med}  (heuristique ≈ 1)")

    out = {
        "meta": {"protocole": "p_GCC(T) = plus petit p tel que tout trajet de "
                              "durée ≤ T touche la zone A (grille) ; "
                              "contrôle probabiliste : f_évit(p,T) ≤ ε",
                 "N_cat": 512, "grille_stade": "200x100",
                 "ancres_stade": 24,
                 "heuristique": "|A|_min ~ τ·ln(1/ε)/T, τ ~ 1/λ_max ~ 1/h_top"},
        "cat_maps": cats,
        "stadium": stad,
        "gcc_strict": {"h": [float(v) for v in hs], "C": [float(v) for v in Cs],
                       "slope": float(sl), "intercept": float(ic), "r2": float(r2),
                       "note": "régime strict : plafond par orbites périodiques "
                               "collantes (p_GCC → const), pas le régime 1/T"},
        "heuristic_test": {
            "h": [float(v) for v in hh],
            "tau": [float(t) if t else None for t in cat_tau],
            "tau_x_h": [float(t) for t in tau_h],
            "tau_x_h_median": float(np.median(tau_h)) if tau_h else None,
            "p_eps_x_T": [float(p) if p else None for p in cat_peps],
            "slope_p_eps": float(slope_p) if slope_p is not None else None,
            "r2_p_eps": float(r2_p) if r2_p is not None else None,
            "prediction_slope": -1.0, "prediction_tau_h": 1.0},
        "tau_check": {"tau_x_lambda_median": tau_med,
                      "prediction": 1.0,
                      "note": "Lemme 5 : τ ~ 1/λ_max → τ·λ ≈ 1"},
    }
    path = os.path.join(DATA, "h8_zone.json")
    json.dump(out, open(path, "w"))
    log(f"écrit {path} ({os.path.getsize(path)//1024} ko)")


if __name__ == "__main__":
    main()
