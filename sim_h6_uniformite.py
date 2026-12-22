#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sim_h6_uniformite.py — Verrou H6 : UNIFORMITÉ des bornes Sieber–Richter
(paires ET triplets) en longueur d'orbite — flèche V2/V5 de GBGS-β.

Énoncé (GBGS-β, verrou 5) : il existe des constantes C, C' indépendantes de
la longueur L telles que, pour toutes les fenêtres d'orbites,
    #paires   |ΔS| < δ   ≤  C  · δ · N(L)
    #triplets span  < δ   ≤  C' · δ² · N(L)        (deux contraintes)

Ce que la simulation teste, coquille par coquille (fenêtre de longueur largeur
w, N_coq orbites, densité locale d'actions ρ_coq = N_coq / largeur observée) :

  T1. exposants  N2(δ) ~ δ^α  (attendu α = 1)  et  N3(δ) ~ δ^β (β = 2) ;
  T2. littéral   C2 = N2/(δ·N)      et  C3 = N3/(δ²·N)  — croît avec ρ ?
      → la forme LITTÉRALE de l'énoncé est fausse pour tout ensemble d'actions
        de densité croissante (les paires sont quadratiques en N) : le facteur
        densité est indispensable ;
  T2′. densité-normalisée  g2 = N2/(δ·N·ρ)  et  g3 = 2·N3/(δ²·N·ρ²)
      → doit rester BORNÉ quand L croît (g = 1 pour un processus de Poisson) :
        c'est la vraie uniformité exigée par (H6) ;
  T3. paires SR seules (proxy géométrique : distance cyclique de mots ≤ 2) :
      C_SR = N2_SR/(δ·N) doit rester borné en L — c'est la forme littérale
      avec N(L) (le nombre de partenaires SR par orbite est O(1)) ;
  T4. excès au-dessus du nul de Poisson (z-scores) : signature SR ;
  T5. contrôle : les compteurs sont exacts (pointeurs) et le nul est calibré
      sur la même densité.

Usage : python3 sim_h6_uniformite.py   (≈ 1 min, requis : numpy)
"""
import json
import os
import time

import numpy as np

from sim_h6_sr_lib import d2_key, cyclic_edit

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
T0 = time.time()


def log(m):
    print(f"[h6u] {m}  ({time.time()-T0:.0f}s)", flush=True)


# --------------------------------------------------------------- comptages
def counts(s, deltas):
    """N2(δ) = #paires i<j avec s_j − s_i < δ ; N3(δ) = #triplets avec
    span < δ  (deux pointeurs, exact)"""
    s = np.sort(np.asarray(s, float))
    n2, n3 = [], []
    for d in deltas:
        m = np.searchsorted(s, s + d, side="left") - np.arange(len(s)) - 1
        m = np.maximum(m, 0)
        n2.append(int(np.sum(m)))
        n3.append(int(np.sum(m * (m - 1) // 2)))
    return np.array(n2), np.array(n3)


def poisson_null(rng, n, W, deltas, reps=400):
    """n points uniformes sur un intervalle de largeur W (Poisson homogène
    de densité n/W) — les mêmes compteurs, même densité que la coquille"""
    A = np.zeros((reps, len(deltas)))
    B = np.zeros((reps, len(deltas)))
    for i in range(reps):
        p = np.sort(rng.uniform(0.0, W, n))
        a, b = counts(p, deltas)
        A[i], B[i] = a, b
    return A, B


def fit_exponent(deltas, vals, vmin=10, vmax=None):
    """pente de log(val) vs log(δ) sur la plage  vmin ≤ val ≤ vmax :
    vmin garantit la significativité statistique, vmax (par défaut 35 % du
    nombre total de paires/triplets) exclut la SATURATION en grand δ, qui
    fausse la pente vers le bas."""
    v = np.asarray(vals, float)
    m = (v >= vmin) & (np.asarray(deltas) > 0)
    if vmax is not None:
        m &= (v <= vmax)
    if m.sum() < 3:
        return None, None
    x = np.log(np.asarray(deltas)[m])
    y = np.log(v[m])
    p = np.polyfit(x, y, 1)
    r2 = 1 - np.sum((y - (p[0] * x + p[1])) ** 2) / max(np.sum((y - y.mean()) ** 2), 1e-30)
    return float(p[0]), float(r2)


# ------------------------------------------------------- paires SR (mots)
def sr_pairs(orbs, L, gap_max=0.2, edit_max=2, cap=6000):
    """paires (i,j) avec 0 < L_j − L_i < gap_max ET distance cyclique de mots
    ≤ edit_max → proxy des paires de Sieber–Richter (même période, segment
    échangé). Retourne le dictionnaire des distances d'édition par paire."""
    order = np.argsort(L)
    words = [tuple(o["murs"]) for o in orbs]
    out = {}
    n = len(L)
    for a in range(n):
        i = order[a]
        for b in range(a + 1, n):
            j = order[b]
            gap = L[j] - L[i]
            if gap >= gap_max:
                break
            if len(out) >= cap:
                return out
            out[(min(i, j), max(i, j))] = cyclic_edit(words[i], words[j])
    return out


def main():
    raw = json.load(open(os.path.join(DATA, "orbits_stade.json")))
    orbits = [o for o in raw["orbits"] if not o["degen"]]
    classes = {}
    for o in orbits:
        k = d2_key(o["pts"])
        if k not in classes:
            classes[k] = o
    orbs = list(classes.values())
    L = np.array([o["L"] for o in orbs])
    periods = np.array([o["n"] for o in orbs])
    n_all = len(L)
    log(f"{n_all} orbites (quotient D2) ; L ∈ [{L.min():.2f}, {L.max():.2f}]")

    deltas = np.array([0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4])
    rng = np.random.default_rng(20261222)

    # ---- T3 : paires SR (édition de mots) --------------------------------
    log("T3 : distances d'édition cyclique sur les paires proches…")
    edits = sr_pairs(orbs, L, gap_max=0.2, edit_max=99, cap=8000)
    n_pairs_gap = len(edits)
    n_sr = sum(1 for v in edits.values() if v <= 2)
    log(f"  {n_pairs_gap} paires avec ΔS < 0.2 ; dont {n_sr} à édition ≤ 2 "
        f"({100*n_sr/max(n_pairs_gap,1):.1f} %)")
    # contrôle : paires au hasard
    rr = np.random.default_rng(5)
    words = [tuple(o["murs"]) for o in orbs]
    rand_ed = []
    while len(rand_ed) < min(600, n_all * 2):
        i, j = int(rr.integers(n_all)), int(rr.integers(n_all))
        if i != j:
            rand_ed.append(cyclic_edit(words[i], words[j]))
    log(f"  édition moyenne : proches {np.mean([v for v in edits.values()]):.2f} "
        f"vs hasard {np.mean(rand_ed):.2f}")

    # ---- T1/T2/T2'/T4 : coquilles de longueur ----------------------------
    W_SHELL = 1.0
    shells = []
    lo, hi = L.min(), L.max()
    edges = np.arange(lo, hi + W_SHELL, W_SHELL)
    for a, b in zip(edges[:-1], edges[1:]):
        m = (L >= a) & (L < b)
        if m.sum() >= 20:
            shells.append((a, b, np.sort(L[m]), periods[m]))
    log(f"{len(shells)} coquilles retenues (largeur {W_SHELL}, N ≥ 20)")

    rows = []
    for si, (a, b, s, per) in enumerate(shells):
        n = len(s)
        span = max(s[-1] - s[0], 1e-9)
        rho = n / span                       # densité locale d'actions
        n2, n3 = counts(s, deltas)
        # nul de Poisson (même densité, même largeur)
        A, B = poisson_null(rng, n, span, deltas, reps=300)
        z2 = (n2 - A.mean(0)) / np.maximum(A.std(0), 1e-9)
        z3 = (n3 - B.mean(0)) / np.maximum(B.std(0), 1e-9)
        vmax2 = 0.35 * n * (n - 1) / 2
        vmax3 = 0.35 * n * (n - 1) * (n - 2) / 6
        alpha, r2a = fit_exponent(deltas, n2, vmax=vmax2)
        beta, r2b = fit_exponent(deltas, n3, vmax=vmax3)
        # même ajustement sur le NUL (mêmes n, même span) : le rapport
        # mesure la dépendance en δ au-delà de l'effet de bord de fenêtre
        alpha_n, _ = fit_exponent(deltas, A.mean(0), vmax=vmax2)
        beta_n, _ = fit_exponent(deltas, B.mean(0), vmax=vmax3)
        # paires SR dans la coquille (une seule passe)
        idx_set = set(int(i) for i in np.where((L >= a) & (L < b))[0])
        sr_in = 0
        c_sr = np.zeros(len(deltas))
        for (i, j), e in edits.items():
            if e > 2 or i not in idx_set or j not in idx_set:
                continue
            g = abs(L[i] - L[j])
            if g < 0.2:
                sr_in += 1
            c_sr += (g < deltas).astype(float)
        c_sr = (c_sr / (deltas * n)).tolist()
        g2 = [float(n2[k] / (deltas[k] * n * rho)) for k in range(len(deltas))]
        g3 = [float(2.0 * n3[k] / (deltas[k] ** 2 * n * rho ** 2))
              for k in range(len(deltas))]
        c2_raw = [float(n2[k] / (deltas[k] * n)) for k in range(len(deltas))]
        row = {"L_center": float((a + b) / 2), "a": float(a), "b": float(b),
               "N": n, "span": float(span), "rho": float(rho),
               "delta": deltas.tolist(),
               "n2": n2.tolist(), "n3": n3.tolist(),
               "n2_null": A.mean(0).tolist(), "n2_null_sd": A.std(0).tolist(),
               "n3_null": B.mean(0).tolist(), "n3_null_sd": B.std(0).tolist(),
               "z2": z2.tolist(), "z3": z3.tolist(),
               "alpha": alpha, "alpha_r2": r2a, "alpha_null": alpha_n,
               "beta": beta, "beta_r2": r2b, "beta_null": beta_n,
               "g2": g2, "g3": g3, "c2_raw": c2_raw, "c_sr": c_sr,
               "n_sr_pairs": int(sr_in)}
        rows.append(row)
        k = 1                                   # δ = 0.01
        fa = f"{alpha:.2f}" if alpha is not None else "  -- "
        fb = f"{beta:.2f}" if beta is not None else "  -- "
        log(f"  coq L≈{row['L_center']:5.2f} N={n:3d} ρ={rho:6.1f} | "
            f"α={fa} β={fb} | g2(0.01)={g2[k]:.2f} "
            f"g3(0.01)={g3[k]:.2f} | C2 brut={c2_raw[k]:.1f} "
            f"C_SR={c_sr[k]:.2f} | z2={z2[k]:+.1f}")

    # ---- T2 : croissance des constantes brutes vs normalisées ------------
    def slope(xs, ys):
        m = np.isfinite(ys) & (np.asarray(ys) > 0)
        if m.sum() < 3:
            return None
        return float(np.polyfit(np.log(np.asarray(xs)[m]),
                                np.log(np.asarray(ys)[m]), 1)[0])

    Lc = [r["L_center"] for r in rows]
    # à δ = 0.01 (indice 1)
    k = 1
    raw_c = [r["c2_raw"][k] for r in rows]
    g2_c = [r["g2"][k] for r in rows]
    g3_c = [r["g3"][k] for r in rows]
    c_sr_c = [r["c_sr"][k] for r in rows]
    a_all = [r["alpha"] for r in rows if r["alpha"]]
    b_all = [r["beta"] for r in rows if r["beta"]]
    a_null = [r["alpha_null"] for r in rows if r.get("alpha_null")]
    b_null = [r["beta_null"] for r in rows if r.get("beta_null")]
    s_raw = slope(Lc, raw_c)
    s_g2 = slope(Lc, g2_c)
    s_g3 = slope(Lc, g3_c)
    s_sr = slope(Lc, c_sr_c)
    log(f"T2 : pente log C2 brut vs log L = {s_raw:+.2f} "
        f"(croissance ~ densité ⇒ borne littérale fausse)")
    log(f"T2′: pente log g2 vs log L = {s_g2:+.2f} ; log g3 = {s_g3:+.2f} "
        f"(0 = uniforme) ; g2 ∈ [{min(g2_c):.2f}, {max(g2_c):.2f}]")
    log(f"T3 : pente log C_SR vs log L = {s_sr:+.2f} ; "
        f"C_SR ∈ [{min(c_sr_c):.3f}, {max(c_sr_c):.3f}]")
    log(f"T1 : α moyen = {np.mean(a_all):.2f} (nul {np.mean(a_null):.2f}) ; "
        f"β moyen = {np.mean(b_all):.2f} (nul {np.mean(b_null):.2f}) → "
        f"ratios {np.mean(a_all)/np.mean(a_null):.2f} / "
        f"{np.mean(b_all)/np.mean(b_null):.2f}")
    log(f"T4 : z2(δ=0.01) ∈ [{min(r['z2'][k] for r in rows):+.1f}, "
        f"{max(r['z2'][k] for r in rows):+.1f}]")

    out = {
        "meta": {"systeme": "billard du stade", "n_orbits": n_all,
                 "quotient": "D2", "coquille": W_SHELL, "delta": deltas.tolist(),
                 "hypothese_testee": "(H6) #paires ≤ C·δ·N(L) et "
                                     "#triplets ≤ C'·δ²·N(L) uniformes en L",
                 "null": "Poisson homogène de même densité (calibré par coquille)",
                 "sr_proxy": "distance cyclique de mots ≤ 2 (segment échangé)"},
        "shells": rows,
        "summary": {
            "alpha_mean": float(np.mean(a_all)) if a_all else None,
            "beta_mean": float(np.mean(b_all)) if b_all else None,
            "alpha_null_mean": float(np.mean(a_null)) if a_null else None,
            "beta_null_mean": float(np.mean(b_null)) if b_null else None,
            "g2_min": float(min(g2_c)), "g2_max": float(max(g2_c)),
            "g3_min": float(min(g3_c)), "g3_max": float(max(g3_c)),
            "c2_raw_slope": s_raw, "g2_slope": s_g2, "g3_slope": s_g3,
            "c_sr_slope": s_sr,
            "c_sr_min": float(min(c_sr_c)), "c_sr_max": float(max(c_sr_c)),
            "c2_raw_min": float(min(raw_c)), "c2_raw_max": float(max(raw_c)),
            "rho_min": float(min(r["rho"] for r in rows)),
            "rho_max": float(max(r["rho"] for r in rows)),
            "n_shells": len(rows),
            "n_sr_pairs": n_sr, "n_gap_pairs": n_pairs_gap,
            "edit_sr": float(np.mean([v for v in edits.values()])),
            "edit_random": float(np.mean(rand_ed)),
        },
        "r_goe": 0.5307, "r_poisson": 0.3863,
    }
    path = os.path.join(DATA, "h6_uniformite.json")
    json.dump(out, open(path, "w"))
    log(f"écrit {path} ({os.path.getsize(path)//1024} ko)")


if __name__ == "__main__":
    main()
