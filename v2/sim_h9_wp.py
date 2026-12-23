#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sim_h9_wp.py — Verrou H9 : loi des actions (reste n°5, flèche V8 Weil–Petersson).

Question (GBGS-β, verrou 8) : quelle est la loi des actions S_γ des géodésiques
fermées (compteurs d'orbites) ?  Le note cite Mirzakhani (volumes WP) et
Anantharaman–Monk (distribution des longueurs sous μ_WP).

Banc d'essai exact (la méthode du note, vérifiable) : groupe de SCHOTTKY libre
sur 2 générateux loxodromiques — chaque mot réduit w est une géodésique fermée
de longueur ℓ_w = 2 arcosh(|tr M_w|/2) (avec det M = 1).

Tests
  1. PING-PONG vérifié NUMÉRIQUEMENT (4 disques disjoints, A^{±1} et B^{±1}
     invariant) → le groupe est bien libre/discret (Schottky) ;
  2. THÉORÈME DES GÉODÉSIQUES PREMIÈRES : N(ℓ) vs e^{hℓ}/(hℓ) ;
     h mesuré vs prédiction combinatoire h = ln3/⟨ℓ⟩ (comme dans H20) ;
  3. « LOI DES ACTIONS » : 15 groupes (paramètres aléatoires) → spectres de
     longueurs dépliés → statistique r + Var(N(L)) vs moyenne →
     comparaison Poisson / GOE. (Honnête : l'ensemble de Schottky n'est PAS
     μ_WP — c'est le banc d'essai de la méthode, pas la preuve.)

Usage : python3 sim_h9_wp.py          (≈ 1 min, requis : numpy)
"""
import json
import math
import os
import time

import numpy as np

from sim_h6_sr_lib import local_unfold

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
T0 = time.time()


def log(m):
    print(f"[h9] {m}  ({time.time()-T0:.0f}s)", flush=True)


# ------------------------------------------------------------- SL(2,R) utils
def mm(A, B):
    return A @ B


def word_matrix(w, A, B, Ai, Bi):
    """produit M = g_{w1}···g_{wn} (gauche → droite)"""
    M = np.eye(2)
    for ch in w:
        M = M @ {"A": A, "B": B, "a": Ai, "b": Bi}[ch]
    return M


def length_of(M):
    """ℓ = 2 arcosh(|tr M|/2), det = 1 (on normalise d'abord)"""
    d = np.linalg.det(M)
    if d <= 0:
        return None
    M = M / math.sqrt(d)
    t = abs(np.trace(M))
    if t < 2:
        return None                    # elliptique (ne devrait pas arriver)
    return 2.0 * math.acosh(t / 2.0)


def schottky_generators(t=6.0, a=4.0):
    """A = diag(t,1/t) ; B = G A G^{-1} avec G: z → (z-a)/(z+3) (ping-pong)"""
    A = np.diag([t, 1.0 / t])
    G = np.array([[1.0, -a], [1.0, 3.0]])
    Gi = np.linalg.inv(G)
    B = G @ A @ Gi
    return A, B, np.linalg.inv(A), np.linalg.inv(B), G, Gi


def mobius(G, z):
    return (G[0, 0] * z + G[0, 1]) / (G[1, 0] * z + G[1, 1])


def image_circle(G, c, r):
    """image d'un cercle (centre c, rayon r) par une transformation de Möbius"""
    th = np.linspace(0, 2 * np.pi, 720)
    pts = mobius(G, c + r * np.exp(1j * th))
    # cercle passant par 3 points
    p1, p2, p3 = pts[0], pts[240], pts[480]
    A_ = np.array([[p1.real, p1.imag, 1], [p2.real, p2.imag, 1],
                   [p3.real, p3.imag, 1]])
    b_ = np.array([abs(p1) ** 2, abs(p2) ** 2, abs(p3) ** 2])
    try:
        sol = np.linalg.solve(A_, b_)
    except np.linalg.LinAlgError:
        return None, None
    cx, cy = sol[0] / 2, sol[1] / 2
    rad = math.sqrt(sol[2] + cx * cx + cy * cy)
    return complex(cx, cy), rad


def verify_pingpong(t, a, r0=0.2, R0=20.0, n=400, seed=0):
    """4 disques : D0 (|z|<r0), D∞ (|z|>R0), D_B± = G(D0), G(D∞)"""
    A, B, Ai, Bi, G, Gi = schottky_generators(t, a)
    rng = np.random.default_rng(seed)
    res = {"ok": True, "checks": []}
    # (i) invariance A(D∞) ⊂ D∞ et A^{-1}(D0) ⊂ D0
    z = R0 * (1 + rng.uniform(0, 1, n)) * np.exp(1j * rng.uniform(0, 2 * np.pi, n))
    w = mobius(A, z)
    ok1 = bool(np.all(np.abs(w) > R0))
    z0 = r0 * rng.uniform(0, 1, n) * np.exp(1j * rng.uniform(0, 2 * np.pi, n))
    w0 = mobius(Ai, z0)
    ok2 = bool(np.all(np.abs(w0) < r0))
    # (ii) images B : G(D∞), G(D0) — par conjugaison, identique à (i)
    # (iii) disjoints : centres/rayons
    cBp, rBp = image_circle(G, 0j, R0)          # G(|w|=R0) → contour de D_B+
    cBm, rBm = image_circle(G, 0j, r0)          # G(|w|=r0)  → contour de D_B-
    disks = [("D0", 0j, r0), ("DB-", cBm, rBm), ("DB+", cBp, rBp)]
    disj = True
    for i in range(len(disks)):
        for j in range(i + 1, len(disks)):
            (n1, c1, r1), (n2, c2, r2) = disks[i], disks[j]
            d = abs(c1 - c2)
            if d < r1 + r2 - 1e-9:
                disj = False
                res["checks"].append(f"{n1}∩{n2}≠∅ (d={d:.3f} < {r1+r2:.3f})")
    # D_B± doivent être dans |z| < R0 (disjoints de D∞)
    inside_R = (abs(cBp) + rBp < R0) and (abs(cBm) + rBm < R0)
    res["checks"] += [f"A(D∞)⊂D∞: {ok1}", f"A⁻¹(D0)⊂D0: {ok2}",
                      f"disques disjoints: {disj}",
                      f"DB± ⊂ |z|<{R0}: {inside_R}",
                      f"DB+ : c={cBp:.3f} r={rBp:.3f}",
                      f"DB- : c={cBm:.3f} r={rBm:.3f}"]
    res["ok"] = bool(ok1 and ok2 and disj and inside_R)
    return res


# --------------------------------------------------------- mots réduits
def reduced_words(maxlen):
    """mots sur {A,B,a,b} sans facteur immédiat x x^{-1}"""
    out = []
    stack = [""]
    inv = {"A": "a", "a": "A", "B": "b", "b": "B"}
    while stack:
        w = stack.pop()
        if w:
            out.append(w)
        if len(w) == maxlen:
            continue
        for ch in "ABab":
            if w and w[-1] == inv[ch]:
                continue
            stack.append(w + ch)
    return out


def length_spectrum(t, a, maxlen=9):
    A, B, Ai, Bi, _, _ = schottky_generators(t, a)
    lens = []
    for w in reduced_words(maxlen):
        L = length_of(word_matrix(w, A, B, Ai, Bi))
        if L and L > 1e-9:
            lens.append(L)
    return np.sort(np.array(lens))


def r_stat(sp):
    x, y = sp[:-1], sp[1:]
    return float(np.mean(np.minimum(x, y) / np.maximum(x, y)))


def main():
    # ---- 1. ping-pong ------------------------------------------------------
    log("1. Vérification numérique du ping-pong (Schottky)…")
    pp = verify_pingpong(6.0, 4.0)
    for c in pp["checks"]:
        log(f"   {c}")
    log(f"   → Schottky VALIDÉ" if pp["ok"] else "   → ÉCHEC ping-pong !")

    # ---- 2. longueurs + théorème des géodésiques premières -----------------
    log("2. Spectre de longueurs (mots réduits ≤ 9)…")
    lens = length_spectrum(6.0, 4.0, maxlen=9)
    log(f"   {len(lens)} géodésiques, ℓ ∈ [{lens.min():.2f}, {lens.max():.2f}]")
    # h mesuré : N(ℓ) ~ C e^{hℓ}/(hℓ)  →  ln(N·ℓ) = ln C/h... fit sur le bulk
    edges = np.arange(lens.min(), lens.max() + 0.5, 0.5)
    cnt, _ = np.histogram(lens, bins=edges)
    cc = 0.5 * (edges[:-1] + edges[1:])
    m = (cnt > 0) & (cc > 3) & (cc < lens.max() - 1)
    # N cumulé
    Ncum = np.cumsum(cnt)
    m2 = (Ncum > 20) & (cc < lens.max() - 1.5)
    if m2.sum() >= 4:
        sl, ic = np.polyfit(cc[m2], np.log(Ncum[m2] * cc[m2]), 1)
        h_meas = float(sl)
        r2 = 1 - np.sum((np.log(Ncum[m2] * cc[m2]) - (sl * cc[m2] + ic)) ** 2) / \
            np.sum((np.log(Ncum[m2] * cc[m2]) -
                    np.mean(np.log(Ncum[m2] * cc[m2]))) ** 2)
    else:
        h_meas, r2 = None, None
    # prédiction combinatoire : h = ln3/<ℓ>  (croissance des mots = 3^{n})
    prim = [length_of(word_matrix(w, *schottky_generators(6.0, 4.0)[:4]))
            for w in reduced_words(6) if len(w) <= 6]
    prim = [x for x in prim if x]
    # longueur moyenne par lettre (mots longs) :
    wl = []
    A, B, Ai, Bi, _, _ = schottky_generators(6.0, 4.0)
    for w in reduced_words(9):
        if len(w) >= 7:
            L = length_of(word_matrix(w, A, B, Ai, Bi))
            if L:
                wl.append(L / len(w))
    lbar = float(np.mean(wl)) if wl else None
    h_pred = math.log(3) / lbar if lbar else None
    log(f"   h mesuré = {h_meas:.4f} (R²={r2:.4f}) ; "
        f"prédiction ln3/⟨ℓ⟩ = {h_pred:.4f} (⟨ℓ⟩={lbar:.3f})")

    # ---- 3. loi des actions : ensemble de 15 groupes ----------------------
    log("3. Ensemble de 15 groupes → statistique des actions…")
    rng = np.random.default_rng(5)
    rs, vs = [], []
    spectra = []
    for i in range(15):
        t = float(rng.uniform(4.0, 9.0))
        a = float(rng.uniform(2.5, 5.5))
        L = length_spectrum(t, a, maxlen=8)
        if len(L) < 120:
            continue
        E = local_unfold(L, k=41, deg=4)
        sp = np.diff(E)
        sp = sp[sp > 0]
        sp = sp / sp.mean()
        rs.append(r_stat(sp))
        # Var(N(L)) vs moyenne (Poisson : Var = moy)
        bins = np.linspace(L.min(), L.max(), 12)
        c_, _ = np.histogram(L, bins=bins)
        vs.append((float(c_.var()), float(c_.mean())))
        spectra.append({"t": round(t, 3), "a": round(a, 3), "n": int(len(L)),
                        "r": rs[-1]})
        log(f"   groupe {i}: t={t:.2f} a={a:.2f} n={len(L):4d} r={rs[-1]:.4f}")
    rs = np.array(rs)
    var = np.array([v for v, _ in vs]); mean = np.array([m for _, m in vs])
    fano = float(np.mean(var / np.maximum(mean, 1e-9)))
    log(f"   r moyen = {rs.mean():.4f} ± {rs.std():.4f}  "
        f"(GOE 0.5307 / Poisson 0.3863) ; Fano Var/mean = {fano:.2f} (Poisson 1)")

    out = {
        "meta": {"systeme": "groupe de Schottky (A=diag(t,1/t), B=GAG⁻¹, "
                            "G: z→(z-a)/(z+3)) ; ℓ = 2 arcosh(|tr|/2)",
                 "methode": "mots réduits ≤ 9 ; ping-pong vérifié numériquement",
                 "limite_honnete": "l'ensemble de Schottky n'est PAS μ_WP : "
                                   "banc d'essai de la méthode (Mirzakhani/"
                                   "Anantharaman–Monk restent la cible)",
                 "hypothese_testee": "(H9) loi des actions S_γ = E·ℓ_γ"},
        "pingpong": pp,
        "lengths": {"n": int(len(lens)),
                    "min": float(lens.min()), "max": float(lens.max()),
                    "hist_bins": cc.tolist(), "hist": cnt.tolist(),
                    "h_meas": h_meas, "h_r2": r2,
                    "h_pred_ln3_lbar": h_pred, "lbar": lbar},
        "ensemble": {"n": len(spectra), "spectra": spectra,
                     "r_mean": float(rs.mean()) if len(rs) else None,
                     "r_sd": float(rs.std()) if len(rs) else None,
                     "fano": fano,
                     "r_goe": 0.5307, "r_poisson": 0.3863,
                     "fano_poisson": 1.0},
    }
    path = os.path.join(DATA, "h9_wp.json")
    json.dump(out, open(path, "w"))
    log(f"écrit {path} ({os.path.getsize(path)//1024} ko)")


if __name__ == "__main__":
    main()
