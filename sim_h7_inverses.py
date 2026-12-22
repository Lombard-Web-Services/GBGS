#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sim_h7_inverses.py — Verrou H7 : inverses, classe générale (reste n°3).

Question (GBGS-β, verrou 6) : que détermine le spectre de Dirichlet d'un
domaine plan ?  (a) Weyl → aire et périmètre (inversion) ; (b) l'empreinte
spectre est-elle injective sur une famille GÉNÉRIQUE (non symétrique) ? ;
(c) dans une classe à un paramètre (ellipses), le spectre détermine-t-il le
paramètre ? (voisin de Hezari–Zelditch) ; (d) rappel du contre-exemple GWW
(isospectraux non congruents — data/isospectral.json).

Méthode
  · domaines « étoile » r(θ) = 1 + Σ_{k=2}^{5} a_k cos(kθ+φ_k) (génériques,
    sans symétrie) + ellipses ; masque raster ; laplacien de Dirichlet 5 pts ;
  · Richardson λ_∞ ≈ (4λ_{h/2} - λ_h)/3 (annule l'erreur O(h²)) ;
  · INVERSION WEYL : N(k) = A k²/(4π) - P k/(8π) + c  →  (A, P) mesurés
    vs (A, P) exacts du tracé ;
  · empreinte : (λ_1..λ_15)/λ_1 → distance minimale entre paires ;
  · ellipses : e ↦ λ_2/λ_1 doit être strictement monotone (injectivité).

Usage : python3 sim_h7_inverses.py    (≈ 2–4 min, requis : numpy, scipy)
"""
import json
import os
import time

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
T0 = time.time()


def log(m):
    print(f"[h7] {m}  ({time.time()-T0:.0f}s)", flush=True)


# ------------------------------------------------------------------ masques
def star_mask(h, coeffs, N=256):
    """r(θ) = 1 + Σ a_k cos(kθ+φ_k) ; coeffs = [(k,a,φ),...] ; domaine ~ rayon 0.55"""
    th = np.linspace(0, 2 * np.pi, N, endpoint=False)
    r = 0.55 * (1 + sum(a * np.cos(k * th + ph) for k, a, ph in coeffs))
    px = np.arange(-1.0, 1.0, h)
    X, Y = np.meshgrid(px, px, indexing="ij")
    # à l'intérieur si pour un θ quelconque : r(θ) > distance angulaire…
    # test exact pour domaine étoile : |(x,y)| < r(atan2(y,x))
    R = np.hypot(X, Y)
    TH = np.arctan2(Y, X) % (2 * np.pi)
    rr = 0.55 * (1 + sum(a * np.cos(k * TH + ph) for k, a, ph in coeffs))
    inside = R < rr
    return X[inside], Y[inside], r, th


def ellipse_mask(h, a=1.0, b=0.6):
    px = np.arange(-1.2, 1.2, h)
    X, Y = np.meshgrid(px, px, indexing="ij")
    inside = (X / a) ** 2 + (Y / b) ** 2 < 1
    return X[inside], Y[inside]


def poly_area_perimeter(xs, ys, h):
    """aire/périmètre du masque (discrétisation) : aire = N h² ; périmètre =
    longueur du contour des cellules frontalières"""
    key = {(round(x / h), round(y / h)) for x, y in zip(xs, ys)}
    area = len(key) * h * h
    per = 0.0
    for (gx, gy) in key:
        for d in ((1, 0), (0, 1)):
            if (gx + d[0], gy + d[1]) not in key:
                per += h
    return area, per


def fd_matrix(xs, ys, h):
    N = len(xs)
    key = {(round(x / h), round(y / h)): i for i, (x, y) in enumerate(zip(xs, ys))}
    rows, cols, vals = [], [], []
    for i, (x, y) in enumerate(zip(xs, ys)):
        gx, gy = round(x / h), round(y / h)
        rows.append(i); cols.append(i); vals.append(4.0)
        for d in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            j = key.get((gx + d[0], gy + d[1]))
            if j is not None:
                rows.append(i); cols.append(j); vals.append(-1.0)
    A = csr_matrix((vals, (rows, cols)), shape=(N, N)) / (h * h)
    return A


def richardson_eigs(xs, ys, h, kmax):
    """λ_∞ ≈ (4λ_{h/2} - λ_h)/3 sur les kmax premières"""
    A1 = fd_matrix(xs, ys, h)
    e1 = eigh(A1.toarray(), eigvals_only=True)[:kmax]
    # demi-maille : rééchantillonne le masque à h/2
    H = h / 2
    key = {(round(x / h), round(y / h)) for x, y in zip(xs, ys)}
    pts = []
    for (gx, gy) in key:
        for ix in (0, 1):
            for iy in (0, 1):
                pts.append(((2 * gx + ix) * H, (2 * gy + iy) * H))
    pts = np.array(pts)
    A2 = fd_matrix(pts[:, 0], pts[:, 1], H)
    e2 = eigh(A2.toarray(), eigvals_only=True)[:kmax]
    n = min(len(e1), len(e2))
    return (4.0 * e2[:n] - e1[:n]) / 3.0


def weyl_fit(lams):
    """N(k) = A k²/4π - P k/4π + c  →  (A, P, c) ; k = sqrt(λ)

    Note : le terme de périmètre vaut P/(4π) en 2D (pas P/(8π) — c'est la
    trace de chaleur qui porte P/(8π) ; par Tauberian : coefficient de
    √λ dans N = 2×(coefficient de t^{-1/2} dans Tr e^{-tΔ}) = P/(4π)).
    Vérifié sur le disque : β = -0.489 ≈ -1/2 = -R/2 = -(P/4π)."""
    k = np.sqrt(np.maximum(lams, 1e-12))
    M = np.stack([k ** 2 / (4 * np.pi), -k / (4 * np.pi), np.ones_like(k)], 1)
    coef, *_ = np.linalg.lstsq(M, np.arange(1, len(k) + 1), rcond=None)
    pred = M @ coef
    r2 = 1 - np.sum((np.arange(1, len(k) + 1) - pred) ** 2) / \
        np.sum((np.arange(1, len(k) + 1) - np.mean(np.arange(1, len(k) + 1))) ** 2)
    return float(coef[0]), float(coef[1]), float(coef[2]), float(r2)


def smooth_area_perimeter(coeffs, R0=0.55, N=4096):
    """aire ½∫r²dθ  et périmètre ∫√(r²+r'²)dθ  du domaine étoile (exact)"""
    th = np.linspace(0, 2 * np.pi, N, endpoint=False)
    r = R0 * (1 + sum(a * np.cos(k * th + ph) for k, a, ph in coeffs))
    rp = R0 * sum(-k * a * np.sin(k * th + ph) for k, a, ph in coeffs)
    A = 0.5 * np.sum(r * r) * (2 * np.pi / N)
    P = np.sum(np.sqrt(r * r + rp * rp)) * (2 * np.pi / N)
    return float(A), float(P)


def main():
    rng = np.random.default_rng(11)

    # ---------- 1. inversion de Weyl sur domaines génériques --------------
    log("1. Inversion de Weyl (aire + périmètre) sur 6 domaines génériques…")
    shapes = []
    inv = []
    for s in range(6):
        coeffs = [(2, float(rng.uniform(0.10, 0.28)), float(rng.uniform(0, 6))),
                  (3, float(rng.uniform(0.05, 0.18)), float(rng.uniform(0, 6))),
                  (4, float(rng.uniform(0.02, 0.10)), float(rng.uniform(0, 6))),
                  (5, float(rng.uniform(0.01, 0.06)), float(rng.uniform(0, 6)))]
        h = 1 / 40
        xs, ys, _, _ = star_mask(h, coeffs)
        if len(xs) < 500:
            continue
        A_pix, P_pix = poly_area_perimeter(xs, ys, h)
        A_true, P_true = smooth_area_perimeter(coeffs)   # exact (paramétrique)
        lam = richardson_eigs(xs, ys, h, kmax=80)
        A_fit, P_fit, c_fit, r2 = weyl_fit(lam)
        rec = {"shape": s, "A_true": A_true, "P_true": P_true,
               "A_pix": A_pix, "P_pix": P_pix,
               "A_fit": A_fit, "P_fit": P_fit, "r2": r2,
               "err_A": abs(A_fit - A_true) / A_true,
               "err_P": abs(P_fit - P_true) / P_true}
        inv.append(rec)
        shapes.append(coeffs)
        log(f"  domaine {s}: A {A_true:.3f}→{A_fit:.3f} "
            f"({100*rec['err_A']:+.1f}%)  P {P_true:.3f}→{P_fit:.3f} "
            f"({100*rec['err_P']:+.1f}%)  R²={r2:.4f}")

    # ---------- 2. empreinte spectre : injectivité générique ---------------
    log("2. Empreinte (λ_1..λ_15)/λ_1 sur 10 domaines génériques…")
    prints = []
    for s in range(10):
        coeffs = [(2, float(rng.uniform(0.10, 0.28)), float(rng.uniform(0, 6))),
                  (3, float(rng.uniform(0.05, 0.18)), float(rng.uniform(0, 6))),
                  (4, float(rng.uniform(0.02, 0.10)), float(rng.uniform(0, 6)))]
        h = 1 / 32
        xs, ys, _, _ = star_mask(h, coeffs)
        if len(xs) < 400:
            continue
        A = fd_matrix(xs, ys, h)
        k = min(16, len(xs) - 2)
        ev = eigsh(A, k=k, which="SA", return_eigenvectors=False)
        ev = np.sort(np.abs(ev))
        prints.append((ev / ev[0]).tolist())
    dmin = None
    if len(prints) >= 4:
        P = np.array(prints)
        D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
        np.fill_diagonal(D, np.inf)
        dmin = float(D.min())
        i, j = np.unravel_index(np.argmin(D), D.shape)
        log(f"  {len(P)} empreintes : distance minimale = {dmin:.4f} "
            f"(paires {i},{j}) → {'injectif' if dmin > 1e-3 else 'collision !'}")
    else:
        log("  (trop peu d'empreintes)")

    # ---------- 3. ellipses : e ↦ λ_2/λ_1 (injectivité) -------------------
    log("3. Ellipses : injectivité du spectre dans la classe à 1 paramètre…")
    ecc, ratio = [], []
    for e in np.linspace(0.05, 0.90, 10):
        b = float(np.sqrt(1 - e * e))
        h = 1 / 32
        xs, ys = ellipse_mask(h, a=1.0, b=b)
        if len(xs) < 400:
            continue
        A = fd_matrix(xs, ys, h)
        ev = np.sort(np.abs(eigsh(A, k=6, which="SA",
                                  return_eigenvectors=False)))
        ecc.append(float(e)); ratio.append(float(ev[1] / ev[0]))
    mono_inc = all(ratio[i + 1] > ratio[i] for i in range(len(ratio) - 1)) \
        if len(ratio) > 1 else None
    mono_dec = all(ratio[i + 1] < ratio[i] for i in range(len(ratio) - 1)) \
        if len(ratio) > 1 else None
    mono = bool(mono_inc or mono_dec)
    log(f"  λ_2/λ_1 : " + " ".join(f"{r:.3f}" for r in ratio) +
        f"  → {'strictement monotone (injectif)' if mono else 'NON monotone'}")

    # ---------- 4. rappel contre-exemple GWW --------------------------------
    gww = None
    try:
        g = json.load(open(os.path.join(DATA, "isospectral.json")))
        gww = {"source": "data/isospectral.json",
               "note": "couple non isomorphe à spectre identique (GWW 1992)",
               "keys": list(g.keys())[:8]}
        log(f"  GWW rappelé : {gww['note']} ({gww['keys']})")
    except Exception as e:
        log(f"  (GWW absent : {e})")

    out = {
        "meta": {"domaines": "étoiles r(θ)=0.55(1+Σ a_k cos(kθ+φ_k)) + ellipses",
                 "methode": "Richardson (4λ_{h/2}-λ_h)/3 + ajustement de Weyl",
                 "weyl": "N(k) = A k²/4π - P k/8π + c",
                 "hypothese_testee": "(H7) : sur la classe des domaines de "
                                     "GBGS-β, (spectre, longueurs d'orbites) "
                                     "détermine la géométrie"},
        "weyl_inversion": inv,
        "weyl_errors": {"mean_err_A": float(np.mean([r["err_A"] for r in inv])),
                        "mean_err_P": float(np.mean([r["err_P"] for r in inv]))},
        "fingerprint": {"n": len(prints), "dmin": dmin,
                        "prints": prints},
        "ellipse": {"ecc": ecc, "ratio": ratio, "injective": mono},
        "gww": gww,
        "r_goe": 0.5307, "r_poisson": 0.3863,
    }
    path = os.path.join(DATA, "h7_inverses.json")
    json.dump(out, open(path, "w"))
    log(f"écrit {path} ({os.path.getsize(path)//1024} ko)")


if __name__ == "__main__":
    main()
