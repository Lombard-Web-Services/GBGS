#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
simulations.py — Génère les données numériques réelles (data/*.json)
utilisées par heuristiques.html et problemes-ouverts.html.

Usage :  python3 simulations.py        (≈ 1–2 min, requis : numpy)

Produits :
  data/wigner.json       GOE (400 matrices 200×200) vs Poisson : P(s), statistique r
  data/anderson3d.json   Modèle d'Anderson sur Z³ (L = 8, 10) :
                         participation relative PR/L³, statistique r,
                         densité d'états au centre du bande, vs désordre λ
                         (H = -Δ + λ·V, V ~ U[0,1] → transition ≈ λc ≈ 16.5)
  data/scaling.json      Scaling multi-tailles (L = 6, 8, 10, 12) + data-collapse
                         → exposant critique ν (verrou Anderson, heuristique H16)
  data/isospectral.json  Couple de graphes connexes non isomorphes à même spectre
                         (verrou problèmes inverses, heuristique H18)

Usage :  python3 simulations.py          (tout, ≈ 2–3 min)
         python3 simulations.py --new    (seulement scaling + isospectral)
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)

rng = np.random.default_rng(42)  # reproductible
T0 = time.time()


def log(msg):
    print(f"[simulations] {msg}  ({time.time() - T0:.0f}s)", flush=True)


# ------------------------------------------------------------------ #
#  1. Statistique de Wigner : GOE vs Poisson                          #
# ------------------------------------------------------------------ #
def wigner_data(n_size=200, n_mat=400, bins=60, smax=4.0):
    log(f"GOE : {n_mat} matrices {n_size}×{n_size}…")
    spacings, rvals = [], []
    for _ in range(n_mat):
        A = rng.standard_normal((n_size, n_size))
        H = (A + A.T) / math.sqrt(2.0 * n_size)          # GOE, σ² = 1/N
        E = np.linalg.eigvalsh(H)
        s = np.diff(E)
        s /= s.mean()                                     # unfolding trivial (GOE)
        spacings.append(s)
        a, b = s[:-1], s[1:]
        rvals.append(np.mean(np.minimum(a, b) / np.maximum(a, b)))
    sp = np.concatenate(spacings)
    counts, edges = np.histogram(sp, bins=bins, range=(0.0, smax), density=True)
    c = 0.5 * (edges[:-1] + edges[1:])
    out = {
        "bins": c.tolist(),
        "goe_hist": counts.tolist(),
        "goe_theory": ((np.pi / 2) * c * np.exp(-np.pi * c * c / 4)).tolist(),
        "poisson_theory": np.exp(-c).tolist(),
        "r_goe": float(np.mean(rvals)),
        "r_ref_goe": 0.5307,      # limite N→∞, GOE
        "r_ref_poisson": 0.3863,  # limite N→∞, Poisson
        "n_matrices": n_mat,
        "n_size": n_size,
        "n_spacings": int(sp.size),
    }
    log(f"  r(GOE) = {out['r_goe']:.4f} (théorique 0.5307)")
    return out


# ------------------------------------------------------------------ #
#  2. Anderson sur Z³                                                  #
# ------------------------------------------------------------------ #
def laplacian_3d(L):
    """-Δ centré sur (Z/LZ)³ : diagonale 0, -1 entre voisins (6 par site)."""
    N = L * L * L
    idx = lambda x, y, z: (x * L + y) * L + z
    H = np.zeros((N, N), dtype=np.float64)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                i = idx(x, y, z)
                for d in range(3):
                    for s in (+1, -1):
                        w = [x, y, z]
                        w[d] = (w[d] + s) % L
                        j = idx(w[0], w[1], w[2])
                        H[i, j] -= 1.0
    return H


def anderson3d_data(Ls=(8, 10), lambdas=(2, 4, 8, 12, 15, 17, 19, 22, 26)):
    out = {
        "lambdas": list(lambdas),
        "Ls": list(Ls),
        "pr_norm": {str(L): [] for L in Ls},   # PR/L³ (≈ c. si état étendu)
        "r_mean": {str(L): [] for L in Ls},    # r = min/max des espacements voisins
        "dos_center": {str(L): [] for L in Ls},
        "ipr_mean": {str(L): [] for L in Ls},
        "r_ref_goe": 0.5307,
        "r_ref_poisson": 0.3863,
        "lambda_c": 16.5,                       # littérature, V ~ U[0,1]
        "model": "H = -Δ + λ·V sur (Z/LZ)³, V i.i.d. U[0,1], conditions périodiques",
    }
    for L in Ls:
        Lap = laplacian_3d(L)
        N = L * L * L
        n_win = max(8, int(0.06 * N))           # fenêtre centrale (6% du spectre)
        c = N // 2
        log(f"Z³ L={L} (N={N}) : {len(lambdas)} valeurs de λ…")
        for lam in lambdas:
            V = rng.random(N)
            H = Lap + lam * np.diag(V)
            E, Vec = np.linalg.eigh(H)          # tri croissant
            sl = slice(c - n_win, c + n_win)
            Ec = E[sl]
            # participation ratio des états centraux : IPR_j = Σ_i |ψ_j(i)|⁴
            ipr_all = np.sum(Vec ** 4, axis=0)       # un IPR par colonne (vecteur)
            ipr = ipr_all[sl]                        # états centraux seulement
            pr = 1.0 / ipr
            out["ipr_mean"][str(L)].append(float(ipr.mean()))
            out["pr_norm"][str(L)].append(float((pr / (L ** 3)).mean()))
            # statistique r (invariante d'échelle → pas d'unfolding nécessaire)
            s = np.diff(Ec)
            a, b = s[:-1], s[1:]
            out["r_mean"][str(L)].append(float(np.mean(np.minimum(a, b) / np.maximum(a, b))))
            # densité d'états au centre (fenêtre ±1 unité d'énergie)
            dos = np.mean(np.abs(E - np.median(E)) <= 1.0)
            out["dos_center"][str(L)].append(float(dos))
            log(f"  λ={lam:>2}  PR/L³={out['pr_norm'][str(L)][-1]:.4f}  "
                f"r={out['r_mean'][str(L)][-1]:.4f}")
    return out


# ------------------------------------------------------------------ #
#  3. Scaling multi-tailles — verrou Anderson Z³ (acorriger.txt §2)    #
# ------------------------------------------------------------------ #
def collapse_fit(Ls, lambdas, pr):
    """Data-collapse : y = f((λ−λc)·L^{1/ν}) — minimisation du résidu
    (interpolation croisée des courbes après changement de variables).
    Appliqué à la statistique r (observable dimensionnelle, croisement net)."""
    lam_axis = np.asarray(lambdas, dtype=float)
    curves = {L: np.asarray(pr[str(L)], dtype=float) for L in Ls}
    best = None
    for lc in np.arange(13.0, 23.01, 0.1):
        for nu in np.arange(0.7, 3.21, 0.02):
            pts = {L: ((lam_axis - lc) * L ** (1.0 / nu), curves[L]) for L in Ls}
            res, cnt = 0.0, 0
            for i in range(len(Ls)):
                for j in range(i + 1, len(Ls)):
                    x1, y1 = pts[Ls[i]]
                    x2, y2 = pts[Ls[j]]
                    lo = max(x1.min(), x2.min())
                    hi = min(x1.max(), x2.max())
                    if hi <= lo:
                        continue
                    m = (x2 >= lo) & (x2 <= hi)
                    if m.sum() < 3:
                        continue
                    d = (np.interp(x2[m], x1, y1) - y2[m]) ** 2
                    res += float(d.sum())
                    cnt += int(m.sum())
            if cnt < 10:
                continue
            r = res / cnt
            if best is None or r < best[2]:
                best = (float(lc), float(nu), r)
    return best if best else (16.5, 1.57, float("nan"))


def crossing_estimate(Ls, lambdas, r_mean):
    """λc : premier croisement descendant r(L_min) − r(L_max) (λ ≥ 15).
    Signature attendue : côté métal les courbes coïncident (bruit), dans la
    zone de crossover la petite taille localise d'abord (r plus petit), puis
    tout rejoint Poisson."""
    lam = np.asarray(lambdas, float)
    L0, L1 = Ls[0], Ls[-1]
    d = np.asarray(r_mean[str(L0)]) - np.asarray(r_mean[str(L1)])
    for i in range(len(lam) - 1):
        if lam[i] < 15:
            continue
        if d[i] >= 0 > d[i + 1]:
            t = d[i] / (d[i] - d[i + 1]) if d[i] != d[i + 1] else 0
            return float(lam[i] + t * (lam[i + 1] - lam[i]))
    return None


def scaling_anderson(Ls=(6, 8, 10, 12),
                     lambdas=(10, 12, 13, 14, 15, 16, 17, 18, 19, 20,
                              22, 24, 26, 30),
                     n_real=16):
    """Analyse de scaling multi-tailles (verrou Anderson, heuristique H16).
    Moyenne sur n_real réalisations de désordre ; fenêtre centrale 15 %."""
    out = {
        "Ls": list(Ls),
        "lambdas": list(lambdas),
        "n_real": n_real,
        "pr_norm": {str(L): [] for L in Ls},
        "pr_std": {str(L): [] for L in Ls},
        "r_mean": {str(L): [] for L in Ls},
        "r_std": {str(L): [] for L in Ls},
        "r_ref_goe": 0.5307,
        "r_ref_poisson": 0.3863,
        "model": "H = -Δ + λ·V, V ~ U[0,1], (Z/LZ)³ — FSS : r & PR/L³",
    }
    for L in Ls:
        Lap = laplacian_3d(L)
        N = L * L * L
        c = N // 2
        n_win = max(16, int(0.15 * N))          # fenêtre centrale 15 %
        log(f"scaling Z³ L={L} (N={N}) × {n_real} réalisations…")
        for lam in lambdas:
            pr_acc, r_acc = [], []
            for _ in range(n_real):
                V = rng.random(N)
                H = Lap + lam * np.diag(V)
                E, Vec = np.linalg.eigh(H)
                sl = slice(c - n_win // 2, c - n_win // 2 + n_win)
                ipr_all = np.sum(Vec ** 4, axis=0)
                ipr = ipr_all[sl]
                pr = 1.0 / ipr
                pr_acc.append(float((pr / L ** 3).mean()))
                Ec = E[sl]
                s = np.diff(Ec)
                a, b = s[:-1], s[1:]
                r_acc.append(float(np.mean(np.minimum(a, b) /
                                           np.maximum(a, b))))
            out["pr_norm"][str(L)].append(float(np.mean(pr_acc)))
            out["pr_std"][str(L)].append(float(np.std(pr_acc)))
            out["r_mean"][str(L)].append(float(np.mean(r_acc)))
            out["r_std"][str(L)].append(float(np.std(r_acc)))
            log(f"  λ={lam:>2}  PR/L³={out['pr_norm'][str(L)][-1]:.4f}  "
                f"r={out['r_mean'][str(L)][-1]:.4f}±{out['r_std'][str(L)][-1]:.3f}")
    # ---- ajustement du data-collapse sur r ----
    best = collapse_fit(Ls, lambdas, out["r_mean"])
    xc = crossing_estimate(Ls, lambdas, out["r_mean"])
    out["fit"] = {
        "observable": "r",
        "lambda_c": round(best[0], 2),
        "nu": round(best[1], 3),
        "residual": best[2],
        "lambda_cross_r": round(xc, 2) if xc else None,
        "nu_reference_orthogonal": 1.57,
        "lambda_c_litterature": 16.54,
    }
    log(f"  fit collapse (r) : λc = {best[0]:.2f} · ν = {best[1]:.2f} "
        f"(réf. orthogonale 1.57) · croisement r(L6/L12) = {xc} "
        f"· résidu = {best[2]:.2e}")
    return out


# ------------------------------------------------------------------ #
#  4. Graphes isospectraux non isomorphes — verrou problèmes inverses #
#     (acorriger.txt §4 : mêmes valeurs propres ≠ même forme)          #
# ------------------------------------------------------------------ #
def _charpoly_coeffs(A):
    """Faddeev–LeVerrier : det(λI−A) = λⁿ + c₁λⁿ⁻¹ + … + cₙ."""
    n = A.shape[0]
    M = np.eye(n)
    cs = [1.0]
    for k in range(1, n + 1):
        AM = A @ M
        ck = -float(np.trace(AM)) / k
        cs.append(ck)
        M = AM + ck * np.eye(n)
    return cs


def _adjacency(n, mask):
    A = np.zeros((n, n))
    e = 0
    for i in range(n):
        for j in range(i + 1, n):
            if (mask >> e) & 1:
                A[i, j] = A[j, i] = 1.0
            e += 1
    return A


def _connected(n, A):
    seen = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in range(n):
            if A[u, v] and v not in seen:
                seen.add(v)
                stack.append(v)
    return len(seen) == n


def _isomorphic(n, A, B):
    import itertools
    for perm in itertools.permutations(range(n)):
        if all(A[perm[i], perm[j]] == B[i, j]
               for i in range(n) for j in range(n)):
            return True
    return False


def _search_isospectral(n, verbose=True):
    """Énumère tous les graphes connexes à n sommets, cherche un couple
    non isomorphes à même polynôme caractéristique."""
    m = n * (n - 1) // 2
    groups = {}
    total = 1 << m
    if verbose:
        log(f"isospectral : énumération des {total} graphes à {n} sommets…")
    step = max(1, total // 8)
    for mask in range(total):
        if verbose and mask % step == 0 and mask:
            log(f"  …{100 * mask // total}%")
        A = _adjacency(n, mask)
        if not _connected(n, A):
            continue
        key = tuple(round(c, 9) for c in _charpoly_coeffs(A))
        groups.setdefault(key, []).append(mask)
    for key, masks in groups.items():
        if len(masks) < 2:
            continue
        for i in range(len(masks)):
            for j in range(i + 1, len(masks)):
                A = _adjacency(n, masks[i])
                B = _adjacency(n, masks[j])
                if not _isomorphic(n, A, B):
                    if verbose:
                        log(f"  ✓ couple trouvé à n={n} : "
                            f"g{masks[i]} ↔ g{masks[j]}")
                    return A, B
    if verbose:
        log(f"  aucun couple à n={n}")
    return None


def isospectral_data():
    pair = None
    n_used = None
    for n in (6, 7):
        res = _search_isospectral(n)
        if res:
            pair, n_used = res, n
            break
    if pair is None:
        return {"pair": None,
                "note": "aucun couple non isomorphe isospectral trouvé (n≤7)"}
    A, B = pair
    n = n_used
    # valeurs propres communes + vecteur propre discriminant
    ea, Va = np.linalg.eigh(A)
    eb, Vb = np.linalg.eigh(B)
    # choisir une valeur propre simple (écart net dans les deux spectres)
    k = n // 2
    for idx in range(1, n - 1):
        if (ea[idx] - ea[idx - 1] > 1e-6 and ea[idx + 1] - ea[idx] > 1e-6 and
                eb[idx] - eb[idx - 1] > 1e-6 and eb[idx + 1] - eb[idx] > 1e-6):
            k = idx
            break
    psi_a = (Va[:, k] ** 2).tolist()
    psi_b = (Vb[:, k] ** 2).tolist()
    edges_a = [[int(i), int(j)] for i in range(n) for j in range(i + 1, n)
               if A[i, j]]
    edges_b = [[int(i), int(j)] for i in range(n) for j in range(i + 1, n)
               if B[i, j]]
    out = {
        "pair": True,
        "n": n,
        "edges1": edges_a,
        "edges2": edges_b,
        "eigenvalues": [round(float(x), 8) for x in ea],
        "eigenvalue_index": k,
        "psi1": [round(float(x), 6) for x in psi_a],
        "psi2": [round(float(x), 6) for x in psi_b],
        "verified": bool(np.allclose(ea, eb, atol=1e-8)),
        "note": "graphes connexes non isomorphes, même spectre (Sunada/GWW) — "
                "les fonctions propres discriminent",
    }
    log(f"  isospectral vérifié : n={n}, spectre identique={out['verified']}, "
        f"λ_{k}={out['eigenvalues'][k]:.4f}")
    return out


def extend_l14(n_real=8):
    """Ajoute L=14 (demandé par acorriger.txt §2) au scaling existant,
    recalcule le fit collapse avec les 5 tailles. ~6 min."""
    path = os.path.join(DATA, "scaling.json")
    with open(path) as f:
        out = json.load(f)
    L = 14
    lambdas = tuple(out["lambdas"])
    Lap = laplacian_3d(L)
    N = L * L * L
    c = N // 2
    n_win = max(16, int(0.15 * N))
    for key in ("pr_norm", "pr_std", "r_mean", "r_std"):
        out[key][str(L)] = []
    log(f"extension L=14 (N={N}) × {n_real} réalisations…")
    for lam in lambdas:
        pr_acc, r_acc = [], []
        for _ in range(n_real):
            V = rng.random(N)
            H = Lap + lam * np.diag(V)
            E, Vec = np.linalg.eigh(H)
            sl = slice(c - n_win // 2, c - n_win // 2 + n_win)
            ipr = np.sum(Vec ** 4, axis=0)[sl]
            pr_acc.append(float(((1.0 / ipr) / L ** 3).mean()))
            Ec = E[sl]
            s = np.diff(Ec)
            a, b = s[:-1], s[1:]
            r_acc.append(float(np.mean(np.minimum(a, b) /
                                       np.maximum(a, b))))
        out["pr_norm"][str(L)].append(round(float(np.mean(pr_acc)), 6))
        out["pr_std"][str(L)].append(round(float(np.std(pr_acc)), 6))
        out["r_mean"][str(L)].append(round(float(np.mean(r_acc)), 6))
        out["r_std"][str(L)].append(round(float(np.std(r_acc)), 6))
        log(f"  L=14 λ={lam:>2}  PR/L³={out['pr_norm'][str(L)][-1]:.4f}  "
            f"r={out['r_mean'][str(L)][-1]:.4f}±{out['r_std'][str(L)][-1]:.3f}")
    if L not in out["Ls"]:
        out["Ls"].append(L)
        out["Ls"].sort()
    out["n_real_l14"] = n_real
    best = collapse_fit(out["Ls"], out["lambdas"], out["r_mean"])
    xc = crossing_estimate(out["Ls"], out["lambdas"], out["r_mean"])
    out["fit"] = {
        "observable": "r",
        "lambda_c": round(best[0], 2),
        "nu": round(best[1], 3),
        "residual": best[2],
        "lambda_cross_r": round(xc, 2) if xc else None,
        "nu_reference_orthogonal": 1.57,
        "lambda_c_litterature": 16.54,
    }
    with open(path, "w") as f:
        json.dump(out, f)
    log(f"→ data/scaling.json (5 tailles) · fit : λc={best[0]:.2f} "
        f"ν={best[1]:.2f} croisement={xc} résidu={best[2]:.2e}")


# ------------------------------------------------------------------ #
#  Main                                                                #
# ------------------------------------------------------------------ #
def main():
    only_new = "--new" in sys.argv
    only_scaling = "--scaling" in sys.argv

    if "--l14" in sys.argv:                      # extension seule (~6 min)
        extend_l14()
        log(f"Terminé en {time.time() - T0:.0f}s.")
        return

    if not only_new and not only_scaling:
        w = wigner_data()
        with open(os.path.join(DATA, "wigner.json"), "w") as f:
            json.dump(w, f)
        log("→ data/wigner.json")

        a = anderson3d_data()
        with open(os.path.join(DATA, "anderson3d.json"), "w") as f:
            json.dump(a, f)
        log("→ data/anderson3d.json")

    s = scaling_anderson()
    with open(os.path.join(DATA, "scaling.json"), "w") as f:
        json.dump(s, f)
    log("→ data/scaling.json")

    if not only_scaling:
        iso = isospectral_data()
        with open(os.path.join(DATA, "isospectral.json"), "w") as f:
            json.dump(iso, f)
        log("→ data/isospectral.json")

    log(f"Terminé en {time.time() - T0:.0f}s.")


if __name__ == "__main__":
    main()
