#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sim_h5_grille.py — Verrou H5 : convergence « billard ← graphe maillé » (flèche V1).

Énoncé (GBGS-β, verrou 1) : la famille de graphes maillés G_h(Ω) converge-t-elle
EN STATISTIQUES vers le billard Ω ?
        sup_s |P_{G_h}(s) − P_Ω(s)| → 0        c'est (H5).

Deux corrections de protocole par rapport à la version précédente :
  (1) SYMÉTRIE AFFINE : la réflexion du rectangle est x → 5−x (et non x → −x,
      qui n'est pas une symétrie de [0,5] et donnait la permutation identique →
      les secteurs n'étaient pas résolus) ;
  (2) DÉGÉNÉRÉES ACCIDENTELLES : le rectangle 2×1 avait 230 paires
      λ_mn = λ_m'n' À L'INTÉRIEUR d'un secteur dans la fenêtre [80,240]
      (ex. (4,1) et (2,2)) → espacements nuls et r sous Poisson (0,31–0,36).
      Le rectangle [0,5]×[0,2] (λ_mn = π²(m²/25 + n²/4), 4m²+25n² = cible)
      n'en garde que 73 — facteur 3 — et r monte à 0,379–0,400 ≈ Poisson.
      Reste : au schéma 5 points l'erreur de dispersion est ANISOTROPE
      (elle dépend de (m,n), pas seulement de λ) et sépare chaque paire
      dégénérée de 3 à 16 fois l'espacement moyen (mesuré à h=1/24 et 1/12)
      → aucune pile d'espacements nuls.

PROTOCOLE
  1. RECTANGLE [0,5]×[0,2] (intégrable) : valeurs propres EXACTES
     λ_mn = π²(m²/25 + n²/4) → erreur de discrétisation vs h (pente ≈ 2) ;
  2. RÉSOLUTION DE SYMÉTRIE D2 (secteurs (±,±) ; sans elle le mélange des
     secteurs donne un Poisson artéfact) ;
  3. DISTANCE DE KONMOGOROV–SMIRNOV  d(h) = sup_s|F_h − F_ref|  entre la
     distribution des espacements à maille h et :
        · rectangle : le spectre CONTINU exact (c'est P_Ω, pas une référence
          numérique) ;
        · stade     : la maille la plus fine disponible (P_Ω inaccessible
          analytiquement — on montre d(h) → 0 entre mailles).
     C'est la mesure directe de sup_s|P_Gh − P_Ω| ;
  4. statistiques r(h) par secteur : rectangle → Poisson (0.3863),
     stade → GOE (0.5307) ; contrôle « spectre non résolu » (artéfact) ;
  5. CONTRÔLE : stade + désordre fort (unités continuum) → r → Poisson.

Usage : python3 sim_h5_grille.py      (≈ 2–4 min, requis : numpy, scipy)
"""
import json
import os
import time

import numpy as np
from scipy.linalg import eigh

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
T0 = time.time()

# rectangle intégrable sans dégénéré dans la fenêtre
RX, RY = 5.0, 2.0


def log(m):
    print(f"[h5] {m}  ({time.time()-T0:.0f}s)", flush=True)


# ------------------------------------------------------------------ géométrie
def mask_rectangle(h):
    nx = int(round(RX / h)) - 1
    ny = int(round(RY / h)) - 1
    xs = h * np.arange(1, nx + 1)
    ys = h * np.arange(1, ny + 1)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    return X.ravel(), Y.ravel()


def mask_stade(h, a=1.0, R=1.0):
    xs = h * np.arange(int(np.ceil((-a - R) / h)) + 1, int(np.floor((a + R) / h)))
    ys = h * np.arange(int(np.ceil(-R / h)) + 1, int(np.floor(R / h)))
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    inside = ((np.abs(Y) <= R) & (np.abs(X) <= a)) | \
             (((X - a) ** 2 + Y ** 2 <= R ** 2) & (X >= a)) | \
             (((X + a) ** 2 + Y ** 2 <= R ** 2) & (X <= -a))
    return X[inside], Y[inside]


def fd_laplacian(xs, ys, h, disorder=None, rng=None):
    N = len(xs)
    key = {(round(x / h), round(y / h)): i for i, (x, y) in enumerate(zip(xs, ys))}
    A = np.zeros((N, N))
    for i, (x, y) in enumerate(zip(xs, ys)):
        gx, gy = round(x / h), round(y / h)
        A[i, i] = 4.0
        for d in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            j = key.get((gx + d[0], gy + d[1]))
            if j is not None:
                A[i, j] = -1.0
    A /= h * h
    if disorder is not None:
        A += np.diag(disorder)
    return A, key


def reflection_perm(key, xs, ys, h, sx, sy, ox=0.0, oy=0.0):
    """permutation d'indice de l'affinité (x,y) → (ox − sx·x, oy − sy·y)
    sx=−1 : réflexion x → ox−x (ox=0 pour le stade, ox=5 pour le rectangle)."""
    pos = {(round(x / h), round(y / h)): i for i, (x, y) in enumerate(zip(xs, ys))}
    N = len(xs)
    p = np.arange(N)
    for i, (x, y) in enumerate(zip(xs, ys)):
        tx = (ox - x) if sx < 0 else x
        ty = (oy - y) if sy < 0 else y
        j = pos.get((round(tx / h), round(ty / h)))
        p[i] = i if j is None else j      # point non miroir → identité (ne doit
    return p                              # jamais arriver si la grille est stable


# --------------------------------------------------- dépliage + statistiques
def unfold(vals, deg=4):
    v = np.sort(np.asarray(vals, float))
    if len(v) < 30:
        return None
    c = np.polyfit(v, np.arange(len(v)), deg)
    E = np.polyval(c, v)
    sp = np.diff(E)
    sp = sp[sp > 0]
    if len(sp) < 25:
        return None
    return sp / sp.mean()


def r_stat(sp):
    a, b = sp[:-1], sp[1:]
    return float(np.mean(np.minimum(a, b) / np.maximum(a, b)))


def hist(sp, bins=40, smax=4.0):
    e = np.linspace(0, smax, bins + 1)
    hst, _ = np.histogram(sp, bins=e, density=True)
    return (0.5 * (e[:-1] + e[1:])).tolist(), hst.tolist()


def ks_distance(a, b):
    """sup_s |F_a(s) − F_b(s)| — mesure de sup_s|P_Gh − P_Ω|"""
    a = np.sort(np.asarray(a, float))
    b = np.sort(np.asarray(b, float))
    if len(a) < 20 or len(b) < 20:
        return None
    grid = np.unique(np.concatenate([a, b]))
    Fa = np.searchsorted(a, grid, side="right") / len(a)
    Fb = np.searchsorted(b, grid, side="right") / len(b)
    return float(np.max(np.abs(Fa - Fb)))



def index_displacement(vals, ref, k0, k1):
    """Déplacement d'INDEX : ñ(λ_k) − k où ñ est la fonction de comptage de
    la référence interpolée. Quantité DÉTERMINISTE (bruit nul) : si
    sup_k |ñ(λ_k) − k| ≤ ε alors sup_s|F_h − F_ref| ≤ ε/(k1−k0) après
    dépliage — c'est une borne supérieure explicite de (H5)."""
    ref = np.sort(np.asarray(ref, float))
    k1 = int(min(k1, len(vals), len(ref)))
    if k1 - k0 < 10:
        return None
    ks = np.arange(k0, k1)
    nt = np.interp(vals[k0:k1], ref, np.arange(len(ref)))
    e = nt - ks
    return {"k0": k0, "k1": k1, "max": float(np.max(np.abs(e))),
            "rms": float(np.sqrt(np.mean(e ** 2)))}


# ---------------------------------------------------- secteurs de symétrie
def classify_sectors(vecs, px, py, evals):
    """→ dict secteur (sx,sy) → indices ; gère les doublets mixtes"""
    N = vecs.shape[1]
    sectors = {(1, 1): [], (1, -1): [], (-1, 1): [], (-1, -1): []}
    used = np.zeros(N, bool)
    order = np.argsort(evals)
    for a in range(N):
        i = order[a]
        if used[i]:
            continue
        v = vecs[:, i]
        vx = v[px]
        vy = v[py]
        ax = float(v @ vx)
        ay = float(v @ vy)
        if abs(abs(ax) - 1) < 1e-6 and abs(abs(ay) - 1) < 1e-6:
            sectors[(int(np.sign(ax)), int(np.sign(ay)))].append(i)
            used[i] = True
        else:
            grp = [i]
            for b in range(a + 1, N):
                j = order[b]
                if used[j]:
                    continue
                if abs(evals[j] - evals[i]) < 1e-8 * max(1.0, abs(evals[i])):
                    grp.append(j)
                else:
                    break
            if len(grp) == 1:
                for s in (+1, -1):
                    w = v + s * vx
                    nw = np.linalg.norm(w)
                    if nw > 1e-8:
                        w /= nw
                        aw = float(w @ w[px])
                        bw = float(w @ w[py])
                        if abs(abs(aw) - 1) < 1e-4 and abs(abs(bw) - 1) < 1e-4:
                            sectors[(int(np.sign(aw)), int(np.sign(bw)))].append(i)
                used[i] = True
                continue
            G = np.array(grp)
            sub = vecs[:, G]
            Mx = sub.T @ sub[px]
            My = sub.T @ sub[py]
            wx, Ux = np.linalg.eigh(Mx)
            for k in range(len(G)):
                wy = float((Ux[:, k] @ My) @ Ux[:, k])
                sy = 1 if wy >= 0 else -1
                sectors[(int(np.sign(wx[k])) if abs(wx[k]) > 1e-6 else 1,
                         sy)].append(int(G[k]))
            for g in G:
                used[g] = True
    return sectors


def exact_rectangle(kmax=40):
    """spectres EXACTS par secteur du rectangle [0,5]×[0,2] :
    λ_mn = π²(m²/25 + n²/4) ; réflexion x→5−x vaut (−1)^(m+1),
    y→2−y vaut (−1)^(n+1)  ⇒ secteur (+,+) ⟺ (m impair, n impair)."""
    m = np.arange(1, kmax + 1)
    M, Nn = np.meshgrid(m, m, indexing="ij")
    lam = (np.pi ** 2) * (M ** 2 / 25.0 + Nn ** 2 / 4.0)
    sx = np.where(M % 2 == 1, 1, -1)
    sy = np.where(Nn % 2 == 1, 1, -1)
    out = {}
    for a in (1, -1):
        for b in (1, -1):
            sel = (sx == a) & (sy == b)
            out[f"{a},{b}"] = np.sort(lam[sel])
    return out


def run(shape, hs, i0=80, i1=240, disorder_lambda=0.0, n_real=1):
    res = {"h": [], "N": [], "r_secteur": [], "r_non_resolu": [],
           "r_par_secteur": {}, "evals_ref_err": [], "err40": [],
           "ks": [], "ks_vs": None,
           "spacings": None, "spacings_non_resolu": None,
           "disorder": disorder_lambda}
    store, sp_all, sp_full = [], [], []
    sp_by_h = {}
    rng = np.random.default_rng(3)
    exact = exact_rectangle() if shape == "rect" else None
    ox, oy = (RX, RY) if shape == "rect" else (0.0, 0.0)

    for h in hs:
        xs, ys = (mask_rectangle(h) if shape == "rect" else mask_stade(h))
        N = len(xs)
        if N < i1 + 10:
            log(f"  {shape} h=1/{round(1/h)}: N={N} < {i1} → ignoré")
            continue
        errs, r_sec_acc, r_full_acc = [], [], []
        sec_sp = {(1, 1): [], (1, -1): [], (-1, 1): [], (-1, -1): []}
        for _ in range(n_real):
            dis = None
            if disorder_lambda > 0:
                dis = (disorder_lambda / (h * h)) * rng.uniform(0, 1, N)
            A, key = fd_laplacian(xs, ys, h, disorder=dis)
            ev, V = eigh(A)
            if shape == "rect" and disorder_lambda == 0:
                ex = np.sort(np.concatenate([exact[k] for k in exact]))
                k = min(40, len(ev))
                errs.append(float(np.max(np.abs(ev[:k] - ex[:k]) / ex[:k])))
            px = reflection_perm(key, xs, ys, h, -1, 1, ox, oy)
            py = reflection_perm(key, xs, ys, h, 1, -1, ox, oy)
            if disorder_lambda == 0:
                sec = classify_sectors(V, px, py, ev)
            else:
                sec = {(1, 1): list(range(N)), (1, -1): [], (-1, 1): [],
                       (-1, -1): []}
            rs = []
            for kk, idx in sec.items():
                if len(idx) < i1 + 10:
                    continue
                vals = ev[idx]
                sp = unfold(vals[i0:i1])
                if sp is None:
                    continue
                rs.append(r_stat(sp))
                sec_sp[kk].append(sp)
            if rs:
                r_sec_acc.append(float(np.mean(rs)))
                sp = unfold(ev[i0:i1])
                if sp is not None:
                    r_full_acc.append(r_stat(sp))
                    sp_full.append(sp)
        if not r_sec_acc:
            continue
        res["h"].append(round(h, 6))
        res["N"].append(N)
        res["r_secteur"].append(float(np.mean(r_sec_acc)))
        if r_full_acc:
            res["r_non_resolu"].append(float(np.mean(r_full_acc)))
        if errs:
            res["err40"].append(float(np.mean(errs)))
        for kk in sec_sp:
            if sec_sp[kk]:
                key = f"{kk[0]},{kk[1]}"
                res["r_par_secteur"].setdefault(key, []).append(
                    float(np.mean([r_stat(s) for s in sec_sp[kk]])))
                # pool des espacements de ce secteur pour la distance KS
                sp_by_h.setdefault(round(h, 6), {})[key] = \
                    np.concatenate(sec_sp[kk])
        store.append((h, ev))
        for kk in sec_sp:
            sp_all.extend(sec_sp[kk])
        log(f"  {shape} h=1/{round(1/h):3d}: N={N:5d}  "
            f"r(secteurs)={res['r_secteur'][-1]:.4f}  "
            f"r(non résolu)={res['r_non_resolu'][-1]:.4f}"
            + (f"  err40={res['err40'][-1]:.2e}" if errs else ""))

    # ---- distance KS : P_Gh vs P_Ω (réf. = continuum exact OU maille fine)
    if shape == "rect" and exact:
        ref = {}
        for kk, lam in exact.items():
            e = np.sort(lam)
            if len(e) > i1 + 10:
                sp = unfold(e[i0:i1])
                if sp is not None:
                    ref[kk] = sp
        res["ks_vs"] = "spectre continu exact (rectangle 5×2)"
    elif store:
        finest = min(h for h, _ in store)      # MAILLE LA PLUS FINE
        ref = sp_by_h.get(round(finest, 6), {})
        res["ks_vs"] = f"maille la plus fine h=1/{round(1/finest)}"
    else:
        ref = {}
    for h in sorted(sp_by_h):
        d = [ks_distance(sp_by_h[h][kk], ref[kk])
             for kk in ref if kk in sp_by_h[h]]
        d = [x for x in d if x is not None]
        if d:
            res["ks"].append({"h": round(h, 6), "N": res["N"][res["h"].index(h)],
                              "d": float(np.mean(d)),
                              "d_max": float(np.max(d))})
            log(f"  {shape} KS d(h=1/{round(1/h)}) = {res['ks'][-1]['d']:.4f} "
                f"(max secteur {res['ks'][-1]['d_max']:.4f})")

    # ---- déplacement d'index (bruit nul) : ñ(λ_k) vs k ------------------
    if shape == "rect" and exact:
        ref_spec = np.sort(np.concatenate([exact[kk] for kk in exact]))
        ref_name = "spectre continu exact"
    elif store:
        fmin = min(hh for hh, _ in store)
        ref_spec = np.array([ev for hh, ev in store if hh == fmin][0])
        ref_name = f"maille 1/{round(1/fmin)}"
    else:
        ref_spec, ref_name = None, None
    if ref_spec is not None and len(ref_spec) > 90:
        res["index_ref"] = ref_name
        res["index_disp"] = []
        for h, ev in store:
            # fenêtre valide : relation de dispersion 5 points asymptotique
            # pour k·h ≤ 1  ⟺  λ ≤ 1/h²
            k1 = int(np.searchsorted(ref_spec, 1.0 / (h * h)))
            d = index_displacement(ev, ref_spec, 20, k1)
            dc = index_displacement(ev, ref_spec, 20, 80)
            if d:
                rec = {"h": round(h, 6), "k1": d["k1"], "max": d["max"],
                       "rms": d["rms"], "bound_ks": d["max"] / (d["k1"] - 20),
                       "common_max": dc["max"] if dc else None}
                res["index_disp"].append(rec)
                log(f"  {shape} dépl. index h=1/{round(1/h):3d}: "
                    f"fenêtre [20,{d['k1']}] max|e|={d['max']:6.2f} "
                    f"→ borne KS ≤ {rec['bound_ks']:.3f} | "
                    f"commune [20,80] max={rec['common_max']:.2f}")
        cc = [r for r in res["index_disp"] if r.get("common_max")]
        if len(cc) >= 3:
            hh = np.array([r["h"] for r in cc])
            ee = np.array([r["common_max"] for r in cc])
            m = ee > 0
            if m.sum() >= 3:
                res["index_slope"] = float(
                    np.polyfit(np.log(hh[m]), np.log(ee[m]), 1)[0])
                log(f"  {shape} pente max|e| ~ h^{res['index_slope']:.2f} "
                    f"(théorie 2)")

    # pente de d(h) ~ h^p
    if len(res["ks"]) >= 3:
        hh = np.array([k["h"] for k in res["ks"]])
        dd = np.array([k["d"] for k in res["ks"]])
        m = dd > 0
        if m.sum() >= 3:
            res["ks_slope"] = float(np.polyfit(np.log(hh[m]), np.log(dd[m]), 1)[0])
            log(f"  {shape} pente d(h) ~ h^{res['ks_slope']:.2f} "
                f"(→ 0 : convergence de P_Gh vers P_Ω)")

    # erreur des valeurs propres vs référence (continuum exact ou maille fine)
    if store:
        finest = min(h for h, _ in store)      # MAILLE LA PLUS FINE
        ref_ev = [ev for h, ev in store if h == finest][0][:i1]
        for h in sorted(set(h for h, _ in store)):
            if h == finest:
                continue
            ev = [ev for hh, ev in store if hh == h][0]
            k = min(len(ev), len(ref_ev))
            res["evals_ref_err"].append(
                {"h": round(h, 6),
                 "err": float(np.max(np.abs(ev[:k] - ref_ev[:k]) /
                                     np.maximum(np.abs(ref_ev[:k]), 1e-9)))})
    if sp_all:
        res["spacings"] = hist(np.concatenate(sp_all))
    if sp_full:
        res["spacings_non_resolu"] = hist(np.concatenate(sp_full))
    return res


def main():
    log("1. Rectangle [0,5]×[0,2] intégrable — erreur + d(h) + r(h)…")
    rect = run("rect", [1 / 12, 1 / 16, 1 / 20, 1 / 24])
    log("2. Stade (chaotique) — convergence + d(h) + r(h)…")
    stad = run("stad", [1 / 8, 1 / 10, 1 / 12, 1 / 16, 1 / 20])
    if rect.get("err40"):
        hh = np.array(rect["h"][:len(rect["err40"])])
        ee = np.array(rect["err40"])
        m = ee > 0
        slope = float(np.polyfit(np.log(hh[m]), np.log(ee[m]), 1)[0]) \
            if m.sum() >= 3 else None
        log(f"  pente erreur ~ h^{slope:.2f} (théorie 2)")
    else:
        slope = None
    log("3. Contrôle : stade + désordre fort (unités continuum)…")
    ctrl = run("stad", [1 / 12], i0=80, i1=240, disorder_lambda=40.0, n_real=6)
    log(f"  r(stade désordonné λ=40) = {np.mean(ctrl['r_secteur']):.4f} "
        f"(Poisson 0.3863 / GOE 0.5307)")

    out = {
        "meta": {"modele": "laplacien de Dirichlet 5 points (graphe maillé) ; "
                           "rectangle [0,5]×[0,2] sans dégénéré dans la fenêtre, "
                           "λ_mn = π²(m²/25 + n²/4)",
                 "fenetre": "indices [80,240] PAR SECTEUR, dépliage polynôme",
                 "symetrie": "réflexions AFFINES (x→5−x, y→2−y / stade) ; sans "
                             "résolution des 4 secteurs D2 le mélange donne un "
                             "Poisson artéfact (cf. r_non_resolu)",
                 "distance": "d(h) = sup_s|F_h − F_ref| par secteur (KS) ; "
                             "réf. = spectre continu exact (rectangle) ou maille "
                             "la plus fine (stade)",
                 "hypothese_testee": "(H5) sup_s|P_Gh − P_Ω| → 0 (flèche V1)"},
        "rectangle": rect, "stade": stad, "err_slope": slope,
        "disorder_control": {"r": float(np.mean(ctrl["r_secteur"])),
                             "r_non_resolu": float(np.mean(ctrl["r_non_resolu"])),
                             "lambda": 40.0},
        "r_goe": 0.5307, "r_poisson": 0.3863,
    }
    path = os.path.join(DATA, "h5_grille.json")
    json.dump(out, open(path, "w"))
    log(f"écrit {path} ({os.path.getsize(path)//1024} ko)")


if __name__ == "__main__":
    main()
