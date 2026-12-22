#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sim_h6_sr.py — Verrou H6 : bornes de Sieber–Richter uniformes (paires ET triplets).

Question (GBGS-β, flèches V2/V5) : les différences d'actions entre orbites
périodiques vérifient-elles des bornes UNIFORMES en complexité :
    #paires   |ΔS| < δ   ≤  C  · δ · N(L)      (C indépendant de L)
    #triplets span < δ    ≤  C' · δ² · N(L)    (deux contraintes)
et y a-t-il un EXCÈS de coincidences au-delà du modèle structuré (signature SR) ?

Méthode
  1. énumération exacte (data/orbits_stade.json) + validation géométrique
     (réflexion spéculaire vérifiée à 3e-10, cf. journal) ;
  2. quotient par la symétrie D2 (dégénérescences triviales retirées) ;
  3. modèle nul STRUCTURÉ : densité lissée (KDE) par période n — le nul
     contrôle le clustering par période, sinon l'excès est artefact ;
  4. N2(δ), N3(δ) exacts (deux pointeurs) + z-scores vs nul structuré ;
  5. uniformité : ratio mesuré/nul pour des fenêtres L ≤ Lmax croissantes ;
  6. statistique des actions dépliées localement : P(s), r vs GOE/Poisson ;
  7. tests géométriques : croisement quasi-tangential ↔ partenaire proche ;
     distance d'édition des mots (paires proches vs au hasard).

Usage : python3 sim_h6_sr.py        (≈ 30 s, requis : numpy)
"""
import json
import os
import time

import numpy as np

import billard
from sim_h6_sr_lib import d2_key, lev, cyclic_edit, local_unfold, kde_sample

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
T0 = time.time()


def log(m):
    print(f"[h6] {m}  ({time.time()-T0:.0f}s)", flush=True)


def main():
    raw = json.load(open(os.path.join(DATA, "orbits_stade.json")))
    orbits = [o for o in raw["orbits"] if not o["degen"]]
    log(f"{len(orbits)} orbites brutes (familles dégénérées exclues)")

    # ---- 1. quotient D2 ---------------------------------------------------
    classes = {}
    for o in orbits:
        k = d2_key(o["pts"])
        if k not in classes:
            classes[k] = o
    orbs = list(classes.values())
    log(f"{len(orbs)} orbites modulo symétrie D2 "
        f"({len(orbits) - len(orbs)} images symétriques retirées)")

    L = np.array([o["L"] for o in orbs])
    words = [tuple(o["murs"]) for o in orbs]
    periods = np.array([o["n"] for o in orbs])
    N = len(L)
    Ls = np.sort(L)

    # ---- 2. entropie topologique (comptes n ≤ 8 : énumération complète) ---
    ns_all = sorted(int(k) for k in raw["counts"])
    ns_fit = [n for n in ns_all if n <= 8]
    cnt = np.array([int(np.sum(periods == n)) for n in ns_fit], float)
    A = np.vstack([ns_fit, np.ones(len(ns_fit))]).T
    y = np.log(cnt * np.array(ns_fit))
    h, lnC = np.linalg.lstsq(A, y, rcond=None)[0]
    r2 = 1 - np.sum((y - A @ np.array([h, lnC])) ** 2) / np.sum((y - y.mean()) ** 2)
    log(f"h_top mesuré = {h:.4f} (fit ln(N_n·n), n≤8, R²={r2:.4f})")

    # ---- 3. modèle nul structuré (KDE par période) ------------------------
    def sample_null(rng, src_L=L, src_p=periods, bw_factor=1.0):
        out = []
        for n in np.unique(src_p):
            Ln = src_L[src_p == n]
            if len(Ln) >= 3:
                out.append(kde_sample(rng, Ln, len(Ln), bw_factor=bw_factor))
            else:
                out.append(rng.choice(Ln, len(Ln), replace=True))
        return np.sort(np.concatenate(out))

    # ---- 4. comptages exacts ---------------------------------------------
    def counts_delta(Lx, deltas):
        s = np.sort(np.asarray(Lx, float))
        n2, n3 = [], []
        for d in deltas:
            m = np.searchsorted(s, s + d, side="left") - np.arange(len(s)) - 1
            n2.append(int(np.sum(np.maximum(m, 0))))
            n3.append(int(np.sum(np.maximum(m, 0) * np.maximum(m - 1, 0) // 2)))
        return np.array(n2), np.array(n3)

    deltas = np.array([0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6])
    n2, n3 = counts_delta(L, deltas)

    rng = np.random.default_rng(7)
    n_rep = 300
    N2n = np.zeros((n_rep, len(deltas)))
    N3n = np.zeros((n_rep, len(deltas)))
    for i in range(n_rep):
        N2n[i], N3n[i] = counts_delta(sample_null(rng), deltas)
    n2_mean, n2_sd = N2n.mean(0), N2n.std(0)
    n3_mean, n3_sd = N3n.mean(0), N3n.std(0)
    z2 = (n2 - n2_mean) / np.maximum(n2_sd, 1e-9)
    z3 = (n3 - n3_mean) / np.maximum(n3_sd, 1e-9)
    log("N2 mesuré : " + " ".join(str(int(v)) for v in n2))
    log("N2 nul    : " + " ".join(f"{v:.0f}" for v in n2_mean))
    log("z(N2)     : " + " ".join(f"{v:.1f}" for v in z2))
    log("z(N3)     : " + " ".join(f"{v:.1f}" for v in z3))

    # sensibilité au bande KDE (le z doit être robuste)
    sens = []
    for f in (0.5, 1.0, 2.0):
        nn = np.zeros((120, len(deltas)))
        for i in range(120):
            nn[i] = counts_delta(sample_null(rng, bw_factor=f), deltas)[0]
        z_f = (n2 - nn.mean(0)) / np.maximum(nn.std(0), 1e-9)
        sens.append({"bw_factor": f, "z_delta_0.05": float(z_f[2]),
                     "z_delta_0.1": float(z_f[3]), "z_delta_0.4": float(z_f[5])})
        log(f"  sensib. bande ×{f}: z(δ=0.05)={z_f[2]:.1f}  z(δ=0.1)={z_f[3]:.1f}  "
            f"z(δ=0.4)={z_f[5]:.1f}")

    # ---- 5. uniformité en L ----------------------------------------------
    uni = []
    d0 = 0.1
    for Nt in (50, 100, 200, 300, 400, N):
        Lmax = float(np.sort(L)[min(Nt, N) - 1])
        m = L <= Lmax
        Nm = int(m.sum())
        if Nm < 30:
            continue
        s = np.sort(L[m]); pm = periods[m]
        mm = np.searchsorted(s, s + d0, side="left") - np.arange(Nm) - 1
        N2 = int(np.sum(np.maximum(mm, 0)))
        N3 = int(np.sum(np.maximum(mm, 0) * np.maximum(mm - 1, 0) // 2))
        rng_w = np.random.default_rng(123 + Nt)
        n2w, n3w = [], []
        for _ in range(200):
            a, b = counts_delta(sample_null(rng_w, L[m], pm), [d0])
            n2w.append(a[0]); n3w.append(b[0])
        n2w = np.array(n2w, float); n3w = np.array(n3w, float)
        uni.append({"N": Nm, "Lmax": round(Lmax, 3), "N2": N2, "N3": N3,
                    "N2_null": float(n2w.mean()), "N2_ratio": float(N2 / max(n2w.mean(), 1e-9)),
                    "N2_z": float((N2 - n2w.mean()) / max(n2w.std(), 1e-9)),
                    "N3_ratio": float(N3 / max(n3w.mean(), 1e-9)),
                    "N3_z": float((N3 - n3w.mean()) / max(n3w.std(), 1e-9))})
        log(f"  N≤{Nm:3d} (L≤{Lmax:5.2f}) : N2={N2:5d} nul={n2w.mean():7.1f} "
            f"ratio={N2/max(n2w.mean(),1e-9):.2f} (z={uni[-1]['N2_z']:+.1f})  "
            f"N3 ratio={N3/max(n3w.mean(),1e-9):.2f}")

    # ---- 6. actions dépliées (dépliage local) -----------------------------
    E = local_unfold(Ls, k=41, deg=3)
    sp = np.diff(E)
    sp = sp[sp > 0]
    sp = sp / sp.mean()
    a, b = sp[:-1], sp[1:]
    r_val = float(np.mean(np.minimum(a, b) / np.maximum(a, b)))
    bins = np.linspace(0, 4, 61)
    hist, _ = np.histogram(sp, bins=bins, density=True)
    c = 0.5 * (bins[:-1] + bins[1:])
    log(f"r(actions dépliées) = {r_val:.4f}  (GOE 0.5307 / Poisson 0.3863)")

    # ---- 7a. croisements ↔ partenaire proche -----------------------------
    cross = []
    for o in orbs:
        cs = billard.self_cross(np.array(o["pts"]))
        cross.append(min((x[2] for x in cs), default=None))
    cross = np.array([np.nan if cc is None else cc for cc in cross], float)

    D = np.abs(L[:, None] - L[None, :])
    np.fill_diagonal(D, np.inf)
    dmin = D.min(1)

    # test de rang (Mann–Whitney) croisés vs non croisés
    has = ~np.isnan(cross)
    if has.sum() > 5 and (~has).sum() > 5:
        allv = np.concatenate([dmin[has], dmin[~has]])
        ranks = allv.argsort().argsort().astype(float) + 1
        n1, n2_ = int(has.sum()), int((~has).sum())
        U = ranks[:n1].sum() - n1 * (n1 + 1) / 2
        mu = n1 * n2_ / 2
        sd = np.sqrt(n1 * n2_ * (n1 + n2_ + 1) / 12)
        z_cross = float((U - mu) / sd)
    else:
        z_cross = None
    log(f"croisés (n={int(has.sum())}) médiane ΔSmin={np.median(dmin[has]):.4f} vs "
        f"non croisés (n={int((~has).sum())}) {np.median(dmin[~has]):.4f}  z={z_cross}")

    edge = [0, 10, 20, 40, 70, 91]
    lab = ["<10°", "10–20°", "20–40°", "40–70°", ">70°/aucun"]
    bins_cross, n_cross, med_d = [], [], []
    for i in range(len(edge) - 1):
        if i < 4:
            m = (cross >= edge[i]) & (cross < edge[i + 1])
        else:
            m = np.isnan(cross) | (cross >= edge[i])
        if m.sum() == 0:
            continue
        bins_cross.append(lab[i]); n_cross.append(int(m.sum()))
        med_d.append(float(np.median(dmin[m])))
        log(f"  croisement {lab[i]:>12}: n={int(m.sum()):4d}  "
            f"médiane |ΔS|min = {np.median(dmin[m]):.4f}")

    ok = ~np.isnan(cross)
    sp_cor = (float(np.corrcoef(cross[ok].argsort().argsort(),
                                dmin[ok].argsort().argsort())[0, 1])
              if ok.sum() > 5 else None)

    # ---- 7b. édition des mots --------------------------------------------
    order = np.argsort(L)
    near, seen_pairs = [], set()
    for i in order:
        j = int(np.argmin(np.where(np.arange(N) == i, np.inf, D[i])))
        key = (min(i, j), max(i, j))
        if key not in seen_pairs and D[i, j] < 0.2:
            seen_pairs.add(key); near.append(key)
        if len(near) >= 400:
            break
    rr = np.random.default_rng(11)
    rand_pairs = []
    while len(rand_pairs) < 400:
        i, j = int(rr.integers(N)), int(rr.integers(N))
        if i != j:
            rand_pairs.append((min(i, j), max(i, j)))
    ed_near = [cyclic_edit(words[i], words[j]) for i, j in near]
    ed_rand = [cyclic_edit(words[i], words[j]) for i, j in rand_pairs]
    z_ed = float((np.mean(ed_near) - np.mean(ed_rand)) /
                 np.sqrt(np.var(ed_near) / len(ed_near) + np.var(ed_rand) / len(ed_rand)))
    log(f"édition moyenne : proches {np.mean(ed_near):.2f} vs hasard "
        f"{np.mean(ed_rand):.2f} (z={z_ed:.1f})")

    out = {
        "meta": {"systeme": "billard du stade", "n_orbits_brutes": len(orbits),
                 "n_orbits": N, "quotient": "D2 (symétries x,y)",
                 "complet_jusqua": 8,
                 "validation": "réflexion spéculaire 693/693 à 3e-10 ; miroirs = points fixes"},
        "counts": {"n": ns_all,
                   "N": [int(np.sum(periods == n)) for n in ns_all],
                   "h_fit": float(h), "h_r2": float(r2)},
        "pairs": {"delta": deltas.tolist(), "n2": n2.tolist(),
                  "n2_null": n2_mean.tolist(), "n2_null_sd": n2_sd.tolist(),
                  "z": z2.tolist(), "bandwidth_sensitivity": sens},
        "triplets": {"delta": deltas.tolist(), "n3": n3.tolist(),
                     "n3_null": n3_mean.tolist(), "n3_null_sd": n3_sd.tolist(),
                     "z": z3.tolist()},
        "uniformity": uni,
        "actions": {"bins": c.tolist(), "hist": hist.tolist(),
                    "r": r_val, "r_goe": 0.5307, "r_poisson": 0.3863,
                    "n_spacings": int(len(sp))},
        "crossings": {"bins": bins_cross, "n": n_cross, "median_dS": med_d,
                      "z_mannwhitney": z_cross, "spearman": sp_cor,
                      "n_has_cross": int(has.sum()), "n_no_cross": int((~has).sum()),
                      "median_has": float(np.median(dmin[has])) if has.sum() else None,
                      "median_none": float(np.median(dmin[~has])) if (~has).sum() else None,
                      "scatter_angle": [float(x) for x in cross[ok]],
                      "scatter_dS": [float(x) for x in dmin[ok]]},
        "words": {"edit_near": ed_near, "edit_rand": ed_rand,
                  "edit_near_mean": float(np.mean(ed_near)),
                  "edit_rand_mean": float(np.mean(ed_rand)), "z": z_ed},
    }
    path = os.path.join(DATA, "h6_sr.json")
    json.dump(out, open(path, "w"))
    log(f"écrit {path} ({os.path.getsize(path)//1024} ko)")


if __name__ == "__main__":
    main()
