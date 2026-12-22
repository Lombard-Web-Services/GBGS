#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sim_r2_cible.py — Vérification de la CIBLE de corrélation à deux points de GBGS-β.

La note GBGS-β §1 pose, pour la classe β,
        R_2^{(β)}(s) = 1 - ( sin(πβs) / (πβs) )^2 .
La voie P2 (Lemme 2) calcule que la contribution diagonale vaut 1 (Poisson) et que
les paires de Sieber-Richter ajoutent exactement -sinc^2(πs).  Reste à savoir si
cette cible est bien la corrélation de l'ensemble correspondant :

  β = 2 (GUE) : noyau sin — R_2 exact = 1 - sinc^2(πs)  → contrôle de l'estimateur ;
  β = 1 (GOE) : statistique NON déterminante (Pfaffienne) — R_2 exact ≠ forme sin ;
  β = 0 (Poisson) : R_2 ≡ 1.

PROTOCOLE
  1. matrices GOE / GUE de taille N (graine fixe), dépliage par la densité de Weyl
     lissée (ajustement polynomial de l'indice en fonction de l'énergie) ;
  2. estimateur de R_2 :  R_2(s) ≈ #{i<j : |x_i - x_j| ∈ [s-Δ/2, s+Δ/2]} / (L Δ),
     L = longueur de la fenêtre en unités d'espacement moyen (=1 par construction) ;
  3. comparaison avec la cible 1 - sinc^2(πs) et avec 1 (Poisson) :
     écart sup, erreur quadratique, comportement à petit s (répulsion) ;
  4. P(s) mesuré vs surmise de Wigner a_β s^β exp(-b_β s²).

Usage : python3 sim_r2_cible.py   (≈ 1 min, requis : numpy)
"""
import json
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
T0 = time.time()
SEED = 20261222
N = 400            # taille des matrices
NMAT = 160         # nombre de matrices par classe
BULK = 0.6         # fenêtre centrale : |E| <= BULK * (bord de bande)
DS = 0.05          # pas de l'histogramme de corrélations
SMAX = 4.0


def log(m):
    print(f"[r2] {m}  ({time.time()-T0:.0f}s)", flush=True)


# --------------------------------------------------------------- matrices
def goe(n, rng):
    a = rng.standard_normal((n, n)) / np.sqrt(n)
    return (a + a.T) / np.sqrt(2.0)


def gue(n, rng):
    a = (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))) / np.sqrt(2.0 * n)
    h = (a + a.conj().T) / np.sqrt(2.0)
    return (h + h.conj().T) / 2.0 * 2.0   # même échelle que GOE : bande ~ [-2, 2]


# --------------------------------------------------------------- dépliage
def unfold(ev, deg=7):
    """Dépliage : l'indice cumulé est ajusté par un polynôme en E (Weyl lissé)."""
    idx = np.arange(len(ev), dtype=float)
    c = np.polyfit(ev, idx, deg)
    return np.polyval(c, ev)


# --------------------------------------------------------------- estimateurs
def pair_correlation(levels_list, ds=DS, smax=SMAX):
    """R_2(s) = #paires / (2 L ds), moyenné sur les spectres dépliés."""
    edges = np.arange(0.0, smax + ds, ds)
    counts = np.zeros(len(edges) - 1)
    tot_len = 0.0
    for x in levels_list:
        x = np.sort(np.asarray(x, float))
        if len(x) < 10:
            continue
        w = x[-1] - x[0]                 # longueur de la fenêtre (espacement moyen = 1)
        if w <= 0:
            continue
        d = np.abs(x[:, None] - x[None, :])
        iu = np.triu_indices(len(x), k=1)
        h, _ = np.histogram(d[iu], bins=edges)
        counts += h
        tot_len += w
    cent = 0.5 * (edges[:-1] + edges[1:])
    # paires NON ordonnées comptées (triangular superior) → division par L·ds
    return cent, counts / (tot_len * ds)


def spacing_dist(levels_list, smax=5.0, ds=0.05):
    edges = np.arange(0.0, smax + ds, ds)
    counts = np.zeros(len(edges) - 1)
    for x in levels_list:
        s = np.diff(np.sort(np.asarray(x, float)))
        s = s[s > 0]
        h, _ = np.histogram(s, bins=edges, density=False)
        counts += h
    tot = counts.sum()
    cent = 0.5 * (edges[:-1] + edges[1:])
    return cent, counts / (tot * ds)


def r_ratio(levels_list):
    """r moyen (Atas et al.) sur tous les espacements dépliés."""
    rs = []
    for x in levels_list:
        s = np.diff(np.sort(np.asarray(x, float)))
        s = s[s > 0]
        if len(s) < 3:
            continue
        a, b = np.minimum(s[:-1], s[1:]), np.maximum(s[:-1], s[1:])
        rs.append(a / b)
    return float(np.mean(np.concatenate(rs))) if rs else float("nan")


def run(kind, rng, ev_range=(-1.2, 1.2)):
    spectra = []
    ev_hist = []
    for _ in range(NMAT):
        h = goe(N, rng) if kind == "GOE" else gue(N, rng)
        ev = np.linalg.eigvalsh(h)
        ev = np.sort(ev)
        # fenêtre du centre (bande ~ [-2,2] → |E| <= 1.2 = milieu du demi-bande)
        m = np.abs(ev) <= ev_range[1]
        e = ev[m]
        if len(e) < 100:
            continue
        u = unfold(e)
        # recentrage : le dépliage doit donner espacement moyen 1 sur la fenêtre
        u = (u - u[0])
        n = len(u)
        u = u * (n - 1) / max(u[-1], 1e-12)   # échelle → espacement moyen 1
        spectra.append(u)
        ev_hist.append(e)
    log(f"{kind} : {len(spectra)} spectres, {sum(len(s) for s in spectra)} niveaux")
    c, r2 = pair_correlation(spectra)
    cs, p = spacing_dist(spectra)
    return {"s": c, "r2": r2, "s_sp": cs, "p": p, "r": r_ratio(spectra),
            "n_levels": int(sum(len(s) for s in spectra))}


def main():
    rng = np.random.default_rng(SEED)
    log(f"graine {SEED} · N={N} · {NMAT} matrices/classe")

    out = {"meta": {"graine": SEED, "N": N, "n_matrices": NMAT,
                    "fenetre_bulk": "|E| <= 1.2 (bande ~ [-2,2])",
                    "depliage": "polynôme d'indice degré 7, échelle → espacement moyen 1",
                    "estimateur": "R2(s) = #{i<j : |x_i-x_j|∈[s-ds/2,s+ds/2]} / (L·ds)",
                    "ds": DS, "smax": SMAX,
                    "cible": "R2(s) = 1 - (sin(πs)/(πs))^2  (GBGS-β §1, β=1)"}}

    # ---- cible
    s = np.arange(DS / 2, SMAX, DS)
    target = 1.0 - (np.sin(np.pi * s) / (np.pi * s)) ** 2
    out["cible"] = {"s": s.tolist(), "r2": target.tolist()}

    # ---- Poisson de contrôle (processus homogène, même densité)
    rngp = np.random.default_rng(SEED + 1)
    pois = []
    for _ in range(40):
        n = N
        x = np.sort(rngp.uniform(0, 1, n)) * n
        pois.append(x)
    cp, rp = pair_correlation(pois)
    out["poisson"] = {"s": cp.tolist(), "r2": rp.tolist(), "r": r_ratio(pois)}

    # ---- GOE / GUE
    for kind in ("GOE", "GUE"):
        r = run(kind, rng)
        m = (r["s"] >= 0.1) & (r["s"] <= 4.0)
        dev = np.abs(np.asarray(r["r2"])[m] - target[m])
        # surmise de Wigner vs P(s) mesuré
        sp_c, sp_d = np.asarray(r["s_sp"]), np.asarray(r["p"])
        if kind == "GOE":
            sur = (np.pi / 2) * sp_c * np.exp(-np.pi * sp_c ** 2 / 4)
        else:
            sur = (32 / np.pi ** 2) * sp_c ** 2 * np.exp(-4 * sp_c ** 2 / np.pi)
        msw = (sp_c >= 0.05) & (sp_c <= 4.0)
        devw = float(np.max(np.abs(sp_d[msw] - sur[msw])))
        out[kind.lower()] = {
            "wigner_surmise_ecart_sup": devw,
            "wigner_surmise_a_s1": float(np.interp(1.0, sp_c, sur)),
            "P_mesure_a_s1": float(np.interp(1.0, sp_c, sp_d)),
            "s": np.asarray(r["s"]).tolist(),
            "r2": np.asarray(r["r2"]).tolist(),
            "s_sp": np.asarray(r["s_sp"]).tolist(),
            "p": np.asarray(r["p"]).tolist(),
            "r": r["r"], "n_levels": r["n_levels"],
            "ecart_sup_cible": float(np.max(dev)),
            "ecart_rms_cible": float(np.sqrt(np.mean(dev ** 2))),
            "r2_a_s0.5": float(np.interp(0.5, r["s"], r["r2"])),
            "cible_a_s0.5": float(np.interp(0.5, s, target)),
            "r2_a_s1.0": float(np.interp(1.0, r["s"], r["r2"])),
            "cible_a_s1.0": float(np.interp(1.0, s, target)),
            "repulsion_petit_s": float(np.interp(0.2, r["s"], r["r2"])),
            "r2_grand_s_moy": float(np.mean(np.asarray(r["r2"])[m & (r["s"] >= 3.0)])),
        }
        log(f"{kind}: r={r['r']:.4f}  écart sup à la cible = "
            f"{out[kind.lower()]['ecart_sup_cible']:.4f}  "
            f"(R2(0.5)={out[kind.lower()]['r2_a_s0.5']:.3f} vs cible "
            f"{out[kind.lower()]['cible_a_s0.5']:.3f})")

    # ---- cibles de P(s)
    out["wigner"] = {
        "goe": {"a": np.pi / 2, "b": np.pi / 4},
        "gue": {"a": 32 / np.pi ** 2, "b": 4 / np.pi},
        "r_ref_goe": 0.5307, "r_ref_gue": 0.5996, "r_ref_poisson": 0.3863,
    }

    out["synthese"] = {
        "goe_r2_ecart_sup": out["goe"]["ecart_sup_cible"],
        "gue_r2_ecart_sup": out["gue"]["ecart_sup_cible"],
        "goe_r": out["goe"]["r"], "gue_r": out["gue"]["r"],
        "poisson_r": out["poisson"]["r"],
        "surmise_goE_ecart_sup": out["goe"]["wigner_surmise_ecart_sup"],
        "surmise_gue_ecart_sup": out["gue"]["wigner_surmise_ecart_sup"],
        "lecture": ("la cible 1-sinc²(πs) est la corrélation EXACTE du noyau sin "
                    "(β=2) ; pour β=1 elle est une surmise : l'écart mesuré quantifie "
                    "l'ordre suivant (triplets) exigé par la 2e contrainte de (H6)"),
    }

    path = os.path.join(DATA, "r2_cible.json")
    json.dump(out, open(path, "w"), allow_nan=False)
    log(f"écrit {path} ({os.path.getsize(path)//1024} ko)")


if __name__ == "__main__":
    main()
