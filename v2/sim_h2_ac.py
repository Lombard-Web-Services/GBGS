#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sim_h2_ac.py — Verrou H2 : spectre AC sur Z³ à faible désordre (reste n°1).

Objectif : tester, à des échelles NUMÉRIQUES ACCESSIBLES, les trois pièces
d'évidence sur lesquelles reposent les deux annonces 2026 de la WD.

  PDF A — « Absolutely Continuous Spectrum for Weak-Disorder Anderson Models
  in Dimensions at Least Three » (OpenAI Math, 23 sept. 2026) :
      Thm 1.1  : pour d≥3 et 0<λ<λ_d, I_d ⊂ σ(H) et χ_{I_d} ℓ² ⊂ H_ac,
                 I_3 = (-6+e2/2, -6+e2),  e2 ∈ (0, 1/100) ;
      Prop 2.1 : CERTIFICAT FINI-VOLUME — il existe A ⊂ T_L, |A| ≥ N/2, et
                 r_i complexes avec c ≤ ℑr_i ≤ C, tels que
                     Ĝ = (H_L - E - η diag_A r)^{-1}   existe,
                     ℑ Ĝ_ii ≥ c  (i ∈ A),   c > 0 indépendant de η ;
      Cor. 1.2 : coexistence — I_d est AC alors que J = (-2d-λ, -2d-λ+δ)
                 est purement point avec fonctions propres à décroissance
                 exponentielle (localisation de bord, Elgart–Klein).
  PDF B — Liu, Shi, Zhang (déc. 2026) : composante AC à GRAND désordre
      Bernoulli en d ≥ d₀ (Thm 1.1), corollaire de percolation quantique.

Le point technique que la simulation doit respecter est l'ORDRE DES LIMITES :
à volume fini, ℑG_ii(E+iη) est la DOS locale lissée de largeur η, elle vaut
πρ(E) pour η ≫ δ_L (espacement moyen local) et décroît ∝ η pour η ≪ δ_L —
que le spectre soit AC ou non. La preuve prend L = 4^(20m) ≫ η^(-1) AVANT
η → 0. La simulation mesure donc δ_L et ne conclut que dans la fenêtre
δ_L ≪ η (c'est la condition de validité affichée partout).

PANNEAUX
  1. CERTIFICAT (Prop 2.1) : Ĝ avec amortissement η UNIQUEMENT sur A
     (|A| = p·N, p = 1, 1/2, 1/4, 3/4) — la « moitié des sites » du PDF.
     On mesure c(η) = médiane_{i∈A} ℑĜ_ii et C(η) = moyenne_i min(1,ℑĜ_ii).
     Signature AC : PLATEAU de c(η) sur δ_L ≪ η ≪ 1.
     Contrôle : décroissance ∝ η dès que η < δ_L (artefact de taille finie).
  2. BARRIÈRE DE TAILLE FINIE EXACTE sur I_3 : sans diagonalisation, on
     compte exactement N_L(I_3) = #{k ∈ (2π/L)Z³ : ε(k) ≤ -6+e2/2} pour le
     laplacien périodique libre. On déduit le L requis pour que δ_L ≪ η.
     → c'est la quantification de ce qui sépare l'expérience de la preuve.
  3. COEXISTENCE (Cor. 1.2) : PR/L³ (participation ratio) des états
     (i) dans la bande à λ faible (attendu : étendu, PR/L³ = cste),
     (ii) dans la bande à λ fort (attendu : localisé, PR/L³ → 0),
     (iii) sous le bord de bande (états de Lifshitz/impureté : localisés).
  4. r(λ) et PR/L³ : réutilisation de data/anderson3d.json + data/scaling.json.

Usage : python3 sim_h2_ac.py        (≈ 3 min, requis : numpy)
"""
import json
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
T0 = time.time()


def log(m):
    print(f"[h2] {m}  ({time.time()-T0:.0f}s)", flush=True)


# ------------------------------------------------------------ outils communs
_LAP = {}


def laplacian_3d(L):
    """H_hop = -Σ_e translation sur (Z/LZ)³ — bande [-6,6] (PDF A, Eq. 1)."""
    if L in _LAP:
        return _LAP[L]
    N = L ** 3
    idx = np.arange(N).reshape(L, L, L)
    A = np.zeros((N, N))
    for ax in range(3):
        for s in (+1, -1):
            nb = np.roll(idx, -s, axis=ax).ravel()
            A[np.arange(N), nb] += 1.0
    _LAP[L] = -A
    return _LAP[L]


def resolvent_full(evals, evecs, E, eta):
    """ℑ[(H-E-iη)^{-1}]_ii = Σ_k |U_ik|² η/((e_k-E)²+η²)   (amortissement PARTOUT)"""
    w = eta / ((evals - E) ** 2 + eta ** 2)
    return (evecs ** 2) @ w


def resolvent_partial(H, E, eta, mask):
    """Ĝ = (H - E - iη·1_A)^{-1} — amortissement UNIQUEMENT sur A (Prop 2.1).
    ℑĜ ≥ 0 car ℑ(H-E-iη1_A) ≤ 0 ⇒ ℑĜ = -Ĝ ℑ(.) Ĝ* ≥ 0."""
    N = H.shape[0]
    X = (H - E * np.eye(N)).astype(complex)
    ii = np.where(mask)[0]
    X[ii, ii] -= 1j * eta
    G = np.linalg.inv(X)
    return np.imag(np.diag(G))


def local_spacing(evals, E, k=20):
    """espacement moyen local δ_L(E) autour de E (k états de part et d'autre)"""
    o = np.argsort(np.abs(evals - E))
    idx = np.sort(o[: 2 * k])
    if len(idx) < 4:
        return float("inf")
    return float((evals[idx[-1]] - evals[idx[0]]) / max(len(idx) - 1, 1))


def verdict_plateau(etas, cvals, delta):
    """Régime asymptotique = sous-grille η ≥ 3δ (sinon l'espacement fini
    domine et C(η) décroît ∝ η quel que soit le spectre).
    Retourne (pente locale d log C / d log η, régime)."""
    valid = [i for i, e in enumerate(etas) if e >= 3 * delta]
    if len(valid) < 3:
        return None, "hors régime (δ_L ≳ η/3 : grille insuffisante)"
    x = np.log([etas[i] for i in valid[-3:]])
    y = np.log([max(cvals[i], 1e-15) for i in valid[-3:]])
    slope = float(np.polyfit(x, y, 1)[0])
    if abs(slope) < 0.3:
        return slope, "asymptotique : plateau (δ≪η) — certificat satisfait"
    if slope > 0.5:
        return slope, "décroissance ∝η (η < δ : artefact de taille finie)"
    return slope, "asymptotique : dérive lente (DOS non localement plate)"


# ------------------------------------------- 1. certificat fini-volume
def panel_certificate():
    lam_list = (0.5, 8.0, 24.0)
    Ls = (12, 14)
    Es = (-3.0, -5.5)
    etas = (1.6, 0.8, 0.4, 0.2, 0.1, 0.05, 0.025)
    etas_p = (0.8, 0.2, 0.05)          # amortissement partiel (inverses)
    n_real = 3
    rng = np.random.default_rng(20260923)

    out = {"etas": list(etas), "etas_partial": list(etas_p), "lambdas": list(lam_list),
           "Ls": list(Ls), "E": list(Es), "full": {}, "partial": {}, "delta": {}}

    for lam in lam_list:
        for L in Ls:
            N = L ** 3
            lap = laplacian_3d(L)
            for E in Es:
                key = f"lam{lam}_L{L}_E{E}"
                Cf = np.zeros(len(etas))
                Cp = np.zeros(len(etas_p))
                cp_med = np.zeros(len(etas_p))
                cp_min = np.zeros(len(etas_p))
                cp_frac = np.zeros(len(etas_p))
                dos = np.zeros(len(etas))
                deltas = []
                for _ in range(n_real):
                    V = rng.uniform(-1, 1, N)
                    H = lap + np.diag(lam * V)
                    ev, U = np.linalg.eigh(H)
                    deltas.append(local_spacing(ev, E))
                    mask = np.zeros(N, bool)
                    mask[rng.choice(N, N // 2, replace=False)] = True   # |A| = N/2
                    for ie, eta in enumerate(etas):
                        imf = resolvent_full(ev, U, E, eta)
                        Cf[ie] += float(np.mean(np.minimum(1.0, imf)))
                        dos[ie] += float(np.mean(imf) / np.pi)
                        if eta in etas_p:
                            ip = etas_p.index(eta)
                            imp = resolvent_partial(H, E, eta, mask)
                            a = imp[mask]
                            Cp[ip] += float(np.mean(np.minimum(1.0, imp)))
                            cp_med[ip] += float(np.median(a))
                            cp_min[ip] += float(np.min(a))
                            cp_frac[ip] += float(np.mean(a >= 0.1 * np.mean(imp)))
                Cf /= n_real; Cp /= n_real; cp_med /= n_real
                cp_min /= n_real; cp_frac /= n_real; dos /= n_real
                delta = float(np.median(deltas))
                r_f, v_f = verdict_plateau(list(etas), list(Cf), delta)
                # indicateur « moitié des sites » de la Prop. 2.1 :
                # fraction des sites amortis avec ℑĜ ≥ 0.1·moyenne(ℑĜ),
                # pris au plus grand η partiel encore ≥ 3δ (régime asymptotique)
                ok_eta = [i for i, e in enumerate(etas_p) if e >= 3 * delta]
                ip = ok_eta[-1] if ok_eta else 0
                frac_half = float(cp_frac[ip])
                eta_half = float(etas_p[ip])
                cert_ok = frac_half >= 0.5
                out["full"][key] = {"C": Cf.tolist(), "dos": dos.tolist(),
                                    "slope_valid": r_f, "regime": v_f}
                out["partial"][key] = {"C_partial": Cp.tolist(),
                                       "c_median": cp_med.tolist(),
                                       "c_min": cp_min.tolist(),
                                       "frac_ge_0.1mean": cp_frac.tolist(),
                                       "eta_frac": eta_half,
                                       "frac_half": frac_half,
                                       "c_median_at_eta_frac": float(cp_med[ip]),
                                       "certificate": "satisfait (≥ 1/2 des "
                                                      "sites)" if cert_ok
                                                      else "échoué (< 1/2 des "
                                                           "sites)"}
                out["delta"][key] = delta
                log(f"  λ={lam:4} L={L} E={E:+.1f}: δ_L={delta:.4f}  "
                    f"C(η)={Cf[0]:.4f}→{Cf[-1]:.4f}  "
                    f"c_med(η={eta_half})={cp_med[ip]:.4f}  "
                    f"frac_half={frac_half:.2f} [{v_f}]")

    # --- 1b. balayage de la densité p de sites amortis (seuil |A| ≥ N/2 ?)
    lam, L, E = 0.5, 14, -3.0
    N = L ** 3
    lap = laplacian_3d(L)
    etas_pscan = (0.2, 0.05)
    pscan = {"p": [1.0, 0.75, 0.5, 0.25], "etas": list(etas_pscan), "c_median": []}
    acc = {p: np.zeros(len(etas_pscan)) for p in pscan["p"]}
    n_real = 2
    for _ in range(n_real):
        V = rng.uniform(-1, 1, N)
        H = lap + np.diag(lam * V)
        ev, U = np.linalg.eigh(H)
        for ie, eta in enumerate(etas_pscan):
            imf = resolvent_full(ev, U, E, eta)
            acc[1.0][ie] += float(np.median(imf))
        order = rng.permutation(N)
        for p in (0.75, 0.5, 0.25):
            mask = np.zeros(N, bool)
            mask[order[: int(round(p * N))]] = True
            for ie, eta in enumerate(etas_pscan):
                imp = resolvent_partial(H, E, eta, mask)
                acc[p][ie] += float(np.median(imp[mask]))
    for p in pscan["p"]:
        pscan["c_median"].append([float(acc[p][i] / n_real)
                                  for i in range(len(etas_pscan))])
        log(f"  p-scan p={p:4}: c_med(η=0.2)={pscan['c_median'][-1][0]:.4f}  "
            f"c_med(η=0.05)={pscan['c_median'][-1][1]:.4f}")
    out["p_scan"] = pscan
    return out


# ------------------ 1b. PDF B : grand désordre Bernoulli, d élevé
def panel_bernoulli(sizes={3: 8, 4: 6, 5: 4}, lambdas=(6, 12), n_real=3,
                    etas=(0.4, 0.2, 0.1, 0.05, 0.025)):
    """PDF B (Liu–Shi–Zhang, déc. 2026, Thm 1.1) : composante AC pour
    λ ≥ 2√(2d)·a* en d ≥ d₀, dans la fenêtre 2d + √(2d)·I, I ⊂ (−∞,0).
    H = 2d·I − A_adj + λ·diag(ω), ω ∈ {0,1} (Bernoulli).
    d₀ non explicite dans le PDF → on teste la TENDANCE en d = 3,4,5.
    Mêmes quantités que le panneau 1 : C(η) (damping partout) et la
    fraction des sites ≥ 0,1·moyenne — honnête : à λ = 6,12 on est en
    grand désordre seulement pour d ≥ 4 (√(2d)·a* croît avec d)."""
    out = {"sizes": {str(k): v for k, v in sizes.items()},
           "lambdas": list(lambdas), "eta": list(etas),
           "e_window": [-2.0, -0.2], "cert": {}, "frac": {}, "verdicts": {}}
    rng = np.random.default_rng(77)
    for d, L in sizes.items():
        N = L ** d
        idx = np.arange(N).reshape((L,) * d)
        A = np.zeros((N, N))
        for ax in range(d):
            for sgn in (+1, -1):
                nb = np.roll(idx, -sgn, axis=ax).ravel()
                A[np.arange(N), nb] += 1.0
        base = 2 * d * np.eye(N) - A
        Es = 2 * d + np.sqrt(2 * d) * np.linspace(-2.0, -0.2, 9)
        for lam in lambdas:
            cert = np.zeros((len(Es), len(etas)))
            frac = np.zeros((len(Es), len(etas)))
            for _ in range(n_real):
                w = rng.integers(0, 2, N).astype(float)
                ev, U = np.linalg.eigh(base + lam * np.diag(w))
                for ie, E in enumerate(Es):
                    for it, eta in enumerate(etas):
                        im = resolvent_full(ev, U, float(E), eta)
                        cert[ie, it] += float(np.mean(np.minimum(1.0, im)))
                        frac[ie, it] += float(np.mean(im >= 0.1 * np.mean(im)))
            cert /= n_real
            frac /= n_real
            out["cert"][f"d{d}_lam{lam}"] = cert.tolist()
            out["frac"][f"d{d}_lam{lam}"] = frac.tolist()
            ratios = cert[:, -1] / np.maximum(cert[:, 0], 1e-12)
            ib = int(np.argmax(ratios))
            fv = float(frac[ib, -1])
            st = ("plateau (AC-like) + sites ≥ seuil" if (ratios[ib] > 0.5 and fv >= 0.5)
                  else ("plateau mais sites < seuil" if ratios[ib] > 0.5
                        else "décroissance ∝η"))
            out["verdicts"][f"d{d}_lam{lam}"] = {
                "E_best": float(Es[ib]), "ratio": float(ratios[ib]),
                "frac_eta_min": fv, "status": st}
            log(f"  d={d} λ={lam}: e*={Es[ib] - 2*d:.2f}  C: {cert[ib,0]:.3f} → "
                f"{cert[ib,-1]:.3f} (ratio {ratios[ib]:.2f})  frac={fv:.2f} → {st}")
    return out


# ------------------------------- 2. barrière de taille finie EXACTE (libre)
def count_below(L, Etop):
    """N_L(≤ Etop) exact pour ε(k) = -2Σcos(2πk_j/L), k ∈ {0..L-1}³.
    ε ≤ Etop ⟺ Σcos(2πk_j/L) ≥ -Etop/2 =: s. Un triple ne peut contenir
    que des k avec cos ≥ s-2 (les deux autres cos ≤ 1) → borne exacte."""
    s = -Etop / 2.0
    if s <= -3.0:
        return L ** 3
    thr = s - 2.0
    if thr > 1.0:
        return 0
    if thr <= -1.0:
        ks = np.arange(L)
    else:
        kmax = int(np.floor(np.arccos(min(thr, 1.0)) * L / (2 * np.pi)))
        ks = np.unique(np.concatenate([np.arange(0, kmax + 1),
                                       np.arange(L - kmax, L)]))
    c = np.cos(2 * np.pi * ks / L)
    S = (c[:, None, None] + c[None, :, None] + c[None, None, :]).ravel()
    return int(np.sum(S >= s - 1e-12))


def panel_barrier():
    e2 = 0.01                                  # e2 < 1/100 (Thm 1.1)
    I3 = (-6 + e2 / 2, -6 + e2)                # I_3 = (-6.005, -6.000)
    Ls = [8, 12, 16, 32, 64, 96, 128, 160, 176, 178, 192, 224, 256, 320, 384, 512]
    rows = []
    for L in Ls:
        n_top = count_below(L, I3[1])          # états ≤ -6.000
        n_bot = count_below(L, I3[0])          # états ≤ -6.005
        n_win = n_top - n_bot
        # densité locale dans I_3 (différence finie sur 0.01)
        rho = (count_below(L, I3[1] + 0.005) - count_below(L, I3[0] - 0.005)) \
            / (0.02 * L ** 3)
        delta = 1.0 / (L ** 3 * rho) if rho > 0 else None   # JSON valide
        rows.append({"L": L, "N_below": n_top, "N_in_I3": n_win,
                     "rho_I3": float(rho),
                     "delta_I3": float(delta) if delta is not None else None})
        log(f"  L={L:4d}: N(≤-6.000)={n_top:6d}  N(I_3)={n_win:5d}  "
            f"ρ(I_3)={rho:.3e}  δ(I_3)="
            f"{('%.3e' % delta) if delta is not None else '∞'}")

    # L requis pour δ(I_3) ≪ η, η = 0.01 (échelle raisonnable) et η = 1e-3
    need = {}
    for eta, tag in ((1e-2, "eta=1e-2"), (1e-3, "eta=1e-3"), (1e-4, "eta=1e-4")):
        Lreq = None
        for L in range(4, 1201, 2):
            r = (count_below(L, I3[1] + 0.005) - count_below(L, I3[0] - 0.005)) \
                / (0.02 * L ** 3)
            if r <= 0:
                continue
            if 1.0 / (L ** 3 * r) <= eta / 10:
                Lreq = L
                break
        need[tag] = Lreq
        log(f"  L requis pour δ(I_3) ≤ η/10 avec {tag} : "
            f"{Lreq if Lreq else '>1200'}")
    # première taille où un état entre dans I_3
    first = next((r["L"] for r in rows if r["N_in_I3"] > 0), None)
    log(f"  premier L avec un état dans I_3 : {first}")
    return {"I3": list(I3), "e2": e2, "rows": rows, "need": need,
            "first_L_with_state": first,
            "pdf_scales": {"eta": "u·4^-m, u∈(1/4,1], m ≥ 4n₀, n₀=⌊log₄(3/λ²)⌋",
                           "L": "4^(20m)  (§2.1 du PDF A)"}}


# ------------------------------------- 3. coexistence (Cor. 1.2) : PR/L³
def panel_coexistence():
    lam_list = (0.5, 8.0, 24.0)
    Ls = (8, 10, 12, 14)
    k = 40
    rng = np.random.default_rng(77)
    out = {"lambdas": list(lam_list), "Ls": list(Ls), "k": k,
           "in_band": {}, "edge": {}}

    for lam in lam_list:
        for L in Ls:
            N = L ** 3
            lap = laplacian_3d(L)
            V = rng.uniform(-1, 1, N)
            ev, U = np.linalg.eigh(lap + np.diag(lam * V))
            # (i) états proches de E = -3 (centre de bande)
            o = np.argsort(np.abs(ev + 3.0))[:k]
            ipr_in = float(np.mean(np.sum(U[:, o] ** 4, axis=0)))
            # (ii) états STRICTEMENT SOUS le bord de bande libre (E < -6) :
            #      c'est l'intervalle J = (-2d-λ, -2d-λ+δ) de la Cor. 1.2
            #      (impureté / Lifshitz — localisés d'après Elgart–Klein)
            below = np.where(ev < -6.0)[0]
            n_below = int(len(below))
            rec = {"PR_over_N": float(1.0 / ipr_in / N),
                   "PR": float(1.0 / ipr_in),
                   "E_mean": float(np.mean(ev[o])),
                   "delta": local_spacing(ev, -3.0),
                   "n_below_edge": n_below}
            if n_below >= 8:
                o2 = below[np.argsort(ev[below])][:k]
                ipr_ed = float(np.mean(np.sum(U[:, o2] ** 4, axis=0)))
                rec2 = {"PR_over_N": float(1.0 / ipr_ed / N),
                        "PR": float(1.0 / ipr_ed),
                        "E_mean": float(np.mean(ev[o2])),
                        "n_below_edge": n_below}
            else:
                rec2 = {"PR_over_N": None, "PR": None, "E_mean": None,
                        "n_below_edge": n_below}
            out["in_band"].setdefault(str(lam), []).append({"L": L, **rec})
            out["edge"].setdefault(str(lam), []).append({"L": L, **rec2})
            e2s = (f"E≈{rec2['E_mean']:+.2f} PR/N={rec2['PR_over_N']:.4f}"
                   if rec2["PR_over_N"] is not None
                   else f"n(E<-6)={n_below} < 8 → inaccessible à cette taille")
            log(f"  λ={lam:4} L={L}: bande E≈{rec['E_mean']:+.2f} "
                f"PR/N={rec['PR_over_N']:.4f} (δ={rec['delta']:.3f}) | "
                f"bord {e2s}")

    # pente log(PR/N) vs log L  (0 = étendu, <0 = localisé)
    for reg, name in (("in_band", "bande"), ("edge", "bord")):
        for lam in lam_list:
            pts = [p for p in out[reg][str(lam)] if p.get("PR_over_N")]
            if len(pts) < 3:
                out[reg][str(lam) + "_slope"] = None
                log(f"  pente {name} λ={lam}: calcul impossible "
                    f"({len(pts)} points exploitables)")
                continue
            x = np.log([p["L"] for p in pts])
            y = np.log([max(p["PR_over_N"], 1e-12) for p in pts])
            slope = float(np.polyfit(x, y, 1)[0])
            out[reg][str(lam) + "_slope"] = slope
            log(f"  pente {name} λ={lam}: d log(PR/N)/d log L = {slope:+.3f} "
                f"({'étendu' if slope > -0.15 else 'localisé'})")
    return out


# ------------------------------------------- 4. réutilisation des données
def panel_levels():
    out = {}
    for f, keys in (("anderson3d.json",
                     ["lambdas", "Ls", "pr_norm", "r_mean", "r_ref_goe",
                      "r_ref_poisson", "lambda_c", "model"]),
                    ("scaling.json",
                     ["Ls", "lambdas", "pr_norm", "r_mean", "r_std",
                      "r_ref_goe", "r_ref_poisson", "fit", "model"])):
        try:
            d = json.load(open(os.path.join(DATA, f)))
            out[f] = {k: d[k] for k in keys if k in d}
            log(f"  repris data/{f}")
        except Exception as e:
            out[f] = {"error": str(e)}
    return out


def main():
    log("Panneau 1 — certificat fini-volume (Prop 2.1, PDF A)…")
    cert = panel_certificate()
    log("Panneau 1b — grand désordre Bernoulli d=3,4,5 (PDF Liu–Shi–Zhang)…")
    bern = panel_bernoulli()
    log("Panneau 2 — barrière de taille finie sur I_3 (exact, libre)…")
    bar = panel_barrier()
    log("Panneau 3 — coexistence (Cor. 1.2) : PR/L³ bande vs bord…")
    coex = panel_coexistence()
    log("Panneau 4 — statistiques spectrales (données existantes)…")
    lev = panel_levels()

    out = {
        "meta": {
            "hypothese": "(H2) spectre AC sur Z³ à faible désordre — reste n°1",
            "pdf_A": "OpenAI Math, 23 sept. 2026 — Thm 1.1 (I_d AC), "
                     "Prop 2.1 (certificat), Cor. 1.2 (coexistence)",
            "pdf_B": "Liu–Shi–Zhang, déc. 2026 — composante AC Bernoulli "
                     "grand désordre d ≥ d₀",
            "modele": "H = -Δ + λV, V~U[-1,1] sur (Z/LZ)³, conditions périodiques",
            "critere": "C(η)=moy_i min(1,ℑĜ_ii), Ĝ=(H-E-iη1_A)^{-1}, "
                       "|A|=pN ; c(η)=médiane_{i∈A} ℑĜ_ii",
            "ordre_des_limites": "δ_L ≪ η requis (L → ∞ avant η → 0) ; "
                                 "η < δ_L ⇒ décroissance ∝ η, artefact",
            "statut": "prépublications 2026 NON pair-évaluées ; "
                      "(H2) reste ouvert côté preuve",
        },
        "certificate": cert, "bernoulli_high_d": bern,
        "barrier": bar, "coexistence": coex,
        "level_stats": lev,
        "r_goe": 0.5307, "r_poisson": 0.3863,
    }
    path = os.path.join(DATA, "h2_ac.json")
    json.dump(out, open(path, "w"), allow_nan=False)
    log(f"écrit {path} ({os.path.getsize(path)//1024} ko)")


if __name__ == "__main__":
    main()
