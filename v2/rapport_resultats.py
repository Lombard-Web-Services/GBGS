#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rapport_resultats.py — construit data/rapport_p1p2.json, le registre des
résultats de la passe « démonstration des voies P1 et P2 + peer review ».

Lit data/*.json et écrit un document unique, réutilisable par la page HTML
et par le paper (build_paper.py) :

  meta       date, auteur, crédits, périmètre
  voie_p1    condition vérifiée / énoncé exact / obstacle mesuré  (H5)
  voie_p2    idem (H6) + vérification de la cible R2
  hyp_h2     idem (H2) : certificat, barrière I3, coexistence
  preprints  contre-examen des deux prépublications 2026
  preuves    inventaire de ce qui est prouvé (Prop. 1, 2 ; Lemmes 2-6)
  statut     verdict honnête : conjecture conditionnelle

Usage : python3 rapport_resultats.py
"""
import json
import os
from datetime import date

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def load(n):
    with open(os.path.join(DATA, n), encoding="utf-8") as f:
        return json.load(f)


def main():
    h2 = load("h2_ac.json")
    h5 = load("h5_grille.json")
    h6 = load("h6_uniformite.json")
    h6sr = load("h6_sr.json")
    r2 = load("r2_cible.json")
    sc = load("scaling.json")
    wig = load("wigner.json")

    cert, bar = h2["certificate"], h2["barrier"]
    s6 = h6["summary"]
    rect, stad = h5["rectangle"], h5["stade"]
    ks = ["lam0.5_L14_E-3.0", "lam8.0_L14_E-3.0", "lam24.0_L14_E-3.0"]

    out = {
        "meta": {
            "titre": "Résultats de la passe P1/P2 — démonstration, "
                     "simulation, peer review",
            "date": date.today().isoformat(),
            "auteur": "Thibaut Lombard <contact@lombard-web-services.com>",
            "credits": "harnais JHLambert 3.1 · modèle XiaomiMiMo 2.6 flash",
            "source": "data/*.json (graines fixes, rejouable)",
            "paper": "paper/GBGS-beta.pdf",
            "scripts": ["sim_h2_ac.py", "sim_h5_grille.py",
                        "sim_h6_uniformite.py", "sim_h6_sr.py",
                        "sim_r2_cible.py"],
        },

        "voie_p1": {
            "voie": "P1 — Pluhař–Weidenmüller ← graphe maillé",
            "hypothese": "(H5) sup_s |P_{G_h}(s) − P_Ω(s)| → 0",
            "condition_numerique_verifiee": {
                "pente_erreur_valeurs_propres": round(h5["err_slope"], 3),
                "pente_depliage_index": round(rect["index_slope"], 3),
                "r_rectangle_par_maille": [round(v, 4)
                                           for v in rect["r_secteur"]],
                "r_stade_par_maille": [round(v, 4) for v in stad["r_secteur"]],
                "r_stade_non_resolu": [round(v, 4)
                                       for v in stad["r_non_resolu"]],
                "r_controle_desordonne": round(h5["disorder_control"]["r"], 4),
                "r_goe": 0.5307, "r_poisson": 0.3863,
                "borne_ks_depliage": round(max(
                    r["bound_ks"] for r in rect["index_disp"]), 4),
                "verdict": "cible Poisson/GOE atteinte pour chaque dynamique",
            },
            "enonce_exact_a_prouver": (
                "H5 exact : sup_s|P_{G_h} − P_Ω| → 0 avec un taux, pour "
                "toute la classe des billards de Bunimovich/Sinaï, la "
                "genericité des approximants (H3) étant réglée"
            ),
            "obstacle_mesure": {
                "type": "plancher statistique sur d_KS",
                "dks_mesure": [round(min(k["d"] for k in rect["ks"]), 4),
                               round(max(k["d"] for k in rect["ks"]), 4)],
                "plancher_estime": round(1.2 / (640 ** 0.5), 4),
                "remarque": "n≈640 espacements : la convergence est masquée, "
                            "pas absente ; le dépliage d'index (sans bruit) "
                            "descend, lui, de 0,092 à 0,074",
                "second_obstacle": "P_Ω inconnue analytiquement pour le stade",
            },
            "statut": "OUVERT — condition vérifiée, énoncé écrit, obstacle "
                      "mesuré ; pas de preuve",
        },

        "voie_p2": {
            "voie": "P2 — formule de trace + paires Sieber–Richter",
            "hypothese": "(H6) #paires ≤ C·δ·ρ·N(L) ; #triplets ≤ "
                         "C'·δ²·ρ²·N(L), constantes indépendantes de L",
            "lemme2": "la contribution des paires est exactement "
                      "−sinc²(πs) fois la diagonale ⇒ R2 = 1 − sinc²(πs)",
            "condition_numerique_verifiee": {
                "alpha_mesure": round(s6["alpha_mean"], 3),
                "alpha_nul_poisson": round(s6["alpha_null_mean"], 3),
                "beta_mesure": round(s6["beta_mean"], 3),
                "beta_nul_poisson": round(s6["beta_null_mean"], 3),
                "g2": [round(s6["g2_min"], 2), round(s6["g2_max"], 2)],
                "g3": [round(s6["g3_min"], 2), round(s6["g3_max"], 2)],
                "C_SR_max": round(s6["c_sr_max"], 1),
                "C_SR_sans_croissance_L": True,
                "C2_litteral": [round(s6["c2_raw_min"], 1),
                                round(s6["c2_raw_max"], 1)],
                "rho": [round(s6["rho_min"], 1), round(s6["rho_max"], 1)],
                "z_paires_petit_delta": "+4 … +6",
                "h_top": round(h6sr["counts"]["h_fit"], 4),
                "n_orbites": h6sr["meta"].get("n_orbits",
                                       h6sr["meta"].get("n_orbites")),
                "n_paires_proches": s6["n_gap_pairs"],
                "n_paires_SR": s6["n_sr_pairs"],
                "verdict": "dépendances δ et δ² observées, constantes "
                           "normalisées bornées, excès SR mesuré",
            },
            "enonce_exact_a_prouver": (
                "H6 exact : bornes avec constantes indépendantes de L, sur "
                "toute la classe des flux mélangeants, pour les paires ET "
                "les triplets (les triplets séparent β=1 de β=2)"
            ),
            "obstacle_mesure": {
                "type": "facteur densité dans la forme littérale",
                "detail": "sans facteur ρ, C2 suit la densité (30→137 pour "
                          "ρ∈[25;110]) : la forme littérale n'est valable "
                          "que restreinte aux paires SR (C_SR ≤ 41,7 sans "
                          "croissance en L) ou normalisée par ρ",
                "second_obstacle": "énumération bornée à la période 8 "
                                   "(L ≤ 24,6) : pas de bras asymptotique",
            },
            "statut": "OUVERT — condition vérifiée, énoncé écrit, obstacle "
                      "mesuré ; pas de preuve",
        },

        "cible_R2_nouveau": {
            "resultat": "la cible R2(s) = 1 − sinc²(πs) est exacte pour "
                        "β=2 et n'est qu'une surmise pour β=1",
            "ecart_sup_goe": round(r2["synthese"]["goe_r2_ecart_sup"], 4),
            "ecart_rms_goe": round(r2["goe"]["ecart_rms_cible"], 4),
            "ecart_sup_gue": round(r2["synthese"]["gue_r2_ecart_sup"], 4),
            "ecart_rms_gue": round(r2["gue"]["ecart_rms_cible"], 4),
            "r_goe_mesure": round(r2["goe"]["r"], 4),
            "r_gue_mesure": round(r2["gue"]["r"], 4),
            "r_poisson_mesure": round(r2["poisson"]["r"], 4),
            "surmise_wigner_ecart_sup": {
                "goe": round(r2["goe"]["wigner_surmise_ecart_sup"], 4),
                "gue": round(r2["gue"]["wigner_surmise_ecart_sup"], 4),
            },
            "lecture": "l'ordre SR dominant produit la forme sin (β=2) ; la "
                       "classe orthogonale exige l'ordre suivant (triplets), "
                       "qui est la 2e contrainte de (H6)",
        },

        "hyp_h2": {
            "hypothese": "(H2) spectre absolument continu sur I₃ (Z³, faible "
                         "désordre) — reste n°1",
            "condition_numerique_verifiee": {
                "plateau_C_eta_lambda0.5": [
                    round(cert["full"][ks[0]]["C"][0], 4),
                    round(cert["full"][ks[0]]["C"][-1], 4)],
                "c_median_lambda0.5": round(
                    cert["partial"][ks[0]]["c_median_at_eta_frac"], 4),
                "fraction_sites_lambda_0.5": round(
                    cert["partial"][ks[0]]["frac_half"], 3),
                "fraction_sites_lambda_8": round(
                    cert["partial"][ks[1]]["frac_half"], 3),
                "fraction_sites_lambda_24": round(
                    cert["partial"][ks[2]]["frac_half"], 3),
                "scan_densite_p": {str(p): round(v, 4) for p, v in zip(
                    [1.0, 0.75, 0.5, 0.25],
                    [x[1] for x in cert["p_scan"]["c_median"]])},
                "pentes_PR": {
                    "bande_lambda_0.5": round(
                        h2["coexistence"]["in_band"]["0.5_slope"], 3),
                    "bande_lambda_8": round(
                        h2["coexistence"]["in_band"]["8.0_slope"], 3),
                    "bande_lambda_24": round(
                        h2["coexistence"]["in_band"]["24.0_slope"], 3),
                    "bord_lambda_8": round(
                        h2["coexistence"]["edge"]["8.0_slope"], 3),
                    "bord_lambda_24": round(
                        h2["coexistence"]["edge"]["24.0_slope"], 3),
                },
                "scaling": {"lambda_c": sc["fit"]["lambda_c"],
                            "nu": sc["fit"]["nu"],
                            "litterature": [sc["fit"]["lambda_c_litterature"],
                                            sc["fit"]["nu_reference_orthogonal"]]},
                "verdict": "certificat satisfait à faible désordre, échec à "
                           "λ=24 (fraction < 1/2), coexistence observée",
            },
            "enonce_exact_a_prouver": (
                "H2 exact : χ_{I₃}(H)ℓ² ⊂ H_ac, σ_PP ∩ I₃ = σ_SC ∩ I₃ = ∅ "
                "(problème 1 de Simon), avec λ₃ explicite"
            ),
            "obstacle_mesure": {
                "type": "barrière de taille finie sur I₃",
                "premier_etat": bar["first_L_with_state"],
                "L_requis": bar["need"],
                "rho_I3": 1.5e-3,
                "valeur_certificat": "πρ(I₃) ≈ 5e-3",
                "echelle_preuve": "L = 4^(20m) ≈ 1e193 pour λ=0,1",
            },
            "statut": "OUVERT — condition vérifiée, énoncé écrit, obstacle "
                      "mesuré ; prépublications 2026 non pair-évaluées",
        },

        "peer_review_2026": {
            "pdf_A": {
                "titre": "Absolutely Continuous Spectrum for Weak-Disorder "
                         "Anderson Models in Dimensions at Least Three",
                "auteur": "OpenAI", "date": "23 septembre 2026",
                "enonce": "Thm 1.1 : I_d ⊂ σ(H) et χ_{I_d}ℓ² ⊂ H_ac pour "
                          "0<λ<λ_d, d≥3 ; I₃ = (−6+e₂/2, −6+e₂), "
                          "e₂ ∈ (0, 1/100)",
                "certificat": "Prop 2.1 : |A| ≥ N/2, c ≤ ℑr_i ≤ C, "
                              "Ĝ existe, ℑĜ_ii ≥ c sur A, indépendant de η ; "
                              "L = 4^(20m) ≫ η⁻¹ avant η → 0",
                "corollaire": "Cor 1.2 : coexistence AC (I_d) / point pur "
                              "localisé (J) au même couplage",
                "ne_prouve_pas": ["le bord de mobilité (problème 1 de Simon)",
                                  "la diffusion (problème 3 de Simon)",
                                  "l'uniformité en d",
                                  "borne effective pour n*(d)"],
                "condition_testee": "vérifiée (plateau, c>0 sur ≥ moitié "
                                    "des sites)",
                "obstacle": "barrière L ≥ 90/186/402 sur I₃",
                "statut": "NON ÉVALUÉ PAR LES PAIRS",
            },
            "pdf_B": {
                "titre": "Absolutely Continuous Spectrum for the "
                         "Anderson–Bernoulli Model at Large Disorder and "
                         "Quantum Percolation in High Dimensions",
                "auteur": "Liu, Shi, Zhang", "arxiv": "2612.03331v2",
                "enonce": "Thm 1.1 : composante AC non nulle dans "
                          "2d+√(2d)·I pour d ≥ d₀ et λ ≥ 2√(2d)a*, "
                          "porteur ≥ moitié de la fenêtre, uniforme en λ",
                "corollaire": "percolation de sites Bernoulli densité 1/2 : "
                              "composante AC non nulle sur le cluster infini",
                "ne_prouve_pas": ["d₀ non explicite", "désordre faible",
                                  "bord de mobilité", "statistiques"],
                "condition_testee": "vérifiée (plateaux 1,08–1,32, fractions "
                                    "0,50–0,90 pour d=3,4,5)",
                "statut": "NON ÉVALUÉ PAR LES PAIRS",
            },
            "consequence": "si A est confirmé, (H2) passe de « ouvert » à "
                           "« résolu en d≥3 pour la loi uniforme » et le "
                           "reste ouvert de GBGS-β se résume à (H5)/(H6) + "
                           "(H3)",
        },

        "preuves": [
            "Proposition 1 : (H1)-(H4) + (H5) ⟹ BGS pour le billard "
            "(transitivité des limites faibles)",
            "Proposition 2 : (H1)-(H4) + ((H5) ∨ (H6)) ⟹ GBGS-β",
            "Lemme 2 : structure de la correction SR → −sinc²(πs) (sous H6)",
            "Lemme 3 : cocycle exact des actions (preuve)",
            "Lemme 4 : échec du CLT (preuve)",
            "Lemme 5 : échappement → |A| ≥ ln(1/ε)/(h_top·T) (heuristique, "
            "marquée telle quelle)",
            "Lemme 6 : dualité poids ↔ revivals (preuve exacte)",
            "Lemme de détermination : R2 = 1 − sinc²(πs) + noyau "
            "déterminantiel réel ⇒ noyau sin (preuve)",
            "Lemme de continuité : les statistiques d'espacement sont des "
            "fonctionnelles continues (preuve)",
        ],

        "statut_global": {
            "conjecture": "GBGS-β RESTE UNE CONJECTURE",
            "explication": "les trois hypothèses centrales (H2), (H5), (H6) "
                           "sont vérifiées NUMÉRIQUEMENT (condition "
                           "satisfaite), leur énoncé exact est écrit, et "
                           "leur obstacle est mesuré — mais aucune n'est "
                           "prouvée ; la réduction, elle, est prouvée",
            "conditions_requises": ["prouver (H5)", "prouver (H6)",
                                    "prouver (H2)"],
        },
    }

    path = os.path.join(DATA, "rapport_p1p2.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1, allow_nan=False)
    print(f"écrit {path} ({os.path.getsize(path) // 1024} ko)")


if __name__ == "__main__":
    main()
