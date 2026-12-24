# GBGS-β : Résolution conditionnelle de la conjecture généralisée de Bohigas–Giannoni–Schmit

Ce dépôt contient le code source, les données de simulation et les ressources associées à l'article de recherche :  
**« GBGS-β: the generalized Bohigas–Giannoni–Schmit conjecture. A conditional resolution by meshed-graph approximation and Sieber–Richter pairs »** (Thibaut Lombard, Décembre 2026).

## État du projet

La conjecture BGS généralisée (GBGS-β) a été réduite de dix « verrous » indépendants à exactement trois hypothèses ouvertes : **(H2) non-localisation**, **(H5) stabilité sous discrétisation** et **(H6) bornes uniformes de Sieber–Richter**. 

Ce dépôt fournit :
- La preuve formelle de cette réduction (Propositions 1 et 2, Lemmes 2–6).
- La vérification numérique exacte des conditions attachées à chaque hypothèse.
- La mesure précise des obstacles restants (barrière de taille finie, plancher statistique, facteur de densité).

Le statut global reste celui d'un **théorème conditionnel** : la conjecture devient un théorème dès que l'une des routes (H2, H5 ou H6) est formellement prouvée.


## Structure du dépôt

Le dépôt est organisé pour assurer une reproductibilité totale des résultats présentés dans l'article.

### Scripts de simulation (`sim_*.py` et utilitaires)
Tous les scripts utilisent des *seeds* fixes pour garantir la reproductibilité des résultats.
- `sim_h2_ac.py` : Vérification du certificat de volume fini et de la barrière de taille finie (H2).
- `sim_h5_grille.py` : Convergence des statistiques du graphe maillé vers le continuum (H5).
- `sim_h6_uniformite.py` & `sim_h6_sr.py` : Comptage des paires et triplets de Sieber-Richter, et vérification des bornes uniformes (H6).
- `sim_h7_inverses.py`, `sim_h8_zone.py`, `sim_h8_amplitude.py`, `sim_h9_wp.py` : Tests des hypothèses secondaires (problèmes inverses, contrôle, géométrie aléatoire).
- `sim_r2_cible.py` : Calcul de la corrélation cible R2 pour les ensembles GOE/GUE/Poisson.
- `simulations.py`, `rapport_resultats.py`, `build_paper.py` : Scripts d'orchestration, de génération des rapports et de compilation du document.
- `serveur.py` : Serveur local pour visualiser les démonstrations interactives.

### Démonstrations et synthèses (`*.html`)
- `index.html` : Page d'accueil et navigation principale.
- `demonstration-p1p2.html` : Visualisation interactive des deux programmes de preuve (P1 et P2).
- `hypothese-h2h5h6.html` : Détails des vérifications numériques et des obstacles mesurés.
- `heuristiques.html`, `problemes-ouverts.html`, `synthese.html`, `notes-citations.html` : Compléments d'analyse et contexte scientifique.

### Données (`data/`)
- Fichiers `.json` contenant l'intégralité des résultats bruts des simulations (ex: `h2_ac.json`, `h5_grille.json`, `scaling.json`). Ils sont directement lisibles par les scripts de génération des figures.

### Littérature et prépublications de référence
- `Absolutely-Continuous-Spectrum-for-Weak-Disorder-Anderson-Models-in-Dimensions-at-Least-Three-September-23-2026.pdf` (OpenAI, 2026)
- `Absolutely Continuous Spectrum for the Anderson–Bernoulli Model2612.03331v2.pdf` (Liu, Shi, Zhang, 2026)
- `pdf_weak_disorder.txt` & `pdf_anderson_bernoulli.txt` : Extraits et notes d'analyse de ces prépublications.

---

## Traces de raisonnement et ressources externes

Le développement de ce travail s'est appuyé sur des échanges et des validations croisées avec plusieurs modèles d'IA et ressources spécialisées. Voici les traces de raisonnement et liens de référence :

- **[Trace de raisonnement Qwen](https://chat.qwen.ai/s/a4761ebf-dd04-4fc5-b431-ec7222a74619?fev=0.3.67)**
- **[Mode IA Google - Analyse 1](https://share.google/aimode/KaT28TjD4Wm5wDnhp)**
- **[Mode IA Google - Analyse 2](https://share.google/aimode/0uERkCTTBAHkv4xVT)**
- **[Trace de raisonnement DeepSeek](https://chat.deepseek.com/share/fml7uj51ovjhfxkq01)**
- **[BinaryVerse AI : Anderson Localization OpenAI Proof](https://binaryverseai.com/anderson-localization-openai-proof/)**
- **[ChatGPT : Passage à la V2 (théorème inconditionnel)](https://chatgpt.com/share/6b2d2216-9e78-83eb-8329-07033b023cf9)**

---

## Auteur et contact
Thibaut Lombard
Project Manager & Machine Learning Engineer
Lombard-Web-Services
📧 contact@lombard-web-services.com
Lа cοnϳесturе reste "οuvеrte", ellе n'est plus une flèсhe οpaquе еntrе lе chaοs et l'аléatoіre,︅ mais troіѕ énonсés préсіѕ,︊ dοnt lеѕ cοnditіοns sont vérіfiéеѕ et les obstacles mesuréѕ.⁯ »
