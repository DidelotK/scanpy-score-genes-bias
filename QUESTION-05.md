# Question 05 — le défaut de `score_genes` sur un tirage au sort de listes publiées

Pré-enregistrée le 2026-12-21, **avant** tout calcul de `W`, de `Δ` ou de p-value sur
les listes concernées. Les règles sont celles codées dans
[`scripts/msigdb05.py`](scripts/msigdb05.py), commité juste après ce fichier.

## 1. Pourquoi

L'[analyse 04](rapport-04-structure-artefact.md) laisse trois trous.

1. **H3 comparait des listes curées à un tirage uniforme.** Il manquait des listes
   publiées de même taille, sans rapport avec la sénescence.
2. **H1 a été mesurée sur des listes construites**, et H4 sur 13 listes choisies à la main.
3. **La lecture utile de H4 est venue après coup** : les 17 désaccords restants étaient
   tous des franchissements marginaux du seuil. Une observation post hoc se teste sur
   d'autres données avant d'être affirmée. C'est l'objet de K5.

**Une erreur de l'analyse 04 est corrigée ici.** Elle affirmait que MSigDB n'expose pas
d'énumération sans compte. C'est faux : les collections complètes sont en accès libre sur
`data.broadinstitute.org`. Un tirage au sort dans une population énumérée est donc possible.

## 2. Ce que je sais déjà

- Tous les résultats de H1, H3, H4 et trois signatures sur treize de H2.
- Pour la population de ce travail : **les noms et les tailles des listes, rien d'autre**.
  La phase `population` a tourné avant ce commit pour vérifier que chaque signature a
  assez de comparables (de 25 à 218). Aucun `W`, aucun `Δ`, aucune p-value.

## 3. Population et échantillon

- MSigDB 2026.2.Hs, les quatre collections d'où viennent les 13 signatures : CGP,
  Reactome, WikiPathways, GO BP. Sommes SHA-256 dans `results/gtex/echantillon05.json`.
- Exclues : les 13 signatures, et tout nom contenant l'un des motifs du script
  (`SENESC`, `AGING`, `AGEING`, `_AGED`, `SASP`, `SEN_MAYO`, `TELOMER`, `LONGEVITY`,
  `PROGERI`). L'exclusion porte sur le nom, pas sur le contenu : une liste sans rapport
  affiché peut partager des gènes avec une signature.
- Taille dans l'univers GTEx de 20 à 500 pour K1, de 30 à 500 ailleurs (grille de
  calibration de `W`).
- **Échantillon** : 100 listes par collection, tirées uniformément, graine 5. Les 40
  premières de chaque collection servent à K4 et K5. Aucun remplacement.
- GTEx, scores, pondérations et nuls : ceux de l'analyse 04, code importé. Seule
  différence, 5 000 listes par nul au lieu de 20 000 pour les p empiriques, soit une
  erreur Monte-Carlo de 0,003 environ sur un p de 0,05.

## 4. Hypothèses et règles

Trois issues partout. `atteinte` et `rejetee` répondent à l'énoncé en gras.

**K1 — les signatures de sénescence sont plus déséquilibrées que les listes publiées
comparables.** Pour chaque signature, rang de son `W` (0 à 1) parmi les listes de même
collection et de taille à ± 10 %. Unités : les signatures qu'aucune autre ne contient.
Atteinte si l'IC à 95 % (Student) du rang moyen est au-dessus de 0,5. Rejetée si cet IC
est sous 0,5, ou si l'IC à 90 % tient dans [0,25 ; 0,75]. Indéterminée sinon.

**K2 — une majorité des listes publiées dépasse le 95ᵉ centile de `W` d'un tirage
uniforme.** Recensement de la population. Atteinte si c'est vrai dans les quatre
collections, rejetée si ce n'est vrai dans aucune, indéterminée sinon.

**K3 — la relation entre `W` et `Δ` tient sur des listes réelles.** Corrélation partielle
de H1, IC par rééchantillonnage des listes. Atteinte si ρ ≥ 0,40 et borne basse > 0,20.
Rejetée si ρ < 0,20. Indéterminée sinon.

**K4 — la correction divise au moins par deux les désaccords entre nuls.** Rapport
`D_B / D_A`, totaux sur les 160 listes, IC à 95 % par rééchantillonnage des listes.
Atteinte si l'IC est entièrement sous 0,5, rejetée s'il est entièrement au-dessus.

**K5 — les désaccords qui restent après correction sont marginaux.** Un désaccord est
marginal si ses deux p diffèrent de moins de 0,05. Part des désaccords `D_B` marginaux,
IC à 95 % par rééchantillonnage des listes. Atteinte si l'IC est entièrement au-dessus de
0,90, rejetée s'il est entièrement au-dessous. Indéterminée s'il reste moins de 30
désaccords.

**Publié sans verdict** : le sens des désaccords ; le nombre de listes et de tissus où la
conclusion change entre scanpy et la version corrigée, à nul identique ; les résultats par
collection.

## 5. Banc d'essai

`scripts/banc_seuils05.py`, lancé avant ce commit, importe les fonctions de verdict du
script : les trois branches des cinq règles sont vivantes
([`results/banc_seuils05.json`](results/banc_seuils05.json)). Ses lois sont des priors
larges, pas des mesures. Un banc vert n'est pas une validation.

## 6. Limites connues d'avance

- `W` et `Δ` sont apparentés par construction : K3 vérifie une cohérence, pas une loi.
- K1 n'a que neuf unités ; seul un écart net sera détecté.
- Des listes de la population se recouvrent. Le rééchantillonnage par liste traite les
  tissus comme solidaires, mais pas les listes apparentées : ses IC sont un peu optimistes.
- Un seul jeu de données, un seul trait (l'âge).
- Un désaccord entre nuls n'est pas une erreur dans une publication donnée.

## 7. Règles de conduite

Aucun seuil ne bouge après ce commit. Aucun verdict n'est lu avant que toutes les listes
d'une phase soient calculées ; le script s'arrête s'il en manque. Une liste sans nul
apparié dans plus de 4 tissus est écartée de K3, comptée, jamais remplacée. Aucune
conclusion biologique ni clinique.
