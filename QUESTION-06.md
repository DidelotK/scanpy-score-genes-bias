# Question 06 — le défaut de `score_genes` sur des matrices de cellules uniques

Pré-enregistrée le 2026-12-22, **avant** tout calcul de `W`, de `Δ`, de score ou
de p-value sur ce jeu de données. Les règles sont celles codées dans
[`scripts/sc06.py`](scripts/sc06.py) et
[`scripts/verdicts06.py`](scripts/verdicts06.py), commités juste après ce
fichier. Tout écart entre ces fichiers et celui-ci est un bug, pas une mise à
jour.

Les hypothèses portent la lettre **S** (cellules uniques). H appartient à
l'analyse 04, K à l'analyse 05.

## 1. Pourquoi

Les cinq analyses rendues portent toutes sur du tissu entier. Le `README.md` du
dépôt le reconnaît comme la limite la plus sérieuse de l'ensemble : « One bulk
dataset, one trait. Nothing is measured on single cells, scanpy's main use. »
C'est aussi la première objection qu'un relecteur formulerait, et c'est le
régime qui décide si ces chiffres comptent pour la discussion en cours sur
`score_genes`.

Il y a une raison mécanique de penser que le régime change tout. `score_genes`
découpe les gènes en 25 classes d'abondance par `rank(method="min") // (G/24)`,
puis tire un groupe de contrôles **par classe occupée** au lieu d'un **par gène
de la liste**. Sur une matrice creuse, une grande partie des gènes a la même
valeur moyenne — zéro ou presque — donc le rang minimal est partagé par des
milliers de gènes, qui tombent tous dans la même classe. Le nombre de classes
réellement occupées s'effondre, et c'est exactement la quantité par laquelle le
défaut opère.

Mais le sens de l'effet n'est pas déductible. Moins de classes occupées peut
rendre les deux pondérations **plus proches** (à la limite, une seule classe
occupée les rend identiques) aussi bien que plus éloignées. Personne ne le sait.
Un « quasi nul » serait un résultat utile et sera rapporté tel quel.

## 2. Ce que je sais déjà

Règle du dépôt : ce qui est connu au moment de fixer les seuils est déclaré ici.

- **Tous les résultats des analyses 01 à 05**, y compris les verdicts K1 à K5, le
  rapport `D_B/D_A = 0,094` sur bulk et les `Δ` des 397 listes publiées de
  l'analyse 05. Ces fichiers servent ici de comparateur, et ils sont commités
  depuis le 22/12 au matin, donc antérieurs à ce pré-enregistrement.
- **Un inventaire du jeu de cellules uniques a tourné avant ce commit**
  (`scripts/inventaire06.py`, `results/sc06/inventaire06.json`). Il ne mesure que
  des **effectifs** : nombre de cellules, de types cellulaires, de donneurs,
  distribution des âges, et taille de l'univers de gènes selon quatre règles de
  détection candidates. Précédent explicite : la phase `population` de
  l'analyse 05 a tourné avant le commit de `QUESTION-05.md` pour la même raison,
  et sa section 2 le déclare. Le motif est le même : l'analyse 04 a payé cher
  d'avoir fixé H2 sans vérifier qu'elle était éprouvable, alors que c'était
  calculable le jour même.
  Ce que l'inventaire a mesuré, et que je connais donc : **1 821 725 cellules,
  108 donneurs, 38 types cellulaires annotés, âges de 11 à 65 ans (25 valeurs
  entières distinctes)**. Tailles d'univers selon la règle de détection :
  27 182 gènes à « ≥ 3 cellules », **11 225 à « ≥ 1 % des cellules »**,
  7 393 à « ≥ 5 % », et **2 471 à la règle du bulk « ≥ 20 % »**. Ce dernier
  chiffre est la raison chiffrée de l'écart de règle annoncé en section 4 :
  appliquer la règle du bulk ici écarterait 92 % des gènes détectés.
  Vingt-quatre types cellulaires passent la règle d'inclusion de la section 4,
  tous avec 107 ou 108 donneurs et l'étendue d'âge complète.
- **Ce que l'inventaire n'a délibérément pas mesuré** : le taux de zéros par
  unité, le nombre de classes d'abondance occupées, et toute valeur de `W`, de
  `Δ` ou de p. Les deux premiers sont sous hypothèse (S4) ; les regarder avant de
  fixer leur seuil serait la faute que la section 10 de `QUESTION-04.md`
  interdit.
- **Une sonde de coût a tourné avant ce commit** (`--phase sonde`,
  `results/sc06/cout06.json`) sur une liste de 124 gènes tirée avec la graine
  jetable 999, hors de la population de l'analyse. Elle n'écrit **que des
  durées** : 12,6 s par unité pour `Δ`, 30,2 s pour `D_A`/`D_B`, soit **6,7 h et
  8,0 h** aux tailles fixées en section 4. Le dépôt exige qu'un chiffre de coût
  sorte d'un fichier ; il ne peut pas en sortir sans avoir été mesuré une fois,
  et l'analyse 04 a appris qu'une estimation faite de tête se trompe d'un facteur
  deux. C'est ce chiffre qui a fixé le nombre de jeux de gènes scorés, avant que
  le moindre `Δ` soit calculé. La sonde emploie `k = 124`, au-dessus de la taille
  médiane attendue, donc l'estimation est plutôt haute.
- Ordre de grandeur de connaissance générale, pas une mesure de ce jeu : une
  matrice 10x de PBMC est creuse à environ 90–95 %. C'est pourquoi aucun seuil de
  S4 ne porte sur une **valeur absolue** de taux de zéros, seulement sur une
  **relation entre unités**.

## 3. Le jeu de données, et pourquoi celui-là

**Human Immune Health Atlas**, Allen Institute for Immunology — Gong *et al.*,
*Nature*, 2025, [doi:10.1038/s41586-025-09686-5](https://doi.org/10.1038/s41586-025-09686-5),
collection CZ CELLxGENE Discover
[`77f9d7e9`](https://cellxgene.cziscience.com/collections/77f9d7e9-5675-49c3-abed-ce02f39eef1b),
schéma CELLxGENE 7.1.0, chimie 10x 3′ v3.

Trois propriétés décident du choix :

1. **108 donneurs sains** — pédiatriques, jeunes adultes, adultes âgés — sans
   antécédent de maladie chronique ou auto-immune, de l'infection chronique ni
   d'allergie sévère.
2. **L'âge du donneur est porté par chaque cellule**
   (`obs/sample.subjectAgeAtDraw`). La question posée est donc **exactement celle
   des analyses bulk** : le score monte-t-il avec l'âge. La comparaison entre
   régimes est directe, et non analogique.
3. **Annotations de type cellulaire standardisées** (`obs/cell_type`, Cell
   Ontology), ce qui donne les unités d'analyse.

**Alternative écartée, et pourquoi.** Tabula Sapiens couvre 35 tissus, ce qui
ressemble davantage aux 49 tissus GTEx, mais ne compte que 3 à 15 donneurs par
tissu (3 pour le pancréas). La question de l'âge y serait sans puissance. Un
atlas multi-tissus mal doté en donneurs est moins utile ici qu'un seul
compartiment bien doté — et la contrepartie, un seul compartiment, est énoncée en
section 8.

**Ce qui est téléchargé.** La collection expose huit fichiers : l'atlas entier et
sept fichiers par lignage. Les sept lignages **partitionnent exactement** l'atlas
(leurs effectifs somment à 1 821 725 cellules, le compte de l'atlas), donc on
télécharge les sept et il n'y a **aucune sélection de fichier à justifier**.
`scripts/download_iha06.py` échoue si la somme ne tombe pas juste, et échoue si le
compte lu dans un fichier diffère de celui annoncé par l'API. Sommes SHA-256 dans
`data/checksums.json` et `data/iha06/provenance06.json`.

**Licence et citation — ce qui est vérifié et ce qui ne l'est pas.** Vérifié le
2026-12-22 : accès libre sans compte, données dé-identifiées (le schéma CELLxGENE
interdit les identifiants directs), article publié. Chaque fichier porte sa
chaîne de citation dans `uns/citation`, recopiée telle quelle dans la provenance ;
c'est elle qui sera citée. **Non vérifié, et il faut le dire** : les pages lues de
CZ CELLxGENE Discover (`https://cellxgene.cziscience.com/tos/`, « Last Updated:
December 15, 2025 ») n'énoncent **aucune licence Creative Commons** pour les jeux
hébergés. Des sources secondaires annoncent du CC BY 4.0 ; la source primaire
décrit une permission accordée à Biohub d'héberger et de dériver, pas une licence
au réutilisateur. On n'affirmera donc pas « CC BY 4.0 ». Les données de séquence
brutes (dbGaP phs003841) sont en accès contrôlé et **ne sont pas utilisées**.

## 4. Les unités, l'univers de gènes et la variable de sortie

**Unité d'analyse = un type cellulaire** (`obs/cell_type`), l'analogue d'un tissu
GTEx. Règle d'inclusion, fixée ici : au moins **3 000 cellules** et au moins
**50 donneurs** dans l'atlas. Les types écartés sont comptés et nommés, jamais
complétés.

**Sous-échantillonnage.** 1 500 cellules par unité, **stratifiées par donneur au
prorata** (méthode du plus fort reste, au moins une cellule par donneur), graine
6. Pourquoi stratifier : l'âge est une propriété du donneur, et un tirage
uniforme pourrait laisser un donneur hors de l'échantillon et rétrécir l'étendue
de la variable de sortie. Pourquoi plafonner : le harnais travaille sur des
matrices denses en float64, et c'est le plafond qui garde le coût du même ordre
qu'un tissu GTEx.

**Univers de gènes.** Gènes détectés (compte brut non nul) dans **au moins 1 %
des cellules de l'atlas entier**, appliqué **une fois** comme le ferait un
utilisateur, identique pour toutes les unités. Les classes d'abondance sont en
revanche recalculées **par unité**, comme elles le sont par tissu sur GTEx.

**Écart assumé avec les analyses bulk, et pourquoi.** La règle du dépôt pour le
bulk (`filter_genes`, détecté dans ≥ 20 % des échantillons) n'est **pas** reprise.
Sur une matrice creuse elle ne laisserait que les gènes les plus exprimés, donc
elle effacerait précisément le régime qu'on veut mesurer. La règle retenue est
celle de la pratique en cellules uniques (`sc.pp.filter_genes`). Les quatre
tailles d'univers mesurées par l'inventaire sont publiées, pour que le lecteur
voie ce qu'aurait donné chaque règle.

**Normalisation.** CP10K puis `log2(x+1)`, depuis `raw.X`. Le `X` fourni n'est pas
employé : sa transformation n'est pas déclarée dans le fichier
(`uns/x_approximate_distribution` est absent), et une analyse ne doit pas dépendre
d'une convention non écrite. La base du logarithme est sans effet sur les classes
d'abondance (un changement de base est un facteur positif, qui préserve les rangs
des moyennes) et sans effet sur Spearman.

**Variable de sortie : l'âge du donneur, porté par la cellule.** Spearman entre le
score et l'âge, sur les cellules de l'unité.

**Pseudo-réplication : reconnue, pas contournée.** Corréler sur les cellules
traite les cellules d'un même donneur comme indépendantes, ce qu'elles ne sont
pas. Ce bras reste **primaire** pour deux raisons : c'est ce que fait un
utilisateur de `score_genes` sur un AnnData, et les deux nuls subissent
exactement la même pseudo-réplication, ce qui laisse `D_A` et `D_B` comparables
entre eux — et c'est leur rapport, pas la p-value, qui porte les verdicts. Un
**bras secondaire par donneur**, qui l'élimine en moyennant les scores par
donneur avant de corréler, est calculé et publié **sans verdict**, pour que
l'écart entre les deux niveaux d'agrégation soit visible.

**Les jeux de gènes sont ceux de l'analyse 05**, sans nouvelle sélection : la
population MSigDB 2026.2.Hs, son tirage au sort (graine 5) et l'ordre des noms
viennent de `echantillon05.json`, pré-enregistré et commité avant l'analyse 05.
Seule la **taille** change, l'univers n'étant pas le même ; la règle d'inclusion
reste 30 à 500 gènes après intersection, et les jeux qui en sortent sont comptés
et nommés, jamais remplacés. On score les **20 premiers de chaque collection**
pour `Δ` (80 jeux) et les **10 premiers de chaque collection** pour `D_A`/`D_B`
(40 jeux) : des sous-ensembles emboîtés dans l'ordre déjà commité, donc aucun
choix nouveau. Le motif est le coût, et il est chiffré par la sonde.

## 5. Hypothèses et règles

Trois issues partout. `atteinte` et `rejetee` répondent à l'énoncé en gras ;
« indéterminée » est un verdict honorable.

**S1 — sur cellules uniques, l'écart structurel entre les deux pondérations est
plus grand que sur bulk.** Pour chacune des cinq tailles de la grille de
calibration de l'analyse 04 (30, 60, 124, 250, 500), on tire 2 000 listes
uniformes par unité (graine 6) et on prend la médiane de `W`. Statistique :
médiane, sur les unités, de l'écart au `W` médian du bulk à la même taille
(`calib_structure04.json`, commité le 2026-12-20). IC à 95 % par
rééchantillonnage des unités (10 000 tirages). **Atteinte** si les cinq IC sont
entièrement au-dessus de 0 ; **rejetée** s'ils sont tous entièrement au-dessous ;
**indéterminée** sinon. Cette mesure ne demande **aucune variable de sortie** :
c'est la plus propre du lot.

**S2 — pour les mêmes jeux de gènes publiés, le biais `Δ` du nul apparié est plus
grand sur cellules uniques que sur bulk.** `Δ` est la quantité de l'analyse 04 :
`|moyenne du nul apparié sous A| − |moyenne sous B|`, agrégée par la médiane sur
les unités (sur bulk, la médiane par grappe anatomique). Comparaison **appariée
par jeu de gènes**, le `Δ` bulk étant lu dans `verdicts05.json`. IC à 95 % de la
différence médiane par rééchantillonnage des jeux de gènes. **Atteinte** si l'IC
est entièrement au-dessus de 0, **rejetée** s'il est entièrement au-dessous,
**indéterminée** sinon.

**S3 — la correction divise au moins par deux les désaccords entre nul apparié et
nul uniforme, sur cellules uniques aussi.** Rapport `D_B/D_A`, totaux sur les 40
jeux de gènes, IC à 95 % par rééchantillonnage des jeux. **Atteinte** si l'IC est
entièrement sous 0,5 ; **rejetée** s'il est entièrement au-dessus ;
**indéterminée** sinon. À lire à côté du bulk : 902 → 85 sur 7 837 comparaisons,
rapport 0,094, IC [0,073 ; 0,120].

**S4 — le nombre de classes d'abondance occupées prédit le biais, d'une unité à
l'autre.** Spearman entre le nombre médian de classes occupées par les jeux de
gènes scorés dans une unité et le `Δ` médian de cette unité. p de permutation
(10 000 permutations), IC à 95 % par rééchantillonnage des unités. Le signe
attendu est **négatif** — moins de classes occupées, plus de biais — et il est
déclaré ici, avant les données. **Atteinte** si ρ ≤ −0,40 et p < 0,01 ;
**rejetée** si l'IC à 95 % est entièrement au-dessus de −0,40, ce qui dit que le
lien n'est pas aussi fort que le mécanisme l'annonce, ou qu'il a l'autre signe ;
**indéterminée** sinon. Le taux de zéros par unité est publié avec sa corrélation
au `Δ`, **sans verdict** : il est quasi colinéaire au nombre de classes occupées,
et c'est ce dernier que le mécanisme nomme.

**S5 — `W` transfère d'un régime à l'autre : le `Δ` d'un jeu de gènes est prédit
par sa structure, quel que soit le régime de données.** C'est l'hypothèse qui
peut échouer franchement, et c'est l'enjeu pratique : si elle tient, l'outil
d'audit de l'analyse 04 — calculer `W` sans jamais regarder la variable de
sortie — vaut aussi en cellules uniques ; sinon, il ne vaut que sur bulk.
Opération : ajuster `log(Δ) ~ 1 + W + log(k)` par moindres carrés sur les **397
listes publiées de l'analyse 05, déjà commitées** (aucun calcul nouveau côté
bulk), puis prédire le `Δ` de chaque jeu de gènes à partir de son `W`
**mesuré sur cellules uniques** et de sa taille. Statistique : médiane du rapport
`Δ` observé / `Δ` prédit, IC à 95 % par rééchantillonnage des jeux de gènes.
**Atteinte** si l'IC tient dans [0,75 ; 1,333] ; **rejetée** s'il est entièrement
hors de cette bande ; **indéterminée** sinon, ou s'il reste moins de 15 jeux
jugeables. Un jeu dont le `W` tombe **hors de la plage de `W` du bulk** n'est pas
extrapolé : il est écarté, compté et nommé, conformément à la règle du dépôt qui
interdit d'extrapoler une grille de calibration.

**Publié sans verdict** : le sens des désaccords ; le bras par donneur ; les
résultats par collection et par unité ; le nombre de classes occupées et le taux
de zéros de chaque unité ; les quatre tailles d'univers candidates.

## 6. Banc d'essai

`scripts/banc_seuils06.py`, lancé **avant** ce commit (obligation C2.4), importe
les fonctions de verdict de `sc06.py` : il éprouve le code qui décidera, pas une
recopie. Les trois branches des cinq règles sont vivantes
([`results/banc_seuils06.json`](results/banc_seuils06.json)).

**Il a corrigé une de ces règles avant qu'elle soit commitée.** La première
rédaction de S4 rejetait si l'IC de ρ tenait dans [−0,20 ; 0,20]. Le banc l'a
déclarée **impossible** : avec une vingtaine d'unités, la demi-largeur de Fisher
vaut 0,37 à 0,66, donc un IC aussi étroit ne peut jamais survenir, et la règle ne
pouvait rendre qu'un seul verdict. Prouver l'absence de lien demanderait des
centaines d'unités, que ce jeu n'a pas. La règle réécrite tranche une question
que le dispositif peut trancher : le lien est-il **aussi fort** que le mécanisme
l'annonce. Ce n'est pas un seuil déplacé — rien n'avait encore été commité, et
aucune donnée n'avait été vue.

**Ce que le banc annonce de la sévérité des règles, pour qu'on ne le découvre pas
après** : sous ses lois déclarées, la branche `atteinte` de S5 ne se déclenche que
dans 5,8 % des tirages. Elle est vivante, mais S5 est la plus exigeante des cinq,
parce qu'une bande d'équivalence demande un intervalle étroit. Ses lois sont des
priors larges, non sourcées, et le banc l'imprime.

## 7. Conventions reprises sans modification

- Les trois pondérations (A = `scanpy` actuel, B = PR #4373 par gène, C = Seurat),
  les deux nuls et la quantité `W` sont **importés** de
  `ctrlvariants.py`, `permnull.py`, `calib_structure04.py` et
  `calib_artefact04.py`. Seule C n'est pas employée ici : l'analyse 03 l'a déjà
  située, et l'ajouter triplerait le coût sans répondre à la question du régime.
- 25 classes d'abondance, `ctrl_size = 50`, gènes de la liste exclus des
  contrôles, graines fixes, p empiriques par `(compte+1)/(N+1)`.
- 1 000 réplicats de nul pour `Δ` (comme la calibration 04), 5 000 listes par nul
  pour les p empiriques (comme l'analyse 05, et non 20 000 : l'erreur
  Monte-Carlo sur un p de 0,05 vaut alors environ 0,003).
- Reprise par unité de travail, avec une empreinte qui couvre les paramètres, la
  **composition** de l'univers de gènes et celle du jeu de gènes. Changer l'un
  invalide le point de reprise au lieu de mélanger deux calculs.
- Toute statistique agrégée sur les unités porte un intervalle rééchantillonné,
  comme l'exige la section 7 de `QUESTION-04.md`.

## 8. Limites connues d'avance

- **Un seul compartiment.** Les PBMC ne sont pas un atlas multi-tissus. Rien ici
  ne dit ce que donnerait un tissu solide dissocié, dont la structure de
  dispersion diffère.
- **Pseudo-réplication du bras primaire**, décrite en section 4. Le bras par
  donneur la mesure, il ne la corrige pas pour les verdicts.
- **`W` et `Δ` sont apparentés par construction** : S5 vérifie un transport entre
  régimes, pas une loi.
- **Un seul trait**, l'âge, comme dans toutes les analyses précédentes.
- **La variable d'âge a un trou.** La cohorte est bâtie en trois groupes
  (pédiatrique, jeune adulte, adulte âgé) et ne contient **aucun donneur dans la
  quarantaine** : les décennies présentes sont 10, 20, 30, 50 et 60. Spearman
  accommode cette distribution, mais ce n'est pas un échantillonnage uniforme de
  l'âge, et une relation non monotone y serait mal vue. Constaté par l'inventaire
  avant ce commit, et déclaré ici plutôt que découvert dans le rapport.
- **Les unités ne sont pas indépendantes** : les 24 types cellulaires viennent
  des mêmes 108 donneurs, et plusieurs sont des états voisins d'un même lignage
  (quatre sous-types de lymphocytes T CD4, trois de monocytes). Le
  rééchantillonnage par unité les traite comme échangeables, ce qu'elles ne sont
  pas, donc les IC de S1 et S4 sont optimistes. Même réserve que les « 49 tissus
  indépendants » rétablie dans le rapport 03.
- **Les jeux de gènes se recouvrent.** Le rééchantillonnage par jeu traite les
  unités comme solidaires, mais pas les jeux apparentés : ses IC sont un peu
  optimistes. Même réserve que K4.
- **Les p-values ne sont pas corrigées** pour la multiplicité, et un désaccord
  entre nuls n'est pas une erreur dans une publication donnée.
- **1 500 cellules par unité** est un plafond de coût, pas une propriété du jeu.
  Un plafond plus haut rapprocherait les p de leur valeur asymptotique sans
  changer la structure des classes d'abondance, qui est ce qui porte le défaut.
- **Aucune conclusion biologique ni clinique**, et aucun jugement sur `scanpy`
  comme logiciel.

## 9. Règles de conduite

Aucun seuil ne bouge après ce commit ; un amendement s'ajoute en fin de fichier,
daté et justifié, jamais une modification en place. Aucun verdict n'est lu avant
que toutes les unités de travail d'une phase soient calculées ; le script
s'arrête s'il en manque. Un jeu de gènes sans nul apparié dans plus de 10 % des
unités est écarté, compté, jamais remplacé. Tout garde-fou échoue quand il ne
peut pas vérifier. Un chiffre rapporté n'est pas un résultat tant qu'il n'a pas
été re-dérivé depuis les fichiers : la synthèse sera recalculée par un script
indépendant qui n'importe pas le code d'origine. Si un résultat contredit une
conclusion antérieure du projet, il est dit tel quel dans le rapport.

---

## Amendement 1 — 2026-12-22, un contrôle post hoc sur l'origine de l'écart de `W`

Ajouté après avoir vu le résultat de S1 et **avant** d'écrire le rapport. Cet
amendement **ne déplace aucun seuil** et **ne change aucun verdict** : S1 reste
tranchée par la règle de la section 5, telle qu'elle a été commitée. Il déclare
un calcul **descriptif, sans verdict**, et dit pourquoi il est devenu nécessaire.

**Ce que la phase structurelle a montré, et qui pose un problème de lecture.** Le
`W` des listes aléatoires est plus *petit* sur cellules uniques que sur bulk, et
l'écart croît avec la taille de la liste. Cela va contre le mécanisme énoncé en
section 1, qui prévoyait l'inverse. Mais en regardant *pourquoi*, un défaut de la
comparaison apparaît, et il n'est pas dans les données : **les deux `W` ne sont
pas construits de la même façon.**

- Sur **bulk**, les classes d'abondance sont découpées tissu par tissu sur tous
  les gènes que le filtre de ce tissu retient (environ 33 000), puis les listes
  sont tirées dans l'intersection des 49 tissus (25 474 gènes). Classes découpées
  sur un ensemble, listes tirées dans un autre : les effectifs par classe
  deviennent inégaux dans l'univers de tirage.
- Sur **cellules uniques**, l'univers de tirage *est* l'ensemble sur lequel les
  classes sont découpées (11 225 gènes), donc les 24 classes y ont le même
  effectif à une unité près — 468 gènes chacune, vérifié.

Attribuer l'écart entier à la matrice creuse serait donc mettre au compte du
régime ce qui vient de la plomberie. Refuser de le mesurer serait pire.

**Ce qui est calculé.** `scripts/controle_univers06.py`, sur les mêmes 49 tissus
GTEx, purement structurel — aucun score, aucun âge, aucun tirage de contrôle —
produit trois variantes qui ne diffèrent que d'un pas à la fois :

| | Variante | Classes découpées sur | Univers de tirage |
|---|---|---|---|
| **A** | convention des analyses 02 à 05 | tous les gènes du tissu | 25 474 (intersection) |
| **B** | convention alignée sur 06 | l'univers de tirage | 25 474 |
| **C** | convention et taille alignées | l'univers de tirage | 11 225, tiré au sort |

L'écart total se décompose alors en trois parts lisibles : A→B la convention de
découpage, B→C la taille de l'univers, C→cellules uniques **le reste, et lui seul
peut être porté au compte du régime de données**.

**Garde-fou.** La variante A est recalculée par ce script avec un autre tirage de
listes que `calib_structure04.py` ; le script **échoue** si elle ne retombe pas
sur le `W` du fichier commité à 0,005 près. Sans cela, le contrôle ne comparerait
pas ce qu'il annonce.

**Ce que cet amendement ne fait pas.** Il n'ajoute pas d'hypothèse, il ne touche
pas aux règles de S1 à S5, et il ne requalifie pas le verdict de S1. Le rapport
énoncera le verdict pré-enregistré, puis la décomposition, puis ce que la
décomposition permet et ne permet pas de dire. Si le reste C→cellules uniques est
proche de zéro, il faudra écrire que **S1, telle qu'elle était posée, ne séparait
pas le régime de sa plomberie** — et le dire comme un défaut de ma règle, pas
comme un résultat.

---

## Amendement 2 — 22 décembre 2026, la même confusion atteint S5

**Pourquoi.** Le contrôle de l'amendement 1 a été lancé et a répondu : l'écart de
`W` entre bulk et cellules uniques vient presque entièrement de la convention de
découpage des classes (A→B), à peine de la taille de l'univers (B→C), et il ne
reste quasi rien pour le régime de données. Ce constat ne concerne pas que S1.
**S5 ajuste `log(Δ) ~ 1 + W + log(k)` sur les 397 listes bulk de l'analyse 05 —
dont les `W` sont de convention A — puis prédit le Δ des cellules uniques à
partir d'un `W` de convention B.** Les deux `W` ne sont donc pas sur la même
échelle, et S5 peut être rejetée pour cette seule raison, sans qu'aucun transport
de régime ait été mis en défaut.

Je ne l'avais pas vu en écrivant §5 : à ce moment-là je croyais `W` défini par la
seule liste de gènes. C'est faux, et c'est l'amendement 1 qui l'a établi.

**Ce que j'ajoute.** `scripts/controle_s5_06.py`, **post hoc, descriptif, sans
verdict**. Il recalcule le `W` des 397 listes bulk sous la convention B, réajuste
le modèle, et refait la comparaison de S5 avec ce second modèle. Il publie les
deux côte à côte, plus la corrélation entre `W` de convention A et `W` de
convention B sur ces mêmes 397 listes.

**Garde-fou.** Le script recalcule aussi le `W` de convention A et **échoue** si
l'écart médian avec le `W` commité par l'analyse 05 dépasse 0,01. Il échoue
également si une liste ne retrouve pas son `k` dans l'univers commun, parce qu'il
comparerait alors autre chose que ce qu'il annonce.

**Ce que cet amendement ne fait pas.** Il ne change aucune règle : le verdict de
S5 reste celui que tranche la règle pré-enregistrée sur le modèle de convention A,
et c'est ce verdict-là que le rapport énonce. Il ne corrige pas non plus les Δ :
seuls les `W` sont recalculés, les 397 Δ bulk restent ceux de l'analyse 05,
produits sous la convention A. Un contrôle complet exigerait de refaire tous les
calculs GPU de l'analyse 05 sous la convention B ; ce n'est pas fait, et le
rapport le dira ainsi.

**Conséquence déjà acquise, à écrire quel que soit le résultat.** `W` n'est pas
une propriété de la seule liste de gènes : il dépend de la façon dont l'univers de
gènes et les classes d'abondance ont été construits. À l'intérieur d'une même
étude la convention est constante et les comparaisons entre listes restent
valides — les analyses 04 et 05 ne sont pas remises en cause. Mais **un `W`
publié n'est pas transportable d'une étude à l'autre sans que la convention soit
dite**, et le rapport 06 doit le signaler.

---

## Amendement 3 — 22 décembre 2026, relecture adverse du rapport 06 pour sélection favorable

**Pourquoi.** Une relecture adverse du dépôt voisin a trouvé une classe de défaut
que les garde-fous de ce dépôt ne savent pas voir : un tableau dont chaque
chiffre est exact, correctement re-dérivé depuis sa clé, et dont il manque la
moitié — la moitié la moins commode pour la phrase qui suit. Trois formes
voisines y ont été relevées : une arithmétique faite en prose à partir de
chiffres justes et qui compte faux, un en-tête de colonne recouvrant deux
grandeurs différentes, et une affirmation d'ordre des opérations qui n'a pas eu
lieu. Aucun de ces défauts n'est détectable par `assemble06.py` (qui refuse un
chiffre tapé à la main, pas une colonne absente) ni par `rederive06.py` (qui
recalcule ce qui est publié, pas ce qui ne l'est pas).

Le rapport 06 a donc été balayé pour cette classe de défaut le 22/12/2026 au
soir, sur `rapport-06-cellules-uniques.md` et `report-06-en.md`. **Rien n'est
corrigé par cet amendement** : une réparation faite le soir même sur un texte
déjà public vaut moins qu'une réparation faite à froid. Cet amendement
**consigne**, ne déplace aucun seuil, ne touche à aucune règle et ne requalifie
aucun verdict.

### A. Constats étayés par un fichier et une ligne

**A1 — Une affirmation fausse, et c'est la plus lourde.** § 5, S3,
[`rapport-06-cellules-uniques.md:159`](rapport-06-cellules-uniques.md) et
[`report-06-en.md:155`](report-06-en.md) : « Les deux intervalles se recouvrent :
rien ici ne permet de dire que la correction aide plus ou moins sur cellules
uniques qu'en bulk. » **Ils ne se recouvrent pas.** `verdicts06.json`,
`S3.ic95` = [0,1333 ; 0,4722] et `S3.bulk_analyse_05.ic95` = [0,0727 ; 0,1197] :
la borne basse des cellules uniques est au-dessus de la borne haute du bulk.
Aggravant : l'IC du bulk n'est **imprimé nulle part dans le rapport** (il n'est
que dans la § 5 de ce fichier), donc le lecteur ne peut pas vérifier
l'affirmation qu'on lui demande d'accepter. La phrase conclut dans le sens
prudent, ce qui est précisément la forme que prend ce défaut : elle ne
sur-vend rien, elle affirme simplement une chose que les chiffres contredisent.
À réparer, et à remplacer par une clé, pas par une autre phrase tapée.

**A2 — La moitié manquante d'un tableau, et c'est exactement le défaut du dépôt
voisin.** § 5, tableau de S1,
[`rapport-06-cellules-uniques.md:128`](rapport-06-cellules-uniques.md). Cinq de
ses six colonnes portent les deux régimes ; la sixième, « Classes occupées
(c. u.) », n'en porte qu'un. **La moitié bulk existe, mesurée et commitée** :
`controle_univers06.json`,
`variantes.A_convention_du_depot.<taille>.classes_occupees_mediane` = 17 / 21 /
23 / 24 / 24, contre 17 / 22 / 24 / 24 / 24 sur cellules uniques. Elles sont
quasi identiques. Or le paragraphe qui suit le tableau explique l'écart de `W`
par une occupation des classes « inégale » en bulk : montrée, la colonne bulk
n'étaye pas cette phrase en *nombre* de classes. Ce qui diffère réellement est
l'*effectif* des classes — `effectif_classe_min_max` = [3 ; 1440] en bulk contre
468 par classe sur cellules uniques, dans ce même fichier — et cette
quantité-là n'est montrée nulle part. Le mécanisme énoncé est juste ; la colonne
publiée pour l'étayer n'est pas celle qui l'étaye, et celle qui ferait hésiter le
lecteur est disponible et absente.

**A3 — Deux chiffres différents pour la même grandeur, sous deux en-têtes qui se
lisent pareil.** « `W` médian bulk » (§ 5, lignes 132 et 133) vaut 0,2139 à
k = 124 et 0,1986 à k = 250, lus dans `results/gtex/calib_structure04.json` ;
« A, convention du dépôt » (§ 7, lignes 217 et 218) vaut 0,2151 et 0,1990, lus
dans `controle_univers06.json`. C'est la même quantité, recalculée avec un autre
tirage de listes — ce que l'amendement 1 prévoyait, garde-fou à 0,005 près — et
**le rapport ne le dit pas**. Conséquence mesurable : à k = 124, les trois parts
de la décomposition du § 7 somment à −0,0484 alors que l'écart du § 5 vaut
−0,0472 ; un lecteur qui additionne les colonnes n'obtient pas le chiffre de
l'autre tableau. Il faut nommer la recomputation dans l'en-tête ou en note.

**A4 — Un même nom pour deux grandeurs.** « Classes occupées » désigne au § 5,
tableau de S1, la médiane sur 2 000 listes **aléatoires** de taille k par unité
(`sc06.py:364`), et au § 5, S4, lignes 173–175, la médiane sur les jeux de gènes
**réels** scorés dans l'unité (20 à 21). Les deux séries ne se recouvrent même
pas (17 contre 20 au bas de la grille) et rien dans le texte ne permet au lecteur
de comprendre pourquoi. C'est la forme « en-tête recouvrant deux grandeurs » de
la classe de défaut.

**A5 — Une colonne calculée sur un dixième de son échantillon, sans le dire.**
`sc06.py:364` : `occ = ... for l in listes[:200]`, alors que le `W_median` de la
même ligne du tableau porte sur les 2 000 listes. La réduction à 200 est un choix
de coût défendable, mais elle n'est déclarée ni dans ce fichier ni dans le
rapport.

**A6 — Une arithmétique en prose dont le dénominateur n'est pas celui qu'on
croit.** § 10, [`rapport-06-cellules-uniques.md:296`](rapport-06-cellules-uniques.md)
et `report-06-en.md:280` : « **135 listes écartées sur 265 retenues** ». « sur »
se lit « sur un total de » : le lecteur calcule 135/265 = 51 % d'attrition, quand
la population est de 400 (`verdicts06.json`, `n_jeux_ecartes` = 135 +
`n_jeux_retenus` = 265) et l'attrition de 34 %. Le total de 400 n'apparaît nulle
part dans le rapport. Ici l'erreur de lecture va **contre** l'auteur, ce qui ne
la rend pas moins fautive.

**A7 — Cinq limites promises par la § 8 de ce fichier ne sont pas portées au
rapport.** Vérifié par recherche littérale dans les deux versions : ni
« optimist », ni « indépendan », ni « multiplicit », ni « un seul trait », ni
« apparent » n'y figurent. Manquent donc :

- **un seul trait, l'âge** — alors que c'est la moitié de la phrase du README
  que cette analyse était censée lever (« One bulk dataset, one trait ») ;
- **les unités ne sont pas indépendantes** : 24 types cellulaires issus des
  mêmes 108 donneurs, dont quatre sous-types T CD4 et trois de monocytes, « donc
  les IC de S1 et S4 sont optimistes ». C'est la plus lourde des cinq : le
  tableau de S1 affiche des IC aussi serrés que [−0,0054 ; −0,0054] sans la
  moindre réserve, nulle part ;
- **les jeux de gènes se recouvrent**, donc les IC rééchantillonnés par jeu sont
  eux aussi optimistes ;
- **les p-values ne sont pas corrigées** pour la multiplicité ;
- **`W` et `Δ` sont apparentés par construction : S5 vérifie un transport entre
  régimes, pas une loi.**

**A8 — Les cinq exclusions de S5 sont toutes du même côté, et le rapport ne le
dit pas.** `verdicts06.json` : les 75 listes jugées couvrent `W` de 0,1788 à
0,4990 ; les cinq listes de `jeux_hors_plage` couvrent 0,1373 à 0,1544, donc
**toutes sous le plancher**, et toutes grandes (k de 200 à 322). L'exclusion est
pré-enregistrée (§ 5) et légitime ; le lecteur de « 5 listes sont hors de la
plage de `W` du modèle » (ligne 186) supposera qu'elles se répartissent des deux
côtés. Ce que cette unilatéralité fait au rapport médian n'a pas été calculé et
ne doit pas être deviné.

**A9 — Deux publications promises sans verdict n'ont pas eu lieu.** La § 5 de ce
fichier annonce comme publiés sans verdict « les résultats par collection et par
unité ». Le mot « collection » n'apparaît pas une fois dans l'un ou l'autre
rapport, aucun agrégat par collection n'existe dans `results/sc06/`, et aucun
fichier n'est nommé où le lecteur trouverait le détail par unité. Les étiquettes
de collection sont bien dans `verdicts06.json`, jeu par jeu ; rien n'en est tiré.

### B. Ce que le balayage a trouvé juste, et qui méritait d'être vérifié

- **La grille de tailles est déclarée et entière.** 30 / 60 / 124 / 250 / 500 est
  la grille complète de l'analyse 04, codée en dur
  (`scripts/calib_structure04.py:47`) et citée identique par `QUESTION-04.md:304`.
  124 n'est pas un choix d'après coup, et aucune taille n'est omise.
- **Les sous-ensembles 80 et 40 sont justifiés par écrit avant les données**
  (§ 4 : les 20 puis les 10 premiers de chaque collection, dans un ordre commité
  par l'analyse 05, pour un motif de coût chiffré par la sonde). Emboîtés, donc
  sans choix nouveau.
- **Aucune unité n'est citée en exemple.** Les deux rapports ne nomment aucun
  type cellulaire individuel ; il n'y a donc pas d'exemple favorable à une
  phrase. Les 135 listes écartées et les 5 hors plage sont bien nommées dans les
  fichiers, avec leur motif, comme promis.
- **Aucune chronologie inventée.** La § 10 affirme que les deux contrôles ont été
  déclarés par amendement avant d'être lancés ; les horodatages le confirment :
  `structure06.json` 17:10:40 → amendement 1 commité 17:16:49 →
  `controle_univers06.json` 17:23:13 ; amendement 2 commité 17:33:24 →
  `controle_s5_06.json` 19:30:38 ; `verdicts06.json` 19:29:27, après les deux.
- **Les conséquences imposées par les amendements sont portées** : celle de
  l'amendement 2 au § 8, celle de l'amendement 1 (« le dire comme un défaut de ma
  règle ») au § 7.
- **La traduction ne perd aucune réserve.** Les deux § 10 portent les mêmes huit
  limites, une pour une, et les mêmes réserves de § 5 et § 7. L'erreur A1 est
  dans les deux versions à l'identique, ce qui est cohérent avec un garde-fou de
  parité de clés qui fonctionne : il garantit les mêmes chiffres, il ne garantit
  rien sur les phrases.

### C. Doutes que je ne peux pas étayer

- **Je ne peux pas dire si ces omissions sont une sélection favorable ou du
  rangement.** A1 va dans le sens prudent, A6 va contre l'auteur, A2 et A7 vont
  dans le sens confortable. Une direction mélangée plaide contre un biais
  systématique — mais c'est aussi à cela que ressemble le rangement, et de
  l'intérieur je ne sais pas distinguer les deux. Le dépôt voisin a montré que
  l'auteur n'en sait rien non plus.
- Je ne sais pas si un lecteur additionne effectivement les trois colonnes du
  § 7 (A3).
- Je n'ai pas calculé l'effet de A8 sur le rapport médian de S5, et je ne
  l'estime pas.

### D. Ce que cet amendement engage pour la suite

Rien n'est corrigé ce soir. À froid, et dans cet ordre : A1 d'abord (une
affirmation fausse dans un texte public), puis A7 et A2, puis A3, A4, A6, A9,
enfin A5 et A8. Chaque réparation passe par une clé de `results/`, jamais par un
chiffre ou une borne tapés — y compris la phrase de A1, dont le remplacement doit
lire les deux IC depuis `verdicts06.json`.

**Et une leçon sur le dispositif, qui dépasse le rapport 06.** `assemble06.py`
refuse un chiffre inventé et `rederive06.py` recalcule tout chiffre publié :
aucun des deux ne voit une colonne absente, un dénominateur implicite, un en-tête
qui recouvre deux grandeurs, ni une limite promise et non écrite. Les neuf
constats ci-dessus sont tous passés au travers. Le dépôt a donc une classe
entière de défauts sans garde-fou, et c'est à écrire tel quel.

---

## Amendement 4 — 22 décembre 2026, ce qui a été corrigé, et une erreur à moi

Kévin a demandé de corriger les constats consignés le même soir — ceux de
l'amendement 3 pour le rapport 06, ceux de
[`RELECTURE-ADVERSE-2026-12-22.md`](RELECTURE-ADVERSE-2026-12-22.md) pour les
rapports 01 à 05. Cet amendement dit ce qui a été fait, **un commit par
constat**, ce qui a été revérifié avant correction, et ce qui n'a pas été fait.

**Règle tenue sur toute la série : aucun chiffre n'a été modifié.** Tous étaient
justes, et la classe de défaut cherchée ne contient par définition aucun chiffre
faux. Les corrections ajoutent des grandeurs qui manquaient, nomment celles qui
portaient un nom ambigu, et remplacent des énoncés faux *sur* des chiffres
justes. Aucune réserve n'a été resserrée au passage ; là où une réserve reposait
sur une prémisse fausse (S3), elle a été reposée là où elle tient, pas retirée.

### A. Une erreur à moi, d'abord

L'amendement 3, section B, affirmait : « La grille de tailles est déclarée et
entière. 30 / 60 / 124 / 250 / 500 est la grille complète de l'analyse 04, codée
en dur (`scripts/calib_structure04.py:47`) et citée identique par
`QUESTION-04.md:304`. 124 n'est pas un choix d'après coup. » **C'est trop
généreux, et dans le sens qui m'arrange.**

Ce qui est vrai : la grille était commitée bien avant `QUESTION-06.md`, donc
l'analyse 06 n'a sélectionné aucune taille après coup et n'en a omis aucune. Ce
que je n'avais pas vérifié : elle n'a **pas d'antériorité sur la calibration 04
elle-même**. `QUESTION-04.md` ne déclare que l'étendue, « de 30 à 500 gènes » ;
`scripts/calib_structure04.py` est entré au dépôt dans le **même commit** que son
fichier de résultats (`76653cc`) ; et la ligne 304 que je citais appartient à
l'**amendement 1**, écrit après la calibration. J'avais donc validé une
antériorité en citant un texte postérieur, ce qui est exactement la faute que
l'amendement 3 reprochait au rapport 01. Elle est consignée ici plutôt que
corrigée dans l'amendement 3, que la règle de la section 9 interdit de modifier
en place. Le rapport 04 porte désormais la déclaration manquante.

### B. Les corrections, par rapport

**Rapport 06** — les neuf constats de l'amendement 3 sont tous traités :

- l'affirmation fausse de S3 (A1) : les deux IC sont disjoints, et celui du bulk
  est désormais imprimé depuis `bulk_analyse_05.ic95` ;
- la moitié bulk de la colonne « classes occupées » (A2), et ce qu'elle oblige à
  écrire : le nombre de classes est quasi le même dans les deux régimes, ce qui
  sépare les deux est l'**effectif** des classes ;
- la colonne A du § 7 nommée « recalculée », avec les écarts constatés, parce
  qu'elle ne redonne pas le `W` bulk du § 5 (A3) ;
- « classes occupées » dédoublé en deux grandeurs nommées (A4), et le
  sous-échantillon de 200 listes sur 2 000 déclaré, sa taille étant désormais
  **persistée** dans `structure06.json` plutôt que tapée (A5) ;
- « écartées **sur** … retenues » devenu « écartées, … retenues » (A6) ;
- les cinq limites promises par la section 8 portées au § 10 (A7) ;
- l'unilatéralité des cinq exclusions de S5 dite, avec la plage du modèle (A8) ;
- le détail par unité renvoyé à son fichier, et l'absence d'agrégat par
  collection écrite comme une promesse non tenue (A9).

**Rapports 01 à 05** — huit constats de la relecture adverse, chacun revérifié
depuis les fichiers avant correction :

- la chronologie des amendements du rapport 01 : quatre dans la première version,
  pas cinq, A5 arrivé douze minutes plus tard. Corrigé aussi dans l'encadré de
  `QUESTION.md`, qui portait la même phrase ;
- la moyenne de nul du mauvais score, section 4.2 ;
- la demi-table du nul uniforme, section 4.3 ;
- « un facteur qui peut dépasser 5 », qui vaut 3 ;
- l'antériorité du protocole 02, et les 24 lignes d'amendement A1 versionnées
  avec les résultats ;
- « le décalage du nul **disparaît** », qui passe sous une tolérance ;
- le quatrième tissu à faible corrélation du rapport 02, le seul dont le nul soit
  centré, donc le seul que le mécanisme n'explique pas ;
- les deux valeurs de puissance et l'IC à 90 % du rapport 05, les quatre tranches
  de taille de K2, les deux niveaux d'agrégation de `W` du rapport 04, et
  l'antériorité de sa grille de tailles ;
- « trois choses » pour quatre réglages, et le compte par tissu 45/49 du
  rapport 03.

### C. Ce qui a été revérifié et tenait

Les constats de la relecture ont tous été refaits depuis les fichiers avant
correction, comme demandé — deux relecteurs s'étaient déjà trompés dans le sens
qui les arrangeait le même soir. Aucun ne s'est révélé faux. Un seul demandait
une nuance : le commit `11695db` modifie bien `resultats.json` et `analyze.py` en
même temps qu'il ajoute A5, mais les seuls champs qui y changent sont deux durées
et un titre de figure. Aucune statistique n'y bouge, et le rapport le précise,
pour ne pas laisser croire à une retouche de résultat.

### D. Ce qui n'a pas été fait, et pourquoi

- **Aucun agrégat par collection n'a été calculé** pour le rapport 06. La
  consigne était de corriger des énoncés faux, pas de produire à cette heure une
  analyse manquante. Le rapport dit que la promesse n'est pas tenue.
- **L'effet de l'unilatéralité des exclusions de S5 sur le rapport médian n'est
  pas estimé.** Il demanderait de rejuger les cinq listes hors plage, donc
  d'extrapoler le modèle hors de sa grille, ce que la règle du dépôt interdit.
- **Trois doutes de la relecture restent ouverts** et ne sont pas des énoncés
  faux : deux grandeurs appelées « écart médian » voisinant au § 6 du rapport 03,
  une médiane de variante qui diffère entre deux fichiers (+0,1198 et +0,1251)
  sans que la cause ait été cherchée, et le découpage « cytokines / reste » du
  rapport 01 que le protocole annonce sans définir son critère.
- **Rien n'est poussé.** Les corrections sont commitées sur `master` ; la
  publication appartient à Kévin.

### E. Ce que cette série apprend sur le dispositif

Les dix-huit constats sont tous passés à travers `assemble0N.py`, qui refuse un
chiffre tapé à la main, et à travers les scripts de re-dérivation, qui recalculent
tout chiffre publié. Aucun des deux ne voit une colonne absente, un dénominateur
implicite, un en-tête recouvrant deux grandeurs, une limite promise et non écrite,
ni une affirmation fausse énoncée en prose à partir de chiffres justes. Le dépôt a
donc une classe entière de défauts sans garde-fou automatique, et la seule chose
qui l'ait trouvée est une relecture adverse.

Un garde-fou possible, et peu coûteux, reste à écrire : faire échouer
l'assemblage quand une limite déclarée par la section « limites connues d'avance »
d'un pré-enregistrement n'a pas de contrepartie dans le rapport assemblé. Il
aurait attrapé A7 seul parmi les dix-huit, ce qui dit aussi la mesure de ce qu'un
automate peut espérer voir ici.
