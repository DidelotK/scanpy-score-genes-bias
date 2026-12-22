# QUESTION — Analyse 01 : réplication de la signature de sénescence SenMayo

> ## Avertissement ajouté le 2026-12-19 : antériorité non vérifiable
>
> Ce document a été versionné **dans le même commit que ses propres résultats**
> (`f0cdaef`, 17:44 : `QUESTION.md`, `rapport-01-replication.md`,
> `results/resultats.json` et tous les scripts). `git log --follow` ne montre
> aucun commit antérieur. **Quatre des cinq amendements y figuraient déjà, pas
> cinq** : `git show f0cdaef:QUESTION.md` contient A1 à A4 et pas A5, lequel est
> arrivé douze minutes plus tard dans `11695db` (17:56), après la lecture des
> premiers résultats. A5 est la règle de décision conservatrice qui conduit le
> verdict de l'analyse 01 à INDÉCIDABLE. *(Correction du 2026-12-22 à cet
> avertissement — ajouté lui-même après coup, et non au texte du protocole
> ci-dessous, qui n'est pas modifié. Constat d'une relecture adverse.)*
>
> Le texte ci-dessous a bien été écrit avant le chargement de toute matrice
> d'expression, mais **le dépôt ne peut pas le corroborer**. Ce document ne
> vaut donc pas pré-enregistrement au sens où on l'entend d'ordinaire, et
> l'analyse 01 ne doit pas être présentée comme une étude pré-enregistrée.
> L'historique git n'a volontairement pas été réécrit pour y remédier : cela
> aurait été pire que le défaut.
>
> Pour un pré-enregistrement réellement horodaté, voir
> [`QUESTION-02.md`](QUESTION-02.md), versionné **sans ses résultats**
> (`b0dcf65`, 18:23, avec deux scripts) deux heures avant eux (`a635124`,
> 20:30), sous la réserve énoncée en tête du rapport 02.

**Statut : document de protocole.** Écrit le 2026-12-19, **avant** d'avoir chargé la
moindre matrice d'expression. Seules les métadonnées (présence d'une colonne
« age ») ont été inspectées à ce stade. Les critères de réplication et d'échec
ci-dessous sont donc décidés à l'aveugle et ne doivent plus être modifiés.

---

## 0. Pour un non-biologiste : de quoi on parle

Une cellule **sénescente** est une cellule qui a arrêté définitivement de se
diviser mais qui ne meurt pas. Elle reste dans le tissu et sécrète un cocktail de
molécules inflammatoires appelé **SASP** (*Senescence-Associated Secretory
Phenotype*). L'hypothèse dominante du domaine est que ces cellules s'accumulent
avec l'âge et contribuent activement au vieillissement — c'est le socle théorique
des « sénolytiques », des médicaments censés les éliminer.

Problème pratique : on ne sait pas compter les cellules sénescentes dans un tissu
humain. Il n'existe pas de marqueur unique fiable. Alors on utilise des
**signatures** : une liste de gènes dont on mesure l'expression moyenne, en
supposant que « liste plus allumée » = « plus de cellules sénescentes ».

**SenMayo** est la signature la plus citée de ce type (Saul et al., *Nature
Communications* 2022). C'est un panel de ~125 gènes. Le détail qui compte pour
nous : **83 de ces 125 gènes sont des facteurs sécrétés du SASP**, donc des gènes
inflammatoires.

Un « score de signature » par échantillon, concrètement, c'est : on prend les
~124 gènes, on regarde leur niveau d'expression dans cet échantillon, on
normalise, on fait la moyenne. Un nombre par échantillon. On regarde ensuite si
ce nombre monte avec l'âge du donneur.

---

## 1. Ce qui est déjà publié — et pourquoi on ne le refait pas

Vérifié par recherche bibliographique le 2026-12-19, **avant** d'écrire du code.

- **Saul et al. 2022** (*Nat Commun*, PMID 35974106) introduit SenMayo et montre
  une association à l'âge dans **l'os**, sur deux cohortes de femmes âgées
  (p = 0,002 et p = 0,003), plus des tissus de souris. C'est l'analyse des auteurs
  eux-mêmes, sur un tissu unique, dans un seul sexe.
- **Martins-Silva et al. 2026** (markeR, *NAR Genomics and Bioinformatics* 8(2),
  lqag057) a déjà scoré SenMayo sur **les 49 tissus de GTEx v8** et testé
  l'association à l'âge. Résultat : **dépendante du tissu**, environ 8 tissus sur
  49 significatifs, et dans certains tissus (côlon sigmoïde, nerf tibial) le score
  **diminue** avec l'âge. Les auteurs qualifient eux-mêmes ces résultats
  d'« exploratoires ».
- Plusieurs revues (Ntintas et al., *FEBS Open Bio* 2026) reprochent à SenMayo
  d'être sensible mais **peu spécifique**, et de refléter surtout le SASP
  inflammatoire plutôt que la sénescence elle-même.

**Conclusion : la question large « le score SenMayo monte-t-il avec l'âge ? » est
déjà traitée. Nous ne la reposons pas.**

### Le trou qui reste

Le modèle nul de markeR tire ses gènes aléatoires en les appariant **uniquement
sur le nombre de gènes** (100 tirages, « random selection of the same number of
genes »), pas sur le niveau d'expression. Or :

- les gènes du SASP sont des gènes **fortement exprimés et très variables** entre
  individus ;
- un tirage uniforme dans tout le transcriptome attrape majoritairement des gènes
  **faiblement exprimés**, dont la mesure est dominée par le bruit d'échantillonnage.

Comparer SenMayo à un tel nul, c'est comparer un panel de gènes abondants à un
panel de gènes bruités. **Le nul est mécaniquement trop facile** : n'importe
quelle liste de gènes abondants le battrait. Et le seul chiffre de taux de faux
positifs publié par markeR (FPR = 0,09) porte sur la discrimination
sénescence-vs-quiescence *in vitro*, **pas** sur l'association à l'âge.

C'est le trou que cette analyse comble.

---

## 2. La question, en une phrase falsifiable

> **Le score SenMayo est-il associé à l'âge chronologique du donneur plus
> fortement que des listes de gènes tirées au hasard, de même taille et appariées
> sur le niveau d'expression moyen, dans trois cohortes publiques indépendantes
> portant sur trois tissus différents ?**

L'hypothèse nulle testée n'est donc **pas** « le score SenMayo n'est pas corrélé à
l'âge » (question déjà tranchée, et trivialement rejetable dès qu'un tissu est
inflammatoire). C'est :

> **H₀ : l'association SenMayo–âge est celle qu'on obtiendrait avec n'importe
> quelle liste de 124 gènes de même abondance.**

Si H₀ n'est pas rejetée, SenMayo ne porte aucune information sur l'âge au-delà du
fait d'être une liste de gènes très exprimés — ce qui invaliderait son usage comme
mesure de charge sénescente, sans rien dire de la biologie de la sénescence
elle-même.

---

## 3. Critères décidés à l'avance

Trois jeux de données, trois tissus (section 4). Pour chacun : score SenMayo par
échantillon, corrélation de Spearman ρ avec l'âge, et p empirique obtenue contre
**1000 listes aléatoires appariées sur l'expression**.

`p_apparié` = proportion des 1000 listes aléatoires dont le ρ avec l'âge est
**supérieur ou égal** à celui de SenMayo (test unilatéral : l'hypothèse du domaine
prédit une hausse avec l'âge).

### RÉPLIQUE si

Dans **au moins 2 des 3 jeux de données** :
- ρ(score, âge) > 0, **et**
- p nominal (Spearman) < 0,05, **et**
- **p_apparié < 0,05**.

### NE RÉPLIQUE PAS si

Dans **au moins 2 des 3 jeux de données**, l'une de ces conditions est vraie :
- ρ(score, âge) ≤ 0 (association absente ou inversée), **ou**
- p_apparié ≥ 0,05 — c'est-à-dire que **SenMayo ne fait pas mieux que des gènes
  au hasard de même abondance**.

Ce second cas est le résultat négatif intéressant : la signature peut être
« significativement corrélée à l'âge » au sens classique **et** échouer ici. Les
deux ne sont pas contradictoires, et c'est tout l'objet de l'analyse.

### INDÉCIDABLE si

- Les 3 jeux donnent des directions contradictoires sans majorité de 2, **ou**
- la puissance est insuffisante (section 5) pour trancher au seuil retenu, **ou**
- un jeu de données ne se télécharge pas / ne s'analyse pas (auquel cas on le dit
  et on ne le remplace pas en cours de route par un jeu choisi après coup).

### Ce qui ne comptera pas comme réplication

- Un résultat obtenu après avoir retiré des échantillons non prévus au départ.
- Un résultat obtenu en changeant de méthode de score après avoir vu les données.
- Un résultat significatif dans 1 seul jeu sur 3.
- Un sous-ensemble de gènes de SenMayo sélectionné après coup.

---

## 4. Jeux de données (fixés avant analyse)

Choisis pour trois tissus distincts, âge **continu** disponible dans les
métadonnées GEO (vérifié), et matrice d'expression téléchargeable publiquement.

| Accession | Tissu | Type | n (annoncé) | Âges |
|---|---|---|---|---|
| **GSE113957** | Fibroblastes dermiques (peau, en culture) | RNA-seq (FPKM) | 143 | 1–94 ans |
| **GSE164471** | Muscle squelettique (*vastus lateralis*) | RNA-seq (comptages) | ~53 | 20–87 ans |
| **GSE53890** | Cortex frontal (cerveau) | Microarray (GPL570) | ~41 | 22–106 ans |

Citations complètes et commandes de téléchargement : `scripts/download_*.py`.

**Indépendance** : trois consortiums différents, trois plateformes, trois tissus,
et **aucun n'est GTEx** — donc aucun recouvrement avec markeR, qui est
exclusivement GTEx pour la partie âge.

**Limite assumée d'emblée** : GSE113957 porte sur des fibroblastes **mis en
culture**, pas sur du tissu frais. La culture cellulaire induit sa propre
sénescence réplicative, indépendante de l'âge du donneur. Ce jeu teste donc une
question légèrement différente des deux autres, et ce sera dit dans le rapport.

---

## 5. Puissance — calculée avant analyse

Effet minimal détectable pour un Spearman bilatéral à α = 0,05 et 80 % de
puissance :

| Jeu | n | \|ρ\| minimal détectable |
|---|---|---|
| GSE113957 | ~143 | ≈ 0,23 |
| GSE164471 | ~53 | ≈ 0,38 |
| GSE53890 | ~41 | ≈ 0,43 |

Conséquence actée à l'avance : **les deux plus petits jeux ne peuvent pas
détecter un effet modéré.** Une absence de significativité dans GSE164471 ou
GSE53890 n'est donc pas, à elle seule, une preuve d'absence d'effet — elle sera
rapportée comme telle et pondérée dans le verdict.

---

## 6. Méthode de score (figée avant analyse)

1. **Normalisation** : log2(x + 1) sur FPKM/TPM ; pour les comptages bruts,
   CPM puis log2(x + 1) ; les microarrays sont utilisés tels que déposés
   (déjà normalisés RMA/MAS5).
2. **Filtrage des gènes** : on retire les gènes non détectés dans plus de 80 %
   des échantillons, avant toute constitution des listes de contrôle.
3. **Score primaire** : `scanpy.tl.score_genes`, qui soustrait au score la
   moyenne d'un jeu de gènes de contrôle tirés dans les mêmes classes
   d'expression (25 classes, paramètres par défaut).
4. **Score secondaire** : moyenne des expressions z-scorées par gène. Rapporté en
   parallèle pour vérifier que le verdict ne dépend pas du choix de méthode.
5. **Contrôle négatif (le cœur de l'analyse)** : 1000 listes de 124 gènes tirées
   au hasard, **appariées à SenMayo sur l'abondance** — les gènes du jeu de
   données sont répartis en 25 classes d'expression moyenne, et chaque liste
   aléatoire reprend exactement le même nombre de gènes par classe que SenMayo.
   Chaque liste est scorée et corrélée à l'âge exactement comme SenMayo.
6. **Seeds fixés** (`numpy` seed = 0) et versions figées dans
   `requirements.txt`.

### Contrôle supplémentaire, décidé maintenant

SenMayo étant majoritairement inflammatoire, un score élevé pourrait refléter
l'« inflammaging » plutôt que la sénescence. On rapportera donc aussi le ρ avec
l'âge du sous-ensemble **non-inflammatoire** de SenMayo, à titre descriptif.
Ce n'est **pas** un critère de verdict — c'est une piste d'interprétation.

---

## 7. Engagements

- Aucun chiffre ne sera écrit dans le rapport sans sortir d'un script rejouable.
- Si un téléchargement échoue, c'est dit et l'analyse s'arrête sur ce jeu — on ne
  le remplace pas par un jeu choisi après avoir vu les résultats des autres.
- Un verdict « ne réplique pas » est un résultat publiable et sera présenté
  comme tel, sans euphémisme.
- Aucune conclusion clinique. Ce travail porte sur la **métrologie** d'une
  signature, pas sur la biologie de la sénescence ni sur l'intérêt des
  sénolytiques.

---

# AMENDEMENTS

Tout écart au protocole ci-dessus est consigné ici, daté et motivé. Rien n'est
réécrit en amont : les sections 1 à 7 restent dans leur état du 2026-12-19
avant analyse.

## A1 — 2026-12-19 : nombre de tirages, 1 000 → 100 000

**Changé** : `N_RANDOM` passe de 1 000 à 100 000 listes aléatoires.

**Motif** : avec 1 000 tirages, le plus petit p empirique résoluble est 1·10⁻³,
et une valeur nulle ne signifie rien d'autre que « < 10⁻³ ». À 100 000 tirages
la résolution descend à 1·10⁻⁵.

**Portée** : c'est le **même test, mieux résolu**. L'hypothèse, la statistique
et le seuil de décision (0,05) sont inchangés. Décidé avant d'avoir lu le
moindre verdict.

## A2 — 2026-12-19 : score primaire réimplémenté au lieu d'importé

**Changé** : la section 6.3 prévoyait d'appeler `scanpy.tl.score_genes`.
L'analyse ne l'importe pas ; elle en contient une réimplémentation locale
(`scripts/analyze.py::score_control_subtracted`).

**Motif** : sur cette machine, `import pyarrow` suivi de `import torch` échoue
(WinError 1114, conflit de DLL runtime). `pandas` important `pyarrow`, et
`scanpy`/`anndata` important `pandas`, scanpy devient inimportable dès que
torch est présent dans l'environnement. Une analyse dont le résultat dépend de
la réussite d'un import n'est pas reproductible.

**Portée** : **l'algorithme est inchangé**, à l'identique (même découpage en
classes d'abondance, même `ctrl_size=50` par classe, même union, même seed).
L'équivalence numérique est **vérifiée et non supposée** :
`scripts/test_score_genes.py` compare la réimplémentation à scanpy 1.10.4 sur
les trois jeux et obtient un écart maximal de **1,2·10⁻¹⁴**. Ce test s'exécute
dans un environnement séparé sans torch (`.venv-scanpy-test`) et échoue si
l'équivalence est rompue.

## A3 — 2026-12-19 : correction d'un écart entre le code et le protocole

**Ceci est l'amendement le plus important du document. Il est déclaré en
entier, y compris sa chronologie, parce qu'un premier résultat avait déjà été
lu quand l'erreur a été trouvée.**

**Ce qui s'est passé, dans l'ordre :**

1. Une première version du code a été exécutée et son verdict lu :
   **INDÉCIDABLE** (réplique dans 1 jeu sur 3).
2. En relisant le code contre le protocole, deux écarts ont été trouvés :
   - la fonction de verdict tranchait sur le score **secondaire** (z-moyen),
     alors que la section 6.3 désigne `score_genes` comme score **primaire** ;
   - le nul apparié était calculé sur le score secondaire, donc comparé à une
     statistique observée qui n'était pas celle du verdict. Un nul doit être
     calculé avec **la même fonction de score** que la statistique à laquelle
     on le compare.
3. Les deux écarts ont été corrigés, ramenant le code au protocole écrit.
4. Après correction, le verdict devient **RÉPLIQUE** (2 jeux sur 3).

**Pourquoi ce n'est pas un choix opportuniste** : la correction est dictée par
le texte du pré-enregistrement, écrit avant toute donnée, et non par la
direction du résultat. Le protocole désignait déjà `score_genes` comme score
primaire ; le code s'en écartait, c'était un bogue.

**Pourquoi c'est déclaré quand même** : la séquence « voir un résultat →
modifier le code → voir un résultat différent » est exactement ce que le
pré-enregistrement existe pour empêcher, quelle qu'en soit la justification.
Le lecteur doit pouvoir en juger lui-même.

**Conséquence sur le rapport** : les deux méthodes de score sont rapportées
côte à côte pour les trois jeux, et **le verdict dépend de ce choix**. Ce n'est
pas un détail d'implémentation à trancher en coulisse, c'est un résultat de
l'étude et il est présenté comme tel.

**Changement technique associé** : le découpage en classes d'abondance du nul
apparié utilise désormais la règle exacte de scanpy
(`rank(method="min") // round(G/(n_bins-1))`) au lieu de quantiles de même
effectif (`pd.qcut`), afin que le nul et le score primaire partagent le même
découpage.

## A4 — 2026-12-19 : ajout de deux références trouvées après rédaction

Deux travaux pertinents, non connus à la rédaction de la section 1, ont été
vérifiés à la source primaire et ajoutés au rapport :

- **Atlas single-cell du poumon humain** (Nat Commun 2026, PMID 41571679) :
  section intitulée mot pour mot « SenMayo does not correlate with age », et
  « the SenMayo score was not significantly increased with age in any cell type
  in our dataset (p > 0.05) », sur 199 400 cellules de 60 donneurs.
  C'est une **non-réplication indépendante**, sur un tissu non couvert ici.
- **Sen-Age / Health and Retirement Study** (Innov Aging 2025, PMC12760898) :
  sous-ensemble de 97 gènes SenMayo sélectionnés par Lasso contre l'âge.
  Résumé de congrès, sans section Méthodes consultable.

**Portée** : aucune modification du protocole. La conséquence est sur la
**prétention à la nouveauté** : des non-réplications de SenMayo existent déjà.
L'apport de ce travail n'est donc pas « personne n'a vérifié », mais
« personne n'a testé la signature contre un nul apparié sur l'abondance ».

## A5 — 2026-12-19 : règle de décision ajoutée (conservatrice), déclarée comme telle

**Ajouté** : le champ `verdict_reported` de `results/resultats.json` applique une
règle qui ne figurait **pas** dans la section 3 — si le verdict obtenu sur le
score primaire diffère de celui obtenu sur le score secondaire, le verdict
rapporté devient `INDÉCIDABLE`.

**Motif** : la section 6.4 annonçait le score secondaire comme un contrôle
destiné à « vérifier que le verdict ne dépend pas du choix de méthode », mais
sans dire ce qu'il fallait conclure si le contrôle échouait. Le cas s'est
produit. Laisser passer un verdict `RÉPLIQUE` alors que le contrôle de
robustesse prévu échoue serait contraire à l'intention explicite de la
section 6.4.

**Portée et biais** : cette règle est **strictement conservatrice** — elle ne
peut qu'affaiblir une conclusion, jamais la renforcer, et ne peut pas
transformer un échec en réplication. Elle est néanmoins ajoutée **après** avoir
vu les résultats, et doit donc être lue comme telle.

**Transparence** : les deux verdicts bruts restent publiés séparément et sans
arbitrage dans `results/resultats.json` (`verdict` pour le critère primaire,
`verdict_secondary_score` pour le secondaire, `robustness_check_passed` pour
leur accord). Un lecteur en désaccord avec cette règle dispose de tout le
nécessaire pour conclure autrement.

## A6 — 2026-12-19 : correction d'un défaut de spécification du nul uniforme

**Corrigé** : dans le nul **uniforme** (celui qui imite markeR), les gènes de
contrôle étaient tirés dans les classes d'abondance occupées par **SenMayo**.
Ils sont désormais tirés dans **toutes** les classes.

**Motif** : `scanpy.tl.score_genes` tire ses gènes de contrôle dans les classes
occupées par **la liste qu'il score**. Pour le nul **apparié**, les listes
aléatoires occupent par construction exactement les mêmes classes que SenMayo,
et l'ancien code était donc **exact**. Pour le nul **uniforme**, les listes
couvrent quasiment toutes les classes (124 gènes répartis sur 25 classes en
touchent ≈ 24,8 en moyenne) : leur imposer les classes de SenMayo était une
erreur de spécification. Elle ne concernait que le nul uniforme, jamais le nul
apparié ni le score observé.

**Ampleur, mesurée et non supposée** (`scripts/test_uniform_null_bins.py`,
20 000 tirages) :

Valeurs de production, les seules qui font foi (100 000 tirages, `analyze.py`) :

| Jeu | p uniforme avant | p uniforme après | p **apparié** avant et après | classes occupées par SenMayo |
|---|---|---|---|---|
| GSE113957 | 0,12135 | 0,12135 | 0,04259 → 0,04259 | 24 sur 24 — aucun écart possible |
| GSE164471 | 0,02074 | 0,03704 | 0,11431 → 0,11431 | 22 sur 25 |
| GSE53890 | 0,04100 | 0,05090 | 0,04502 → 0,04502 | 22 sur 25 |

Les p du nul **apparié** sont identiques au chiffre près après correction, ce
qui vérifie que celle-ci n'a touché que ce qu'elle devait toucher.

Le diagnostic préalable (`scripts/test_uniform_null_bins.py`, 20 000 tirages)
donnait les mêmes écarts à la résolution près : 0,1175 → 0,1175 ; 0,0197 →
0,0355 ; 0,0396 → 0,0498.

Le nul correctement spécifié est bien **centré sur zéro** (moyenne −0,005 ;
−0,005 ; −0,010) alors que l'ancien était décalé (−0,005 ; −0,037 ; −0,045),
ce qui confirme le diagnostic.

**Portée sur les conclusions** : **aucune**. Le nul uniforme ne servait dans
l'analyse 01 qu'à la comparaison descriptive de la section 4.4 du rapport, et
son sens est inchangé — l'appariement durcit dans le muscle (0,114 contre
0,037), assouplit dans la peau (0,043 contre 0,121), est neutre dans le cerveau
(0,045 contre 0,051). Le verdict rapporté reste INDÉCIDABLE.

Un point mérite d'être noté plutôt que caché : dans GSE53890 le p uniforme
passe de 0,041 à 0,051, donc traverse le seuil de 0,05. Cela ne change aucun
verdict, qui repose sur le nul apparié, mais illustre la fragilité d'une
décision binaire prise à proximité immédiate d'un seuil.

**Trouvé par relecture du code**, pas par un résultat qui surprenait.
