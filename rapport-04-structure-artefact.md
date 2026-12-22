# Analyse 04 — L'ampleur de l'artefact de pondération est-elle prévisible à partir de la seule structure d'une liste de gènes ?

> Assemblé par `scripts/assemble04.py` depuis `rapport-04-source.md` : ne pas modifier ici.

Les quatre hypothèses sont rendues : H1, la corrélation entre structure et artefact ; H2,
l'équivalence entre une signature publiée et des listes aléatoires de même structure ; H3,
la position des signatures publiées dans l'espace des structures ; H4, l'effet de la
correction sur le choix du nul. **Aucun de ces quatre verdicts ne se lit seul** : les
sections 9 et 10 disent ce que chacun vaut.

**Réponse courte.** L'ampleur de l'artefact est liée à la
structure de la liste, mais **seulement à taille contrôlée** : sans ce contrôle, `W`
prédit mal, et c'est la taille de la liste qui porte l'essentiel de la relation. Dix
des onze signatures jugeables se trouvent dans la queue haute de `W` — mais ce
constat compare des listes curées à un tirage uniforme, ce qui est beaucoup plus faible
que ce que le pré-enregistrement laissait entendre. Enfin, la relation H1 est mesurée
sur une plage de `W` **construite, pas rencontrée**, et sur des listes **choisies par
décile**, pas tirées au hasard. À structure voisine, aucune des treize signatures ne se
distingue des listes aléatoires, mais le test est grossier et il était presque acquis par
construction.
La correction proposée réduit fortement les désaccords entre les deux nuls sans les annuler ;
sur les signatures publiées, ceux qui restent opposent des p-values voisines, avec un petit
décalage systématique. Sur vingt-six listes aléatoires, la réduction est du même ordre, mais
trois des dix désaccords restants opposent des p franchement différents.

Pré-enregistrement : [`QUESTION-04.md`](QUESTION-04.md), avec **deux amendements et deux
corrections**. Le premier amendement fixe les seuils, après la calibration et avant toute
signature publiée ; la correction 1, écrite après deux relectures adverses, dit ce qu'il
affirmait à tort ; la correction 2 suit le banc d'essai des seuils ; l'amendement 2, écrit
après les résultats et deux nouvelles relectures, liste les obligations restées sans
exécution ; elles ont été exécutées depuis, et leurs résultats, descriptifs, sont aux tableaux 8
et 9. Les trois reproches que la correction 1 accepte
**sans les corriger** — parce qu'un seuil pré-enregistré ne se déplace pas après coup —
sont en section 10.

> **Ce travail porte sur un instrument de mesure, pas sur la sénescence.** Aucune
> conclusion biologique ni clinique n'en sort, et une signature très exposée à l'artefact
> n'est pas une mauvaise signature : elle est concentrée en abondance, ce qui est souvent
> le signe qu'elle est cohérente.

---

## 1. La question, et la prémisse qui a bougé

Le brief du 19 décembre demandait pourquoi le choix du modèle nul faisait passer SenMayo
de deux à vingt-cinq tissus significatifs. L'[analyse 03](rapport-03-variantes.md) a
répondu avant que l'analyse 04 commence : c'était le défaut de pondération de scanpy.
La question du brief n'a donc plus d'objet, et la garder reviendrait à chercher la cause
d'un effet qui n'existe pas.

Ce qui reste ouvert est ailleurs, et c'est l'objet de ce rapport. L'ampleur de l'artefact
n'avait été mesurée que sur **une seule liste de gènes**. Or le mécanisme du défaut dit
qu'elle ne peut pas être la même pour toutes : `scanpy.tl.score_genes` tire un jeu de
contrôles **par classe d'abondance occupée**, donc chaque classe occupée pèse autant dans
le score, quel que soit le nombre de gènes de la liste qu'elle contient. Une liste
répartie uniformément sur ses classes n'en souffre pas ; une liste concentrée en souffre
beaucoup.

L'écart entre la pondération correcte (chaque gène pèse `1/k`, donc la classe `b` pèse
`n_b/k`) et celle de scanpy (chaque classe occupée pèse `1/B`) est entièrement déterminé
par la structure de la liste. Le pré-enregistrement le résume par la distance de variation
totale `W(L) = (1/2) · Σ_b |n_b/k − 1/B|`, qui se calcule à partir de la **seule matrice
d'expression** : sans âge, sans score, sans tirage. C'est un diagnostic *a priori*, et
c'est ce qui fait son intérêt s'il prédit quelque chose.

La mesure de l'artefact est `Δ(L)`, la médiane sur les tissus de `|décalage_A| −
|décalage_B|` : de combien la pondération de scanpy décale le nul apparié **de plus** que
la pondération corrigée.

## 2. Le périmètre, et tout ce qui en a été retiré

Rien n'a été retéléchargé du côté des données : le périmètre d'expression est celui de
l'[analyse 02](rapport-02-gtex.md), sans modification. Les signatures, elles, viennent de
MSigDB, chacune avec son identifiant systématique, son PMID quand il existe, sa source
exacte et son URL consignés dans un fichier de provenance.

### Tableau 1 — périmètre, signatures sourcées, et tout ce qui en a été retiré

| | |
|---|---|
| Données | GTEx, celles de l'analyse 02, **rien de retéléchargé** |
| Tissus | 49 |
| Grappes anatomiques | 29 |
| Gènes de l'univers commun aux tissus | 25 474 |
| Classes d'abondance | 25 |
| Noms de signatures candidats | 20 |
| Téléchargées avec provenance complète | 18 |
| Écartées au téléchargement | 2 |
| Écartées par la règle d'inclusion (taille dans l'univers GTEx) | 5 |
| **Signatures retenues** | **13** |
| Écartées au total | 7 |

Le détail des exclusions, dans l'ordre du fichier de provenance :

| Signature écartée | Gènes MSigDB | Gènes dans l'univers GTEx | Motif |
|---|---:|---:|---|
| GOBP_AGING | — | — | telechargement impossible : HTTP Error 400:  |
| GOBP_CELL_AGING | — | — | telechargement impossible : HTTP Error 400:  |
| FRIDMAN_SENESCENCE_DN | 13 | 11 | 11 genes dans l'univers GTEx, hors de 20-600 (regle d'inclusion 3) |
| GOBP_REPLICATIVE_SENESCENCE | 14 | 13 | 13 genes dans l'univers GTEx, hors de 20-600 (regle d'inclusion 3) |
| COURTOIS_SENESCENCE_TRIGGERS | 4 | 4 | 4 genes dans l'univers GTEx, hors de 20-600 (regle d'inclusion 3) |
| DEMAGALHAES_AGING_DN | 16 | 15 | 15 genes dans l'univers GTEx, hors de 20-600 (regle d'inclusion 3) |
| LY_AGING_OLD_UP | 7 | 6 | 6 genes dans l'univers GTEx, hors de 20-600 (regle d'inclusion 3) |

**La sélection des candidats est un échantillon de convenance, et le pré-enregistrement ne le prévoyait pas ainsi.** Le fichier de provenance l'écrit : « echantillon de convenance de noms MSigDB, pas un recensement exhaustif : MSigDB n'expose pas d'enumeration mecanique sans compte, et les interdits du pre-enregistrement excluent d'en creer un. Liste commitee avant le premier telechargement. » La liste de noms est commitée avant le premier téléchargement, ce qui empêche de la choisir après coup, mais ne la rend pas exhaustive pour autant.

Le repère non aveugle, SAUL_SEN_MAYO, est exclu des candidats : ses chiffres étaient connus avant l'analyse 04 et il ne sert jamais de test.

Deux choses à retenir de ce tableau avant tout résultat. D'abord, **la liste des noms
candidats est un échantillon de convenance**. Le fichier de provenance le justifie par
l'absence d'énumération mécanique de MSigDB sans compte : **cette justification est
fausse**, les collections complètes sont en accès libre, ce qui a été découvert après coup
([`QUESTION-05.md`](QUESTION-05.md)). Un recensement était donc possible et n'a pas été
fait. La liste est commitée avant le premier téléchargement, ce qui empêche de la choisir après
coup, mais elle n'est pas un recensement. Ensuite, **la règle d'inclusion et la grille de
calibration ne se parlaient pas** : la première accepte les signatures de 20 à 600 gènes,
la seconde ne couvre que 30 à 500. Les signatures tombées dans cet écart sont déclarées
non jugeables sur H3, comptées et dites, jamais extrapolées.

## 3. La structure `W`, mesurée avant tout scoring

L'étape 1 de la calibration est purement structurelle : caractériser la distribution de
`W` sur des listes tirées uniformément, pour une grille de tailles. Aucun score, aucun
âge, aucun seuil n'intervient ici.

**Les cinq tailles de cette grille n'ont pas d'antériorité vérifiable, et il faut le
dire.** Le pré-enregistrement ne déclare que l'étendue — « une grille de tailles `k`
allant de 30 à 500 gènes » (section 5) — jamais les cinq valeurs retenues. Celles-ci
n'apparaissent au dépôt que dans `scripts/calib_structure04.py`, entré dans le même
commit que son fichier de résultats (`76653cc`), et ne sont citées dans
`QUESTION-04.md` que par son amendement 1, écrit après la calibration. Cela compte,
parce que le seuil de H3 est **interpolé sur cette grille** et que deux signatures sont
déclarées non jugeables au motif qu'elles tombent hors de ses bords. Ce dépôt sait faire
cette déclaration ailleurs — trois scripts y sont explicitement commités avant leur
lancement — et l'exception n'était pas déclarée. *(Ajouté le 2026-12-22, constat d'une
relecture adverse.)*

### Tableau 2 — la structure W des listes tirées uniformément, par taille

| k | W médian par tissu | W médian par grappe | 5ᵉ centile (grappe) | 95ᵉ centile (grappe) | min–max par tissu | Classes occupées (médiane) |
|---:|---:|---:|---:|---:|---|---:|
| 30 | 0,2095 | 0,2095 | 0,2000 | 0,2333 | 0,1784 – 0,2667 | 17,0 |
| 60 | 0,2262 | 0,2262 | 0,2076 | 0,2500 | 0,1944 – 0,2833 | 21,0 |
| 124 | 0,2135 | 0,2139 | 0,1909 | 0,2419 | 0,1653 – 0,2703 | 23,0 |
| 250 | 0,1960 | 0,1986 | 0,1737 | 0,2268 | 0,1497 – 0,2657 | 24,0 |
| 500 | 0,1807 | 0,1867 | 0,1643 | 0,2100 | 0,1347 – 0,2383 | 24,0 |

2 000 listes par taille, graine 0. **Aucun score, aucun âge, aucun seuil** : calibration STRUCTURELLE : aucun score, aucun age, aucun seuil.

Sur l'ensemble des tailles, `W` des listes uniformes va de **0,1347 à 0,2833**. L'amendement 1 annonçait « 0,19 à 0,23 », chiffre venu d'un essai à vide non commité ; la correction 1 le rectifie. L'erreur allait contre son auteur : elle faisait paraître le vivier à structure forcée plus artificiel qu'il ne l'est.

La colonne « W médian par tissu » et la suivante diffèrent par le niveau d'agrégation, non par la définition. Les trois hypothèses qui lisent `W` utilisent désormais le même niveau — la grappe —, ce qui n'était pas le cas avant la correction 1.

**Ce tableau justifie à lui seul le vivier à structure forcée de la section suivante.**
Les listes tirées uniformément occupent une plage de `W` étroite ; tester une relation
entre `W` et `Δ` sur cette seule plage n'aurait rien testé, et une absence de corrélation
y aurait été ininterprétable.

## 4. L'artefact `Δ`, et une positivité qui tient de justesse

L'étape 2 est le calcul coûteux : `Δ` sur un sous-échantillon de listes couvrant
l'étendue de `W`, sous les deux pondérations, avec les deux nuls. La moitié du vivier est
tirée avec une **structure forcée** — échantillonnage autour d'une classe d'abondance
centrale, largeur variable — ce qui porte la plage de `W` bien au-delà de celle d'un
tirage uniforme et englobe SenMayo. Le contenu reste aléatoire et sans rapport avec
l'âge ; la structure, elle, est choisie.

### Tableau 3 — l'artefact Δ sur les deux tirages de calibration, avec ses intervalles

| Tirage | Listes retenues | Écartées | k | W par grappe | Δ par grappe | IC 95 % excluant zéro (tissu / grappe) |
|---|---:|---:|---|---|---|---|
| graine 0 | 50 | 0 | 30 – 500 | 0,1607 – 0,5403 | 0,0037 – 0,1031 | 50 / 50 sur 50 |
| graine 1 | 49 | 1 | 30 – 500 | 0,1500 – 0,5738 | 0,0078 – 0,1068 | 49 / 49 sur 49 |

1 000 réplicats nuls par liste et par tissu, 49 tissus. Les intervalles sont rééchantillonnés 10 000 fois, graine 0, aux deux niveaux exigés par la section 7 du pré-enregistrement ; **c'est la grappe qui se cite**.

| Tirage | Liste à la borne basse la plus faible | k | Médiane par grappe | IC 95 % par grappe |
|---|---|---:|---:|---:|
| graine 0 | `k30_s0` | 30 | 0,0037 | [0,0003 ; 0,0102] |
| graine 1 | `k30_s1` | 30 | 0,0080 | [0,0026 ; 0,0134] |
| **repère non aveugle** | `senmayo_non_aveugle` | 111 | 0,0327 | [0,0142 ; 0,0598] |

**L'affirmation « Δ est strictement positif pour toutes les listes » survit, et il faut dire à quel prix.** Les intervalles à 95 % excluent zéro pour toutes les listes testées des deux tirages, aux deux niveaux. Mais la borne basse de la liste la plus faible vaut 0,0003 par grappe pour la graine 0 : à un cheveu de zéro. L'énoncé correct est que `Δ` est positif pour toutes les listes testées, et que pour les listes de 30 gènes cette positivité tient de justesse.

La version précédente de cette affirmation la fondait sur un multiple d'« erreurs types de Monte-Carlo », pris sur le `Δ` **par tissu** sous une rubrique annonçant la grappe, et divisé par un dénominateur qui mesurait l'erreur type de la pondération A seule. Le fichier d'intervalles publie désormais les trois grandeurs sous trois noms distincts : « le champ erreur_type_mc_mediane, dont le nom annoncait l'incertitude du Delta median et dont le calcul rendait la mediane des erreurs types par tissu de la ponderation A seule ».

Limite du fichier, écrite dans le fichier lui-même : « les Delta par tissu ne vivent que dans les points de reprise, gitignores : les chiffres ci-dessous sont commites, leurs entrees non, mais elles sont regenerables »

| Tirage | Liste | k | W par tissu | Tissus sans nul apparié | Écartée ? |
|---|---|---:|---:|---:|---|
| graine 0 | `k500_s2` | 500 | 0,1787 | 2 | non |
| graine 1 | `k250_s2` | 250 | 0,1927 | 1 | non |
| graine 1 | `k500_s9` | 500 | 0,5580 | 6 | **oui** |

**Le nul apparié n'existe pas toujours**, et la règle d'écartement est celle qui était déclarée avant le calcul : « liste sans nul apparie dans plus de 4 tissus sur 49 ; ecartee et comptee, jamais completee ». C'est une limite du dispositif de nul apparié lui-même, pas un incident de calcul : quand une classe d'abondance offre moins de contrôles que la liste n'y a de gènes, l'appariement est impossible, et la garde interrompt le tissu au lieu de rétrécir le nul en silence.

**L'amendement 1 attribuait ce défaut à « une liste (k = 250) », ce qui est faux pour le tirage qu'il décrivait.** Les listes concernées sont celles de ce tableau, et leur `W` dit que la perte du nul apparié ne va pas seulement aux listes les plus concentrées.

*(Correction du 2026-12-22 : les deux colonnes `W` de cette section portaient le même en-tête alors qu'elles ne sont pas au même niveau d'agrégation — par grappe dans le premier tableau, par tissu dans celui-ci, l'écart médian entre les deux niveaux valant 0,0043. Le niveau est désormais nommé dans chaque en-tête, comme il l'est partout ailleurs dans ce rapport. Aucune conclusion ne bascule. Constat d'une relecture adverse.)*

**Ce que cette section établit.** La pondération de scanpy décale le nul apparié
davantage que la pondération corrigée, en médiane sur les tissus, pour *toutes* les
structures testées, pas seulement pour SenMayo. `Δ` est une différence de valeurs absolues :
il dit que le nul s'éloigne **davantage** de zéro, **pas dans quel sens**. Selon la liste et
le tissu, le décalage va dans un sens ou dans l'autre. Et comme le nul corrigé est presque
centré, un `Δ` positif est ce qu'on attend dès que le nul de scanpy est décalé. L'artefact n'est donc pas une particularité d'une liste.

**Ce qu'elle n'établit pas, et qui a dû être corrigé.** La version précédente de cette
affirmation reposait sur un multiple d'erreurs types pris au mauvais niveau d'agrégation
et divisé par un dénominateur qui ne mesurait pas ce que son nom annonçait. L'obligation
de la section 7 du pré-enregistrement — un intervalle rééchantillonné à deux niveaux pour
toute statistique agrégée sur les tissus — n'était pas tenue pour `Δ`, et l'erreur type en
tenait lieu. L'intervalle par grappe portait en outre, jusqu'au 22 décembre, sur la médiane
des tissus mis en commun et non sur la médiane des grappes affichée ; il est recalculé. L'affirmation survit à sa mise à l'épreuve correcte, mais de justesse pour
les plus petites listes, et le tableau le dit ligne par ligne.

## 5. H1 — la structure prédit-elle l'ampleur de l'artefact ?

### Tableau 4 — H1, la corrélation entre la structure W et l'artefact Δ

| | graine 0 | graine 1 (réplication) |
|---|---:|---:|
| ρ partiel, W et Δ par grappe | **0,6608** | **0,7282** |
| ρ partiel, W par tissu (niveau non conforme, publié) | 0,6565 | 0,7304 |
| Écart entre les deux niveaux de W | 0,0043 | 0,0022 |
| ρ brut, tailles confondues | 0,3855 | 0,4250 |
| ρ entre la taille k et Δ | 0,7860 | 0,7169 |
| p de permutation (bilatéral) | 9,9990·10⁻⁵ | 9,9990·10⁻⁵ |
| Permutations | 10 000 | 10 000 |
| Listes retenues | 50 | 49 |
| Statut | **mesure, pas verdict** | **atteinte** |

Seuils de l'amendement 1, fixés le 2026-12-20, avant que ce calcul existe (vrai du second tirage ; le premier était déjà mesuré) : atteinte si rho >= 0.4 et p < 0.01, rejetée si rho < 0.2 ou p >= 0.05, indéterminée entre les deux.

**Le chiffre de la graine 0 n'est pas un verdict, et le pré-enregistrement le dit avant le résultat.** MESURE, pas verdict : la calibration a execute le test de H1 avant que son seuil puisse etre fixe (amendement 1, section A1.2). Aucun seuil ne lui est applique.

**Et le verdict de la réplication ne confirme pas l'hypothèse.** ne teste que la reproductibilite du tirage, pas l'hypothese : le seuil a ete fixe en connaissant la mesure de graine 0. L'écart entre les deux ρ vaut 0,0674.

Le p de permutation vaut son plancher aux deux tirages : « (compte + 1) / (N + 1), plancher 1/(N+1) = 0.00010 ; le bilateral decide ». La version précédente publiait `0.0`, un zéro qu'aucun tirage de permutation ne peut produire.

La définition exacte de ce qui est corrélé : « Spearman entre W par grappe et Delta par grappe, residus apres regression sur log k, p par permutation ; les deux quantites sont au MEME niveau d'agregation, ce qui n'etait pas le cas avant la correction du 21/12 »

**La corrélation brute, tailles confondues, est bien plus basse que la corrélation partielle** : sans contrôle de la taille, `W` seul prédit mal. C'est `Δ` qui croît d'abord avec k, et le ρ de la ligne correspondante le chiffre.

Le `W` par grappe des listes de calibration n'était persisté nulle part : il est régénéré depuis la graine par un script dont la garde « echoue si le W par tissu regenere ne reproduit pas celui des fichiers commites, liste par liste », à la tolérance `1e-12`. Pire écart de reproduction constaté : 0.0 pour la graine 0, 0.0 pour la graine 1.

**Le statut de ce résultat demande d'être lu avant le chiffre.** La section 5 du
pré-enregistrement imposait de caractériser la distribution de `Δ` sur des listes
aléatoires avant de fixer les seuils. Or H1 **est** cette corrélation : en faisant la
calibration, le test de H1 a été exécuté avant que son seuil puisse être fixé. Ce n'est
pas rattrapable, et fixer ensuite un seuil en connaissant la mesure aurait été
exactement ce que la section 10 du pré-enregistrement interdit. Le chiffre de la graine 0
est donc rapporté **comme mesure, pas comme verdict**, et la réplication de graine 1 ne
teste que la reproductibilité du tirage — son seuil, lui, a été fixé en connaissant la
mesure de la graine 0.

**La relation était attendue par construction.** `W` est la distance entre les deux jeux de
poids dont `Δ` mesure l'effet : à `W` nul, les deux pondérations coïncident. H1 vérifie que
cette distance se traduit bien en décalage mesuré ; ce n'est pas la découverte d'un lien
inattendu.

**Trois réserves portent sur ce que H1 mesure, et aucune ne vient d'un résultat
décevant.**

1. **La relation dépend beaucoup du contrôle de la taille.** Tailles confondues, la
   corrélation est nettement plus faible, sans disparaître. C'est la taille de
   la liste qui porte l'essentiel du lien avec `Δ`. Un auteur qui voudrait un diagnostic
   *a priori* a donc besoin des deux quantités, pas de `W` seule.
2. **La plage de `W` est construite, pas rencontrée.** La moitié du vivier a une structure
   choisie. L'extrapolation hors de la plage couverte n'est pas couverte par ce résultat.
3. **Les listes ne sont pas « tirées au hasard » au sens où H1 est énoncée.** Les dix
   listes par taille ne sont pas tirées mais **choisies une par décile de `W`** parmi
   quatre cents. C'est déclaré dans le script, commité dans les
   minutes qui ont suivi le lancement du run et non avant, et c'est le choix qui
   pèse le plus sur la corrélation : il étale délibérément la variable explicative. H1
   est énoncée à la section 3 du pré-enregistrement comme portant « sur des listes tirées
   au hasard » ; aucune des cinquante ne l'est, et il faut l'énoncer autrement — la
   relation est mesurée sur un plan d'expérience à `W` étalé, ce qui est une façon
   raisonnable de tester une relation, mais pas ce qui était écrit.

## 6. H2 — les signatures publiées sont-elles ordinaires, à structure égale ?

H2 demande si une signature publiée, à `W` et `k` donnés, subit le même artefact qu'une
liste aléatoire de `W` et `k` voisins : `k` à ±10 %, `W` à ±0,02.

### Tableau 5 — H2, les signatures publiées comparées à des listes de structure appariée

| Signature | k | W | Δ signature | Médiane appariées | Bande 5–95 % | Écart-type | Dans la bande ? | Dans la marge ? | Appariées utilisables | Candidates tirées | Verdict |
|---|---:|---:|---:|---:|---|---:|---|---|---:|---:|---|
| FRIDMAN_SENESCENCE_UP | 74 | 0,4449 | 0,0404 | 0,0487 | [0,0326 ; 0,1035] | 0,0272 | **oui** | **oui** | 40 | 1 800 | **atteinte** |
| REACTOME_CELLULAR_SENESCENCE | 127 | 0,3578 | 0,0639 | 0,0580 | [0,0431 ; 0,1020] | 0,0171 | **oui** | **oui** | 40 | 600 | **atteinte** |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 0,3032 | 0,0278 | 0,0346 | [0,0227 ; 0,0704] | 0,0157 | **oui** | **oui** | 40 | 600 | **atteinte** |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 0,2698 | 0,0190 | 0,0151 | [0,0061 ; 0,0300] | 0,0072 | **oui** | **oui** | 40 | 600 | **atteinte** |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0,2778 | 0,0287 | 0,0325 | [0,0213 ; 0,0701] | 0,0167 | **oui** | **oui** | 40 | 600 | **atteinte** |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 0,2576 | 0,0148 | 0,0194 | [0,0125 ; 0,0370] | 0,0081 | **oui** | **oui** | 40 | 600 | **atteinte** |
| GOBP_CELLULAR_SENESCENCE | 78 | 0,3252 | 0,0423 | 0,0431 | [0,0220 ; 0,0758] | 0,0175 | **oui** | **oui** | 40 | 1 200 | **atteinte** |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 0,3905 | 0,0459 | 0,0532 | [0,0370 ; 0,0980] | 0,0223 | **oui** | **oui** | 40 | 600 | **atteinte** |
| KAMMINGA_SENESCENCE | 37 | 0,2342 | 0,0161 | 0,0137 | [0,0066 ; 0,0221] | 0,0043 | **oui** | **oui** | 40 | 600 | **atteinte** |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 0,2646 | 0,0186 | 0,0180 | [0,0116 ; 0,0390] | 0,0083 | **oui** | **oui** | 40 | 600 | **atteinte** |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0,2539 | 0,0229 | 0,0211 | [0,0138 ; 0,0274] | 0,0051 | **oui** | **oui** | 40 | 600 | **atteinte** |
| DEMAGALHAES_AGING_UP | 53 | 0,3933 | 0,0452 | 0,0350 | [0,0226 ; 0,0838] | 0,0184 | **oui** | **oui** | 40 | 1 200 | **atteinte** |
| LY_AGING_PREMATURE_DN | 29 | 0,2440 | 0,0155 | 0,0151 | [0,0087 ; 0,0207] | 0,0036 | **oui** | **oui** | 40 | 600 | **atteinte** |

Seuils de l'amendement 1, fixés le 2026-12-20 (amendement 1) : au moins 30 listes appariées, tolérance de ±0.1 sur k, bande de W de ±0.02, marge de 1.5 écart-type, graine 2.

**la marge est large : l'atteindre est une preuve faible, la seule reference disponible etant la dispersion des listes aleatoires elles-memes.**

**Les listes appariées ne sont pas « au hasard » au sens du brief** : structure CHOISIE, contenu ALEATOIRE. Un tirage uniforme ne depasse pas W = 0,2833 et ne pouvait apparier six des treize signatures ; les candidates sont donc tirees autour d'une classe d'abondance centrale avec une largeur variable. Le contenu reste sans rapport avec l'age, ce qui est la seule propriete dont H2 a besoin d'elles. Ce ne sont pas des listes « au hasard » au sens du brief, et le rapport le dira.

**Ce texte, écrit par le script de calcul, est inexact sur deux points** relevés en relecture. Les candidates sont moitié uniformes, moitié à structure forcée. Et la valeur citée est un maximum par tissu, comparé à des bandes par grappe : à cette aune, cinq signatures sont hors d'atteinte d'un tirage uniforme, une sixième est à la limite.

**Ce que la règle pouvait rejeter — vérification exigée par la correction 2 (C2.2), hors verdict.** Un Δ n'est rejeté qu'en dehors de l'intervalle des deux dernières colonnes.

| Signature | Bord bas de la bande, en écarts-types | Bord haut, en écarts-types | Appariées de Δ inférieur | Rejet au-dessous de | Rejet au-dessus de |
|---|---:|---:|---:|---:|---:|
| FRIDMAN_SENESCENCE_UP | 0,59 | 2,01 | 7 | 0,0079 | 0,1035 |
| REACTOME_CELLULAR_SENESCENCE | 0,87 | 2,57 | 31 | 0,0323 | 0,1020 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 0,76 | 2,29 | 9 | 0,0111 | 0,0704 |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 1,26 | 2,07 | 30 | 0,0044 | 0,0300 |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 0,67 | 2,25 | 14 | 0,0075 | 0,0701 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 0,85 | 2,18 | 8 | 0,0072 | 0,0370 |
| GOBP_CELLULAR_SENESCENCE | 1,21 | 1,88 | 19 | 0,0169 | 0,0758 |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 0,73 | 2,02 | 11 | 0,0198 | 0,0980 |
| KAMMINGA_SENESCENCE | 1,63 | 1,92 | 28 | 0,0066 | 0,0221 |
| TANG_SENESCENCE_TP53_TARGETS_UP | 0,77 | 2,55 | 22 | 0,0056 | 0,0390 |
| TANG_SENESCENCE_TP53_TARGETS_DN | 1,43 | 1,24 | 24 | 0,0135 | 0,0287 |
| DEMAGALHAES_AGING_UP | 0,67 | 2,66 | 31 | 0,0074 | 0,0838 |
| LY_AGING_PREMATURE_DN | 1,80 | 1,55 | 21 | 0,0087 | 0,0207 |

**Lecture post hoc, hors verdict.** Tout est rapporté à la médiane des listes appariées de la même signature.

| Signature | Δ signature / médiane | Rejet au-dessous de | Rejet au-dessus de | 95ᵉ / 5ᵉ centile des appariées |
|---|---:|---:|---:|---:|
| FRIDMAN_SENESCENCE_UP | 0,83 | 0,16 | 2,12 | 3,2 |
| REACTOME_CELLULAR_SENESCENCE | 1,10 | 0,56 | 1,76 | 2,4 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 0,81 | 0,32 | 2,04 | 3,1 |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 1,26 | 0,29 | 1,98 | 4,9 |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 0,88 | 0,23 | 2,15 | 3,3 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 0,76 | 0,37 | 1,91 | 3,0 |
| GOBP_CELLULAR_SENESCENCE | 0,98 | 0,39 | 1,76 | 3,5 |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 0,86 | 0,37 | 1,84 | 2,7 |
| KAMMINGA_SENESCENCE | 1,17 | 0,48 | 1,61 | 3,3 |
| TANG_SENESCENCE_TP53_TARGETS_UP | 1,03 | 0,31 | 2,17 | 3,4 |
| TANG_SENESCENCE_TP53_TARGETS_DN | 1,09 | 0,64 | 1,36 | 2,0 |
| DEMAGALHAES_AGING_UP | 1,29 | 0,21 | 2,40 | 3,7 |
| LY_AGING_PREMATURE_DN | 1,03 | 0,58 | 1,37 | 2,4 |

Signatures sous la médiane de leurs appariées : 6 sur 13. Rang moyen parmi les appariées : 0,49 (0,50 attendu sans penchant).

**Le verdict est « atteinte » pour les treize signatures, et c'est une preuve faible.** Le
pré-enregistrement l'annonçait : la marge est auto-échelonnée sur la dispersion des listes
appariées, faute d'autre référence. La dernière table du tableau 5 dit combien elle est
large. Pour être rejetée, une signature aurait dû subir, selon le cas, un artefact inférieur
à une fraction comprise entre 0,16 et 0,64 de la médiane de ses appariées, ou supérieur à
1,36 à 2,40 fois cette médiane. **H2 n'écarte donc que de grands écarts** : un
artefact doublé aurait été rejeté pour huit signatures sur treize, un artefact divisé par
deux pour trois sur treize seulement.

**Le verdict était presque acquis par construction**, ce que le pré-enregistrement n'avait
pas vu. Le nul apparié d'une liste ne dépend d'elle que par la répartition de ses gènes entre
classes d'abondance, et par l'exclusion de ses propres gènes. `Δ` est donc aveugle à la
co-expression des gènes et à leur lien avec l'âge. H2 pouvait seulement détecter une
répartition atypique à `W` et `k` voisins, pas une particularité biologique.

**Les signatures se répartissent de part et d'autre de la médiane de leurs appariées**, avec
un rang moyen voisin du milieu, mais cette lecture faite après coup n'est pas propre. Les
candidates sont tirées par lots d'une seule taille, et pour dix signatures les quarante
appariées ont toutes la même taille, qui n'est celle de la signature que dans un cas. Or `Δ` croît avec
la taille. Le tableau 8 refait donc le calcul à taille exacte.

### Tableau 8 — complément à H2 : intervalles des Δ, et appariées de taille exacte

| Signature | k | Δ par grappe | IC 95 % par grappe | IC 95 % par tissu | Tissus où le nul de scanpy est décalé vers le haut | Δ / médiane à taille exacte | Règle de H2 à taille exacte |
|---|---:|---:|---|---|---:|---:|---|
| FRIDMAN_SENESCENCE_UP | 74 | 0,0404 | [0,0326 ; 0,0862] | [0,0381 ; 0,1134] | 10 sur 49 | 0,8605 | atteinte |
| REACTOME_CELLULAR_SENESCENCE | 127 | 0,0639 | [0,0155 ; 0,0766] | [0,0485 ; 0,1116] | 10 sur 49 | 1,0349 | atteinte |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 0,0278 | [0,0166 ; 0,0570] | [0,0213 ; 0,0861] | 9 sur 49 | 0,8178 | atteinte |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 0,0190 | [0,0117 ; 0,0286] | [0,0147 ; 0,0349] | 10 sur 49 | 1,1956 | atteinte |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0,0287 | [0,0164 ; 0,0498] | [0,0287 ; 0,0935] | 8 sur 49 | 0,9329 | atteinte |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 0,0148 | [0,0082 ; 0,0184] | [0,0146 ; 0,0446] | 9 sur 49 | 0,8717 | atteinte |
| GOBP_CELLULAR_SENESCENCE | 78 | 0,0423 | [0,0177 ; 0,0570] | [0,0301 ; 0,0809] | 11 sur 49 | 0,8595 | atteinte |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 0,0459 | [0,0312 ; 0,1045] | [0,0359 ; 0,1186] | 10 sur 49 | 0,9440 | atteinte |
| KAMMINGA_SENESCENCE | 37 | 0,0161 | [0,0070 ; 0,0262] | [0,0157 ; 0,0511] | 10 sur 49 | 0,9912 | atteinte |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 0,0186 | [0,0156 ; 0,0281] | [0,0165 ; 0,0446] | 10 sur 49 | 1,0472 | atteinte |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0,0229 | [0,0173 ; 0,0341] | [0,0173 ; 0,0341] | 43 sur 49 | 0,9700 | atteinte |
| DEMAGALHAES_AGING_UP | 53 | 0,0452 | [0,0278 ; 0,0652] | [0,0348 ; 0,0899] | 11 sur 49 | 1,4342 | atteinte |
| LY_AGING_PREMATURE_DN | 29 | 0,0155 | [0,0130 ; 0,0207] | [0,0141 ; 0,0368] | 12 sur 49 | 1,1580 | atteinte |

Quarante appariées par signature, toutes à la taille exacte. Signatures sous la médiane de leurs appariées : 8 sur 13. Dans le calcul d'origine, l'écart de taille des appariées et la position de la signature étaient liés : ρ = -0,69 sur 13 signatures.

**À taille exacte, la règle donne le même résultat pour les treize signatures** : aucun
désaccord avec le calcul d'origine n'est à publier. Le reproche était pourtant fondé : dans le
calcul d'origine, plus les appariées étaient grandes par rapport à la signature, plus celle-ci
paraissait basse. La règle reste aussi peu exigeante qu'avant, donc cet accord ne rend pas H2
plus probante.

**L'artefact des treize signatures est positif, intervalle compris**, aux deux niveaux. Pour
douze d'entre elles, le nul de scanpy est décalé vers le *bas* dans la grande majorité des
tissus. Avec un test qui ne cherche que les hausses, un nul trop bas fabrique des résultats
significatifs. La treizième, TANG_SENESCENCE_TP53_TARGETS_DN, est décalée vers le haut.

**La vérification exigée par la correction 2 donne tort à son soupçon, dans un sens
seulement.** C2.2 craignait que la clause de marge ne contraigne rien. C'est à peu près vrai
du côté haut, où la bande empirique dépasse 1,5 écart-type pour douze signatures sur treize.
C'est faux du côté bas : les `Δ` appariés sont dissymétriques, le bord bas de la bande est à
moins de 1,5 écart-type pour onze signatures sur treize, et c'est la marge qui y décide. Elle
y rend le rejet plus difficile encore.

**À `W` et `k` voisins, l'artefact varie encore beaucoup.** Entre listes appariées à une même
signature, le 95ᵉ centile de `Δ` vaut de 2,0 à 4,9 fois le 5ᵉ. `W` et `k` ne suffisent donc
pas à prévoir l'artefact d'une liste *particulière* : ils décrivent une tendance. C'est
attendu : `W` dit de combien la liste est déséquilibrée, pas *quelles* classes elle surcharge.
La part due au bruit de mesure de `Δ` n'a pas été séparée du reste.

**Les listes appariées sont tirées avec une structure choisie, et il a fallu les changer
pour que H2 soit éprouvable.** Elles étaient d'abord tirées uniformément ; or pour
plusieurs des signatures retenues, le bord bas de la bande de `W` exigée est au-dessus du
maximum qu'un tirage uniforme atteint. Pour celles-là, aucune liste appariée n'existait et
H2 serait sortie « indéterminée » — d'autant plus sûrement que H3 réussit sur la
signature. Les deux hypothèses s'asphyxiaient mutuellement. Les candidates sont désormais
moitié uniformes, moitié tirées autour d'une classe d'abondance centrale, comme le vivier de
la calibration. La part d'uniformes parmi les appariées varie donc de toutes à aucune selon
la signature, et avec elle la largeur de la marge.
**Aucun seuil n'a été déplacé** : l'amendement fixe la bande et le nombre minimal de
listes, pas la façon de les tirer.

## 7. H3 — les signatures publiées occupent-elles une région particulière ?

### Tableau 6 — H3, les signatures publiées occupent-elles la queue haute de W ?

| Signature | k | W par grappe | W par tissu | 95ᵉ centile interpolé | Au-dessus ? | Jugeable ? |
|---|---:|---:|---:|---:|---|---|
| FRIDMAN_SENESCENCE_UP | 74 | 0,4449 | 0,4344 | 0,2482 | **oui** | **oui** |
| REACTOME_CELLULAR_SENESCENCE | 127 | 0,3578 | 0,3578 | 0,2416 | **oui** | **oui** |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 0,3032 | 0,3032 | 0,2450 | **oui** | **oui** |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 0,2698 | 0,2597 | — | — | non |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0,2778 | 0,2845 | 0,2496 | **oui** | **oui** |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 0,2576 | 0,2657 | 0,2350 | **oui** | **oui** |
| GOBP_CELLULAR_SENESCENCE | 78 | 0,3252 | 0,3154 | 0,2477 | **oui** | **oui** |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 0,3905 | 0,3775 | 0,2448 | **oui** | **oui** |
| KAMMINGA_SENESCENCE | 37 | 0,2342 | 0,2369 | 0,2372 | non | **oui** |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 0,2646 | 0,2646 | 0,2344 | **oui** | **oui** |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0,2539 | 0,2476 | 0,2461 | **oui** | **oui** |
| DEMAGALHAES_AGING_UP | 53 | 0,3933 | 0,3836 | 0,2461 | **oui** | **oui** |
| LY_AGING_PREMATURE_DN | 29 | 0,2440 | 0,2361 | — | — | non |
| **SAUL_SEN_MAYO** (repère non aveugle, **hors décompte**) | 111 | 0,2838 | 0,2767 | 0,2436 | **oui** | **oui** |

**Verdict : atteinte.** 10 signatures sur 11 jugeables dépassent le 95ᵉ centile de `W` des listes uniformes de même taille, règle « majorite stricte ET p binomial < 0,01 », p binomial 1,0254·10⁻¹². 2 signatures sont **non jugeables** et comptées comme telles.

**Un défaut de mes propres règles, et il n'est pas rattrapé après coup** : « la regle d'inclusion 3 accepte 20 a 600 genes, la grille de calibration de W ne couvre que 30 a 500 : les deux ont ete ecrites a un jour d'intervalle sans se parler. Une signature dans l'ecart est indeterminee sur H3, comptee et dite, jamais extrapolee. »
- `REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE` : k = 28 hors de la grille de calibration de W (30 a 500) : l'amendement 1 n'autorise pas l'extrapolation
- `LY_AGING_PREMATURE_DN` : k = 29 hors de la grille de calibration de W (30 a 500) : l'amendement 1 n'autorise pas l'extrapolation

**Le test binomial suppose les signatures indépendantes, et elles ne le sont pas.** Sur les compositions MSigDB telles que téléchargées, 4 relations d'inclusion stricte existent entre signatures retenues : `REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE` ⊂ `REACTOME_CELLULAR_SENESCENCE` ; `REACTOME_ONCOGENE_INDUCED_SENESCENCE` ⊂ `REACTOME_CELLULAR_SENESCENCE` ; `REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE` ⊂ `REACTOME_CELLULAR_SENESCENCE` ; `REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP` ⊂ `REACTOME_CELLULAR_SENESCENCE`.

Le nombre d'unités réellement indépendantes est donc au plus le nombre de jeux qu'aucun autre ne contient : **9 sur 13** parmi les signatures retenues, **8 sur 11** parmi les jugeables. Le p binomial est à lire comme **anticonservateur** ; le compte brut, lui, est publié dans tous les cas. L'inclusion est calculée sur les compositions MSigDB, avant restriction à l'univers GTEx : c'est la borne la plus défavorable à l'argument d'indépendance, donc celle qu'il faut citer.

**Ce que H3 établit, énoncé pour ce qu'il est** : les signatures publiées ne sont pas des
tirages uniformes. C'est beaucoup plus faible que « les signatures publiées sont les plus
exposées à l'artefact », que la section 3 du pré-enregistrement laissait entendre. La
section 10 dit pourquoi, et nomme le comparateur qui manque.

Le verdict est « atteinte » au sens de la règle pré-enregistrée, mais son p binomial est
**anticonservateur** : les signatures ne sont pas indépendantes, et le tableau chiffre à
combien d'unités au plus elles se réduisent. Le compte brut est publié dans tous les cas,
comme la règle l'exigeait.

## 8. H4 — sous la pondération corrigée, le choix du nul change-t-il encore quelque chose ?

H4 demande si `D_B`, le nombre de tissus où la conclusion diffère entre nul apparié et nul
uniforme, vaut zéro pour toutes les listes sous la pondération corrigée. L'analyse 03
l'avait établi pour SenMayo seule. **Le pré-enregistrement disait « publiées comme
aléatoires » ; le verdict a été rendu sur les treize signatures publiées seules.** Il n'en
dépend pas, puisqu'une seule liste suffit à le rejeter. Les listes aléatoires manquantes ont été
scorées ensuite (tableau 9).

### Tableau 7 — H4, le choix du nul sous la pondération corrigée

| Signature | k | D_A (scanpy) | D_B (corrigée) | Tissus utilisés | Tissus sans nul apparié |
|---|---:|---:|---:|---:|---:|
| FRIDMAN_SENESCENCE_UP | 74 | 22 | 1 | 49 | 0 |
| REACTOME_CELLULAR_SENESCENCE | 127 | 13 | 4 | 49 | 0 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 11 | 2 | 49 | 0 |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 1 | 0 | 49 | 0 |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0 | 0 | 49 | 0 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 5 | 4 | 49 | 0 |
| GOBP_CELLULAR_SENESCENCE | 78 | 3 | 1 | 49 | 0 |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 19 | 0 | 49 | 0 |
| KAMMINGA_SENESCENCE | 37 | 0 | 0 | 49 | 0 |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 4 | 3 | 49 | 0 |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0 | 0 | 49 | 0 |
| DEMAGALHAES_AGING_UP | 53 | 8 | 2 | 49 | 0 |
| LY_AGING_PREMATURE_DN | 29 | 1 | 0 | 49 | 0 |
| **médiane** | — | 4,0 | 1,0 | — | — |
| **total** | — | 87 | 17 | — | — |

**Verdict : rejetee.** 7 signature(s) gardent une discordance sous la ponderation corrigee

Seuils de l'amendement 1, fixés le 2026-12-20 (amendement 1) : tolérance 0, contrôle de puissance « D_A median > 2 ». D_A est le **contrôle positif** : sans discordance détectée sous la pondération fautive, un D_B nul ne démontrerait rien.

**Décomposition des discordances — lecture post hoc, hors verdict.**

| | Pondération scanpy | Pondération corrigée |
|---|---:|---:|
| Comparaisons signature × tissu | 637 | 637 |
| Discordances | 87 | 17 |
| dont significatives sous le nul apparié seul | 87 | 2 |
| dont significatives sous le nul uniforme seul | 0 | 15 |
| Écart médian entre les deux p, discordances seules | 0,2214 | 0,0144 |
| Écart maximal entre les deux p, discordances seules | 0,8373 | 0,0276 |
| Écart médian entre les deux p, toutes comparaisons | 0,0901 | 0,0093 |

Les discordances qui subsistent sous la pondération corrigée, une par une :

| Signature | Tissu | p apparié | p uniforme |
|---|---|---:|---:|
| DEMAGALHAES_AGING_UP | `kidney_cortex` | 0,0485 | 0,0629 |
| DEMAGALHAES_AGING_UP | `pituitary` | 0,0503 | 0,0427 |
| FRIDMAN_SENESCENCE_UP | `prostate` | 0,0610 | 0,0450 |
| GOBP_CELLULAR_SENESCENCE | `lung` | 0,0594 | 0,0421 |
| REACTOME_CELLULAR_SENESCENCE | `adipose_subcutaneous` | 0,0753 | 0,0495 |
| REACTOME_CELLULAR_SENESCENCE | `brain_caudate_basal_ganglia` | 0,0511 | 0,0395 |
| REACTOME_CELLULAR_SENESCENCE | `nerve_tibial` | 0,0701 | 0,0426 |
| REACTOME_CELLULAR_SENESCENCE | `whole_blood` | 0,0539 | 0,0464 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | `artery_tibial` | 0,0616 | 0,0443 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | `brain_amygdala` | 0,0516 | 0,0390 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | `cells_ebv_transformed_lymphocytes` | 0,0578 | 0,0471 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | `nerve_tibial` | 0,0689 | 0,0413 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | `brain_cortex` | 0,0712 | 0,0447 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | `brain_frontal_cortex_ba9` | 0,0683 | 0,0489 |
| TANG_SENESCENCE_TP53_TARGETS_UP | `brain_hippocampus` | 0,0525 | 0,0455 |
| TANG_SENESCENCE_TP53_TARGETS_UP | `esophagus_mucosa` | 0,0556 | 0,0463 |
| TANG_SENESCENCE_TP53_TARGETS_UP | `small_intestine_terminal_ileum` | 0,0491 | 0,0502 |

**Le verdict est « rejetée ».** H4 affirmait qu'aucune discordance ne subsisterait, et il en
subsiste. L'hypothèse était exigeante : zéro discordance sur l'ensemble des comparaisons
signature × tissu, à un seuil de 0,05 que des p-values franchissent pour un rien. La
correction 2 du pré-enregistrement (C2.1) juge sa branche « atteinte » morte en pratique ;
**il faut savoir qu'elle a été écrite alors que des résultats partiels de H4 rendaient déjà
ce rejet certain**, ce qu'elle ne dit pas. Le contrôle de puissance, pris sur la médiane, est
passé.

**L'ampleur est favorable à la correction.** Deux constats, tous deux descriptifs et le
second examiné après coup :

- le nombre de discordances est divisé par cinq environ, **très inégalement** : deux
  signatures portent près de la moitié des discordances de départ, et d'autres ne passent que
  de 5 à 4 ou de 4 à 3 ;
- **celles qui restent ne sont pas de même nature.** Sous la pondération de scanpy, les
  deux p d'une comparaison discordante sont franchement différents, et la discordance va
  toujours dans le même sens : le nul apparié déclare significatif ce que le nul uniforme
  ne retient pas. C'est la signature d'un décalage systématique. Sous la pondération
  corrigée, les deux p sont voisins et tombent de part et d'autre de 0,05, et la plupart
  des discordances vont en sens inverse. Ce sont des p-values voisines séparées par le
  seuil, pas des conclusions opposées.

Deux nuls construits différemment n'ont aucune raison de donner exactement la même
p-value, et un écart résiduel de cette taille **n'est pas la preuve que la correction soit
insuffisante**. Mais ces franchissements **ne sont pas du pur hasard** : sous la pondération
corrigée, le nul apparié rend le plus souvent un p un peu plus grand que le nul uniforme. Il
reste donc un petit décalage systématique, dont la cause n'a pas été cherchée. L'énoncé de
l'analyse 03, « zéro discordance », était vrai de SenMayo et ne se généralise pas.

**Le test est unilatéral, et ce rapport ne le disait pas avant le 22 décembre** : seule une
hausse du score avec l'âge peut être significative. Le choix vient de l'analyse 01. Avec un test
bilatéral, calculé après coup, les désaccords passent de 91 à 10 au lieu de 87 à 17 ; le verdict
reste « rejetée ». Les régions cérébrales portent 51 des 87 désaccords de scanpy, pour 169 des 637
comparaisons.

### Tableau 9 — complément à H4 : listes aléatoires, intervalles et FDR

| | 13 signatures publiées | 13 listes uniformes | 13 listes de structure voisine |
|---|---:|---:|---:|
| Comparaisons | 637 | 637 | 637 |
| Désaccords, scanpy → corrigée | 87 → **17** | 16 → **3** | 45 → **7** |
| Listes avec au moins un désaccord, scanpy → corrigée | 10 → 7 | 11 → 3 | 10 → 4 |
| Rapport | 0,1954 | 0,1875 | 0,1556 |
| IC 95 % du rapport, par tissu | [0,1226 ; 0,2911] | [0,0000 ; 0,5457] | [0,0556 ; 0,3000] |
| IC 95 % du rapport, par grappe | [0,1250 ; 0,5152] | [0,0000 ; 0,5000] | [0,0625 ; 0,5000] |
| IC 95 % du rapport, par liste | [0,0806 ; 0,4098] | [0,0000 ; 0,4545] | [0,0385 ; 0,3333] |
| Désaccords **après FDR**, scanpy → corrigée | 70 → **3** | 0 → **0** | 17 → **0** |
| Écart médian entre les deux p d'un désaccord, corrigée | 0,0144 | 0,0033 | 0,0279 |
| Écart maximal, corrigée | 0,0276 | 0,0042 | 0,1456 |
| p apparié plus grand / plus petit que p uniforme, corrigée | 401 / 232 | 307 / 326 | 419 / 218 |

Au total, sur les listes aléatoires : 61 désaccords sous scanpy, 10 sous la pondération corrigée, pour 1 274 comparaisons. Les 10 qui restent, chaque liste étant nommée d'après la signature dont elle a la taille :

| Sorte | Liste | Tissu | p apparié | p uniforme |
|---|---|---|---:|---:|
| uniforme | FRIDMAN_SENESCENCE_UP | `small_intestine_terminal_ileum` | 0,0490 | 0,0509 |
| uniforme | GOBP_CELLULAR_SENESCENCE | `brain_nucleus_accumbens_basal_ganglia` | 0,0531 | 0,0489 |
| uniforme | REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | `brain_spinal_cord_cervical_c_1` | 0,0475 | 0,0508 |
| appariee | DEMAGALHAES_AGING_UP | `brain_nucleus_accumbens_basal_ganglia` | 0,0584 | 0,0493 |
| appariee | FRIDMAN_SENESCENCE_UP | `cells_cultured_fibroblasts` | 0,0292 | 0,0531 |
| appariee | FRIDMAN_SENESCENCE_UP | `muscle_skeletal` | 0,0392 | 0,0671 |
| appariee | FRIDMAN_SENESCENCE_UP | `nerve_tibial` | 0,0242 | 0,1289 |
| appariee | REACTOME_ONCOGENE_INDUCED_SENESCENCE | `ovary` | 0,0502 | 0,0415 |
| appariee | REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | `adipose_subcutaneous` | 0,0263 | 0,1720 |
| appariee | REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | `artery_aorta` | 0,0329 | 0,1159 |

**Les listes aléatoires disent la même chose sur l'ampleur, et corrigent une de nos phrases.**
Pour chaque signature, deux listes de même taille ont été tirées : l'une uniformément, l'autre
avec un `W` voisin de celui de la signature.

- **La réduction n'est pas propre aux signatures publiées.** Le rapport est du même ordre pour
  les trois sortes de listes. Les intervalles sont larges, surtout par grappe : le facteur exact
  n'est pas connu avec précision.
- **Le verdict de H4 aurait été « rejetée » avec elles aussi** : sept listes aléatoires sur
  vingt-six gardent au moins un désaccord.
- **« Les désaccords restants opposent des p voisins » n'est pas une règle générale.** C'est
  vrai des signatures publiées et des listes uniformes. Parmi les listes de structure voisine,
  trois désaccords sur sept ne le sont pas : celui du nerf tibial, celui du tissu adipeux
  sous-cutané et celui de l'aorte. La correction peut donc laisser de vrais écarts entre les
  deux nuls.
- **Le petit décalage qui reste accompagne la structure de la liste.** Le p apparié est plus
  souvent le plus grand pour les listes concentrées, publiées ou non. Pour les listes uniformes,
  il ne l'est pas. Lecture faite après coup ; les comparaisons partagent gènes et donneurs.

**Avec le FDR par famille promis à la section 7 du pré-enregistrement**, appliqué par liste et
par nul, les désaccords des signatures publiées passent de 70 à 3. La conclusion est la même que
sur les p bruts, qui restent la définition de `D`.

## 9. Ce que ce rapport établit

1. **L'artefact existe pour toutes les structures testées**, pas seulement pour la liste
   sur laquelle il avait été mesuré : les intervalles rééchantillonnés excluent zéro pour
   toutes les listes des deux tirages et pour les treize signatures, aux deux niveaux d'agrégation. Pour les plus
   petites listes, cette positivité tient de justesse.
2. **L'ampleur de l'artefact est liée à la structure, à taille contrôlée.** La
   corrélation partielle est du même ordre aux deux tirages. Sans contrôle de la taille,
   la relation s'affaiblit nettement.
3. **Dix des onze signatures jugeables sont au-dessus du 95ᵉ centile de `W`
   des listes uniformes de même taille.** Dit autrement, et c'est la seule formulation que
   ce dispositif autorise : ce ne sont pas des tirages uniformes.
4. **À structure voisine, l'artefact des treize signatures est dans la plage de celui de
   listes aléatoires.** Le test est grossier, et `Δ` ne pouvait pas voir autre chose que la
   répartition des gènes entre classes d'abondance.
5. **Sur ces treize signatures, la correction réduit d'un facteur cinq environ les couples
   signature × tissu où le choix du nul change la conclusion, sans les annuler.** Les désaccords
   restants opposent des p-values voisines, de part et d'autre du seuil. Ce second point a été
   examiné après coup.
6. **Sur vingt-six listes aléatoires, la réduction est du même ordre**, mais trois des dix
   désaccords restants opposent des p franchement différents.

## 10. Ce que ce rapport n'établit pas

**Trois reproches acceptés et non corrigés**, parce qu'un seuil pré-enregistré ne se
déplace pas après avoir vu les résultats. Ils sont repris de la correction 1 du
pré-enregistrement, et ils affaiblissent les verdicts de ce rapport.

1. **H3 et H4 ont chacune une branche de verdict morte, et ce n'est pas la même.** Pour H3,
   c'est le **rejet** : avec le nombre de signatures jugeables dont on dispose, il exige
   zéro réussite, et la clause binomiale est impliquée par la clause de majorité, donc ne
   contraint rien. Pour H4, c'est l'**atteinte** : la tolérance zéro exige qu'aucune
   discordance n'apparaisse sur l'ensemble des comparaisons signature × tissu. Le verdict
   de H3 ne pouvait guère être « rejetée », celui de H4 ne pouvait guère être autre chose.
   La correction 1 avait décrit H4 à l'envers ; la correction 2 l'a rectifié. Les seuils
   restent tels quels.
2. **Le test binomial de H3 suppose les signatures indépendantes, et elles ne le sont
   pas.** Une partie des réussites vient d'une seule hiérarchie, dont un jeu contient
   entièrement plusieurs des autres. Le tableau 6 chiffre les inclusions et le nombre
   d'unités au plus indépendantes. La réserve de non-indépendance que la section 7 du
   pré-enregistrement promettait pour toutes les p-values a été reproduite sur l'axe des
   signatures ; elle est levée ici, pas dissimulée.
3. **H3 compare des listes curées à un tirage uniforme.** L'[analyse 05](rapport-05-listes-publiees.md)
   l'a vérifié depuis : la grande majorité des listes publiées dépassent ce centile. Comme nous
   l'écrivions avant elle, n'importe quel jeu MSigDB serait probablement au-dessus du 95ᵉ centile, pour la même raison : un jeu curé rassemble des
   gènes co-exprimés, donc d'abondances voisines. Le comparateur qui ferait de H3 un test
   — des jeux de taille appariée **sans rapport avec la sénescence**, tirés des mêmes
   collections — n'existe pas dans ce dépôt et n'a pas été collecté. L'ajouter maintenant
   serait ajouter une hypothèse après avoir vu le résultat de H3 : il est donc **proposé
   comme travail distinct**, pré-enregistré depuis dans
   [`QUESTION-05.md`](QUESTION-05.md).

**Les autres limites, dans l'ordre du pré-enregistrement.**

4. **H1 n'a pas la valeur probante des autres hypothèses** : son seuil n'a pas précédé sa
   mesure, la réplication ne teste que la reproductibilité du tirage, et les listes sur
   lesquelles elle est mesurée sont choisies par décile de `W`, pas tirées au hasard.
5. **La plage de `W` est construite.** L'extrapolation hors de la plage couverte par le
   vivier n'est pas couverte par ces résultats.
6. **Le nul apparié n'existe pas toujours.** Pour certaines listes, une classe d'abondance
   offre moins de contrôles que la liste n'y a de gènes, et la garde interrompt le tissu. C'est une limite
   du dispositif de nul apparié lui-même, pas un incident de calcul.
7. **Les tissus ne sont pas indépendants** — régions cérébrales, sites de peau, artères,
   et les mêmes sujets partout. Un FDR les traiterait comme indépendants et serait
   optimiste. Cette réserve vaut pour **toutes** les p-values de ce rapport, pas
   seulement pour celles qui arrangent.
8. **Les verdicts reposent sur des p non corrigés pour la multiplicité.** H4 en compte un par
   signature, par tissu, par nul et par pondération. Le FDR promis à la section 7 du
   pré-enregistrement n'est venu qu'après coup, à titre descriptif (tableau 9).
9. **L'échantillon de signatures est un échantillon de convenance**, et deux signatures
   candidates n'ont pas pu être téléchargées. Un biais de sélection des noms candidats
   n'est pas exclu, même si la liste a été commitée avant le premier téléchargement.
10. **Le nul ignore la co-expression.** Les gènes d'une liste publiée varient souvent ensemble,
    ceux d'une liste témoin beaucoup moins. Un p sous 0,05 ne montre donc pas, à lui seul, un lien
    propre avec l'âge, même sous la pondération corrigée.
11. **Rien au-delà de GTEx** : un seul jeu de données, une seule quantification, un âge en
    tranches de dix ans.
12. **Rien sur la sénescence comme phénomène biologique, ni sur la qualité des signatures
    étudiées, ni sur les analyses publiées nommément.** Vérifier ce que telle publication
    a réellement calculé demanderait de lire son code, ce qui n'est pas le périmètre.
13. **H2 n'est pas un test puissant**, et son « atteinte » n'est pas une preuve d'identité :
    la section 6 chiffre l'écart qu'elle aurait laissé passer.
14. **Trois obligations du pré-enregistrement n'étaient pas tenues quand les verdicts ont été
    rendus** : H4 sur des listes aléatoires, le FDR par famille, et l'intervalle à deux
    niveaux sur les `Δ` des signatures et sur `D`. Deux relectures adverses les ont trouvées. Les
    calculs ont été faits ensuite ; ils sont descriptifs et ne changent aucun verdict.
15. **H2 a été calculée sur deux machines, en plusieurs processus**, puis assemblée. Dix
    signatures sur treize viennent de la seconde. L'équivalence a été contrôlée avant, par
    l'identité des données et le rejeu de valeurs connues, sans écart.
16. **Des durées citées par l'amendement 1 ne sont dans aucun fichier.** La calibration ne
    persiste ses temps par liste que depuis un commit postérieur à son premier tirage ;
    l'estimateur de coût échoue en le disant plutôt que d'inventer une durée. Aucune durée
    n'est donc citée dans ce rapport.

## 11. Reproduction

Les chiffres de ce rapport sortent tous de `results/gtex/`, écrits par les scripts
ci-dessous, et sont contrôlés par `scripts/verifie_rapport04.py`. **Ce contrôle vérifie
qu'un nombre du rapport existe dans les résultats, jamais qu'il désigne la bonne
grandeur** ; son contrôle négatif mesure la part des coquilles d'un chiffre qu'il rejette.
Les relectures adverses du 20 décembre ont trouvé trois chiffres justes désignant la
mauvaise grandeur, dont un écrit à l'envers : ce vérificateur n'aurait attrapé aucun des
trois, et il n'est pas présenté comme une garantie.

```powershell
.venv\Scripts\python.exe -I scripts/calib_structure04.py      # distribution de W, sans score
.venv\Scripts\python.exe -I scripts/calib_artefact04.py       # distribution de Delta, graine 0
.venv\Scripts\python.exe -I scripts/calib_artefact04.py --graine 1   # second tirage
.venv\Scripts\python.exe -I scripts/w_par_grappe_calib04.py   # W au niveau de la grappe
.venv\Scripts\python.exe -I scripts/ic_delta_calib04.py       # intervalles de Delta
.venv\Scripts\python.exe -I scripts/test_h1_04.py             # H1, aux deux tirages
.venv\Scripts\python.exe -I scripts/download_signatures04.py  # signatures et provenance
.venv\Scripts\python.exe -I scripts/score_signatures04.py --phase H3
.venv\Scripts\python.exe -I scripts/score_signatures04.py --phase H2
.venv\Scripts\python.exe -I scripts/score_signatures04.py --phase H4
.venv\Scripts\python.exe -I scripts/complements04.py --phase composition   # amendement 2
.venv\Scripts\python.exe -I scripts/complements04.py --phase signatures
.venv\Scripts\python.exe -I scripts/complements04.py --phase h4alea
.venv\Scripts\python.exe -I scripts/complements04.py --phase h2exact
.venv\Scripts\python.exe -I scripts/complements04.py --phase synthese
.venv\Scripts\python.exe -I scripts/rederive04c.py         # recalcul séparé des compléments
.venv\Scripts\python.exe -I scripts/tables04.py            # tableaux de ce rapport
.venv\Scripts\python.exe -I scripts/assemble04.py          # insertion des tableaux
.venv\Scripts\python.exe -I scripts/verifie_rapport04.py   # contrôle des chiffres
```

**Relecture adverse** (obligation 8.5). Elle a eu lieu le 22 décembre sur la version
complète, par deux agents travaillant séparément, à qui ni les conclusions espérées ni les
hypothèses n'avaient été annoncées. Aucun tableau de résultats n'a été trouvé faux, mais les
deux ont relevé les mêmes défauts de lecture et les mêmes obligations manquées, corrigés ici
ou exécutées par l'amendement 2. Les compléments (tableaux 8 et 9) sont venus après cette
relecture : ils ont été recalculés par un code séparé, mais aucun relecteur ne les a lus. **Ces relecteurs sont des modèles d'IA, comme l'un des auteurs :
aucun relecteur humain extérieur n'a encore lu ce travail.**
