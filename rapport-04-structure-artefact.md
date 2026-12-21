# Analyse 04 — L'ampleur de l'artefact de pondération est-elle prévisible à partir de la seule structure d'une liste de gènes ?

> **Fichier source.** Ce fichier contient la prose ; les tableaux y sont insérés par
> `scripts/assemble04.py`, qui produit `rapport-04-structure-artefact.md`. C'est ce
> dernier qui se lit et se cite. Ne pas recopier un tableau ici à la main.

**Rapport partiel.** Deux hypothèses sur quatre sont rendues : H1, la corrélation entre
structure et artefact, et H3, la position des signatures publiées dans l'espace des
structures. **H2 et H4 sont en cours de calcul** et leurs sections sont marquées comme
telles : elles portent un tableau d'attente qui nomme le fichier manquant, et aucune
valeur partielle n'y est rendue. Les conclusions de ce rapport ne sont donc pas
complètes, et les sections 9 et 10 disent lesquelles manquent.

**Réponse courte, sur ce qui est rendu.** L'ampleur de l'artefact est liée à la
structure de la liste, mais **seulement à taille contrôlée** : sans ce contrôle, `W`
prédit mal, et c'est la taille de la liste qui porte l'essentiel de la relation. Les
signatures publiées se trouvent presque toutes dans la queue haute de `W` — mais ce
constat compare des listes curées à un tirage uniforme, ce qui est beaucoup plus faible
que ce que le pré-enregistrement laissait entendre. Enfin, la relation H1 est mesurée
sur une plage de `W` **construite, pas rencontrée**, et sur des listes **choisies par
décile**, pas tirées au hasard.

Pré-enregistrement : [`QUESTION-04.md`](QUESTION-04.md), avec **un amendement et une
correction**. L'amendement fixe les seuils ; la correction, écrite après deux relectures
adverses, dit ce que l'amendement affirmait à tort. Les trois reproches qu'elle accepte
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
candidats est un échantillon de convenance** : MSigDB n'expose pas d'énumération
mécanique sans compte, et les interdits du pré-enregistrement excluent d'en créer un. La
liste est commitée avant le premier téléchargement, ce qui empêche de la choisir après
coup, mais elle n'est pas un recensement. Ensuite, **la règle d'inclusion et la grille de
calibration ne se parlaient pas** : la première accepte les signatures de 20 à 600 gènes,
la seconde ne couvre que 30 à 500. Les signatures tombées dans cet écart sont déclarées
non jugeables sur H3, comptées et dites, jamais extrapolées.

## 3. La structure `W`, mesurée avant tout scoring

L'étape 1 de la calibration est purement structurelle : caractériser la distribution de
`W` sur des listes tirées uniformément, pour une grille de tailles. Aucun score, aucun
âge, aucun seuil n'intervient ici.

### Tableau 2 — la structure W des listes tirées uniformément, par taille

| k | W médian par tissu | W médian par grappe | 5ᵉ centile (grappe) | 95ᵉ centile (grappe) | min–max par tissu | Classes occupées (médiane) |
|---:|---:|---:|---:|---:|---|---:|
| 30 | 0,2132 | 0,2134 | 0,2000 | 0,2333 | 0,1784 – 0,2667 | 17,0 |
| 60 | 0,2266 | 0,2266 | 0,2076 | 0,2500 | 0,1944 – 0,2833 | 21,0 |
| 124 | 0,2144 | 0,2151 | 0,1909 | 0,2419 | 0,1653 – 0,2703 | 23,0 |
| 250 | 0,1963 | 0,1992 | 0,1737 | 0,2268 | 0,1497 – 0,2657 | 24,0 |
| 500 | 0,1815 | 0,1868 | 0,1643 | 0,2100 | 0,1347 – 0,2383 | 24,0 |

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

| Tirage | Listes retenues | Écartées | k | W | Δ par grappe | IC 95 % excluant zéro (tissu / grappe) |
|---|---:|---:|---|---|---|---|
| graine 0 | 50 | 0 | 30 – 500 | 0,1607 – 0,5403 | 0,0037 – 0,1031 | 50 / 50 sur 50 |
| graine 1 | 49 | 1 | 30 – 500 | 0,1500 – 0,5738 | 0,0078 – 0,1068 | 49 / 49 sur 49 |

1 000 réplicats nuls par liste et par tissu, 49 tissus. Les intervalles sont rééchantillonnés 10 000 fois, graine 0, aux deux niveaux exigés par la section 7 du pré-enregistrement ; **c'est la grappe qui se cite**.

| Tirage | Liste à la borne basse la plus faible | k | Médiane par grappe | IC 95 % par grappe |
|---|---|---:|---:|---:|
| graine 0 | `k30_s0` | 30 | 0,0037 | [0,0003 ; 0,0129] |
| graine 1 | `k30_s0` | 30 | 0,0080 | [0,0029 ; 0,0189] |
| **repère non aveugle** | `senmayo_non_aveugle` | 111 | 0,0327 | [0,0186 ; 0,0660] |

**L'affirmation « Δ est strictement positif pour toutes les listes » survit, et il faut dire à quel prix.** Les intervalles à 95 % excluent zéro pour toutes les listes testées des deux tirages, aux deux niveaux. Mais la borne basse de la liste la plus faible vaut 0,0003 par grappe pour la graine 0 : à un cheveu de zéro. L'énoncé correct est que `Δ` est positif pour toutes les listes testées, et que pour les listes de 30 gènes cette positivité tient de justesse.

La version précédente de cette affirmation la fondait sur un multiple d'« erreurs types de Monte-Carlo », pris sur le `Δ` **par tissu** sous une rubrique annonçant la grappe, et divisé par un dénominateur qui mesurait l'erreur type de la pondération A seule. Le fichier d'intervalles publie désormais les trois grandeurs sous trois noms distincts : « le champ erreur_type_mc_mediane, dont le nom annoncait l'incertitude du Delta median et dont le calcul rendait la mediane des erreurs types par tissu de la ponderation A seule ».

Limite du fichier, écrite dans le fichier lui-même : « les Delta par tissu ne vivent que dans les points de reprise, gitignores : les chiffres ci-dessous sont commites, leurs entrees non, mais elles sont regenerables »

| Tirage | Liste | k | W | Tissus sans nul apparié | Écartée ? |
|---|---|---:|---:|---:|---|
| graine 0 | `k500_s2` | 500 | 0,1787 | 2 | non |
| graine 1 | `k250_s2` | 250 | 0,1927 | 1 | non |
| graine 1 | `k500_s9` | 500 | 0,5580 | 6 | **oui** |

**Le nul apparié n'existe pas toujours**, et la règle d'écartement est celle qui était déclarée avant le calcul : « liste sans nul apparie dans plus de 4 tissus sur 49 ; ecartee et comptee, jamais completee ». C'est une limite du dispositif de nul apparié lui-même, pas un incident de calcul : une classe d'abondance qui ne contient que le gène de la liste n'offre aucun contrôle appariable, et la garde interrompt le tissu au lieu de rétrécir le nul en silence.

**L'amendement 1 attribuait ce défaut à « une liste (k = 250) », ce qui est faux pour le tirage qu'il décrivait.** Les listes concernées sont celles de ce tableau, et leur `W` dit que la perte du nul apparié ne va pas seulement aux listes les plus concentrées.

**Ce que cette section établit.** La pondération de scanpy décale le nul apparié
davantage que la pondération corrigée pour *toutes* les structures testées, pas seulement
pour SenMayo. L'artefact n'est donc pas une particularité d'une liste.

**Ce qu'elle n'établit pas, et qui a dû être corrigé.** La version précédente de cette
affirmation reposait sur un multiple d'erreurs types pris au mauvais niveau d'agrégation
et divisé par un dénominateur qui ne mesurait pas ce que son nom annonçait. L'obligation
de la section 7 du pré-enregistrement — un intervalle rééchantillonné à deux niveaux pour
toute statistique agrégée sur les tissus — n'était pas tenue pour `Δ`, et l'erreur type en
tenait lieu. L'affirmation survit à sa mise à l'épreuve correcte, mais de justesse pour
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

Seuils de l'amendement 1, fixés le 2026-12-20, avant que ce calcul existe : atteinte si rho >= 0.4 et p < 0.01, rejetée si rho < 0.2 ou p >= 0.05, indéterminée entre les deux.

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

**Trois réserves portent sur ce que H1 mesure, et aucune ne vient d'un résultat
décevant.**

1. **La relation dépend entièrement du contrôle de la taille.** Tailles confondues, la
   corrélation brute est faible : `W` seul ne prédit pas grand-chose. C'est la taille de
   la liste qui porte l'essentiel du lien avec `Δ`. Un auteur qui voudrait un diagnostic
   *a priori* a donc besoin des deux quantités, pas de `W` seule.
2. **La plage de `W` est construite, pas rencontrée.** La moitié du vivier a une structure
   choisie. L'extrapolation hors de la plage couverte n'est pas couverte par ce résultat.
3. **Les listes ne sont pas « tirées au hasard » au sens où H1 est énoncée.** Les dix
   listes par taille ne sont pas tirées mais **choisies une par décile de `W`** parmi
   quatre cents. C'est déclaré dans le script commité avant le run, et c'est le choix qui
   pèse le plus sur la corrélation : il étale délibérément la variable explicative. H1
   est énoncée à la section 3 du pré-enregistrement comme portant « sur des listes tirées
   au hasard » ; aucune des cinquante ne l'est, et il faut l'énoncer autrement — la
   relation est mesurée sur un plan d'expérience à `W` étalé, ce qui est une façon
   raisonnable de tester une relation, mais pas ce qui était écrit.

## 6. H2 — les signatures publiées sont-elles ordinaires, à structure égale ?

**Section en attente.** H2 demande si une signature publiée, à `W` et `k` donnés, subit le
même artefact qu'une liste aléatoire de mêmes `W` et `k`. Le calcul est en cours.

### Tableau 5 — H2, en attente du calcul

| | |
|---|---|
| Fichier attendu | `results/gtex/signatures04_H2.json` |
| État | **absent : la phase est en cours de calcul** |
| Unités déjà sur disque | 3 |

**Aucune valeur partielle n'est rendue ici.** Le verdict de H2 est rendu signature par signature, mais la phase n'est pas terminée et les unités déjà calculées sont celles que l'ordre de passage a servies en premier. En publier les Δ reviendrait à choisir un sous-ensemble après l'avoir vu. Le tableau se remplira sans que cette section change, dès que l'agrégat existera.

Ce que le tableau contiendra, puisque les seuils sont pré-enregistrés : pour chaque signature, son Δ, la médiane et l'écart-type des Δ de ses listes appariées, la bande 5–95 %, le nombre de listes appariées réellement obtenues et de candidates tirées, et le verdict — atteinte si le Δ est dans la bande **et** à moins de 1,5 écart-type de la médiane, rejetée si les deux échouent, indéterminée sinon.

Deux points sont déjà établis sur le dispositif de H2, et ils comptent pour lire le
tableau quand il arrivera.

**Les listes appariées sont tirées avec une structure choisie, et il a fallu les changer
pour que H2 soit éprouvable.** Elles étaient d'abord tirées uniformément ; or pour
plusieurs des signatures retenues, le bord bas de la bande de `W` exigée est au-dessus du
maximum qu'un tirage uniforme atteint. Pour celles-là, aucune liste appariée n'existait et
H2 serait sortie « indéterminée » — d'autant plus sûrement que H3 réussit sur la
signature. Les deux hypothèses s'asphyxiaient mutuellement. Les candidates sont désormais
tirées autour d'une classe d'abondance centrale, comme le vivier forcé de la calibration.
**Aucun seuil n'a été déplacé** : l'amendement fixe la bande et le nombre minimal de
listes, pas la façon de les tirer.

**La marge d'équivalence est large, et l'atteindre sera une preuve faible.** Elle est
auto-échelonnée sur la dispersion des listes appariées, faute d'autre référence
disponible. Un verdict « atteinte » voudra dire que la signature n'est pas distinguable
de listes aléatoires de même structure, avec la puissance d'une trentaine de listes.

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
l'avait établi pour SenMayo seule.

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

**Le verdict est « rejetée », et il faut dire tout de suite ce qu'il vaut : il était acquis
d'avance.** La règle exige zéro discordance sur l'ensemble des comparaisons signature ×
tissu, à un seuil de 0,05 que des p-values franchissent pour un rien. La correction 2 du
pré-enregistrement (C2.1) l'a établi avant la rédaction de ce rapport : la branche
« atteinte » était morte en pratique, la règle ne pouvait guère rendre que ce verdict. Le
contrôle de puissance est passé, donc le dispositif sait détecter une discordance ; mais
« rejetée » veut seulement dire « pas exactement zéro ».

**L'information est dans l'ampleur, et elle est favorable à la correction.** Deux constats,
tous deux descriptifs et le second examiné après coup :

- le nombre de discordances est divisé par cinq environ ;
- **celles qui restent ne sont pas de même nature.** Sous la pondération de scanpy, les
  deux p d'une comparaison discordante sont franchement différents, et la discordance va
  toujours dans le même sens : le nul apparié déclare significatif ce que le nul uniforme
  ne retient pas. C'est la signature d'un décalage systématique. Sous la pondération
  corrigée, les deux p sont voisins et tombent de part et d'autre de 0,05, et la plupart
  des discordances vont en sens inverse. Ce sont des franchissements de seuil, pas des
  conclusions opposées.

Deux nuls construits différemment n'ont aucune raison de donner exactement la même
p-value, et un écart résiduel de cette taille **n'est pas la preuve que la correction soit
insuffisante**. Ce rapport ne dit pas non plus qu'il est nul : le sens majoritaire des
discordances résiduelles suggère un petit écart systématique, dont la cause n'a pas été
cherchée. L'énoncé de l'analyse 03, « zéro discordance », était vrai de SenMayo et ne se
généralise pas à la lettre ; son sens pratique, lui, tient.

## 9. Ce que ce rapport établit

1. **L'artefact existe pour toutes les structures testées**, pas seulement pour la liste
   sur laquelle il avait été mesuré : les intervalles rééchantillonnés excluent zéro pour
   toutes les listes des deux tirages, aux deux niveaux d'agrégation. Pour les plus
   petites listes, cette positivité tient de justesse.
2. **L'ampleur de l'artefact est liée à la structure, à taille contrôlée.** La
   corrélation partielle est du même ordre aux deux tirages. Sans contrôle de la taille,
   la relation s'effondre.
3. **Les signatures publiées retenues sont presque toutes au-dessus du 95ᵉ centile de `W`
   des listes uniformes de même taille.** Dit autrement, et c'est la seule formulation que
   ce dispositif autorise : ce ne sont pas des tirages uniformes.
4. **Rien n'est établi sur H2 ni sur H4** à la date de ce rapport.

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
3. **H3 compare des listes curées à un tirage uniforme.** N'importe quel jeu MSigDB serait
   probablement au-dessus du 95ᵉ centile, pour la même raison : un jeu curé rassemble des
   gènes co-exprimés, donc d'abondances voisines. Le comparateur qui ferait de H3 un test
   — des jeux de taille appariée **sans rapport avec la sénescence**, tirés des mêmes
   collections — n'existe pas dans ce dépôt et n'a pas été collecté. L'ajouter maintenant
   serait ajouter une hypothèse après avoir vu le résultat de H3 : il est donc **proposé
   comme travail distinct**.

**Les autres limites, dans l'ordre du pré-enregistrement.**

4. **H1 n'a pas la valeur probante des autres hypothèses** : son seuil n'a pas précédé sa
   mesure, la réplication ne teste que la reproductibilité du tirage, et les listes sur
   lesquelles elle est mesurée sont choisies par décile de `W`, pas tirées au hasard.
5. **La plage de `W` est construite.** L'extrapolation hors de la plage couverte par le
   vivier n'est pas couverte par ces résultats.
6. **Le nul apparié n'existe pas toujours.** Pour certaines listes, une classe d'abondance
   ne contient que le gène de la liste, et la garde interrompt le tissu. C'est une limite
   du dispositif de nul apparié lui-même, pas un incident de calcul.
7. **Les tissus ne sont pas indépendants** — régions cérébrales, sites de peau, artères,
   et les mêmes sujets partout. Le FDR les traite pourtant comme indépendants, donc les q
   sont optimistes. Cette réserve vaut pour **toutes** les p-values de ce rapport, pas
   seulement pour celles qui arrangent.
8. **Les comparaisons entre signatures et les intervalles post hoc ne sont pas couverts
   par le FDR par famille**, et ne reçoivent aucune correction de multiplicité.
9. **L'échantillon de signatures est un échantillon de convenance**, et deux signatures
   candidates n'ont pas pu être téléchargées. Un biais de sélection des noms candidats
   n'est pas exclu, même si la liste a été commitée avant le premier téléchargement.
10. **Rien au-delà de GTEx** : un seul jeu de données, une seule quantification, un âge en
    tranches de dix ans.
11. **Rien sur la sénescence comme phénomène biologique, ni sur la qualité des signatures
    étudiées, ni sur les analyses publiées nommément.** Vérifier ce que telle publication
    a réellement calculé demanderait de lire son code, ce qui n'est pas le périmètre.
12. **Des durées citées par l'amendement 1 ne sont dans aucun fichier.** La calibration ne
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
.venv\Scripts\python.exe -I scripts/calib_artefact04.py       # distribution de Delta
.venv\Scripts\python.exe -I scripts/w_par_grappe_calib04.py   # W au niveau de la grappe
.venv\Scripts\python.exe -I scripts/ic_delta_calib04.py       # intervalles de Delta
.venv\Scripts\python.exe -I scripts/test_h1_04.py             # H1, aux deux tirages
.venv\Scripts\python.exe -I scripts/download_signatures04.py  # signatures et provenance
.venv\Scripts\python.exe -I scripts/score_signatures04.py --phase H3
.venv\Scripts\python.exe -I scripts/score_signatures04.py --phase H2   # en cours
.venv\Scripts\python.exe -I scripts/score_signatures04.py --phase H4
.venv\Scripts\python.exe -I scripts/tables04.py            # tableaux de ce rapport
.venv\Scripts\python.exe -I scripts/assemble04.py          # insertion des tableaux
.venv\Scripts\python.exe -I scripts/verifie_rapport04.py   # contrôle des chiffres
```

**Relecture adverse obligatoire avant de déclarer ce rapport fini** (obligation 8.5), par
un agent à qui l'on ne dit ni les conclusions espérées ni les hypothèses, avec
l'historique git comme outil d'attaque. Elle n'a pas encore eu lieu sur cette version.
