# Le défaut de pondération de `score_genes` explique la quasi-totalité de l'analyse 02

**Verdict : les trois hypothèses pré-enregistrées tombent du même côté.** Avec un
échantillonnage des contrôles par gène plutôt que par classe d'abondance, la
discordance entre nul apparié et nul uniforme passe de 17 tissus sur 49 à
**0 sur 49**, le décalage du nul disparaît dans **49 tissus sur 49**, et le
nombre de tissus où SenMayo reste associé à l'âge après FDR tombe de **25 à 2**.

L'analyse 02 décrivait pour l'essentiel un artefact logiciel. C'est la
conclusion que son pré-enregistrement m'engageait à écrire sans détour si
`D_B ≤ 5`, et `D_B = 0`.

> ### Deux précisions à lire avant de citer ce rapport
>
> **1. Ceci ne dit pas que SenMayo ne corrèle avec rien.** Avant correction
> pour tests multiples, **16 tissus sur 49** restent significatifs sous la
> variante corrigée, contre 26 sous la variante défectueuse. La chute de 25 à
> 2 vient surtout du FDR. Le défaut ne créait pas des associations à partir de
> rien : **il transformait des associations faibles en associations
> écrasantes.** Un résumé qui écrirait « SenMayo ne corrèle avec rien » serait
> faux.
>
> **2. Le défaut fausse la référence, pas le score.** Les trois variantes
> donnent pratiquement le même score observé (corrélation des ρ = 0,9824 et
> 0,9989). Ce qui est faux, c'est la distribution nulle à laquelle on le
> compare — et elle l'est de deux façons qui se composent. Le nul de scanpy
> est **plus étroit que le nul corrigé dans 49 tissus sur 49**, sans une seule
> exception, et son décalage absolu médian vaut **dix fois** celui du nul
> corrigé : **0,0530 contre 0,0053**. Une référence à la fois déplacée dix fois
> trop et resserrée ne peut que produire des significativités écrasantes.

**Protocole pré-enregistré** dans [`QUESTION-03.md`](QUESTION-03.md), versionné
seul (`f243258`, 21:20) avant la première ligne du scoring corrigé. Les seuils
de décision — `D_B ≤ 5`, `F_B < 0,15` — y sont fixés avant tout calcul, et
n'ont pas été touchés depuis.

**Chiffres** : tous issus de
[`results/gtex/resultats_variantes.json`](results/gtex/resultats_variantes.json).
Ils passent `scripts/check_report_figures.py`, **qui n'est pas une garantie** :
ce contrôle vérifie qu'un nombre existe quelque part dans les résultats, jamais
qu'il désigne la bonne grandeur. Son contrôle négatif mesuré détecte 100 % des
entiers inventés, mais 0 % des nombres à une décimale.

---

## 1. Ce qui était en cause

Noter une « signature » de gènes dans un échantillon ne consiste pas à faire la
moyenne de ses gènes : les gènes très exprimés domineraient. La méthode de
référence (Tirosh et collègues, 2016) soustrait la moyenne d'un ensemble de
gènes **contrôles choisis à la même abondance**. C'est ce que font
`scanpy.tl.score_genes` et `Seurat::AddModuleScore`, et c'est sur cette
soustraction que reposent les analyses 01 et 02.

Les deux implémentations ne tirent pas ces contrôles de la même façon, et le
ticket [scverse/scanpy#3845](https://github.com/scverse/scanpy/issues/3845)
(ouvert le 23/10/2025, jalon 1.14.0) soutient que celle de scanpy s'écarte de
la référence. La PR [#4373](https://github.com/scverse/scanpy/pull/4373)
(ouverte le 21/09/2026, **non fusionnée**) propose un `ctrl_per_gene` qui tire
les contrôles par gène.

Lu dans les sources, et non déduit :

- **scanpy 1.10.4**, `_score_genes.py` : la boucle l. 241 itère sur
  `np.unique(obs_cut.loc[gene_list])` — les **classes occupées**, pas les gènes —
  et tire `ctrl_size` gènes par classe (l. 249-250). L'union (l. 155) est
  ensuite moyennée à plat (l. 163-167). Une classe qui contient 11 gènes de la
  signature pèse donc autant qu'une classe qui en contient 1.
- **Seurat** (branche `develop`), `R/utilities.R` : la boucle l. 287-298 itère
  sur `1:length(features.use)` — les **gènes** — puis déduplique par `unique()`
  (l. 299) avant `colMeans` (l. 307).

Ce qui restait ouvert n'est ni le défaut ni son correctif, tous deux déjà
publics, mais **sa conséquence sur des données biologiques réelles** : le
reproducteur du ticket est une matrice aléatoire, et la PR ne montre qu'une
reproduction synthétique « sans signal biologique voulu ». Aucune des deux
pages ne cite de publication affectée. C'est ce que mesure ce rapport.

## 2. Les trois variantes

| | tirage des contrôles | `ctrl` | `nbin` | exclut la signature |
|---|---|---|---|---|
| **A** `scanpy_bin` | par classe occupée, poids plat | 50 | 25 | oui |
| **B** `pr4373_gene` | par gène, union pondérée | 50 | 25 | oui |
| **C** `seurat` | par gène, union **dédupliquée** | 100 | 24 | **non** |

Chaque variante tourne avec les valeurs par défaut documentées de son
implémentation d'origine. C'est voulu — on compare ce que les utilisateurs
obtiennent réellement — mais cela signifie que **C diffère de B par trois
choses à la fois**, pas seulement par la déduplication. Voir §6.

Vérification de l'implémentation, dans `scripts/test_ctrlvariants.py` : la
variante A, alimentée par un ensemble de contrôles rejoué à l'identique depuis
scanpy, redonne le score de `score_control_subtracted` à 3,553 · 10⁻¹⁵ près sur
12 graines ; la saturation attendue de la déduplication de C, `P(1−(1−t/P)^n)`,
est retrouvée à **0,0 gène** près ; numpy et CUDA coïncident exactement pour les
trois variantes.

## 3. Méthode

49 tissus GTEx v8, 17 329 échantillons, 948 sujets. Pour chaque tissu et chaque
variante : score de SenMayo par échantillon, corrélation de Spearman avec la
tranche d'âge, puis p empirique contre **20 000 listes de gènes tirées au
hasard**, sous deux nuls — apparié en abondance, et uniforme (même nombre de
gènes seulement). FDR de Benjamini-Hochberg sur les 49 tissus. Graine 0,
float64, GPU. 180 minutes de calcul.

## 4. Résultats

### Le score observé ne change presque pas. Le nul, si.

C'est le résultat structurant, et il n'était pas acquis d'avance.

| | ρ médian | accord des ρ avec B | écart médian des ρ |
|---|---|---|---|
| A | +0,1251 | ρ = +0,9824 | 0,0115 |
| B | +0,1371 | — | — |
| C | +0,1342 | ρ = +0,9989 | 0,0029 |

Les trois variantes donnent pratiquement le même score observé : 40 tissus sur
49 à corrélation positive dans les trois cas. **Le défaut ne fausse donc pas
le score de la signature**, contrairement à ce qu'on pourrait craindre en
lisant le ticket. Il fausse la **référence** à laquelle on le compare.

Et il la fausse deux fois :

| moyenne du nul apparié | médiane | plage sur 49 tissus | écart-type médian |
|---|---|---|---|
| A | −0,0288 | **−0,2082 à +0,1487** | 0,0849 |
| B | −0,0049 | −0,0163 à +0,0075 | 0,1215 |
| C | −0,0144 | −0,1012 à +0,0188 | — |

Le nul de A est **décalé** (53 % des tissus au-delà de 0,05) et, en même temps,
**trop étroit**. Un score observé comparé à une distribution à la fois déplacée
et resserrée paraît bien plus extrême qu'il ne l'est. Les deux effets vont dans
le même sens et se composent.

L'étroitesse n'est pas une tendance moyenne, c'est une **régularité sans
exception** : le nul de A est plus étroit que celui de B dans **49 tissus sur
49**, de rapport médian **0,7535**, et le plus défavorable des 49 vaut encore
**0,9725**. Aucun tissu n'échappe à l'un des deux défauts non plus : le
décalage absolu médian vaut **0,0530** sous A contre **0,0053** sous B — un
ordre de grandeur.

Cette universalité compte au-delà de l'élégance. Une médiane peut tenir à
l'échantillon de tissus retenus ; une régularité qui ne souffre aucune
exception sur 49 tissus indépendants écarte le hasard d'échantillonnage sans
qu'il soit besoin d'un test.

### H1 — la discordance entre les deux nuls

`D_B` = nombre de tissus où `p_apparié < 0,05` et `p_uniforme < 0,05` ne
s'accordent pas.

| | brute | après FDR |
|---|---|---|
| A | **17/49** | 23/49 |
| B | **0/49** | 1/49 |
| C | 4/49 | 7/49 |

`D_B = 0`, très en dessous du seuil pré-enregistré de 5.
**Verdict déclaré : la discordance s'effondre.** Le seul tissu discordant de B
après FDR est le tissu adipeux sous-cutané, et de justesse : q = 0,0514 contre
0,0237, de part et d'autre du seuil.

### H2 — le décalage du nul

`F_B` = proportion des tissus dont la moyenne du nul apparié dépasse 0,05 en
valeur absolue. `F_B = 0`, soit **0 tissu sur 49**, contre 26 sur 49 pour A.
Seuil pré-enregistré : `F_B < 0,15`.
**Verdict déclaré : le décalage était causé par le défaut de pondération.**

L'analyse 02 avait trouvé le nul uniforme correctement centré dans 49 tissus
sur 49, et le nul apparié décalé dans 53 %. On sait maintenant pourquoi : ce
n'est pas l'appariement en abondance qui décale, c'est la pondération par
classe. Avec un tirage par gène, le nul apparié se centre à son tour — plage
totale de −0,0163 à +0,0075, soit vingt fois plus resserrée.

### H3 — la conclusion biologique sur SenMayo

Descriptif, sans seuil, comme pré-enregistré.

| tissus significatifs après FDR, nul apparié | |
|---|---|
| A | **25/49** |
| B | **2/49** |
| C | 10/49 |

Sous la variante corrigée, il ne reste que **le sein (ρ = +0,302, q = 0,0453)
et le sang total (ρ = +0,376, q = 0,0453)**, tous deux au bord du seuil. Les
13 régions cérébrales que l'analyse 02 donnait toutes significatives
disparaissent, amygdale comprise (q = 0,0003 sous A).

Il faut être précis sur la mécanique, parce qu'elle n'est pas intuitive :
16 tissus sur 49 restent significatifs **avant** FDR sous B, contre 26 sous A.
La chute de 25 à 2 vient donc surtout de la correction pour tests multiples :
les p de A étaient si petits — **0,00005**, la résolution plancher de
20 000 tirages, pour quatre tissus — qu'ils traversaient le FDR sans dommage,
tandis que ceux de B, qui vont de **0,00145 à 0,03680** pour les 16 tissus
significatifs bruts, n'y survivent pas. Autrement dit, **le défaut ne créait pas des associations à partir de
rien : il transformait des associations faibles en associations écrasantes.**

## 5. Ce que cela fait à l'analyse 02

Son titre — « le choix du nul change la réponse sur 49 tissus GTEx » — est
faux tel quel. Le choix du nul ne change la réponse que lorsque le nul apparié
est construit par la méthode défectueuse. Avec un tirage par gène, les deux
nuls s'accordent sur 49 tissus sur 49.

Ce qui survit de l'analyse 02 :

- La méthode — un nul apparié en abondance, et non seulement en nombre de
  gènes — reste la bonne question à poser, et c'est elle qui a rendu le défaut
  visible. Un nul uniforme ne l'aurait jamais révélé, puisqu'il est
  correctement centré dans les deux cas.
- Son constat que markeR n'apparie que sur le nombre de gènes reste exact.
- Le fait que SenMayo soit faiblement associé à l'âge dans la plupart des
  tissus GTEx (ρ médian +0,1371, 40 tissus positifs sur 49) reste vrai, et
  cohérent entre les trois variantes.

Ce qui ne survit pas : l'ampleur, la significativité, et l'interprétation. Et
la motivation même de l'analyse 02 était doublement fragile, puisque le
décalage de nul de +0,124 observé dans le muscle à l'analyse 01 s'est par
ailleurs révélé en grande partie un artefact de filtrage — il tombe à +0,002
avec un seuil de détection correct (amendement A2 de
[`QUESTION-02.md`](QUESTION-02.md)).

## 6. Seurat se place entre les deux, et pourquoi c'est la question suivante

C est plus proche de B que de A, sans lui être identique : décalage du nul dans
4 tissus sur 49 contre 0, discordance 4/49 contre 0/49, et 10 tissus
significatifs contre 2. L'écart médian entre les moyennes de nul de C et de B
vaut 0,0163, et le nul de C est plus ample que celui de B dans **42 tissus sur
49**.

Cet écart n'est pas du bruit : l'erreur-type de la moyenne d'un nul à 20 000
tirages vaut environ 0,0009, soit dix-huit fois moins.

Mais **on ne peut pas encore en conclure quoi que ce soit sur la déduplication
de Seurat**, parce que C diffère de B par trois choses à la fois : la
déduplication, `ctrl = 100` au lieu de 50, `nbin = 24` au lieu de 25, et
l'absence d'exclusion des gènes de la signature. Attribuer l'écart à la
première serait une inférence sans support.

La question ouverte — posée publiquement le 28/09/2026 par un mainteneur de
scanpy sous la PR #4373, et restée sans réponse — est de savoir si la
déduplication de Seurat suffit à reproduire la pondération que la PR ajoute
explicitement. L'auteur de la PR reconnaît lui-même que Tirosh ne décrit
aucune pondération. **Ce n'est pas un scandale : c'est une ambiguïté de la
référence**, que deux implémentations ont tranchée différemment.

Y répondre demande une variante C′ — déduplication seule, à `ctrl = 50`,
`nbin = 25`, exclusion activée. C'est une question d'**équivalence**, qui ne se
démontre pas par un test de différence non significatif : l'amendement A1 de
[`QUESTION-03.md`](QUESTION-03.md) fixe donc sa marge avant tout calcul.
Résultat ci-dessous.

## 6 bis. C′ : la grille ne tranche pas

**Verdict : indéterminé.** C'est l'une des trois issues prévues, et elle est
rapportée telle quelle.

| | `M` (décalage) | `R` (largeur) |
|---|---|---|
| seuil d'équivalence | < 0,005 | 0,95 à 1,05 |
| seuil de non-équivalence | ≥ 0,020 | hors 0,90 à 1,10 |
| C (Seurat complet) | 0,0163 | 0,9783 |
| **C′ (déduplication seule)** | **0,0091** | **0,9915** |

`R` satisfait la bande d'équivalence ; `M` la manque sans atteindre le seuil de
non-équivalence. La grille refuse de classer C′, comme elle refusait déjà de
classer C.

Ce qu'on peut dire sans sortir de ce que la grille autorise :

- Le décalage résiduel **diminue** quand on isole la déduplication : 0,0163
  pour C contre **0,0091** pour C′. Une partie de l'écart de Seurat à la
  variante corrigée tient donc à ses autres réglages — `ctrl`, `nbin`, absence
  d'exclusion — et non à sa déduplication.
- La déduplication seule ne l'annule pas pour autant. Le nul de C′ reste plus
  décalé que celui de B dans **42 tissus sur 49**, et plus étroit dans **49 sur
  49** (rapport minimal 0,9339). L'écart le plus défavorable atteint 0,0508.
- Trois tissus sur 49 dépassent encore le seuil de 0,05 en décalage absolu,
  contre zéro pour B.

Ce qu'on **ne peut pas** dire : que la déduplication suffit, ni qu'elle ne
suffit pas. La marge a été écrite avant le calcul précisément pour que cette
réponse-là reste disponible, et il serait malhonnête de la contourner
maintenant en invoquant une tendance.

**Ce qu'il faudrait pour trancher** : la question n'est pas de refaire le même
calcul avec plus de tirages — le plancher de bruit vaut 0,0009, vingt fois
sous `M`, donc l'indétermination n'est pas un manque de précision. Elle est
réelle : C′ est à mi-chemin. Trancher demanderait de décider si un décalage de
0,0091 est acceptable, ce qui est un jugement sur l'usage et non une mesure.

## 7. Limites

1. **C n'est pas Seurat.** C'est scanpy paramétré comme Seurat sur trois points
   identifiés par lecture du code. Une quatrième différence que je n'ai pas vue
   expliquerait aussi bien l'écart résiduel. C est une variante construite, pas
   une réimplémentation.
2. **B n'est pas scanpy.** La PR #4373 n'est pas fusionnée. B reproduit sa
   logique de tirage par gène, pas son code.
3. **20 000 tirages** bornent la résolution des p empiriques à 5 · 10⁻⁵. Les
   q = 0,0003 de la variante A sont à cette limite.
4. **L'âge de GTEx est en six tranches de dix ans**, pas en années, et la
   tranche 70-79 ne compte que 32 sujets sur les 948 retenus. Toutes les
   corrélations en sont atténuées, dans les trois variantes également.
5. **Ce rapport ne dit pas que la sénescence ne s'accumule pas avec l'âge.** Il
   dit que la signature SenMayo, appliquée à du tissu entier et comparée à un
   nul correctement construit, n'en porte presque pas la trace dans GTEx. Du
   tissu entier dilue un phénomène qui concerne une petite fraction de
   cellules ; c'est une limite du support, pas une réfutation de la biologie.
6. **Un seul jeu de données.** GTEx v8, un seul assemblage, une seule
   quantification.

## 8. Reproduire

```
python scripts/test_ctrlvariants.py
python scripts/analyze_gtex_variants.py --device cuda --n-random 20000
python scripts/check_report_figures.py rapport-03-variantes.md \
    results/gtex/resultats_variantes.json --self-test
```

Le pipeline écrit un fichier par tissu dans `results/gtex/variantes_par_tissu/`
et reprend où il s'est arrêté. Vérifié : deux appels sur un même tissu séparés
par un appel sur un autre donnent 26 champs sur 26 identiques.

Figures : [`fig06_variantes.png`](results/gtex/fig06_variantes.png),
[`fig07_decalage_variantes.png`](results/gtex/fig07_decalage_variantes.png).
