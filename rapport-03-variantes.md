# Le défaut de pondération de `score_genes` explique la quasi-totalité de l'analyse 02

**Verdict : les trois hypothèses pré-enregistrées tombent du même côté.** Avec un
échantillonnage des contrôles par gène plutôt que par classe d'abondance, la
discordance entre nul apparié et nul uniforme passe de 17 tissus sur 49 à
**0 sur 49**, le décalage du nul passe sous la tolérance déclarée de 0,05 dans
**49 tissus sur 49** — il ne s'annule pas pour autant, voir le §4 —, et le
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

**Chiffres** : issus de quatre fichiers — `results/gtex/resultats_variantes.json`,
`results/gtex/resultats_cprime.json`, `results/gtex/accord_variantes.json` et
`results/tests_variantes_controle.json` — plus `results/gtex/ic_grille_cprime.json`
pour les intervalles ajoutés au §6 bis et `results/gtex/resultats_gtex.json` pour
les renvois à l'analyse 02. Une version antérieure n'en citait qu'un,
et la commande du §8 échouait donc sur seize nombres. Ils passent
`scripts/check_report_figures.py`, **qui n'est pas une garantie** : ce contrôle
vérifie qu'un nombre existe quelque part dans les résultats, jamais qu'il désigne
la bonne grandeur — et trois erreurs de grandeur, corrigées le 20 décembre au soir,
sont passées exactement par là. Une version antérieure annonçait que son contrôle
négatif « détecte 100 % des entiers inventés » : c'était faux, la mesure n'a
jamais donné 100 %, et les entiers sont précisément la classe des chiffres
porteurs de ce rapport (17/49, 0/49, 25 → 2, 49/49). Les taux par classe de
précision sont mesurés à chaque exécution et écrits dans
`results/controle_negatif_rapport-03-variantes.json` — ils ne sont pas recopiés
ici, parce qu'ils dépendent des nombres du rapport et changent donc avec lui.
Deux classes y sont **non contrôlées** de bout en bout : les nombres à une
décimale et ceux à deux décimales, où plus d'une valeur inventée sur deux
passerait.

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
obtiennent réellement — mais cela signifie que **C diffère de B par quatre
réglages à la fois**, pas seulement par la déduplication. Voir §6.

Vérification de l'implémentation, dans `scripts/test_ctrlvariants.py` : la
variante A, alimentée par un ensemble de contrôles rejoué à l'identique depuis
scanpy, redonne le score de `score_control_subtracted` à 4,441 · 10⁻¹⁵ près sur
12 graines ; la saturation attendue de la déduplication de C, `P(1−(1−t/P)^n)`,
est retrouvée à **0,0 gène** près ; numpy et CUDA coïncident exactement pour les
trois variantes.

## 3. Méthode

49 tissus GTEx v8, 17 329 échantillons, 948 sujets. Pour chaque tissu et chaque
variante : score de SenMayo par échantillon, corrélation de Spearman avec la
tranche d'âge, puis p empirique contre **20 000 listes de gènes tirées au
hasard**, sous deux nuls — apparié en abondance, et uniforme (même nombre de
gènes seulement). FDR de Benjamini-Hochberg sur les 49 tissus. Graine 0,
float64, GPU. Environ trois heures de calcul (durée relevée à l'exécution, non
persistée : c'est le seul nombre de ce rapport qui ne sorte pas d'un fichier, et
il ne porte aucun résultat).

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
| C | −0,0144 | −0,1012 à +0,0188 | 0,1157 |

Le nul de A est **décalé** (53 % des tissus au-delà de 0,05) et, en même temps,
**trop étroit**. Un score observé comparé à une distribution à la fois déplacée
et resserrée paraît bien plus extrême qu'il ne l'est. Les deux effets vont dans
le même sens et se composent.

L'étroitesse n'est pas une tendance moyenne, c'est une **régularité sans
exception** : le nul de A est plus étroit que celui de B dans **49 tissus sur
49**, de rapport médian **0,7535**, et le plus défavorable des 49 vaut encore
**0,9725**.

Aucun tissu n'échappe à l'un des deux défauts non plus — mais cette phrase-là est
garantie par la ligne précédente, puisque les 49 tissus ont déjà le nul plus
étroit. Le chiffre informatif est l'autre : le nul de A est plus **décalé** que
celui de B dans **45 tissus sur 49**, et non dans les 49. Le décalage absolu
médian vaut **0,0530** sous A contre **0,0053** sous B, soit un facteur médian de
**9,99** — un ordre de grandeur.

*(Correction du 2026-12-22 : cette universalité n'était étayée que par les deux
médianes, et le compte par tissu — `n_tissus_plus_decale_que_B` = 45, dans
`results/gtex/accord_variantes.json` — n'était affiché nulle part. Sans lui,
l'affirmation pouvait se lire comme trivialement vraie. Constat d'une relecture
adverse.)*

Cette universalité compte au-delà de l'élégance. Une médiane peut tenir à
l'échantillon de tissus retenus ; une régularité qui ne souffre aucune exception
sur les 49 tissus est difficile à mettre sur le compte du hasard
d'échantillonnage.

**Mais elle ne vaut pas 49 tirages indépendants, et une version antérieure de ce
rapport écrivait « 49 tissus indépendants ».** Les 49 tissus partagent les 948
mêmes sujets, 13 sont des régions cérébrales, 2 des sites de peau, 3 des artères
— l'analyse 02 portait cette limite en toutes lettres et celle-ci l'avait perdue.
Des régimes d'abondance corrélés sur les mêmes sujets peuvent produire 49 accords
de signe sans valoir 49 observations. Il faut donc lire « sur les 49 tissus, sans
exception » comme un constat descriptif, et non comme un argument de preuve.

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
12 régions cérébrales sur 13 que l'analyse 02 donnait significatives
disparaissent, amygdale comprise (q = 0,0003 sous A). La treizième, l'hémisphère
cérébelleux, ne l'était déjà pas (q = 0,3235 en analyse 02, 0,3042 sous A) : une
version antérieure écrivait « toutes », en reprenant un 13 sur 13 qui, dans le
rapport 02, portait sur le signe du nul et non sur la significativité.

Il faut être précis sur la mécanique, parce qu'elle n'est pas intuitive :
16 tissus sur 49 restent significatifs **avant** FDR sous B, contre 26 sous A.
La chute de 25 à 2 vient donc surtout de la correction pour tests multiples :
les p de A étaient si petits — **0,00005**, la résolution plancher de
20 000 tirages, pour **neuf** tissus, tous au même q = 0,00027 — qu'ils traversaient le FDR sans dommage,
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
vaut 0,0163, et le nul de C est **plus étroit** que celui de B dans **46 tissus
sur 49** (rapport des écarts-types : médiane 0,9783).

**Une version antérieure de ce rapport écrivait l'inverse**, « plus ample dans 42
tissus sur 49 », en lisant un champ dont le nom mentait : `accord_variantes.py`
appelait `n_tissus_nul_b_plus_ample` un compte établi sur les **moyennes**, donc
sur le décalage et non sur la largeur. Le champ est désormais scindé en deux,
nommés pour ce qu'ils mesurent, et le script imprimait déjà le bon chiffre. Le
fait réel est plus défavorable à Seurat que ce qui était écrit : **C partage le
resserrement du nul de A, en atténué**, au lieu de s'en écarter.

Le décalage, lui, est bien plus grand chez C : |écart| médian 0,0177 contre
0,0053 pour B, et c'est dans 42 tissus sur 49 que le nul de C est le plus décalé
des deux. Cet écart dépasse le plancher de bruit de Monte-Carlo, qui vaut environ
0,0009 — mais ce plancher est l'incertitude d'un nul sur un tissu, pas celle d'une
médiane sur 49 tissus : l'intervalle qui manquait est au §6 bis.

Mais **on ne peut pas encore en conclure quoi que ce soit sur la déduplication
de Seurat**, parce que C diffère de B par quatre réglages à la fois : la
déduplication, `ctrl = 100` au lieu de 50, `nbin = 24` au lieu de 25, et
l'absence d'exclusion des gènes de la signature. Attribuer l'écart à la
première serait une inférence sans support.

*(Correction du 2026-12-22 : ces deux phrases disaient « trois choses » alors que
l'énumération en compte quatre et que le tableau du §2 montre bien quatre
réglages qui diffèrent. Aucun verdict n'en dépendait, mais le compte
sous-estimait les confusions dont ce paragraphe s'interdit ensuite de conclure.
Constat d'une relecture adverse.)*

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

### Les intervalles qui manquaient

La grille compare des **estimations ponctuelles** à des seuils fixes : `M` et `R`
sont des médianes sur 49 tissus, et aucun intervalle ne les accompagnait. Une
version antérieure écartait la question en invoquant le plancher de bruit de
Monte-Carlo (0,0009), qui est l'incertitude de la moyenne d'**un** nul sur **un**
tissu — pas celle d'une médiane sur 49. Le calcul manquant a donc été fait,
**après coup et hors pré-enregistrement** : il ne rejuge aucune hypothèse et ne
change aucun verdict, il dit seulement ce que la grille ponctuelle ne pouvait pas
dire (`scripts/ic_grille_cprime.py`, 10 000 rééchantillonnages, graine 0).

| | `M` | IC 95 % de `M` | `R` | IC 95 % de `R` |
|---|---:|---:|---:|---:|
| C (Seurat complet) | 0,0163 | [0,0112 ; 0,0216] | 0,9783 | [0,9698 ; 0,9845] |
| **C′ (déduplication seule)** | **0,0091** | **[0,0063 ; 0,0131]** | **0,9915** | **[0,9890 ; 0,9941]** |

Trois lectures, et la première corrige le rapport lui-même :

1. **L'IC de `M` pour C′ est entièrement au-dessus de la borne d'équivalence
   (0,005) et entièrement sous celle de non-équivalence (0,020).** L'équivalence
   n'est donc pas seulement « non atteinte » : elle est **exclue par les
   données**. L'indétermination est réelle, et elle tient à l'emplacement de
   l'écart, pas à la précision — ce que le rapport affirmait sans l'avoir mesuré.
2. **L'IC de `R` tient tout entier dans la bande d'équivalence** [0,95 ; 1,05].
   Sur la largeur du nul, C′ est équivalente à B ; c'est le décalage, et lui
   seul, qui résiste.
3. Ces intervalles **sous-estiment l'incertitude**, puisqu'ils rééchantillonnent
   des tissus qui partagent leurs sujets. Un second calcul regroupe les régions
   cérébrales, les sites de peau et les artères en grappes uniques (29 unités au
   lieu de 49) : les intervalles bougent à peine — `M` de C′ passe à
   [0,0067 ; 0,0127]. Cela retire la part la plus visible de la dépendance, pas
   toute.

Ce qu'on peut dire, maintenant qu'il y a de quoi le dire :

- Le décalage résiduel **diminue** quand on isole la déduplication : 0,0163 pour
  C contre **0,0091** pour C′, et cette différence est **établie**, appariée
  tissu par tissu : +0,0071, IC 95 % [0,0043 ; 0,0091]. Une partie de l'écart de
  Seurat à la variante corrigée tient donc à ses autres réglages — `ctrl`,
  `nbin`, absence d'exclusion — et non à sa déduplication. Une version antérieure
  avançait cette conclusion **sans aucun test**, deux paragraphes après s'être
  interdit de conclure sur un écart plus grand : le reproche était fondé, et le
  test, fait depuis, lui donne raison sur le fond.
- **`nbin` ne change pas que les pools de contrôles.** C tire ses 24 classes
  quand A, B et C′ en tirent 25 : les 20 000 listes du nul apparié de C ne sont
  donc **pas les mêmes** que celles de B. La comparaison C contre B est appariée
  par tissu, pas par liste — celle de C′ contre B l'est aux deux niveaux.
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
calcul avec plus de tirages. Les intervalles ci-dessus le montrent au lieu de
l'affirmer : `M` est établi au-dessus de la borne d'équivalence et sous celle de
non-équivalence. C′ est à mi-chemin, et c'est une mesure, pas une limite de
résolution. Trancher demanderait de décider si un décalage de
0,0091 est acceptable, ce qui est un jugement sur l'usage et non une mesure.

## 7. Limites

1. **C n'est pas Seurat.** C'est scanpy paramétré comme Seurat sur trois points
   identifiés par lecture du code. Une quatrième différence que je n'ai pas vue
   expliquerait aussi bien l'écart résiduel. C est une variante construite, pas
   une réimplémentation.
2. **B n'est pas scanpy.** La PR #4373 n'est pas fusionnée. B reproduit sa
   logique de tirage par gène, pas son code.
3. **20 000 tirages** bornent la résolution des p empiriques à 5 · 10⁻⁵. Neuf
   tissus y sont sous la variante A, tous au même q = 0,00027.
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
7. **Les 49 tissus ne sont pas indépendants**, et le FDR les traite comme s'ils
   l'étaient : 13 régions cérébrales, 2 sites de peau, 3 artères, et les mêmes
   948 sujets contribuent à de nombreux tissus. Tous les comptes « après FDR » de
   ce rapport — 25, 2, 10, les discordances — sont donc **optimistes**. Cette
   limite figurait dans l'analyse 02 et avait disparu ici.
8. **GTEx est post-mortem et transversal.** Les conditions du décès et l'intervalle
   avant prélèvement influencent les gènes inflammatoires, soit exactement la
   nature de SenMayo, et aucune correction de composition cellulaire n'est
   appliquée. Deux limites de l'analyse 02 qui valent tout autant ici.
9. **Aucune correction de multiplicité au-delà du FDR par variante.** Les
   comparaisons entre variantes du §4 et du §6, les intervalles post hoc du
   §6 bis et les 49 tissus de chaque famille ne sont pas corrigés ensemble. Le
   FDR est appliqué par variante et par nul séparément, donc deux familles
   corrigées indépendamment sont parfois comparées l'une à l'autre.
10. **Le score observé et le nul ne subissent pas le même traitement**, contrairement
    à ce qu'affirmait un commentaire de `analyze_gtex_variants.py`. L'observé est
    une moyenne sur 25 tirages de contrôles ; chaque réplique du nul n'en subit
    qu'un. Le nul est donc un peu plus dispersé que la distribution
    d'échantillonnage de la statistique observée, ce qui rend les `p_matched`
    **conservateurs** — biais dans le sens de la conclusion du rapport, non
    quantifié, et qui contamine aussi les rapports de largeur `R`.
11. **La vérification contre une implémentation naïve** exigée par le
    pré-enregistrement ne couvrait au départ que la variante A, alors que B est la
    variante primaire. Elle couvre désormais B et C, sur une affectation de
    contrôles fixée (épreuve 2 bis de `test_ctrlvariants.py`) : l'appariement des
    tirages aléatoires, lui, n'est toujours pas vérifié contre un second calcul.

## 8. Reproduire

```
python scripts/test_ctrlvariants.py
python scripts/analyze_gtex_variants.py --device cuda --n-random 20000
python scripts/analyze_gtex_cprime.py --device cuda --n-random 20000
python scripts/accord_variantes.py
python scripts/ic_grille_cprime.py
python scripts/check_report_figures.py rapport-03-variantes.md \
    results/gtex/resultats_variantes.json results/gtex/resultats_cprime.json \
    results/gtex/accord_variantes.json results/gtex/ic_grille_cprime.json \
    results/gtex/resultats_gtex.json results/tests_variantes_controle.json \
    --self-test
```

**Deux mises au point sur la reprise**, parce qu'une version antérieure de cette
section décrivait un mécanisme qui n'a pas servi. Le répertoire
`results/gtex/variantes_par_tissu/` **n'a jamais été créé** : le calcul de trois
heures avait démarré avant que la reprise ne soit ajoutée, et il a donc tourné
sans elle. Les chiffres des §4 à §6 ne sortent pas de ce chemin. Seule l'analyse
C′ en a bénéficié (`results/gtex/cprime_par_tissu/`, 49 fichiers). Et la preuve
citée ici — « 26 champs sur 26 identiques » — est celle que le dépôt a lui-même
récusée depuis : elle établissait le déterminisme, pas l'identité attendue. Un
invariant vrai, vérifié, et hors sujet.

Figures : [`fig06_variantes.png`](results/gtex/fig06_variantes.png),
[`fig07_decalage_variantes.png`](results/gtex/fig07_decalage_variantes.png).
