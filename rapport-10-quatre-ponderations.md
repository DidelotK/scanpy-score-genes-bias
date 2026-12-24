# Quatre façons d'apparier un fond sur l'abondance, mesurées sur les mêmes données

> Question et règles pré-enregistrées dans [`QUESTION-10.md`](QUESTION-10.md),
> écrites avant le premier calcul sur données réelles. Les seuils y sont fixés
> et n'ont pas bougé : `scripts/dessins10.py` enregistre l'empreinte du
> pré-enregistrement (`489ad347e0b01842`) au moment de la mesure, et
> `scripts/verifie_rapport10.py` **s'arrête** si le fichier a changé depuis.
> Cette empreinte ne vaut pas un commit, et la section 7 du pré-enregistrement
> dit pourquoi il n'y en a pas.
>
> Ce rapport est **assemblé par script** : tout nombre qu'il affiche vient
> d'une clé nommée d'un fichier de `results/` — ou, quand il n'en vient pas,
> d'une constante déclarée avec son motif. Le vérificateur reparcourt chaque
> clé, refait la mise en forme par une **seconde implémentation écrite
> séparément**, et rejoue un contrôle négatif. Ce qui reste hors de ce contrôle
> est dit à la section 10, et il faut le lire avant les chiffres.
>
> **Le quatrième dessin, `pegasus`, est une réimplémentation de sa logique, pas
> son code** — comme la PR #4373 l'est déjà dans ce dépôt. Cette phrase est
> répétée partout où un résultat de `pegasus` est présenté, et ce n'est pas une
> formule de prudence : `pegasus` n'a pas été exécuté.
>
> **Ce rapport ne classe pas des logiciels par qualité**, ne dit pas laquelle
> des quatre pondérations a raison, et ne porte aucun jugement sur les outils
> audités ni sur leurs auteurs. La section 9 reprend cette liste, écrite avant
> de mesurer.

## 1. La réponse, en premier

**Sur une même matrice et une même liste, la pondération par classe de `scanpy`
et le tirage par gène de la PR #4373 donnent des classements de cellules
presque identiques — plus proches l'un de l'autre, dans la majorité des cas,
que `scanpy` ne l'est de lui-même quand on change sa graine.** L'accord médian
entre les deux vaut 0,9608 sur
960 couples (liste, unité cellulaire), et sur
**69,1 %** des couples il dépasse l'accord de
`scanpy` avec lui-même entre ses deux graines.

**Le classement par lecture de code ne prédit donc pas le regroupement
mesuré.** L'hypothèse secondaire H3, qui demandait que les trois pondérations
par gène s'accordent mieux entre elles qu'avec la pondération par classe, est
**rejetée** : médiane −0,0299, IC à 95 %
[−0,0339 ; −0,0256]. Ce n'est pas `scanpy` qui se détache des
trois autres, c'est **`pegasus`**.

**Et pourtant la prédiction propre à `pegasus` tient.** L'hypothèse primaire
H1 — `pegasus`, qui ne tire aucun témoin, se range du côté du tirage par gène —
est **atteinte** : médiane 0,0184, IC
[0,0153 ; 0,0243], et l'écart va dans ce sens sur
98,9 % des couples. **Réimplémentation de la logique de
`pegasus`, pas son code.**

**Le contrôle de confusion, publié sans verdict, explique les deux à la fois,
et c'est le résultat le plus utile du dossier.** La même logique de pondération
par gène, appliquée avec le découpage de `scanpy` et sans standardisation,
s'accorde avec le tirage par gène de la PR à
0,9909 — et avec `pegasus`
lui-même à seulement
0,8960. **Ce qui éloigne
`pegasus` des trois autres n'est donc pas sa pondération : ce sont ses autres
réglages**, le découpage par quantiles, le nombre de classes et la division par
un écart type de classe. La section 6 détaille.

**Ce qui nous dessert est à la section 8, et il y a de quoi.** L'écart que ce
dépôt mesure depuis l'analyse 01 ne dépasse pas, ici, le plancher de
matérialité que nous avions nous-mêmes fixé avant de mesurer : H2 est
**indéterminée**.

## 2. Ce qui était en cause, et ce qui ne l'est pas

Le dépôt frère `audit-scoring` a classé onze outils de scoring **par lecture de
code**, citations à l'appui. Sa grille range `scanpy.tl.score_genes` en classe
**A** — la contribution d'une classe d'abondance au score ne dépend pas du
nombre de gènes de la liste qu'elle porte — et `Seurat::AddModuleScore`, la
[PR scverse/scanpy#4373](https://github.com/scverse/scanpy/pull/4373) et
`pegasus.calc_signature_score` en classe **B** — cette contribution croît avec
ce nombre. Le défaut d'origine est
[scverse/scanpy#3845](https://github.com/scverse/scanpy/issues/3845).

Une lecture de code dit ce qu'un programme fait. Elle ne dit pas de combien deux
programmes diffèrent quand on les lance. **C'est tout l'objet de ce dossier**, et
il porte sur les quatre entrées pour lesquelles la question se pose : celles qui
constituent un fond **apparié sur l'abondance**.

### Les trois outils sans témoins sont hors périmètre, et voici pourquoi

`UCell`, `AUCell` et `singscore` — la classe **D** de l'audit — ne constituent
aucun ensemble de gènes témoins : leurs scores reposent sur des rangs internes
normalisés par des bornes calculées analytiquement. **La question de ce dossier
ne peut pas se poser pour eux** : il n'y a pas de fond apparié sur l'abondance
dont on comparerait la pondération. Ils ne font pas la chose en cause, voilà
tout. **Ce n'est pas un mérite qu'on leur attribue**, et rien ici ne dit qu'ils
seraient à l'abri de quoi que ce soit — ils sont hors périmètre d'une question,
pas d'un jugement. `gseapy`, `GSVA` et `decoupler` — classe **C** — sont hors
périmètre pour la même raison : leur fond est uniforme, non apparié.

### Où nous n'étions pas aveugles

La section 2 du pré-enregistrement le dit avant les seuils, et il faut le
relire ici. Nous avions lu le classement d'`audit-scoring`, et nous avions lu
`rapport-03-variantes.md`, qui compare déjà trois des quatre pondérations sur
GTEx. Nous connaissions donc, écrits dans `results/gtex/accord_variantes.json`
commité bien avant ce dossier, la corrélation des `ρ` par tissu entre la
pondération par classe et le tirage par gène —
0,9824 —, entre la
pondération par classe et `Seurat` —
0,9827 — et entre le tirage
par gène et `Seurat` —
0,9989.

**Ce dernier nombre nous retirait l'essentiel de l'aveuglement sur le
regroupement**, et c'est pour cela que l'hypothèse qui le mesure a été écrite
comme **secondaire**. Elle est tombée quand même, et par un dessin sur lequel
aucun fichier du dépôt ne nous renseignait.

## 3. Le dispositif

**L'unité** est un couple (jeu de gènes, unité cellulaire) : une liste, une
matrice, la situation d'un utilisateur. 24 unités cellulaires
déjà construites et commitées par l'analyse 06, 40 jeux de gènes
repris de la même analyse — même tirage au sort, même ordre, même règle
d'inclusion — soit 960 couples. **Aucune sélection nouvelle.**
21 listes ont été écartées par la règle de taille et sont
nommées dans `results/dessins10.json`.

**Le mesurande** est le `ρ` de Spearman entre les deux vecteurs de scores par
cellule. De rang, parce que les quatre dessins ne rendent pas la même grandeur :
`pegasus` rend un z standardisé par classe, les trois autres une différence de
moyennes. Un `ρ` indéfini n'est jamais remplacé par zéro : le couple serait
écarté, compté et nommé, et l'analyse s'arrêterait au-delà de 5 %
de couples écartés. **Le nombre de couples qui ont dû l'être est
0**, et 960 ont été retenus.

**Les intervalles** viennent d'un rééchantillonnage des 40 **jeux de
gènes**, 10 000 tirages, graine 10, jamais des couples : une
même liste revient dans les 24 unités, et rééchantillonner les
couples donnerait des intervalles faussement étroits. Le banc d'essai le
vérifie, et le sabotage de la section 11 montre ce qu'il refuse.

**Les quatre dessins**, avec les réglages par défaut de leur outil :

| Clé | Témoins | Classes | Autres réglages |
|---|---|---:|---|
| `bin` — `scanpy` | `ctrl_size` gènes par **classe occupée**, union, moyenne plate | 25 par rangs | `ctrl_size = `50, liste exclue |
| `gene` — PR #4373 | un jeu par **gène**, chaque gène pesant autant | 25 par rangs | `ctrl_size = `50, liste exclue |
| `seurat` — `Seurat` | un jeu par gène, mis en commun puis **dédupliqué** | 24 par rangs | `ctrl = `100, liste **non** exclue |
| `pegasus` | **aucun tirage** : moyenne sur **tous** les gènes de la classe, appliquée **gène par gène** | 50 par **quantiles** | standardisation par écart type de classe, liste non exclue |

Les trois premiers sont **importés** de `ctrlvariants.control_weights` avec les
réglages déjà fixés par les analyses 03 et 04 : rien n'est recopié, rien n'est
modifié. Le quatrième est une **réimplémentation de la logique de `pegasus`, pas
son code**, écrite depuis deux citations vérifiées dans l'archive source avant
d'écrire une ligne : `pegasus/tools/signature_score.py` ligne 65, où
l'indexation porte sur les gènes de la liste, et `ext_modules/fast_utils.pyx`
lignes 291 à 306, où le fond d'une classe est accumulé sur tous ses gènes sans
aucun tirage. **La description qu'en donne `audit-scoring` est confirmée**, et
deux détails qu'elle ne mentionne pas sont relevés : le découpage est
`pd.qcut`, donc des quantiles, et le fond est **divisé** par un écart type de
classe quand `standardize` vaut vrai, ce qui est le défaut.

## 4. Les trois hypothèses pré-enregistrées

| | Ce qui est mesuré | Médiane | IC à 95 % | Verdict |
|---|---|---:|---|---|
| **H1** | `pegasus` du côté du tirage par gène | 0,0184 | [0,0153 ; 0,0243] | **atteinte** |
| **H2** | l'écart dépasse le bruit du tirage | 0,0068 | [0,0050 ; 0,0094] | **indéterminée** |
| **H3** | les trois pondérations par gène se regroupent | −0,0299 | [−0,0339 ; −0,0256] | **rejetée** |

Le plancher de matérialité, 0,010 en `ρ` de Spearman, est
fixé dans le pré-enregistrement et n'a pas bougé. H1 et H2 l'emploient comme
seuil d'atteinte ; H3 est une prédiction de signe et n'en a pas, pour la raison
dite à la section 2.

**H1 est atteinte.** `pegasus` — réimplémentation de sa logique, pas
son code — s'accorde mieux avec le tirage par gène qu'avec la pondération par
classe, de 0,0184 en médiane, sur
98,9 % des couples, et l'intervalle est entièrement au-dessus
du plancher. **Un outil peut donc apparier son fond sur l'abondance, ne tirer
aucun témoin, et se ranger du côté de la pondération par gène** — ce que la
lecture de code annonçait, et ce qu'aucune mesure n'avait montré.

**H2 est indéterminée**, et c'est le résultat qui nous dessert : voir la
section 8.

**H3 est rejetée.** Le détail par dessin, publié sans verdict, dit
lequel fait tomber le minimum :

| Dessin de la classe B | Accord moyen avec les deux autres de la classe B, moins son accord avec la pondération par classe |
|---|---:|
| PR #4373 (par gène) | −0,0213 |
| `Seurat` | −0,0299 |
| `pegasus` | 0,0205 |

`pegasus` est du bon côté ; **les deux dessins qui tirent au sort s'accordent
chacun mieux avec la pondération par classe qu'avec `pegasus`.** Le verdict
portait sur le minimum des trois, et c'est `Seurat` qui le donne.

## 5. Les six accords, et le bruit du tirage

| Paire de pondérations | Accord médian | Minimum | Maximum |
|---|---:|---:|---:|
| `scanpy` (par classe) — PR #4373 (par gène) | 0,9608 | 0,7274 | 0,9862 |
| `scanpy` (par classe) — `Seurat` (par gène, dédupliqué) | 0,9725 | 0,7799 | 0,9914 |
| `scanpy` (par classe) — `pegasus` (par gène, sans tirage) | 0,8674 | 0,5301 | 0,9590 |
| PR #4373 (par gène) — `Seurat` (par gène, dédupliqué) | 0,9860 | 0,8177 | 0,9954 |
| PR #4373 (par gène) — `pegasus` (par gène, sans tirage) | 0,8874 | 0,5694 | 0,9802 |
| `pegasus` (par gène, sans tirage) — `Seurat` (par gène, dédupliqué) | 0,8908 | 0,5816 | 0,9838 |

Le tirage des témoins est aléatoire : deux exécutions d'un même dessin avec deux
graines ne donnent déjà pas le même classement de cellules. Comparer deux
dessins sans mesurer ce bruit mélangerait l'effet du choix de conception et
l'aléa.

| Pondération | Accord entre ses deux graines | Minimum | Maximum |
|---|---:|---:|---:|
| `scanpy` (par classe) | 0,9585 | 0,7017 | 0,9869 |
| PR #4373 (par gène) | 0,9822 | 0,7809 | 0,9953 |
| `Seurat` (par gène, dédupliqué) | 0,9948 | 0,8767 | 0,9996 |
| `pegasus` (par gène, sans tirage) | 1,0000 | 1,0000 | 1,0000 |

**Ce tableau mérite d'être lu pour lui-même.** Le bruit de graine de la
pondération par classe, 0,9585, est **plus bas** que son
accord avec le tirage par gène, 0,9608 : sur une
unité de cellules uniques, relancer `scanpy` avec une autre graine déplace le
classement des cellules **davantage** que ne le fait le passage au tirage par
gène. Ce chiffre ne dépend d'aucun changement de pondération ; il décrit la
fonction telle qu'elle est.

Le bruit de `pegasus` vaut exactement un, et ce n'est pas une mesure : **il ne
tire rien**, donc deux exécutions sont identiques par construction. La valeur
est affichée pour que la colonne soit complète, pas comme un résultat.

## 6. Le contrôle de confusion : ce n'est pas la pondération qui éloigne `pegasus`

`pegasus` diffère du tirage par gène de la PR par **quatre choses à la fois** :
sa pondération par gène s'obtient sans tirage, son découpage est par quantiles
et non par rangs, il a deux fois plus de classes, et son fond est divisé par un
écart type de classe. Le pré-enregistrement annonçait que, si H1 était atteinte,
rien ne dirait que c'est la pondération qui en est la cause.

Un cinquième dessin a donc été calculé et est publié **sans verdict** : la même
logique de pondération par gène, appliquée avec le découpage de `scanpy` —
25 classes par rangs — et **sans** standardisation.

| Comparé à | Accord médian | Minimum | Maximum |
|---|---:|---:|---:|
| `scanpy` (par classe) | 0,9689 | 0,8195 | 0,9909 |
| PR #4373 (par gène) | 0,9909 | 0,8712 | 0,9978 |
| `pegasus` (par gène, sans tirage) | 0,8960 | 0,5813 | 0,9860 |

**La lecture est nette, et elle corrige l'impression que donnerait la section 5
seule.** Une fois le découpage et la standardisation alignés sur `scanpy`, la
logique de `pegasus` s'accorde avec le tirage par gène de la PR à
0,9909 — mieux que `Seurat`
ne le fait — et ne s'accorde plus qu'à
0,8960 avec `pegasus`
tel qu'il est réglé par défaut. **La distance de `pegasus` aux trois autres
tient donc à ses réglages, pas à sa pondération.**

Cela ne lève pas la confusion pour autant : ce contrôle fait varier trois
réglages d'un coup dans l'autre sens, et il n'isole pas lequel des trois pèse.
**Il n'est l'outil de personne** : c'est un intermédiaire de diagnostic, et il
ne décrit le comportement d'aucun logiciel installable.

## 7. Ce que ce dossier établit sur le classement par lecture de code

Trois choses, et pas une de plus.

1. **La classification A/B décrit bien un mécanisme.** La prédiction qu'elle
   fait sur `pegasus` — un outil qui ne tire rien et qui doit pourtant se
   comporter comme un tirage par gène — est vérifiée, et elle était vérifiable :
   H1 aurait pu tomber.
2. **Elle ne suffit pas à prédire quels outils donneront des scores proches.**
   H3 est rejetée. Sur ce support et ce mesurande, deux outils de la
   même classe peuvent différer bien plus que deux outils de classes
   différentes, parce que d'autres réglages pèsent davantage que l'axe classé.
3. **L'axe classé est réel mais petit devant le reste.** C'est le contrôle de
   confusion de la section 6 qui le montre, et c'est pourquoi il y figure.

## 8. Ce qui nous dessert

**H2 est indéterminée, et c'est le point le plus défavorable du dossier.**
L'écart entre la pondération par classe et le tirage par gène dépasse le bruit
du tirage de 0,0068 en médiane, IC
[0,0050 ; 0,0094]. L'intervalle est entièrement **au-dessus de
zéro** — l'écart existe, et il va dans le sens attendu sur
94,0 % des couples — mais il est entièrement **au-dessous du
plancher de matérialité** que nous avions fixé nous-mêmes avant de mesurer.
Selon notre propre règle, cela ne suffit pas à dire que le choix de conception
déplace le classement des cellules plus que ne le fait le hasard du tirage.

**Et le chiffre brut est pire que le verdict.** Sur
69,1 % des couples, la pondération par classe et
le tirage par gène s'accordent **mieux** entre eux que la pondération par classe
ne s'accorde avec elle-même d'une graine à l'autre. Pour un utilisateur qui trie
ses cellules par score sur une unité de ce type, **changer de graine est un plus
grand changement que changer de pondération**.

Ce constat ne contredit pas les analyses 03 à 06. Elles mesurent autre
chose : non pas l'accord des scores, mais si un **verdict** bascule — et le
rapport 03 écrit déjà, en toutes lettres, que « le défaut fausse la référence,
pas le score ». Ce dossier mesure précisément le score, et il retrouve le même
fait du côté où il est le moins spectaculaire pour nous. **Un lecteur qui
citerait ce rapport pour dire que la pondération de `scanpy` ne change rien
irait trop loin ; un lecteur qui citerait les analyses 03 à 06 pour dire qu'elle
change les scores irait trop loin aussi.**

**Un second point nous dessert, plus discret.** L'hypothèse que nous avions
rétrogradée en secondaire parce que nous en connaissions déjà la réponse est la
seule des trois à être rejetée. Nous avions prévu qu'elle n'apprendrait rien ;
elle a appris quelque chose, et contre nous.

## 9. Ce que ce rapport ne dit pas

Écrit dans le pré-enregistrement **avant** de mesurer, et repris ici mot pour
mot dans son intention.

- **Il ne dit pas qu'une des quatre pondérations est la bonne.** La question de
  la conformité à Tirosh et al. est ouverte chez les mainteneurs de `scanpy` et
  n'est pas tranchée ici.
- **Il ne dit pas qu'un outil est meilleur, plus juste, plus fiable ou mieux
  écrit qu'un autre**, ni rien sur leurs auteurs. Un accord élevé n'est pas une
  recommandation ; un accord faible n'est pas un reproche. Que `pegasus` soit le
  plus éloigné des quatre **n'est pas un défaut de `pegasus`**.
- **Il ne dit pas qu'un résultat publié avec l'un de ces outils est faux.**
- **Il ne dit pas que `pegasus` ou `Seurat` sont « corrects » parce qu'ils
  pondèrent par gène.** La classe B n'est pas une note : c'est la description
  d'un mécanisme.
- **Il ne dit rien sur la sénescence ni sur aucun phénomène biologique.** Les
  jeux de gènes servent de sondes à un instrument de mesure.
- **Il ne dit pas que les outils hors périmètre sont à l'abri de quoi que ce
  soit.**

## 10. Limites, et ce qui échappe au contrôle

Les six limites du pré-enregistrement tiennent toutes, et la troisième est la
plus lourde.

1. **Un seul support.** 24 unités de cellules uniques issues d'un
   même atlas. Rien ne dit que ces accords valent en bulk.
2. **Le mesurande est un accord de rangs, pas un verdict.** Un accord de
   0,9608 peut très bien aller avec des p-values de
   part et d'autre du seuil qui décide dans la littérature concernée.
3. **Quatre réglages varient en même temps que la pondération** pour `pegasus`,
   deux pour `Seurat`. Le contrôle de la section 6 éclaire ce point ; il ne le
   lève pas, et ce dossier ne le lèvera pas.
4. **La réimplémentation reste en float64**, là où `pegasus` calcule son fond en
   float32. Les scores ne sont donc pas ceux que `pegasus` imprimerait au bit
   près.
5. **`pegasus` n'est pas exécuté.** Sa logique est réimplémentée depuis deux
   citations de code. Une erreur de lecture de ces lignes ne serait rattrapée
   par aucun test du banc, qui compare la version vectorisée à une
   transcription faite par **le même lecteur**. C'est une vraie faiblesse, et
   elle n'est pas réparable sans une relecture extérieure.
6. **Aucune relecture humaine extérieure au projet.**

**Ce qui échappe au contrôle des nombres.** Le vérificateur tokenise les
**chiffres**. Les quantités écrites en toutes lettres — « quatre » dessins,
« trois » hypothèses, « six » sabotages — ne passent par aucune clé et ne sont
pas confrontées : ce sont des constantes de structure fixées par le
pré-enregistrement, mais rien dans le dispositif ne le vérifie, et une faute de
frappe y serait invisible. Le dépôt frère `audit-scoring` soumet les nombres en
toutes lettres depuis son douzième amendement ; ce rapport-ci ne le fait pas.

## 11. Rejouer, et les garde-fous mis à l'épreuve

    .venv\Scripts\python.exe -I scripts/banc_seuils10.py
    .venv\Scripts\python.exe -I scripts/dessins10.py
    .venv\Scripts\python.exe -I scripts/assemble10.py --test
    .venv\Scripts\python.exe -I scripts/verifie_rapport10.py

La mesure prend 242,4 secondes, sans GPU. Elle **refuse de tourner**
si `QUESTION-10.md` est absent du disque, et le banc le vérifie dans un
sous-processus.

Le banc d'essai a été **éprouvé en le sabotant** : six fautes injectées une à
une dans une copie du module de mesure, chacune refusée. La plus instructive est
l'injection du défaut audité **dans la réimplémentation de `pegasus`** — faire
indexer son fond par classe occupée au lieu de gène par gène : le banc l'attrape
par deux épreuves à la fois, l'écart à la transcription ligne à ligne et le test
de pondération sur un univers fabriqué. Les cinq autres portaient sur le sens du
minimum de H3, sur le retour de zéro au lieu de `nan` quand l'accord est
indéfini, sur un verdict rendu malgré un intervalle non fini, sur un
rééchantillonnage des couples au lieu des jeux de gènes, et sur la disparition
du plancher de matérialité de H1.

L'assembleur, lancé avec `--test`, se voit soumettre des fautes fabriquées —
un chiffre tapé à la main, une clé absente, un format incompatible avec la
valeur qu'il désigne — et doit toutes les refuser. Le vérificateur, lui, rejoue
son contrôle négatif à **chaque** exécution : il perturbe un chiffre de chaque
nombre du rapport et compte combien de perturbations sont refusées. Ce taux est
imprimé, non recopié ici : il dépend des nombres de ce rapport et change donc
avec lui. Il n'a jamais valu cent pour cent, et ce rapport n'affirmera pas le
contraire.
