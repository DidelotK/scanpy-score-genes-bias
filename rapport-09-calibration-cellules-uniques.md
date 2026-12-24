# Rapport 09 — calibrer `W` en cellules uniques : la liste, oui ; la matrice, non démontré

> Source du rapport. Aucun chiffre de résultat n'est tapé ici : chaque nombre
> affiché est appelé par la clé qui le contient, et `scripts/assemble09.py` va
> le chercher. Question et seuils pré-enregistrés dans
> [`QUESTION-09.md`](QUESTION-09.md), écrit **avant** le premier calcul de la
> quantité mesurée, banc d'essai lancé avant lui. Ce rapport évalue un
> **instrument de mesure** : il ne tire aucune conclusion biologique ni
> clinique, il ne dit rien de la sénescence comme phénomène biologique, il ne
> juge ni les logiciels audités ni leurs auteurs, et il ne dit pas laquelle des
> deux pondérations a raison.

## 1. La réponse, en premier

L'analyse 06 avait rejeté son hypothèse S5 : la relation entre la structure `W`
d'une liste et l'ampleur `Δ` du biais, ajustée sur du tissu entier, prédit en
cellules uniques un biais **0,219 fois** celui qu'on
observe — autrement dit elle le surestime d'un facteur proche de cinq. Ce
dossier refait la calibration **dans le régime**, au lieu de l'y importer.

**Recalibrer répare le niveau.** Sur les mêmes jeux de gènes, le rapport médian
observé/prédit passe de **0,221** sous la
calibration importée du bulk à **1,132** sous la
calibration faite en régime, mesurée hors échantillon. Le gain médian sur
l'écart logarithmique vaut 1,188, IC à 95 %
[1,000 ; 1,462] : C3 est **atteinte**. Ce
n'était pas un pari — le pré-enregistrement annonce cette issue — mais
l'ampleur, elle, n'était pas connue d'avance.

**Et recalibrer transporte vers une liste qu'on n'a pas vue.** Avec
5 parts par jeu de gènes, le rapport médian hors échantillon vaut
1,096, IC [0,955 ; 1,322], dans la
bande d'acceptation [0,75 ; 1,333] : C2 est
**atteinte**.

**Mais elle ne transporte pas, de façon démontrée, vers une matrice qu'on n'a
pas vue — et c'est la question de l'utilisateur, qui n'a qu'une matrice.**
En ajustant sur les 23 autres unités de travail, puis en prédisant dans
l'unité laissée de côté, le rapport
médian vaut 1,329, mais son IC
[0,676 ; 1,930] déborde la bande des deux côtés : C4 est
**indéterminée**. D'une unité à l'autre, le rapport va de
0,19 — où le modèle surestime le
biais d'un facteur cinq — à
2,81, soit une étendue de
**14,6** entre les deux extrêmes. Les
unités concernées sont nommées en section 4.

La réponse courte tient donc en une phrase : **il existe une calibration de `W`
pour ce régime, elle vaut beaucoup mieux que celle du bulk, et rien ne montre
qu'elle vaut pour un type cellulaire qu'elle n'a pas vu.**

## 2. Ce qui était écrit avant, et ce qui en sort

| | Hypothèse | Seuil pré-enregistré | Mesure | Verdict |
|---|---|---|---|---|
| **C1** | en régime, `W` garde un lien avec `Δ` | IC au-dessus de 0,30 | 0,592, IC [0,265 ; 0,764] | **indéterminée** |
| **C2** | transport vers une liste non vue | IC dans [0,75 ; 1,333] | 1,096, IC [0,955 ; 1,322] | **atteinte** |
| **C3** | recalibrer bat importer | IC au-dessus de 0 | 1,188, IC [1,000 ; 1,462] | **atteinte** |
| **C4** | transport vers une matrice non vue | IC dans [0,75 ; 1,333] | 1,329, IC [0,676 ; 1,930] | **indéterminée** |

Aucun seuil n'a bougé. La bande d'acceptation et le plancher de jugeabilité ne
sont pas les nôtres : ce sont ceux de S5, **importés** de la fonction même qui
l'a rejetée, pour que « recalibré » et « importé » soient jugés à la même aune.

## 3. Ce que la recalibration change dans la relation elle-même

| | Constante | Coefficient de `W` | Coefficient de `log(k)` |
|---|---:|---:|---:|
| Bulk, 397 listes publiées (analyse 05) | −6,407 | 3,180 | 0,459 |
| Cellules uniques, 80 jeux de gènes (ce dossier) | −11,380 | 8,553 | 0,977 |

La pente en `W` est presque trois fois plus raide en cellules uniques qu'en
tissu entier, et celle de la taille plus de deux fois. **Ce ne sont pas deux
ajustements du même phénomène à un décalage près : ce sont deux relations
différentes.** C'est la lecture mécanique du rejet de S5, et elle dit pourquoi
aucun ajustement de niveau n'aurait suffi. La part de variance expliquée dans le
régime vaut 0,619, contre
0,746 pour l'ajustement bulk sur ses propres données.

### La distribution de référence de `W`, et les seuils qui en découlent

Ce tableau est le livrable structurel du dossier, et il est publié **sans
verdict**. Pour chaque taille de liste, il donne les quantiles de `W` qu'une
liste **quelconque** de cette taille atteint dans ce régime, médiane sur les
24 unités, sur 2 000 listes uniformes par
unité et par taille. Un `W` lu sur une matrice de cellules uniques se situe
là-dedans, et non dans la grille du bulk.

| Taille de la liste | 5ᵉ centile | 1ᵉʳ quartile | médiane | 3ᵉ quartile | 95ᵉ centile |
|---:|---:|---:|---:|---:|---:|
| 30 | 0,153 | 0,193 | 0,204 | 0,229 | 0,262 |
| 60 | 0,161 | 0,188 | 0,210 | 0,232 | 0,262 |
| 124 | 0,126 | 0,149 | 0,167 | 0,186 | 0,212 |
| 250 | 0,091 | 0,107 | 0,119 | 0,132 | 0,152 |
| 500 | 0,063 | 0,075 | 0,083 | 0,092 | 0,106 |

Les 80 jeux de gènes occupent
54 tailles distinctes, et la référence
est tirée à chacune d'elles dans chaque unité. Le tableau dit l'essentiel : `W`
décroît fortement avec la taille de la liste — la médiane de référence tombe de
plus de moitié entre la plus petite et la plus grande taille de la grille.
Comparer deux `W` de tailles différentes n'a donc pas de sens, en cellules
uniques moins encore qu'en bulk.

**Et les jeux de gènes publiés ne sont pas des listes quelconques.** Le `W`
médian des couples observés vaut 0,231
(du minimum 0,094 au maximum
0,518), ce qui les place au rang
**89,8 %** de la
distribution de référence de leur propre taille :
41,4 % des
1 920 couples dépassent le 95ᵉ centile des listes uniformes. Le
nombre de classes d'abondance qu'un couple occupe va de
8 à
24, sur les 25 classes du
découpage de `scanpy`.
Ce rang dit « atypique pour sa taille dans cette matrice » ; il ne dit pas
« biaisé », et il ne faut pas lui faire dire l'autre.

## 4. Ce qui dessert ce dossier

Cette section n'est pas une précaution de style. Chacun de ces points a été
mesuré ici, et aucun n'est adouci.

**1. C1 est indéterminée, et de justesse par le bas.** Le Spearman partiel entre
`W` et `Δ` à taille contrôlée vaut 0,592 sur les 80 jeux
de gènes, donc du même ordre que le 0,637 de
l'hypothèse K3 en bulk — mais la borne basse de son IC,
0,265, tombe **au-dessous** du seuil pré-enregistré de 0,30. Avec
80 jeux de gènes au lieu des
397 listes du bulk, l'intervalle est trop
large pour trancher. Le dossier publie donc une
calibration dont le prédicteur n'est pas établi comme lié à ce qu'il prédit.

**2. Par couple, le lien est nettement plus faible que par jeu de gènes.** Sur
les 1 920 couples (liste, matrice), pris
un par un et non agrégés, le même Spearman partiel ne vaut plus que
0,274, IC
[0,126 ;
0,362]. Or c'est l'échelle du couple qui est
celle de l'utilisateur. Agréger sur 24 unités lisse le bruit et
flatte la corrélation ; cette ligne-là est publiée sans verdict, et c'est la
moins favorable du dossier.

**3. C2 est atteinte, et le pré-enregistrement dit pourquoi cela ne prouve pas
grand-chose.** Réajuster une régression dans le régime y recentre les résidus
par construction : le rapport médian **devait** tomber près de 1. C2 ne mesure
donc que la dispersion entre jeux de gènes, et son IC
[0,955 ; 1,322] touche presque la borne haute de la
bande. Cette réserve était écrite avant la mesure, pas après.

**4. L'étendue entre unités est de 14,6.**
Le modèle surestime le plus le biais dans l'unité
« CD4-positive, alpha-beta memory T cell »
(rapport 0,19) et le sous-estime
le plus dans « naive regulatory T cell »
(rapport 2,81). Aucune unité
n'est écartée faute de matière — elles sont
24 sur 24 à être jugées — donc ce n'est
pas un défaut d'effectif : c'est l'hétérogénéité réelle du régime.

| Unité de travail | Jeux de gènes à `Δ > 0` | Rapport observé/prédit |
|---|---:|---:|
| Be cell | 68 | 1,28 |
| CD14-low, CD16-positive monocyte | 73 | 0,82 |
| CD14-positive, CD16-negative classical monocyte | 72 | 1,38 |
| CD16-negative, CD56-bright natural killer cell, human | 69 | 1,48 |
| CD16-positive, CD56-dim natural killer cell, human | 69 | 0,67 |
| CD1c-positive myeloid dendritic cell | 56 | 0,79 |
| CD4-positive, alpha-beta memory T cell | 50 | 0,19 |
| CD8aa(I) thymocyte | 68 | 0,53 |
| central memory CD4-positive, alpha-beta T cell | 74 | 1,98 |
| central memory CD8-positive, alpha-beta T cell | 78 | 2,05 |
| effector memory CD4-positive, alpha-beta T cell | 59 | 0,49 |
| effector memory CD8-positive, alpha-beta T cell | 62 | 0,44 |
| intermediate monocyte | 71 | 1,75 |
| mature gamma-delta T cell | 73 | 2,36 |
| memory B cell | 75 | 2,39 |
| memory regulatory T cell | 76 | 1,93 |
| mucosal-associated invariant T cell | 72 | 0,63 |
| naive B cell | 69 | 0,52 |
| naive regulatory T cell | 75 | 2,81 |
| naive thymus-derived CD4-positive, alpha-beta T cell | 78 | 2,46 |
| naive thymus-derived CD8-positive, alpha-beta T cell | 79 | 2,72 |
| plasmacytoid dendritic cell | 72 | 1,84 |
| platelet | 62 | 0,37 |
| transitional stage B cell | 76 | 1,18 |

**5. La sélection sur `Δ` positif favorise les hypothèses.** Un `Δ` négatif n'a
pas de logarithme : 2 jeux de gènes sur
80 sortent du calcul, et
87,3 % seulement des couples ont
un `Δ` strictement positif. Tronquer une distribution par le bas tire la médiane
du rapport vers le haut, c'est-à-dire **dans le sens qui arrange** C2 et C4. La
correction n'existe pas dans ce dispositif ; le compte est publié.

| Jeu de gènes | Écarté de | Motif |
|---|---|---|
| REACTOME_INFLUENZA_INFECTION | C2 et C3 | Delta median <= 0 : pas de logarithme (`Δ` = −0,0060) |
| REACTOME_METABOLISM_OF_AMINO_ACIDS_AND_DERIVATIVES | C2 et C3 | Delta median <= 0 : pas de logarithme (`Δ` = −0,0010) |
| CHEMNITZ_RESPONSE_TO_PROSTAGLANDIN_E2_DN | C3 | `W` = 0,143, hors de la plage des `W` du bulk ; non extrapolé |
| ENK_UV_RESPONSE_EPIDERMIS_UP | C3 | `W` = 0,137, hors de la plage des `W` du bulk ; non extrapolé |
| GOBP_ACTIVATION_OF_INNATE_IMMUNE_RESPONSE | C3 | `W` = 0,154, hors de la plage des `W` du bulk ; non extrapolé |
| GOBP_FATTY_ACID_METABOLIC_PROCESS | C3 | `W` = 0,149, hors de la plage des `W` du bulk ; non extrapolé |
| MONNIER_POSTRADIATION_TUMOR_ESCAPE_UP | C3 | `W` = 0,154, hors de la plage des `W` du bulk ; non extrapolé |

**6. Ce dossier ne répare pas l'analyse 07.** `W` prédit mal **qu'un verdict
bascule** — aire sous la courbe de 0,568 en bulk, inférieure aux
0,666 de la simple taille de la liste, et le seuil ajusté sur le
bulk n'attrape que 37,5 % des bascules des
960 comparaisons de cellules uniques, qui n'en portent
que 8. Tout cela reste vrai après ce dossier, qui calibre une
**amplitude** et rien d'autre. Un lecteur qui veut savoir si sa conclusion à
0,05 va basculer n'a toujours pas d'outil.

**7. Les 24 unités n'en sont pas 24.** Elles
viennent des mêmes donneurs et plusieurs sont des états voisins d'un même
lignage. Le rééchantillonnage par unité les traite comme échangeables, ce
qu'elles ne sont pas : **l'IC de C4 est optimiste**, et c'est l'IC de
l'hypothèse qui compte. De même, les jeux de gènes se recouvrent, donc les IC de
C1, C2 et C3 le sont aussi.

## 5. Par collection MSigDB, sans verdict

| Collection | Jeux de gènes | `W` médian | Rapport médian recalibré |
|---|---:|---:|---:|
| CGP | 21 | 0,211 | 1,067 |
| GOBP | 15 | 0,206 | 0,801 |
| REACTOME | 22 | 0,248 | 1,229 |
| WIKIPATHWAYS | 22 | 0,232 | 1,230 |

Le `Δ` médian par couple vaut 0,00485 et son
95ᵉ centile 0,02887 : ce sont des
déplacements petits en valeur absolue, sur une échelle de score, et c'est leur
rapport entre pondérations qui est l'objet du dépôt, pas leur taille.

## 6. Les garde-fous, et ce qu'ils ont attrapé

**Deux contrôles de reprise, qui arrêtent l'analyse au lieu de l'arranger.**
Le `W` médian par jeu de gènes recalculé ici retombe sur celui de l'analyse 06 à
0,0 près — exactement, donc, au
chiffre près de la machine. Le tirage de référence, qui remplace le tirage
explicite de listes par la loi hypergéométrique qu'il suit, retombe sur le `W`
médian de l'analyse 06 à 0,0027
près dans la pire des 24 unités, pour une tolérance déclarée de
0,02.

**Le banc d'essai a tourné avant le pré-enregistrement**, sur les fonctions de
verdict elles-mêmes. Sous des lois larges et déclarées non sourcées, la branche
`atteinte` ne se déclenche que dans
2,8 % des tirages pour C2 et
C4, contre 19,5 % pour C1 et
29,7 % pour C3 : une bande
d'équivalence est une règle sévère, et c'était annoncé. Aucune des douze
branches n'est morte : le banc en compte 0.

**Le banc a été saboté huit fois et a attrapé les huit** : verdict toujours
`atteinte`, règle sans branche indéterminée, `W` calculé sur les classes de la
matrice au lieu des classes occupées, rééchantillonnage des observations au lieu
des groupes, parts tirées sans grouper par jeu de gènes, `Δ` non positifs jetés
en silence, tirage de référence avec remise. Le dernier n'était d'abord attrapé
que par un garde-fou annexe — avec remise ou sans, `W` est presque le même quand
la liste est petite devant la matrice — et une épreuve a été ajoutée **avant** le
pré-enregistrement, qui regarde la loi plutôt que son effet : une classe de deux
gènes ne peut pas recevoir trois gènes d'une liste.

**Le rapport lui-même** est assemblé par `scripts/assemble09.py` depuis
`rapport-09-source.md`, où aucun chiffre de résultat n'est tapé ;
`scripts/verifie_rapport09.py` reparcourt chaque clé, refait la mise en forme
avec une **seconde implémentation écrite séparément**, et rejoue un contrôle
négatif : un chiffre perturbé dans le rapport doit être refusé.

**Ce garde-fou a lui aussi été saboté quatre fois, et il a attrapé les quatre** :
un chiffre modifié à la main dans le rapport assemblé, une valeur modifiée dans
le fichier de résultats sans réassembler, une clé qui n'existe pas appelée par
la source, et la mise en forme de l'assembleur faussée par une troncature au
lieu d'un arrondi — c'est ce dernier qui éprouve la seconde implémentation, et
il a fait nommer les rendus divergents un par un. Il a aussi révélé un défaut du
vérificateur lui-même : en affichant un rendu négatif, il s'arrêtait sur une
erreur d'encodage de console au lieu de nommer la divergence qu'il venait de
voir. Un garde-fou qui voit une faute et meurt en la disant ne la dit pas ; il
est corrigé.

## 7. Limites

Celles de `QUESTION-09.md` section 8, inchangées, et en premier lieu : un seul
compartiment immunitaire circulant, un seul trait, une convention d'univers de
gènes et un plafond de cellules par unité qui sont ceux de l'analyse 06, une
amplitude et non un verdict, et **aucune relecture humaine extérieure au
projet** — qui reste la limite la plus sérieuse de tout le dépôt.

Un point mérite d'être dit à part, parce qu'il touche l'usage. Les seuils de la
section 3 sont des quantiles de `W` pour des listes **uniformes**. Aucun jeu de
gènes publié n'est une liste uniforme, et ce dossier montre justement qu'ils sont
très au-dessus de cette référence. Ces seuils situent une liste ; ils ne disent
pas ce qu'il faut en faire.

## 8. Provenance et rejeu

Aucun calcul lourd n'a été refait : les unités de travail, leurs classes
d'abondance et les `Δ` par unité sont lus dans le cache de l'analyse 06. La
mesure entière tient en 24 secondes sur un
processeur, sans GPU, graine 9, 10 000 tirages de
rééchantillonnage.

```
.venv\Scripts\python.exe -I scripts/banc_seuils09.py
.venv\Scripts\python.exe -I scripts/regle09.py
.venv\Scripts\python.exe -I scripts/assemble09.py --test
.venv\Scripts\python.exe -I scripts/verifie_rapport09.py
```

Les quantités de ce rapport viennent de
[`results/sc09/regle09.json`](results/sc09/regle09.json),
[`results/banc_seuils09.json`](results/banc_seuils09.json),
[`results/sc06/verdicts06.json`](results/sc06/verdicts06.json) et
[`results/gtex/regle07.json`](results/gtex/regle07.json). La correction
amont discutée par tout le dépôt est la PR `#4373` de `scanpy`, non fusionnée ;
ce dossier ne dit pas qu'elle a raison, seulement ce que son adoption
déplacerait dans notre dispositif de mesure.
