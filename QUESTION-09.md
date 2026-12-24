# Question 09 — calibrer `W` dans le régime cellules uniques, au lieu d'y importer les seuils du bulk

> Pré-enregistrement. Écrit et commité **avant** le premier calcul de la quantité
> qu'il mesure : `scripts/regle09.py` existe au moment où ces lignes sont
> écrites, et ses fonctions de verdict ont été éprouvées par
> `scripts/banc_seuils09.py`, mais **sa phase de mesure n'a pas été lancée**.
> Les seuils sont fixés ici et ne bougeront pas. Les amendements sont ajoutés
> **en fin de fichier**, datés, jamais par modification en place.
> Trois issues partout : `atteinte`, `rejetee`, `indeterminee` ;
> « indéterminée » est un verdict honorable.
>
> Ce document porte sur un **instrument de mesure**. Il ne tire aucune
> conclusion biologique ni clinique, il ne dit rien de la sénescence comme
> phénomène biologique, il ne juge ni les logiciels audités ni leurs auteurs, et
> il ne dit pas laquelle des deux pondérations a raison.

Les hypothèses portent la lettre **C** (calibration). H appartient à l'analyse
04, K à l'analyse 05, S à l'analyse 06, et H1 à H4 de l'analyse 07 sont
désignées ici par « 07/H1 » à « 07/H4 ».

## 1. Pourquoi

L'analyse 06 a mesuré le défaut de `scanpy.tl.score_genes` sur 24 types
cellulaires d'un atlas immunitaire, et elle a **rejeté son hypothèse S5** : la
relation `log(Δ) ~ 1 + W + log(k)`, ajustée sur 397 listes publiées en tissu
entier, prédit mal le biais `Δ` des mêmes jeux de gènes mesuré sur cellules
uniques. Le rapport 06 s'arrête là et appelle, explicitement, une calibration
propre au régime.

Ce dossier la fait. La question n'est plus « le seuil du bulk vaut-il en
cellules uniques » — la réponse est non, elle est acquise — mais :
**un seuil établi dans le régime lui-même existe-t-il, et tient-il quand on le
transporte vers un jeu de gènes qu'il n'a pas vu, puis vers une matrice qu'il
n'a pas vue ?**

Les deux transports ne sont pas la même question, et c'est le second qui
intéresse un utilisateur : il a *une* matrice, pas vingt-quatre. Une
calibration qui ne survit pas au changement de matrice n'est pas une
calibration, c'est une description.

Aucun calcul lourd n'est refait : les 24 unités de travail, leurs classes
d'abondance et les `Δ` par unité sont lus dans le cache déjà produit par
l'analyse 06.

## 2. Ce que je sais déjà, et où je ne suis pas aveugle

L'honnêteté de ce pré-enregistrement tient à ce paragraphe, et il faut le lire
avant les seuils. **Je ne suis pas aveugle. J'ai lu le verdict S5.**

**Lu, dans des fichiers commités avant ce document :**

- `results/sc06/verdicts06.json`, clé `S5` : verdict **rejetée**, rapport médian
  observé/prédit **0,219**, IC à 95 % [0,199 ; 0,264] pour une bande
  d'acceptation [0,75 ; 1,333] ; 75 jeux de gènes jugeables, 5 écartés pour `W`
  hors de la plage du bulk ; coefficients de l'ajustement bulk
  (constante −6,407, `W` 3,180, `log k` 0,459), `R²` 0,746, plage de `W` du bulk
  [0,168 ; 0,761]. **Je sais donc que l'import échoue, et de combien : d'un
  facteur un peu moins de cinq, vers le bas.**
- `results/sc06/verdicts06.json`, clé `S4` : la corrélation de Spearman entre le
  nombre médian de classes d'abondance occupées et le `Δ` médian, d'une unité à
  l'autre, vaut **+0,507** (p de permutation 0,013), alors que le mécanisme
  annonçait un signe **négatif** ; S4 est donc rejetée. Une variable voisine de
  `W` est liée au biais dans ce régime, mais pas dans le sens annoncé.
- `results/sc06/structure06.json` : pour chaque unité et pour les cinq tailles de
  la grille 04 (30, 60, 124, 250, 500), la médiane et les quantiles 5/25/50/75/95
  de `W` sur 2 000 listes uniformes, ainsi que le taux de zéros et le nombre de
  classes non vides. **Une partie de « la distribution de `W` en régime cellules
  uniques » est donc déjà publiée par l'analyse 06**, et je l'ai lue : à 30 gènes
  le `W` médian des unités vaut 0,204 contre 0,210 en bulk, à 500 gènes 0,083
  contre 0,187. C'est le verdict S1 (rejetée) : l'écart n'est pas du même signe à
  toutes les tailles.
- `results/gtex/regle07.json` : en bulk, l'aire sous la courbe ROC de `W` pour
  « le correctif change ma conclusion » vaut **0,568** (07/H1 indéterminée),
  elle est **inférieure** à celle de la taille `k` (07/H3 rejetée), et le seuil
  bulk appliqué aux 960 comparaisons de l'analyse 06 attrape 3 des 8 bascules
  (07/H4 rejetée). **Je sais donc que `W` prédit mal un changement de verdict,
  dans les deux régimes.** Ce dossier ne porte pas sur le changement de verdict :
  il porte sur l'**amplitude** `Δ`, la quantité que S5 prétendait prédire.
- `results/gtex/verdicts05.json`, clé `K3` : en bulk, le Spearman partiel entre
  `W` et `Δ` à taille contrôlée vaut **0,637** (IC borne basse 0,557) sur 397
  listes. C'est le comparateur de C1, et il est lu, pas tapé.

**Ce que je n'ai délibérément pas regardé, alors que c'était à portée de main :**
la clé `S5.jeux` de `verdicts06.json` contient, pour chacun des 75 jeux de
gènes, le couple (`W` mesuré sur cellules uniques, `Δ` observé). Avec ces 75
couples, la corrélation de C1 se calcule en trois lignes. **Je ne l'ai pas
fait, et je n'ai lu que les agrégats cités ci-dessus.** Ce fichier reste
lisible par quiconque veut vérifier que les valeurs ci-dessous en sont
cohérentes ; cette déclaration est la seule garantie que je peux donner, et
elle vaut ce qu'elle vaut.

**Attentes déclarées, écrites avant de mesurer :**

- **C1 : j'attends `atteinte` ou `indeterminee`.** K3 en bulk et S4 en cellules
  uniques pointent tous deux vers un lien non nul entre structure et biais.
- **C2 : j'attends `atteinte` ou `indeterminee`, et une `atteinte` ne prouverait
  pas grand-chose.** Réajuster une régression linéaire dans le régime y recentre
  les résidus par construction : le rapport médian observé/prédit **doit** tomber
  près de 1, sauf si la dispersion entre jeux de gènes est telle que l'IC déborde
  la bande. C2 mesure donc surtout la dispersion, et je le dis ici plutôt que de
  le découvrir après. C'est C4 qui est le vrai test.
- **C3 : j'attends `atteinte`. Ce n'est pas un pari, c'est un contrôle chiffré.**
  Un ajustement fait dans le régime bat presque forcément un ajustement importé
  d'un autre régime. Ce que C3 apporte est l'**ampleur** du gain, pas son signe.
  Si C3 n'était pas atteinte, quelque chose serait cassé dans la chaîne de
  mesure, et ce serait le résultat le plus intéressant du lot.
- **C4 : ouverte.** Je n'ai aucune idée de ce qu'elle donnera, et c'est la seule
  des quatre dont je puisse l'écrire honnêtement.

## 3. L'unité, la quantité et le prédicteur

### L'unité

Un **couple (jeu de gènes, unité de travail)** : une liste et une matrice. C'est
la situation d'un utilisateur. Le cache de l'analyse 06 en porte 80 × 24 = 1 920.

L'agrégation **primaire** est celle de S5, reprise sans modification : par jeu de
gènes, `Δ` et `W` médians sur les 24 unités, soit 80 valeurs. C'est à cette
échelle-là que l'import du bulk a été jugé, et c'est à la même qu'il faut juger
la recalibration, sans quoi la comparaison serait truquée.

**Ni les jeux de gènes ni les unités ne sont indépendants** : une même liste
revient dans 24 unités, et les 24 unités viennent des mêmes 108 donneurs.
Tout intervalle de confiance est obtenu par **rééchantillonnage du groupe
pertinent** — les jeux de gènes pour C1, C2 et C3, les unités pour C4 — jamais
des couples. Tout découpage en parts se fait **par jeu de gènes**.

### La quantité

`Δ`, la quantité de l'analyse 04, lue telle quelle dans le cache 06 :
`|moyenne du nul apparié sous A| − |moyenne sous B|`, où A est la pondération
actuelle de `scanpy` (par classe d'abondance occupée) et B le tirage par gène de
la [PR #4373](https://github.com/scverse/scanpy/pull/4373).

**Un `Δ` négatif ou nul n'a pas de logarithme.** Les jeux de gènes concernés sont
**écartés de l'ajustement et du rapport, comptés et nommés**. Ils ne sont pas
remplacés par une petite valeur, et on ne se replie pas sur une régression sans
logarithme : ce serait changer de critère en cours de route. La conséquence est
une sélection vers le haut, qui **favorise** les hypothèses ci-dessous ; elle est
reprise en section 8.

### Le prédicteur

`W(L, t) = (1/2) * somme_b | n_b/k − 1/B |`, inchangé depuis la section 1 de
`QUESTION-04.md` : la distance de variation totale entre la pondération par
classe de `scanpy` (poids `1/B` à chaque classe occupée) et la pondération par
gène (poids `n_b/k`). Aucun score, aucun âge, aucun tirage de témoins.

**Ce qui est nouveau ici, et qui est la calibration proprement dite :** la
**distribution de référence** de `W` pour une liste uniforme **de la taille
réellement observée**, dans **chaque** unité. La grille de l'analyse 06 n'en
donne que cinq tailles ; les 80 jeux de gènes en occupent beaucoup plus. Cette
référence donne, pour chaque couple, le **rang** de son `W` parmi des listes
quelconques de même taille dans la même matrice — et c'est ce rang, pas le `W`
brut, qui est comparable d'un régime à l'autre.

Les comptes par classe d'une liste uniforme suivent exactement une loi
hypergéométrique multivariée ; c'est elle qui est tirée, et le banc d'essai
vérifie qu'elle rend la même distribution de `W` que le tirage explicite de
listes de l'analyse 04, qu'elle est bien **sans remise**, et que les deux voies
de calcul de `W` coïncident.

## 4. Ce que cette calibration ne dira pas, même si elle marche

- Elle ne dit pas qu'une conclusion publiée est **fausse**, ni **laquelle** des
  deux pondérations a raison.
- Elle ne prédit pas qu'un **verdict** va changer. L'analyse 07 a déjà mesuré que
  `W` s'en acquitte mal, dans les deux régimes, et **rien ici ne répare cela**.
  Ce dossier calibre une **amplitude**.
- Elle vaut pour un compartiment immunitaire circulant, une convention d'univers
  de gènes (détection dans au moins 1 % des cellules), un plafond de 1 500
  cellules par unité, et un seul trait, l'âge du donneur. `W` dépend du découpage
  en classes, donc de la matrice : changer l'une de ces conventions change les
  seuils.
- Elle ne couvre que `score_genes` et son héritier `score_genes_cell_cycle`.

## 5. Hypothèses et règles

Les quatre règles sont codées dans `scripts/regle09.py` et nulle part ailleurs.
La bande d'équivalence [0,75 ; 1,333] et le plancher de 15 éléments jugeables ne
sont **pas redéfinis** : ce sont ceux de S5, **importés** de `sc06.verdict_s5`,
pour que « recalibré » et « importé du bulk » soient jugés à la même aune.

**C1 — en régime, la structure garde un lien avec le biais.** Spearman partiel
entre `W` et `Δ` à `log(k)` contrôlé, par la fonction `test_h1_04.partielle`
(celle de K3, importée), sur les 80 jeux de gènes. IC à 95 % par
rééchantillonnage des 80 jeux de gènes, 10 000 tirages, graine 9.
**Atteinte** si l'IC est entièrement au-dessus de **0,30** ; **rejetée** s'il est
entièrement au-dessous de **0,10** — un IC franchement négatif tombe donc en
`rejetee`, ce qui est la bonne réponse, puisque l'énoncé porte sur un lien de
même sens qu'en bulk ; **indéterminée** sinon. Le comparateur est K3 (0,637), lu
dans `verdicts05.json`. Le seuil haut est fixé bien au-dessous de 0,637 parce
qu'un lien deux fois plus faible resterait exploitable, et le seuil bas à 0,10
parce qu'en dessous il n'y a rien à calibrer. Publié **sans verdict** : la même
corrélation par couple (1 920 observations, groupées par jeu de gènes pour l'IC).

**C2 — la calibration en régime transporte vers un jeu de gènes qu'elle n'a pas
vu.** Découpage en **5 parts par jeu de gènes** (graine 9). Sur les quatre
cinquièmes, `log(Δ) ~ 1 + W + log(k)` par moindres carrés, à `Δ > 0` ; sur le
cinquième laissé de côté, le rapport `Δ` observé / `Δ` prédit. Les cinq
cinquièmes sont agrégés, statistique : **médiane du rapport**, IC à 95 % par
rééchantillonnage des jeux de gènes. **Atteinte** si l'IC tient dans
[0,75 ; 1,333] ; **rejetée** s'il est entièrement hors de la bande ;
**indéterminée** sinon, ou s'il reste moins de **15** jeux de gènes jugeables.

**C3 — recalibrer vaut mieux qu'importer, et voici de combien.** Pour les mêmes
jeux de gènes, on calcule le rapport sous la calibration recalibrée (hors
échantillon, C2) et sous la calibration importée du bulk, celle de S5, dont les
coefficients sont **réajustés ici à partir des mêmes 397 listes commitées**
plutôt que recopiés. Statistique : médiane de
`|log(rapport importé)| − |log(rapport recalibré)|`, appariée par jeu de gènes.
IC à 95 % par rééchantillonnage **apparié** des jeux de gènes. **Atteinte** si
l'IC est entièrement au-dessus de **0** ; **rejetée** s'il est entièrement
au-dessous ; **indéterminée** sinon. Un jeu de gènes dont le `W` tombe **hors de
la plage des `W` du bulk** n'est pas extrapolé : il est écarté de la comparaison,
compté et nommé, comme l'exige la règle du dépôt qui interdit d'extrapoler une
grille de calibration.

**C4 — la calibration en régime transporte vers une matrice qu'elle n'a pas
vue.** Pour chacune des 24 unités : ajustement sur les **23 autres** (`W` et `Δ`
médians sur ces 23 unités, à `Δ > 0`), puis prédiction du `Δ` des jeux de gènes
**dans l'unité laissée de côté**, à partir de leur `W` **dans cette unité**.
Rapport observé/prédit, médian sur les jeux de gènes de l'unité, soit une valeur
par unité. Statistique : **médiane sur les unités**, IC à 95 % par
rééchantillonnage des **unités**. Une unité comptant moins de **10** jeux de
gènes à `Δ > 0` n'est pas jugée : elle est écartée, comptée et nommée.
**Atteinte** si l'IC tient dans [0,75 ; 1,333] ; **rejetée** s'il est entièrement
hors de la bande ; **indéterminée** sinon, ou s'il reste moins de **15** unités
jugeables.

**Publié sans verdict** : la distribution de référence de `W` par unité et par
taille observée, et les seuils qui en découlent (quantiles 5/25/50/75/95, médiane
sur les unités) ; le rang de chaque couple observé dans cette référence ; la part
des couples au-dessus du 95ᵉ centile ; les coefficients ajustés dans le régime et
leur `R²`, à côté de ceux du bulk ; les résultats par collection MSigDB et par
unité ; les quantiles de `Δ` par couple et la part des couples à `Δ > 0` ; le
nombre de classes d'abondance occupées ; et les deux contrôles de reprise de la
section 7.

## 6. Banc d'essai

`scripts/banc_seuils09.py`, lancé **avant** ce document, importe les fonctions
qui décideront — pas une recopie, et pour la bande d'équivalence c'est la
fonction même de l'analyse 06 qui a rejeté S5. Les **trois branches** des quatre
règles sont vivantes ([`results/banc_seuils09.json`](results/banc_seuils09.json)).

Il éprouve aussi cinq choses qu'un résultat ne montrerait pas : `W` sur un cas
calculé à la main ; la coïncidence des **deux voies** de calcul de `W` (par
indices de gènes et par comptes de classes) ; la fidélité du tirage de référence,
y compris le fait qu'il soit **sans remise** ; le **groupement** du
rééchantillonnage par jeu de gènes et non par observation ; et le fait que les
garde-fous **s'arrêtent** au lieu de rendre un chiffre (`Δ ≤ 0` dans un
ajustement en logarithme, liste vide, intervalle non formable). Une épreuve
vérifie enfin que, lorsque le modèle est juste par construction, la chaîne de
mesure rend bien un rapport de 1 — sans quoi la branche `atteinte` de C2 et C4
serait vivante dans la fonction de verdict sans l'être dans la mesure.

**Ce que le banc annonce de la sévérité des règles, pour qu'on ne le découvre pas
après.** Sous des lois larges et déclarées **non sourcées**, la branche
`atteinte` se déclenche dans **19,5 %** des tirages pour C1, **2,8 %** pour C2 et
C4, **29,7 %** pour C3. C2 et C4 sont donc, comme S5, les plus exigeantes :
une bande d'équivalence demande un intervalle étroit. C'est le prix d'une bande,
et il est annoncé ici.

**Le banc a été saboté huit fois** — verdict toujours `atteinte`, règle sans
branche `indeterminee`, `W` calculé sur les classes de la matrice au lieu des
classes occupées, rééchantillonnage des observations au lieu des groupes, parts
tirées sans grouper par jeu de gènes, `Δ ≤ 0` jetés en silence au lieu d'arrêter,
tirage de référence avec remise — et il a attrapé les huit. Le huitième n'était
d'abord attrapé que par un garde-fou annexe : un tirage avec remise donne presque
le même `W` quand `k` est petit devant le nombre de gènes. Une épreuve a donc été
ajoutée **avant** ce commit, qui regarde la loi elle-même : une classe de deux
gènes ne peut pas recevoir trois gènes d'une liste.

## 7. Conventions reprises sans modification

- `W` : `calib_structure04.w_des_listes`, importée. Classes d'abondance : celles
  calculées par unité par l'analyse 06, lues dans son cache, issues de
  `permnull.scanpy_bins` (25 classes, découpage par rangs comme `scanpy`).
- Spearman partiel à taille contrôlée : `test_h1_04.partielle`, importée.
- Bande d'équivalence et plancher de jugeabilité : `sc06.verdict_s5`, importée.
- Univers de gènes, unités, sous-échantillonnage, normalisation, nuls, `Δ` :
  ceux de `QUESTION-06.md`, lus dans le cache et jamais recalculés.
- Jeux de gènes : les 80 de la phase `Δ` de l'analyse 06, dans l'ordre déjà
  commité ; aucune nouvelle sélection. Leur composition est relue dans
  `data/msigdb05/population05.json`.
- Graines fixes (9 pour ce dossier), versions épinglées, données jamais
  commitées. Aucun chiffre tapé à la main dans le rapport : tout nombre affiché
  vient d'une clé nommée, inséré par script, et un nombre sans clé **arrête le
  générateur**.
- **Tout garde-fou échoue quand il ne peut pas vérifier.** Deux contrôles de
  reprise s'arrêtent franchement en cas d'écart : (1) le `W` médian par jeu de
  gènes recalculé ici doit retomber **exactement** (à 10⁻⁹) sur le `W_sc` de
  `verdicts06.json` ; (2) la médiane du tirage de référence doit retomber, aux
  cinq tailles de la grille 04 et dans chaque unité, sur le `W_median` de
  `structure06.json`, à **0,02** près. Un écart arrête l'analyse 09 : ce n'est
  pas à elle de trancher en silence lequel des deux fichiers a raison.

## 8. Limites connues d'avance

1. **La sélection sur `Δ > 0` favorise les hypothèses.** Les couples et les jeux
   de gènes à biais négatif ou nul sortent du calcul du rapport, ce qui tronque
   la distribution par le bas et tire la médiane du rapport vers le haut. Le
   compte est publié ; la correction n'existe pas dans ce dispositif.
2. **Un seul compartiment, et 24 unités qui n'en sont pas 24.** Les types
   cellulaires viennent des mêmes 108 donneurs et plusieurs sont des états
   voisins d'un même lignage. Le rééchantillonnage par unité les traite comme
   échangeables, ce qu'elles ne sont pas : **l'IC de C4 est optimiste**, et c'est
   précisément l'IC de l'hypothèse qui compte.
3. **Les jeux de gènes se recouvrent**, donc les IC de C1, C2 et C3 sont
   optimistes aussi, pour la même raison qu'en K4.
4. **`W` et `Δ` sont apparentés par construction.** Ce dossier mesure un
   transport entre matrices et entre listes, pas une loi.
5. **Une amplitude, pas un verdict.** Voir section 4. Un lecteur qui veut savoir
   si sa conclusion bascule n'a toujours pas d'outil, et ce dossier ne lui en
   donne pas.
6. **La référence est bâtie sur des listes uniformes**, et aucun jeu de gènes
   publié n'est une liste uniforme. Le rang qu'elle donne dit « atypique pour sa
   taille dans cette matrice », pas « biaisé ».
7. **Le plafond de 1 500 cellules par unité et la règle de détection à 1 %** sont
   des conventions de l'analyse 06. Les seuils publiés ici en dépendent.
8. **Aucune relecture humaine extérieure au projet.** C'est la limite la plus
   sérieuse, elle vaut pour tout le dépôt, et ce dossier ne l'entame pas.

## 9. Règles de conduite

Aucun seuil ne bouge après ce commit ; un amendement s'ajoute en fin de fichier,
daté et justifié, jamais une modification en place. Aucun verdict partiel : le
script s'arrête s'il manque une unité de travail ou un jeu de gènes. Rien en
ligne, aucun compte créé, aucun ticket ni commentaire déposé. Aucune conclusion
clinique, aucune affirmation sur la sénescence comme phénomène biologique, aucun
jugement sur les logiciels audités ni sur leurs auteurs. Un résultat qui dessert
ce dossier est écrit tel quel ; adoucir est interdit. La décision de publier ou
de contribuer à une discussion publique appartient à Kévin seul.
