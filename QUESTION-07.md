# Question 07 — peut-on savoir d'avance si le choix du tirage change la conclusion ?

> Pré-enregistrement. Écrit et commité **avant** le premier calcul de la quantité
> qu'il mesure. Les seuils sont fixés ici et ne bougeront pas. Les amendements
> sont ajoutés **en fin de fichier**, datés, jamais par modification en place.
> Trois issues partout : `atteinte`, `rejetee`, `indeterminee`.
>
> Ce document porte sur un **instrument de mesure**. Il ne tire aucune conclusion
> biologique ni clinique, et il ne dit pas laquelle des deux pondérations a
> raison.

## 1. Pourquoi

Les analyses 01 à 06 établissent qu'un choix de conception de
`scanpy.tl.score_genes` — tirer un groupe de témoins par **classe d'abondance
occupée** plutôt que par **gène de la liste** — déplace les scores, et qu'il
déplace assez de verdicts pour que le correctif proposé en amont
([PR #4373](https://github.com/scverse/scanpy/pull/4373)) en supprime l'essentiel.

**Ce travail ne sert à rien à qui a déjà publié.** Un lecteur qui a scoré sa
propre liste sur sa propre matrice apprend qu'un biais existe ; il n'apprend pas
s'il le touche, lui. Les seuls chiffres que nos rapports lui offrent sont des
agrégats sur 49 tissus GTEx et 160 jeux de gènes MSigDB, qui ne sont ni sa
liste ni sa matrice.

La question de ce dossier est donc : **la structure seule d'une liste sur une
matrice — sans aucun score, sans la variable de sortie, sans tirer le moindre
témoin — suffit-elle à dire si le choix du tirage risque de changer la
conclusion ?** Et si oui, avec quel taux d'erreur, annoncé et mesuré.

Si la réponse est oui, le livrable est un script autonome que n'importe qui peut
lancer sur sa matrice et sa liste. Si elle est non, c'est un résultat négatif
publiable, et il vaut mieux qu'un outil qui rassure à tort.

## 2. Ce que je sais déjà, et où je ne suis pas aveugle

L'honnêteté de ce pré-enregistrement tient à ce paragraphe, et il faut le lire
avant les seuils.

**Je ne suis pas aveugle sur le lien entre `W` et l'ampleur du biais.**
L'hypothèse K3 de l'analyse 05, déjà commitée, mesure une corrélation partielle
de Spearman de **0,637** (IC à 95 % borne basse 0,557) entre `W` et le biais `Δ`
du nul apparié, à taille contrôlée, sur 397 listes publiées. Je sais donc que `W`
est lié à **l'amplitude du déplacement**.

**Je suis aveugle sur ce que ce dossier mesure.** Les quantités ci-dessous n'ont
jamais été calculées, ni regardées, ni même approchées :

- `W` par **comparaison** — c'est-à-dire par couple (liste, tissu). Les fichiers
  commités ne portent que des `W` médians sur les tissus ou sur les grappes
  anatomiques. Or c'est la valeur par couple qui intéresse un utilisateur, qui
  n'a qu'une matrice.
- Toute relation entre `W` et le fait qu'un **verdict** change. L'analyse 05 ne
  rapporte que des comptes globaux de désaccords, jamais leur lien avec `W`.
- Tout pouvoir discriminant, toute aire sous la courbe ROC, tout seuil.

**Chiffres déjà connus, cités ici pour que personne n'ait à me croire sur
parole, et tous lus dans des fichiers commités avant ce document :** 160 jeux de
gènes, 49 tissus, 7 837 comparaisons ; sous la pondération actuelle, nul apparié
et nul uniforme sont en désaccord sur **902** comparaisons, contre **85** sous le
tirage par gène ; le verdict change entre les deux pondérations sur **666**
comparaisons sous le nul apparié et **311** sous le nul uniforme. Sur cellules
uniques, 40 jeux et 24 unités, 960 comparaisons, 44 désaccords contre 12.

**Et une attente défavorable, écrite avant de mesurer :** l'hypothèse S5 de
l'analyse 06 a été **rejetée** — `W` ajusté sur bulk prédit mal le biais en
cellules uniques, rapport médian observé/prédit 0,219 pour une bande d'acceptation
[0,75 ; 1,333]. **J'attends donc que H4 ci-dessous soit rejetée.** Si elle
l'est, l'outil ne vaudra que pour le bulk, et il devra le dire lui-même à qui le
lance sur autre chose.

## 3. L'unité, l'étiquette et le prédicteur

### L'unité

Une **comparaison** : un couple (jeu de gènes, matrice). Sur bulk, les 7 837
couples (liste, tissu) de l'analyse 05. C'est l'unité qui correspond à la
situation d'un utilisateur : une liste, une matrice.

Les comparaisons ne sont pas indépendantes — une même liste apparaît dans 49
tissus. **Tout intervalle de confiance est obtenu par rééchantillonnage des
jeux de gènes**, jamais des comparaisons, et tout découpage en parts se fait
**par jeu de gènes**. Rééchantillonner les comparaisons donnerait des
intervalles faussement étroits ; découper par comparaison laisserait la même
liste des deux côtés.

### L'étiquette

Lue dans `results/gtex/p_par_tissu05.csv`, commité le 2026-12-21, **avant ce
document**. L'étiquette ne peut donc pas dériver pendant le travail.

- **Primaire, `Y1` — « le correctif change ma conclusion » :**
  `(scanpy_p_apparie < 0,05)` diffère de `(corrige_p_apparie < 0,05)`.
  C'est la question de l'utilisateur, telle qu'il la pose : si le tirage est
  corrigé en amont, mon verdict tient-il ? Attendu : 666 positifs sur 7 837.
- **Secondaire, `Y2` — « ma conclusion dépend du nul choisi » :** sous la
  pondération actuelle, `(scanpy_p_apparie < 0,05)` diffère de
  `(scanpy_p_uniforme < 0,05)`. C'est le `D_A` de l'analyse 05. Attendu : 902.

`Y1` est primaire, et ce choix est fait **ici**, avant de mesurer quoi que ce
soit. Les résultats sur `Y2` sont publiés mais ne portent aucun verdict : les
annoncer tous les deux à égalité reviendrait à se garder deux chances.

Le seuil 0,05 n'est pas défendu comme bon : il est repris parce que c'est celui
qui décide dans la littérature que ce dossier concerne.

### Le prédicteur

`W(L, t)`, défini à la section 1 de `QUESTION-04.md` et inchangé :

    W(L, t) = (1/2) * somme_b | n_b/k - 1/B |

où `k` est le nombre de gènes de la liste présents dans la matrice, `B` le
nombre de classes d'abondance **occupées par la liste**, et `n_b` le nombre de
gènes de la liste dans la classe `b`. C'est la distance de variation totale
entre la pondération par classe de `scanpy` (poids `1/B` à chaque classe
occupée) et la pondération par gène (poids `n_b/k`).

**Ce prédicteur ne regarde jamais la variable de sortie.** Aucun score, aucun
âge, aucun tirage de témoins, aucune graine : les classes d'abondance viennent
de `permnull.scanpy_bins`, qui reproduit le découpage de `scanpy`, et le reste
est un comptage. C'est ce qui rend l'outil utilisable par quelqu'un qui ne veut
pas refaire l'analyse.

Le concurrent déclaré est **`k`, la taille de la liste**, parce qu'un
utilisateur la connaît sans rien calculer. Si `W` ne bat pas `k`, il ne sert à
rien de le calculer.

## 4. Ce que cette règle ne dira pas, même si elle marche

À écrire dans l'outil lui-même, pas seulement dans le rapport.

- Elle ne dit pas qu'une conclusion publiée est **fausse**. Elle dit qu'elle
  dépend d'un choix de conception arbitraire, dans notre dispositif, sur notre
  variable de sortie.
- Elle ne dit pas **laquelle** des deux pondérations a raison.
- Elle est calibrée sur une variable de sortie — la corrélation d'un score avec
  l'âge du donneur, en bulk GTEx — et **rien ne garantit qu'elle vaut pour une
  autre question**. C'est la limite la plus lourde, et elle ne sera pas levée
  par ce dossier.
- Elle ne couvre que `score_genes` et son héritier `score_genes_cell_cycle`.
  `Seurat` tire par gène et n'est pas concerné ; les outils sans témoins encore
  moins.

## 5. Hypothèses et règles

**H1 — `W` discrimine.** Aire sous la courbe ROC de `W` seul pour `Y1`, sur les
7 837 comparaisons. IC à 95 % par rééchantillonnage des 160 jeux de gènes,
10 000 tirages, graine 7. **Atteinte** si l'IC est entièrement au-dessus de
**0,70** ; **rejetée** s'il est entièrement au-dessous de **0,60** ;
**indéterminée** sinon. Une aire sous 0,60 voudrait dire que la structure ne
sait presque rien, et l'outil ne serait pas publié.

**H2 — une règle de décision utilisable existe.** Découpage en **5 parts par jeu
de gènes** (graine 7). Sur les quatre cinquièmes d'apprentissage, le seuil `s`
est le **plus grand `W` observé dont la sensibilité d'apprentissage atteint au
moins 0,90** — le plus grand, donc celui qui signale le moins à sensibilité
donnée ; les candidats sont les valeurs de `W` effectivement observées dans la
part d'apprentissage. Ce choix de règle
est fixé ici, et non après avoir vu les courbes. Sur le cinquième laissé de
côté, on mesure la **sensibilité** (part des comparaisons où le verdict change
qui sont signalées) et la **part signalée** (part de toutes les comparaisons
dont `W >= s`). Les cinq cinquièmes sont agrégés, IC à 95 % par
rééchantillonnage des jeux de gènes. **Atteinte** si l'IC de la sensibilité est
entièrement au-dessus de **0,80** *et* celui de la part signalée entièrement
au-dessous de **0,50** ; **rejetée** si l'un des deux IC est entièrement du
mauvais côté de son seuil ; **indéterminée** sinon.

La part signalée compte autant que la sensibilité : un outil qui signale tout
attrape tout et ne sert à rien. Le seuil de 0,50 dit qu'il doit au moins diviser
par deux le travail de vérification.

**H3 — `W` apporte quelque chose au-delà de la taille.** Différence des aires
sous la courbe, `AUROC(W) − AUROC(k)`, sur les mêmes comparaisons, par
rééchantillonnage **apparié** des jeux de gènes. **Atteinte** si l'IC à 95 % est
entièrement au-dessus de 0 ; **rejetée** s'il est entièrement au-dessous ;
**indéterminée** sinon. Publié sans verdict : l'aire d'un modèle à deux
variables `W` et `log(k)`, parce qu'un tel modèle n'est plus un outil qu'on lit
à l'œil, et que ce dossier promet un seuil, pas un ajustement.

**H4 — la règle transfère aux cellules uniques.** Le seuil `s*` est recalculé
par la même règle sur **la totalité** des 160 jeux bulk, puis appliqué tel quel
aux 960 comparaisons de l'analyse 06, avec l'étiquette `Y1` construite de la
même façon à partir des fichiers `desaccords_*.json` commités. Sensibilité, IC à
95 % par rééchantillonnage des 40 jeux de gènes. **Atteinte** si l'IC est
entièrement au-dessus de **0,80** ; **rejetée** s'il est entièrement
au-dessous ; **indéterminée** sinon. Une unité dont le `W` tombe **hors de la
plage des `W` du bulk** n'est pas extrapolée : elle est écartée, comptée et
nommée, comme l'exige la règle du dépôt qui interdit d'extrapoler une grille de
calibration. **Attente déclarée : rejetée** (section 2).

**Publié sans verdict** : la courbe ROC entière ; la distribution de `W` par
comparaison ; les résultats par collection MSigDB et par tissu ; le
comportement de la règle à d'autres seuils ; tous les résultats sur l'étiquette
secondaire `Y2` ; et le nombre de classes occupées, qui est une variable voisine
de `W` et sera publié à côté de lui.

## 6. Banc d'essai

`scripts/banc_seuils07.py`, lancé **avant** le commit de ce document, importe
les fonctions de verdict qui décideront — pas une recopie — et vérifie que les
**trois branches** de chacune des quatre règles sont atteignables, sur des
entrées fabriquées. Une règle dont une branche ne peut pas se produire n'est pas
une règle.

Le banc vérifie aussi, sur un jeu minuscule calculé à la main, que `W` vaut bien
ce que la formule dit, et que le rééchantillonnage groupe par jeu de gènes et
non par comparaison — une erreur de groupement fabriquerait des intervalles
étroits et serait invisible dans le résultat.

## 7. Conventions reprises sans modification

- Classes d'abondance : `permnull.scanpy_bins`, 25 classes, découpage par rangs
  comme `scanpy`, et non par quantiles.
- Univers de gènes : l'intersection des 49 tissus, via
  `score_signatures04.univers_et_tissus()`, pour qu'une même liste ait un `W`
  dans chaque tissu.
- Graines fixes, versions épinglées, données jamais commitées.
- Aucun chiffre tapé à la main dans le rapport : tout nombre affiché vient d'une
  clé nommée, inséré par script, et un nombre sans clé **arrête le générateur**.
- Tout garde-fou échoue quand il ne peut pas vérifier.

## 8. Limites connues d'avance

1. **Une seule variable de sortie et un seul jeu bulk.** La règle est calibrée
   sur la corrélation score/âge dans GTEx. Rien ne dit qu'elle vaut pour une
   comparaison entre groupes, une survie, ou un autre jeu.
2. **L'étiquette est binaire autour de 0,05**, donc une comparaison dont les
   deux p encadrent le seuil de très peu compte autant qu'un renversement franc.
   L'analyse 05 a déjà montré que la plupart des désaccords résiduels sont
   marginaux. La part marginale des positifs sera publiée, sans verdict.
3. **`W` dépend du découpage en classes**, donc du nombre de gènes de la matrice
   et de leur distribution. Deux matrices du même tissu peuvent donner deux `W`.
4. **Le nul apparié de ce dépôt n'est pas celui de `scanpy`** : c'est notre
   dispositif de mesure. La règle prédit un changement dans ce dispositif.
5. **Aucune relecture humaine extérieure au projet.** C'est la limite la plus
   sérieuse, elle vaut pour tout le dépôt, et ce dossier ne l'entame pas.

## 9. Règles de conduite

Rien en ligne, aucun compte créé, aucun ticket ni commentaire déposé. Aucune
conclusion clinique. Aucune affirmation sur la sénescence comme phénomène
biologique : ce travail porte sur un instrument de mesure, pas sur la biologie.
Aucun jugement sur les logiciels audités ni sur leurs auteurs. La décision de
publier ou de contribuer à une discussion publique appartient à Kévin seul.
