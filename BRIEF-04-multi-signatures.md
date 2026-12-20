# Brief — Analyse 04 : le choix du nul, propriété de la méthode ou cas particulier ?

> Brief rédigé le 2026-12-19 par la session de coordination, **avant** tout calcul et
> avant que la moindre nouvelle signature ait été téléchargée.
> À exécuter **uniquement** quand les réparations en cours sont terminées et commitées.
> Ce document n'est pas le pré-enregistrement : il dit quoi pré-enregistrer.

## 1. Pourquoi

L'analyse 02 a montré que sur 49 tissus GTEx, le choix du modèle nul fait passer
SenMayo de 2 à 25 tissus significativement associés à l'âge. Tel quel, c'est un
résultat sur **une** signature, et un relecteur répondra « peut-être que SenMayo
est simplement une mauvaise signature ».

La question qui transforme ce cas en contribution est : **est-ce une propriété de
la méthode de scoring, ou une particularité de SenMayo ?** Si c'est la méthode,
le résultat concerne toute la littérature qui score des signatures de gènes, pas
la sénescence.

## 2. La prédiction qui tranche, et elle est forte

Si le phénomène est une propriété de la méthode, alors **des listes de gènes
tirées au hasard doivent le présenter aussi**. Les signatures publiées ne doivent
rien avoir de spécial : la sensibilité au choix du nul doit s'observer sur
n'importe quelle liste de taille comparable.

C'est falsifiable dans les deux sens, et c'est le cœur de l'analyse :

- **Si les listes aléatoires montrent la même sensibilité** → le phénomène est
  méthodologique, et l'énoncé devient « la question posée par ce test n'est pas
  celle qu'on croit poser », valable pour toute signature.
- **Si seules les signatures publiées la montrent** → ce n'est pas la méthode,
  c'est quelque chose dans la façon dont ces listes sont construites (biais de
  sélection sur l'expression, par exemple), ce qui est un autre résultat,
  également intéressant, mais à énoncer différemment.
- **Si personne ne la montre après correction** → l'analyse 02 mesurait le bug
  scanpy et rien d'autre. Il faudra l'écrire ainsi.

## 3. Obligations de méthode — tirées des erreurs du 19/12

Ces quatre points ne sont pas négociables. Chacun répare une famille d'erreurs
identifiée aujourd'hui.

### 3.1 Calibrer avant de figer (le défaut le plus profond)

Aucun seuil ne doit être pré-enregistré avant que **la distribution nulle de la
statistique de test ait été caractérisée**. L'analyse 02 du dépôt voisin a figé
un seuil d'hétérogénéité de 0,15 sur une étendue max−min dont personne ne
connaissait l'espérance ; trois prédicteurs de référence le franchissent sur les
mêmes données, ce qui rend le verdict ininterprétable.

Donc, dans l'ordre : définir la statistique, simuler sa distribution sous
l'hypothèse nulle sur des listes aléatoires de taille appariée, **puis** choisir
le seuil, **puis** commiter le pré-enregistrement, **puis** regarder les
signatures publiées. Le travail de calibration est lui-même à commiter avant la
suite.

### 3.2 Pré-enregistrement dans son propre commit, avant toute donnée

`QUESTION-04.md` doit exister dans un commit qui ne contient **aucun** résultat
et aucune signature téléchargée. C'est précisément ce qui manque à l'analyse 01
et qui la rend impubliable. Le message de commit doit le dire.

### 3.3 Chaque chiffre sort d'un fichier, pas d'une console

Tout nombre destiné au rapport doit être écrit sur disque par le script qui le
produit, y compris les contrôles de concordance et les diagnostics. Plusieurs
sections des rapports actuels citent des valeurs qu'aucun fichier ne contient.

### 3.4 Le vérificateur doit vérifier la correspondance, pas l'existence

Le vérificateur actuel laisse passer des nombres inventés parce qu'il contrôle
qu'une valeur existe quelque part dans les résultats, jamais qu'elle correspond
à la bonne grandeur. Porter le contrôle négatif chiffré du dépôt `bench-structures`
avant d'écrire la moindre ligne de rapport, et ne plus écrire « vérifié
automatiquement » tant qu'il n'est pas en place.

## 4. Périmètre

**Données** : GTEx uniquement, celles déjà sur disque. Aucun nouveau téléchargement
de cohorte. Les 49 tissus et les 948 sujets de l'analyse 02, sans modification de
l'ensemble retenu.

**Signatures** : plusieurs signatures publiées de sénescence ou de vieillissement,
de tailles variées. SenMayo sert de point de comparaison puisqu'il est déjà
caractérisé. Pour chaque autre signature, **vérifier la source primaire
soi-même** — article, identifiant de collection, liste de gènes — et consigner
la provenance dans un fichier, comme l'analyse 02 l'a fait. Ne reprendre aucune
composition de liste depuis un résumé, une page secondaire ou ma propre
description : quatre erreurs de la journée viennent exactement de là. Si une
signature ne peut pas être sourcée proprement, l'écarter et le dire.

**Comparateurs obligatoires** : listes aléatoires de taille appariée (le test
central de la section 2), et le même dispositif sous la pondération corrigée de
la PR scanpy #4373. Sans ce second volet, l'analyse mesure le bug connu.

**Multiplicité** : la règle de correction doit être fixée dans le
pré-enregistrement, en tenant compte des trois axes (tissus, signatures, nuls) et
de la non-indépendance des tissus — 13 régions cérébrales et les mêmes sujets.
L'analyse 02 invoque cette non-indépendance pour relativiser son FDR mais pas
pour ses autres p-values ; ne pas reproduire cette asymétrie.

## 5. Avant de déclarer le rapport fini

Une **relecture adverse** par un agent à qui l'on ne dit ni les conclusions
espérées ni les hypothèses, avec pour consigne d'attaquer. C'est l'étape qui a le
mieux fonctionné le 19/12 : en une passe, elle a trouvé davantage que plusieurs
heures de relecture par la session de coordination, qui avait co-conçu les
analyses et ne pouvait donc pas les relire d'un œil neuf. Traiter ses reproches
avant publication, pas après.

## 6. Interdits

Rien en ligne, aucun compte créé, aucun ticket ni commentaire déposé. Aucune
conclusion clinique. Aucune affirmation sur la sénescence comme phénomène
biologique : ce travail porte sur un instrument de mesure, pas sur la biologie.
La décision de publier ou de contribuer à une discussion publique appartient à
Kévin seul.
