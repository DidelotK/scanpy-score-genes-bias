# Analyse 04 — L'ampleur de l'artefact de pondération est-elle prévisible à partir de la seule structure d'une liste de gènes ?

> **Fichier source.** Ce fichier contient la prose ; les tableaux y sont insérés par
> `scripts/assemble04.py`, qui produit `rapport-04-structure-artefact.md`. C'est ce
> dernier qui se lit et se cite. Ne pas recopier un tableau ici à la main.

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

<!--T1-->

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

<!--T2-->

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

<!--T3-->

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

<!--T4-->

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

<!--T5-->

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

<!--T8-->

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

<!--T6-->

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

<!--T7-->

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

<!--T9-->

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
