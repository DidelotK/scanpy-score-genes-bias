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
prédit mal, et c'est la taille de la liste qui porte l'essentiel de la relation. Les
signatures publiées se trouvent presque toutes dans la queue haute de `W` — mais ce
constat compare des listes curées à un tirage uniforme, ce qui est beaucoup plus faible
que ce que le pré-enregistrement laissait entendre. Enfin, la relation H1 est mesurée
sur une plage de `W` **construite, pas rencontrée**, et sur des listes **choisies par
décile**, pas tirées au hasard. À structure égale, aucune signature publiée ne se distingue
des listes aléatoires, mais le test n'aurait vu qu'un écart de l'ordre du simple au double.
La correction proposée réduit fortement les désaccords entre les deux nuls sans les annuler,
et ceux qui restent sont des franchissements de seuil.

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

H2 demande si une signature publiée, à `W` et `k` donnés, subit le même artefact qu'une
liste aléatoire de mêmes `W` et `k`.

<!--T5-->

**Le verdict est « atteinte » pour les treize signatures, et c'est une preuve faible.** Le
pré-enregistrement l'annonçait : la marge est auto-échelonnée sur la dispersion des listes
appariées, faute d'autre référence. La dernière table du tableau 5 dit combien elle est
large. Pour être rejetée, une signature aurait dû subir, selon le cas, un artefact inférieur
à une fraction comprise entre 0,16 et 0,64 de la médiane de ses appariées, ou supérieur à
1,36 à 2,40 fois cette médiane. **H2 écarte donc une différence de l'ordre du simple au
double, pas une différence de quelques dizaines de pour cent.**

**Aucun penchant d'ensemble n'apparaît**, et cette lecture-là est faite après coup : les
signatures se répartissent de part et d'autre de la médiane de leurs appariées, avec un rang
moyen voisin du milieu. Treize signatures dont plusieurs s'incluent ne permettent pas d'en
dire davantage.

**La vérification exigée par la correction 2 donne tort à son soupçon, dans un sens
seulement.** C2.2 craignait que la clause de marge ne contraigne rien. C'est à peu près vrai
du côté haut, où la bande empirique dépasse 1,5 écart-type pour douze signatures sur treize.
C'est faux du côté bas : les `Δ` appariés sont dissymétriques, le bord bas de la bande est à
moins de 1,5 écart-type pour onze signatures sur treize, et c'est la marge qui y décide. Elle
y rend le rejet plus difficile encore.

**À `W` et `k` fixés, l'artefact varie encore beaucoup.** Entre listes appariées à une même
signature, le 95ᵉ centile de `Δ` vaut de 2,0 à 4,9 fois le 5ᵉ. `W` et `k` ne suffisent donc
pas à prévoir l'artefact d'une liste *particulière* : ils décrivent une tendance. Cette
observation est faite après coup, sa cause n'a pas été cherchée, et la part due au bruit de
mesure de `Δ` n'a pas été séparée du reste.

**Les listes appariées sont tirées avec une structure choisie, et il a fallu les changer
pour que H2 soit éprouvable.** Elles étaient d'abord tirées uniformément ; or pour
plusieurs des signatures retenues, le bord bas de la bande de `W` exigée est au-dessus du
maximum qu'un tirage uniforme atteint. Pour celles-là, aucune liste appariée n'existait et
H2 serait sortie « indéterminée » — d'autant plus sûrement que H3 réussit sur la
signature. Les deux hypothèses s'asphyxiaient mutuellement. Les candidates sont désormais
tirées autour d'une classe d'abondance centrale, comme le vivier forcé de la calibration.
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
l'avait établi pour SenMayo seule.

<!--T7-->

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
4. **À structure égale, aucune des treize signatures publiées ne se distingue des listes
   aléatoires**, à la précision du test près, qui est grossière : il n'exclut qu'un écart de
   l'ordre du simple au double.
5. **La correction réduit d'un facteur cinq environ les tissus où le choix du nul change la
   conclusion, sans les annuler.** Les désaccords restants opposent des p-values voisines, de
   part et d'autre du seuil. Ce second point a été examiné après coup.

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
   comme travail distinct**, pré-enregistré depuis dans
   [`QUESTION-05.md`](QUESTION-05.md).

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
12. **H2 n'est pas un test puissant**, et son « atteinte » n'est pas une preuve d'identité :
    la section 6 chiffre l'écart qu'elle aurait laissé passer.
13. **Des durées citées par l'amendement 1 ne sont dans aucun fichier.** La calibration ne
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
.venv\Scripts\python.exe -I scripts/score_signatures04.py --phase H2
.venv\Scripts\python.exe -I scripts/score_signatures04.py --phase H4
.venv\Scripts\python.exe -I scripts/tables04.py            # tableaux de ce rapport
.venv\Scripts\python.exe -I scripts/assemble04.py          # insertion des tableaux
.venv\Scripts\python.exe -I scripts/verifie_rapport04.py   # contrôle des chiffres
```

**Relecture adverse obligatoire avant de déclarer ce rapport fini** (obligation 8.5), par
un agent à qui l'on ne dit ni les conclusions espérées ni les hypothèses, avec
l'historique git comme outil d'attaque. Elle n'a pas encore eu lieu sur cette version.
