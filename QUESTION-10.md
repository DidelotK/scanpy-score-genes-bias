# Question 10 — que donnent, sur les mêmes données, quatre façons d'apparier un fond sur l'abondance ?

> Pré-enregistrement. Écrit **avant** le premier calcul sur données réelles des
> quantités qu'il mesure. Les seuils sont fixés ici et ne bougeront pas. Les
> amendements sont ajoutés **en fin de fichier**, datés, jamais par
> modification en place. Trois issues partout : `atteinte`, `rejetee`,
> `indeterminee`.
>
> Ce document porte sur un **instrument de mesure**. Il ne tire aucune
> conclusion biologique ni clinique, il ne dit pas laquelle des quatre
> pondérations a raison, et **il ne classe pas des logiciels par qualité** —
> voir la section 4, qui est la plus importante de ce fichier.

## 1. Pourquoi

Le dépôt frère `audit-scoring` a **classé onze outils de scoring par lecture de
code**, citations à l'appui (`audit-scoring/rapport-01-audit-scoring.md`). Sa
grille range `scanpy.tl.score_genes` en classe **A** — la contribution d'une
classe d'abondance au score ne dépend pas du nombre de gènes de la liste
qu'elle porte — et `Seurat::AddModuleScore`, la
[PR scverse/scanpy#4373](https://github.com/scverse/scanpy/pull/4373) et
`pegasus.calc_signature_score` en classe **B** — cette contribution croît avec
ce nombre.

**Ce classement est une lecture de code, et personne n'a mesuré ce que ces
conceptions donnent sur les mêmes données, avec les mêmes listes.** Une lecture
de code dit ce qu'un programme fait ; elle ne dit pas de combien deux
programmes diffèrent quand on les lance. Les quatre entrées ci-dessus sont
celles pour lesquelles la question se pose, parce que ce sont les quatre qui
constituent un **fond apparié sur l'abondance** : c'est l'axe même que la grille
découpe.

La question de ce dossier est donc : **la classification A/B, établie par
lecture de code, se retrouve-t-elle dans les scores que ces quatre conceptions
produisent sur une même matrice avec une même liste ?**

Un résultat négatif — la classification ne prédit pas le regroupement mesuré —
est publiable tel quel, et il vaudrait mieux qu'un classement qu'on croirait
prédictif sans l'avoir vérifié.

## 2. Ce que je sais déjà, et où je ne suis pas aveugle

L'honnêteté de ce pré-enregistrement tient à ce paragraphe, et il faut le lire
avant les seuils. **Je ne suis pas aveugle, et sur un point je le suis si peu
que l'hypothèse concernée a été rétrogradée de primaire à secondaire.**

**J'ai lu le classement d'`audit-scoring` avant d'écrire ce document**, section
par section, y compris la citation de code de `pegasus` et la justification de
son passage de C à B. J'ai donc écrit la quatrième implémentation en sachant ce
que sa lecture de code prédit.

**J'ai lu `rapport-03-variantes.md` et `QUESTION-03.md`**, qui comparent déjà
trois des quatre pondérations — `bin`, `gene`, `seurat` — sur GTEx. J'en connais
le résultat : les trois donnent *pratiquement le même score observé*, la
corrélation des `ρ` par tissu valant 0,9824 entre `bin` et `gene`, 0,9827 entre
`bin` et `seurat`, et **0,9989 entre `gene` et `seurat`**. Ces trois nombres
sont dans `results/gtex/accord_variantes.json`, commité bien avant ce document.

**Ce dernier nombre me retire l'essentiel de l'aveuglement sur le
regroupement.** Que `gene` et `seurat` s'accordent mieux entre eux qu'avec
`bin` est déjà visible dans un fichier commité, sur le support bulk, pour trois
des quatre dessins. L'hypothèse qui mesure ce regroupement est donc **H3,
secondaire**, et non primaire : l'annoncer comme la découverte du dossier
reviendrait à redécouvrir un fichier du dépôt.

**Ce sur quoi je suis réellement aveugle :**

- **Où tombe `pegasus`.** Aucun fichier de ce dépôt ne contient le moindre
  score de `pegasus`. La quatrième implémentation est écrite pour ce dossier.
  `pegasus` ne tire aucun témoin, découpe par quantiles et non par rangs,
  divise par un écart type de classe : rien ne dit d'avance que l'axe de la
  pondération l'emporte sur ces trois différences de réglage. C'est **H1,
  primaire**.
- **L'accord entre vecteurs de scores par cellule.** Les nombres connus
  ci-dessus sont des corrélations *de `ρ` par tissu*, agrégées sur 49 tissus en
  bulk. La grandeur mesurée ici est l'accord entre deux vecteurs de scores
  **cellule par cellule**, dans une unité de cellules uniques. Ce n'est pas la
  même grandeur, et elle n'a jamais été calculée.
- **Le bruit du tirage lui-même**, mesuré sur ce support. C'est **H2**, et il
  décide si les écarts mesurés veulent dire quoi que ce soit.

**Une attente défavorable, écrite avant de mesurer :** sachant que les trois
premiers dessins donnent *pratiquement le même score observé*, j'attends des
accords très élevés et des écarts petits en valeur absolue. **Le risque le plus
sérieux est donc que H1 et H2 tombent `indeterminee`** faute d'écart dépassant
le plancher de matérialité fixé plus bas, et il n'y aura aucun rattrapage : le
plancher est fixé ici.

## 3. L'unité, le mesurande, et les quatre dessins

### L'unité

Un **couple (jeu de gènes, unité cellulaire)** : une liste, une matrice. C'est
la situation d'un utilisateur, et c'est l'unité de l'analyse 06.

Les 24 unités sont les matrices déjà en cache sous `results/sc06/unites/*.npz`,
construites et commitées par l'analyse 06. Les 40 jeux de gènes sont **ceux de
l'analyse 06**, repris de `results/gtex/echantillon05.json` (tirage au sort de
graine 5, pré-enregistré avant l'analyse 05) dans le même ordre alterné par
collection, avec la même règle d'inclusion `30 ≤ k ≤ 500`. **Aucune sélection
nouvelle n'est faite ici** : les listes écartées par la règle de taille sont
comptées et nommées dans le résultat.

Soit 24 × 40 = 960 couples. Les couples ne sont pas indépendants : une même
liste revient dans les 24 unités. **Tout intervalle de confiance est obtenu par
rééchantillonnage des 40 jeux de gènes**, jamais des couples. Rééchantillonner
les couples donnerait des intervalles faussement étroits, et le banc d'essai de
la section 6 le vérifie.

Le support est choisi parce que c'est **le moins coûteux qui réponde à la
question** : les matrices sont déjà sur disque, et la mesure ne demande ni nul
par permutation, ni p-value, ni GPU.

### Le mesurande

Pour un couple et une paire de dessins, le **ρ de Spearman entre les deux
vecteurs de scores par cellule** (1 500 cellules). De rang, parce que les
quatre dessins ne rendent pas la même grandeur : `pegasus` rend un z standardisé
par classe, les trois autres une différence de moyennes. Les comparer en valeur
n'aurait aucun sens ; les comparer en rang en a, et c'est ce qu'un utilisateur
voit quand il trie ses cellules.

Un ρ indéfini — vecteur de scores constant — **n'est jamais remplacé par 0**.
Le couple concerné est écarté, compté et nommé. **Si plus de 5 % des couples
sont écartés, l'analyse s'arrête** au lieu de rapporter une mesure sur ce qui
reste.

### Les quatre dessins, avec les réglages par défaut de leur outil

| Clé | Outil | Témoins | Réglages | Classe `audit-scoring` |
|---|---|---|---|---|
| `bin` | `scanpy.tl.score_genes` | `ctrl_size` gènes par **classe occupée**, union, moyenne plate | 25 classes par rangs, `ctrl_size = 50`, liste exclue | **A** |
| `gene` | PR #4373 `ctrl_per_gene` | un jeu par **gène**, chaque gène pesant autant | 25 classes par rangs, `ctrl_size = 50`, liste exclue | **B** |
| `seurat` | `Seurat::AddModuleScore` | un jeu par gène, mis en commun puis **dédupliqué** | 24 classes, `ctrl = 100`, liste **non** exclue | **B** |
| `pegasus` | `pegasus.calc_signature_score` | **aucun tirage** : le fond d'une classe est la moyenne sur **tous** ses gènes, appliquée **gène par gène** | 50 classes par **quantiles**, standardisation par écart type de classe, liste non exclue | **B** |

Les trois premiers sont **importés** de `ctrlvariants.control_weights`
(variantes `"bin"`, `"gene"`, `"seurat"`) avec les réglages déjà fixés par
`calib_artefact04.PONDERATIONS` et `analyze_gtex_variants` : rien n'est recopié,
rien n'est modifié.

**Le quatrième est une réimplémentation de la *logique* de `pegasus`, et non son
code**, exactement comme ce dépôt réimplémente la logique de la PR #4373. Ce
point sera écrit partout où un résultat de `pegasus` est présenté. Les deux
lignes de source qui fixent la règle, vérifiées dans l'archive
`pegasuspy-1.10.2` avant d'écrire une ligne, sont citées dans le code :

- `pegasus/tools/signature_score.py` ligne 65 — l'indexation
  `data.var["bins"].cat.codes[idx]` porte sur **les gènes de la liste**, puis la
  moyenne est prise sur ces gènes ;
- `ext_modules/fast_utils.pyx` lignes 291 à 306 — `calc_sig_background_dense`
  accumule le fond sur **tous** les gènes de chaque classe et divise par
  `bin_count`, sans aucun tirage.

La description qu'en donne la section 3 du rapport 01 d'`audit-scoring` est donc
confirmée, et deux détails qu'elle ne mentionne pas sont relevés ici : le
découpage est `pd.qcut`, donc des quantiles, et le fond est **divisé** par un
écart type de classe quand `standardize=True`, ce qui est le défaut.

### Les trois outils sans témoins sont hors périmètre, et voici pourquoi

`UCell`, `AUCell` et `singscore` — la classe **D** de l'audit — ne constituent
aucun ensemble de gènes témoins : leurs scores reposent sur des rangs internes
normalisés par des bornes calculées analytiquement. **La question de ce dossier
ne peut pas se poser pour eux** : il n'y a pas de fond apparié sur l'abondance
dont on pourrait comparer la pondération. Ils ne sont pas écartés parce qu'ils
feraient moins bien ni mieux, et **ce n'est pas un mérite qu'on leur attribue**.
Ils ne font pas la chose en cause, voilà tout. Les trois outils de classe **C**
— `gseapy`, `GSVA`, `decoupler` — sont hors périmètre pour la même raison : leur
fond est uniforme, non apparié sur l'abondance.

## 4. Ce que je refuse de conclure

Ce dossier produira un tableau à quatre colonnes portant quatre noms de
logiciels et des nombres à côté. **Il ressemblera à un classement de qualité, ce
que ce projet s'interdit.** Je l'écris avant de mesurer pour n'avoir pas à le
plaider après.

- **Il ne dira pas qu'une des quatre pondérations est la bonne.** La question de
  savoir laquelle est conforme à Tirosh et al. 2016 est ouverte chez les
  mainteneurs de `scanpy` depuis le 28/09/2026 et ne sera pas tranchée ici.
- **Il ne dira pas qu'un outil est meilleur, plus juste, plus fiable ou mieux
  écrit qu'un autre**, ni rien sur leurs auteurs. Un accord élevé entre deux
  dessins n'est pas une recommandation ; un accord faible n'est pas un reproche.
- **Il ne dira pas qu'un résultat publié avec l'un de ces outils est faux.**
  Il dira qu'un score dépend d'un choix de conception, dans notre dispositif,
  sur notre mesurande.
- **Il ne dira pas que `pegasus` ou `Seurat` sont « corrects » parce qu'ils
  pondèrent par gène.** La classe B n'est pas une note : c'est la description
  d'un mécanisme.
- **Il ne dira rien sur la sénescence ni sur aucun phénomène biologique.** Les
  jeux de gènes servent de sondes à un instrument de mesure.
- **Il ne dira pas que les outils hors périmètre sont à l'abri de quoi que ce
  soit.** Ils sont hors périmètre d'une question, pas d'un jugement.

## 5. Hypothèses et règles

Le **plancher de matérialité** est fixé à **0,01 en ρ de Spearman**. C'est le
plus petit écart d'accord que ce dossier consent à appeler quelque chose. Il est
choisi ici, avant toute mesure, et il ne bougera pas.

Dans tout ce qui suit, l'IC est à 95 %, par rééchantillonnage des **40 jeux de
gènes**, 10 000 tirages, graine 10, sur la **médiane** de la grandeur par couple.

**H1 — primaire — `pegasus`, qui ne tire aucun témoin, se range du côté du
tirage par gène.** Grandeur par couple :

    Δ1 = ρ(gene, pegasus) − ρ(bin, pegasus)

**Atteinte** si l'IC est entièrement au-dessus de **+0,01** ; **rejetée** s'il
est entièrement au-dessous de **−0,01** ; **indéterminée** sinon. Une bande
morte des deux côtés, parce que la prédiction de l'audit est une prédiction de
signe et qu'un écart plus petit que le plancher ne la confirme pas.

C'est l'hypothèse primaire, et ce choix est fait **ici** : c'est la seule des
trois sur laquelle aucun fichier du dépôt ne m'a déjà renseigné.

**H2 — l'écart entre pondération par classe et tirage par gène dépasse le bruit
du tirage lui-même.** Les témoins sont tirés au sort : deux exécutions d'un même
dessin avec deux graines ne donnent déjà pas le même score. Comparer deux
dessins sans mesurer ce bruit mélangerait l'effet du choix de conception et
l'aléa. Grandeur par couple, avec deux graines fixes (101 et 102) :

    Δ2 = [ρ(bin g101, bin g102) + ρ(gene g101, gene g102)] / 2 − ρ(bin, gene)

**Atteinte** si l'IC est entièrement au-dessus de **+0,01** ; **rejetée** s'il
est entièrement au-dessous de **0** ; **indéterminée** sinon. Rejetée veut dire
ici que le choix de conception déplace *moins* le score que ne le fait le
hasard du tirage — un résultat parfaitement publiable, et qui réduirait la
portée pratique de tout le dossier.

`pegasus` ne tire rien : son bruit de tirage est **exactement 0** par
construction, et cette valeur sera publiée comme telle plutôt que mesurée.

**H3 — secondaire — les trois pondérations par gène se regroupent.** Pour chaque
dessin `d` de la classe B, `a_in(d)` est son accord moyen avec les deux autres
de la classe B, et `a_out(d)` son accord avec `bin`. Grandeur par couple :

    Δ3 = min sur d dans {gene, seurat, pegasus} de [ a_in(d) − a_out(d) ]

Le **minimum**, parce que la prédiction de l'audit porte sur les trois et non
sur le meilleur. **Atteinte** si l'IC est entièrement au-dessus de **0** ;
**rejetée** s'il est entièrement au-dessous de **0** ; **indéterminée** sinon.
Pas de bande morte ici : la section 2 montre que je connais déjà le signe pour
deux des trois dessins, donc cette hypothèse ne teste plus grand-chose et son
seuil n'a pas à être exigeant. **Elle est secondaire et ne porte aucune part du
résultat du dossier.**

**Publié sans verdict** : les six accords deux à deux et leur étendue ; les
trois niveaux de bruit de tirage ; la répartition par unité cellulaire et par
collection MSigDB ; `W` et le nombre de classes occupées de chaque couple ; et
surtout le **contrôle de confusion** décrit ci-dessous.

### Le contrôle de confusion, publié sans verdict

`pegasus` diffère de la PR #4373 par **quatre choses à la fois** : la
pondération par gène y est obtenue sans tirage, le découpage est par quantiles
et non par rangs, il y a 50 classes et non 25, et le fond est divisé par un
écart type de classe. Si H1 est atteinte, **rien ne dira que c'est la
pondération qui en est la cause** plutôt que l'un des trois autres réglages.

Un cinquième dessin est donc calculé et publié **sans verdict** :
`pegasus_reglages_scanpy`, la même logique de pondération appliquée avec le
découpage de `scanpy` (25 classes par rangs) et sans standardisation. Son accord
avec `gene`, avec `bin` et avec `pegasus` permet de voir combien du résultat
tient à l'axe mesuré. Il ne porte aucun verdict parce qu'il n'est l'outil de
personne : c'est un intermédiaire de diagnostic.

## 6. Banc d'essai

`scripts/banc_seuils10.py`, lancé **avant l'écriture de ce document** et
rejouable, importe les fonctions de verdict qui décideront — pas une recopie —
et vérifie que les **trois branches** de chacune des trois règles sont
atteignables, sur des entrées fabriquées.

Il vérifie aussi cinq choses qu'un résultat ne montrerait pas :

1. que la réimplémentation vectorisée de la logique de `pegasus` retombe, à
   10⁻¹⁰ près, sur une **transcription ligne à ligne du code cité**, écrite
   séparément, en boucles Python sans `numpy`, pour `standardize` vrai et faux ;
2. que les quatre dessins ont bien la propriété qui les distingue : sur un
   univers fabriqué où la liste met cinq gènes dans une classe et un seul dans
   une autre, la classe à cinq gènes pèse **une** fois sous `bin`, **cinq** fois
   sous `gene`, **cinq sixièmes du fond** sous `pegasus`, et strictement plus
   mais moins de cinq fois sous `seurat` — la déduplication écrasant une partie
   de la pondération, ce qu'`audit-scoring` signale déjà ;
3. que `accord` rend `nan`, et jamais 0, quand il ne peut pas conclure ;
4. que le rééchantillonnage groupe par **jeu de gènes** et non par couple : un
   seul jeu doit donner un intervalle dégénéré ;
5. que les garde-fous **arrêtent** au lieu de se rabattre — un IC portant un
   `nan` ne rend aucun verdict, une médiane sur des `nan` ne rend pas un nombre,
   et la mesure refuse de tourner si ce pré-enregistrement est absent du disque.

Le banc a été **éprouvé en le sabotant** : six fautes injectées une à une dans
une copie du module de mesure, dont l'injection du défaut audité lui-même dans
la réimplémentation de `pegasus`. Les six sont refusées, et le résultat est
rapporté dans le rapport.

## 7. Conventions reprises sans modification

- Classes d'abondance de `scanpy`, `Seurat` et de la PR : `permnull.scanpy_bins`
  (`rank // n_items`, et non des quantiles).
- Pondérations : `ctrlvariants.control_weights` et `scores_weighted`, importées.
- Unités cellulaires et jeux de gènes : ceux de l'analyse 06, sans nouvelle
  sélection.
- Graines fixes : 10 pour le rééchantillonnage, 101 et 102 pour le contrôle de
  bruit. Données jamais commitées.
- Aucun chiffre tapé à la main dans le rapport : tout nombre affiché vient d'une
  clé nommée, inséré par script, et un nombre sans clé **arrête le générateur**.
  Le vérificateur refait la mise en forme par une **seconde implémentation
  écrite séparément** et rejoue un contrôle négatif.
- Tout garde-fou échoue quand il ne peut pas vérifier. Jamais de repli sur un
  critère plus faible.

### Une entorse à la discipline du dépôt, déclarée

Le dépôt exige que le pré-enregistrement soit **commité** avant le premier
calcul. L'agent qui écrit ce document n'a pas le droit de commiter ni de faire
`git add` : la consigne de sa tâche le lui interdit explicitement. Le commit
appartient donc à Kévin.

Le palliatif, qui ne vaut pas un commit et n'est pas présenté comme tel : le
script de mesure calcule le **sha256 de ce fichier** avant de produire le
moindre chiffre, l'écrit dans `results/dessins10.json`, et `verifie_rapport10.py`
**s'arrête** si l'empreinte enregistrée ne correspond plus au fichier sur
disque. Cela atteste que les seuils n'ont pas bougé entre la mesure et le
rapport ; cela n'atteste pas qu'ils aient été fixés avant la mesure, ce dont
seul l'historique git peut témoigner.

## 8. Limites connues d'avance

1. **Un seul support et une seule famille de matrices.** 24 unités de cellules
   uniques, 1 500 cellules chacune, issues d'un même atlas. Rien ne dit que les
   accords mesurés valent en bulk, où le dépôt a déjà mesuré *d'autres*
   grandeurs sur les trois premiers dessins.
2. **Le mesurande est un accord de rangs, pas un verdict.** Ce dossier ne dit
   pas si une conclusion bascule — c'est l'objet des analyses 03, 05 et 06 — mais
   de combien deux vecteurs de scores diffèrent. Un accord de 0,99 peut très
   bien aller avec des p-values de part et d'autre de 0,05.
3. **Quatre réglages varient en même temps que la pondération** pour `pegasus`,
   et deux pour `seurat` (`nbin`, `ctrl`, non-exclusion de la liste). Le
   contrôle de confusion de la section 5 éclaire ce point mais ne le lève pas.
   **C'est la limite la plus lourde, et elle ne sera pas levée par ce dossier.**
4. **La réimplémentation de `pegasus` reste en float64**, là où `pegasus`
   calcule son fond en float32 et rend un float32. L'écart est négligeable
   devant ce qui est mesuré, mais il existe, et les scores ne sont donc pas
   ceux que `pegasus` imprimerait au bit près.
5. **`pegasus` n'est pas exécuté.** Sa logique est réimplémentée depuis deux
   citations de code vérifiées dans l'archive source. Une erreur de lecture de
   ces lignes ne serait rattrapée par aucun test du banc, qui compare la version
   vectorisée à une transcription faite par **le même lecteur**.
6. **Aucune relecture humaine extérieure au projet.** C'est la limite la plus
   sérieuse, elle vaut pour tout le dépôt, et ce dossier ne l'entame pas.

## 9. Règles de conduite

Rien en ligne, aucun compte créé, aucun ticket ni commentaire déposé. Aucune
conclusion clinique. Aucune affirmation sur la sénescence comme phénomène
biologique : ce travail porte sur un instrument de mesure, pas sur la biologie.
**Aucun jugement sur les logiciels audités ni sur leurs auteurs** — voir la
section 4. La décision de publier ou de contribuer à une discussion publique
appartient à Kévin seul.
