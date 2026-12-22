# Relecture adverse du 22 décembre 2026 — constats, sans correction

Ce fichier consigne les constats d'une relecture adverse menée le 22 décembre 2026 au soir sur les
rapports 01, 02 et 03. **Aucune correction n'a été apportée au dépôt.** Les constats sont écrits
avant toute réparation, pour que l'ordre des opérations reste vérifiable.

Ceux des rapports 04 et 05 figurent en fin de fichier. Ceux du rapport 06 sont consignés à part,
dans l'amendement 3 de `QUESTION-06.md` (commit `09479cd`, non poussé), parce que ce rapport
dispose de son propre registre d'amendements datés.

**Le constat le plus grave du rapport 06, vérifié indépendamment ici** : son paragraphe 5 affirme
« les deux intervalles se recouvrent » là où `results/sc06/verdicts06.json` donne
[0,1333 ; 0,4722] pour les cellules uniques et [0,0727 ; 0,1197] pour le bulk, qui sont
**disjoints**. L'intervalle du bulk n'est imprimé nulle part dans le rapport : le lecteur ne peut
pas vérifier ce qu'on lui demande d'accepter. La phrase conclut dans le sens prudent, ce qui est
la signature de cette classe de défaut — elle ne survend rien, elle énonce simplement une chose
fausse.

## Pourquoi cette relecture a eu lieu

Une relecture adverse du dépôt `audit-scoring` (non publié) y a trouvé un tableau ne montrant les
résultats que pour deux jeux de données sur quatre — les deux où le résultat gênait le moins la
phrase qui suivait. Chaque chiffre affiché était exact et re-dérivable depuis sa clé. Rien n'était
faux : il manquait la moitié du tableau.

Le vérificateur de ce dépôt contrôle que chaque nombre publié provient d'une clé de fichier de
résultats. Il ne peut pas voir cette classe de défaut, puisqu'elle ne contient aucun chiffre faux.
La relecture a donc porté uniquement sur ce qu'il ne sait pas voir : un sous-ensemble montré sans
règle écrite, une arithmétique faite en prose, un en-tête recouvrant deux grandeurs, une
affirmation d'ordre des opérations non vérifiable.

Les trois rapports relus portent déjà, à plusieurs endroits, la mise en garde sur ce que le
vérificateur ne sait pas voir. La classe de défaut y était donc nommée comme risque résiduel avant
cette relecture.

## Constat vérifié indépendamment, et le plus sérieux

### A. L'antériorité des amendements est démentie par git

`rapport-01-replication.md`, lignes 11–12 : « les amendements **A1 à A5** figuraient déjà dans
cette première version » (le commit `f0cdaef`, 19 décembre, 17:44).

Vérification faite directement dans l'historique : `git show f0cdaef:QUESTION.md` ne contient que
**A1 à A4**. A5 apparaît douze minutes plus tard, dans `11695db` (17:56), dont le message est
« Corrige le titre de la figure 2 et declare la regle de decision ajoutee » et qui modifie
simultanément `QUESTION.md` (+25 lignes), `results/resultats.json`, `scripts/analyze.py` et une
figure.

Pourquoi cela compte plus que les autres constats. A5 est la **règle de décision conservatrice**,
celle qui conduit le verdict du rapport à INDÉCIDABLE. L'encadré la présente comme contemporaine du
protocole initial, alors que git la date d'après le premier jeu de résultats et dans le même commit
que leur modification. L'argument de probité principal de ce dépôt est chronologique : un énoncé de
chronologie que l'historique dément pèse donc davantage qu'une erreur de calcul, et il est dans le
sens qui arrange.

À verser au dossier : l'encadré où figure cette phrase est lui-même un auto-constat de
non-antériorité, c'est-à-dire que le rapport y reconnaît déjà que son protocole n'a pas précédé ses
résultats. Le défaut porte sur l'étendue annoncée de ce qui précédait, pas sur une dissimulation du
problème.

## Autres constats étayés, non revérifiés un à un

Rapportés tels que la relecture les a étayés, avec fichier et ligne. Chacun demande une
vérification propre avant correction.

- **Le chiffre cité ne désigne pas la grandeur dont parle la phrase**
  (`rapport-01-replication.md` 192–195). Le paragraphe traite du score **secondaire** mais
  justifie son cas par une moyenne de nul qui est celle du score **primaire** (−0,140,
  `null_matched_mean_rho`). La valeur correspondant au score secondaire existe dans le même
  fichier (`null_matched_sec_mean_rho` = −0,2406) et n'est affichée nulle part. L'en-tête du
  tableau 4.3 ne dit pas non plus qu'il ne porte que sur le nul primaire.
- **La demi-table absente est celle qui gênerait l'explication**
  (`rapport-01-replication.md` 217–221 et 235–244). Le tableau donne le nul **apparié** ; la
  colonne symétrique du nul **uniforme** existe dans `results/resultats.json` et n'apparaît pas.
  Le texte attribue l'élargissement au caractère co-régulé et abondant de la liste de gènes ;
  les valeurs non montrées indiquent que le nul non apparié est tout aussi large, et plus large
  dans deux jeux sur trois. L'explication avancée n'est pas départageable de l'observation tant
  que cette colonne manque.
- **« Trois choses » pour quatre items énumérés** (`rapport-03-variantes.md` 104 et 277–280).
  L'énumération qui suit en compte quatre, et le tableau du paragraphe 2 montre bien quatre
  réglages qui diffèrent. Aucun verdict n'en dépend, mais le compte sous-estime les confusions
  dont le paragraphe 6 s'interdit ensuite de conclure.
- **« Un facteur qui peut dépasser 5 » qu'aucun chiffre affiché n'atteint**
  (`rapport-01-replication.md` 264–265). Les trois rapports énumérés juste avant valent 2,85,
  3,09 et 1,13. Le facteur d'environ 1 500 cité plus haut porte sur une autre comparaison,
  explicitement distincte.
- **Antériorité annoncée plus large que ce que git montre** (`rapport-02-gtex.md` 30–32). Le
  commit du protocole contient aussi deux scripts, et surtout 24 lignes ont été ajoutées au
  protocole **dans le commit même des résultats** : c'est l'amendement A1, qui corrige la
  spécification du nul uniforme, l'un des deux objets comparés par deux hypothèses. Le rapport
  mentionne A1 mais sans dire qu'il a été versionné avec les résultats.

## Constats mineurs, à arbitrer

- **`rapport-02-gtex.md` 150–157** : trois tissus montrés comme ayant une corrélation
  « pratiquement nulle », sans que l'expression soit définie ni qu'une règle de sélection soit
  écrite. Un quatrième candidat (Kidney - Cortex, ρ = +0,108) n'est pas montré, et c'est le seul
  des quatre dont la moyenne de nul soit centrée, donc le seul que le mécanisme exposé ensuite
  n'explique pas. Le seuil implicite tombe exactement là où ce contre-exemple est exclu. Le
  chiffre est repris plus loin sous la forme prudente « au moins 3 tissus sur 49 ».
- **`rapport-03-variantes.md` 157–159** : une universalité affirmée mais étayée par une médiane,
  alors que le compte par tissu existe dans les résultats (45 tissus, pas 49) et n'est pas
  affiché. La formulation est ambiguë et peut se lire comme trivialement vraie.
- **`rapport-02-gtex.md` 9–11** : « le décalage du nul **disparaît** dans 49 tissus sur 49 ». Le
  compte est exact, mais la grandeur comptée est le nombre de tissus passant sous une tolérance
  de 0,05 : le nul se range sous le seuil, il ne s'annule pas. Le rapport 03 le formule
  correctement ; c'est la seule des deux formulations qui franchit le pas.

## Ce que la relecture a vérifié sans rien trouver

À noter, parce qu'un contrôle qui passe est un résultat :

- **Aucun chiffre faux.** Tous ceux qui ont été recalculés sortent bien de leur clé de fichier,
  y compris la totalité des tableaux du rapport 01 et les comptes du rapport 02.
- **Aucun tableau ne cache un sous-ensemble de jeux ou de tissus.** Les trois jeux du rapport 01
  sont partout tous les trois, et les 49 tissus GTEx sont toujours rapportés en 49, y compris
  quand le compte est défavorable.
- **Les autres affirmations d'ordre tiennent.** Les seuils du rapport 03 sont bien dans un commit
  antérieur au premier script de scoring et strictement inchangés depuis ; l'amendement C′ et sa
  marge d'équivalence précèdent bien les résultats correspondants.

## Doutes que la relecture ne peut pas étayer

- Deux grandeurs appelées toutes deux « écart médian » voisinent au paragraphe 6 du rapport 03.
  Le texte les distingue, mais de justesse.
- La médiane d'une même variante diffère entre deux fichiers de résultats (+0,1198 et +0,1251).
  Chaque rapport cite exactement son propre fichier, donc ce n'est pas un défaut de rédaction ;
  la cause n'a pas été cherchée dans les scripts.
- Le découpage « cytokines / reste » du rapport 01 n'a pas pu être rattaché à une règle écrite
  avant analyse, le protocole annonçant le sous-ensemble sans définir le critère employé. Le
  rapport déclare lui-même le caractère mécanique du découpage.

## Portée de ce fichier

Ces constats portent sur la correspondance entre ce que les chiffres montrent et ce que les phrases
en disent. Ils ne portent pas sur la validité scientifique du travail ni sur ses conclusions, et
aucun d'eux ne met en cause un calcul.

Le dépôt est public. Le constat A est un énoncé actuellement lisible en ligne que l'historique du
dépôt dément. Il est consigné ici avant correction, et non corrigé dans le même geste, parce qu'un
texte qui porte ses erreurs par écrit vaut mieux qu'un texte réparé par quelqu'un qui a intérêt à
ce que la réparation suffise.

---

# Rapports 04 et 05 — relecture du même soir

Périmètre : `rapport-04-structure-artefact.md`, `rapport-05-listes-publiees.md` et leurs versions
anglaises, lus contre `QUESTION-04.md`, `QUESTION-05.md`, `results/gtex/` et l'historique git.

## Constats vérifiés indépendamment

### D. La valeur de puissance qui dérange n'est pas publiée

`rapport-05-listes-publiees.md` lignes 198–199, et la version anglaise 199–200 : « avec la
dispersion observée, un rang moyen vrai de 0,7 n'aurait été détecté qu'environ 40 % du temps ».

Le calcul a porté sur **deux** valeurs, dans la même boucle et la même ligne de code
(`scripts/rederive05.py`). Vérifié dans `results/gtex/derives05.json`, clé
`apres_relecture.K1_puissance` :

    0,7 -> 0,4032        0,8 -> 0,71085

Le rapport montre les 40 % et tait les 71 %. La valeur montrée étaye la phrase qui l'introduit —
la puissance est faible, donc l'indétermination ne prouve rien. La valeur tue dit qu'un écart à
peine plus grand **aurait** été détecté dans sept cas sur dix. Aucune règle écrite ne justifie de
montrer 0,7 plutôt que 0,8, le pré-enregistrement ne prévoyant aucune analyse de puissance.

C'est la forme la plus pure de la classe de défaut cherchée, et le constat le plus net de cette
relecture.

### E. L'intervalle dont dépend le verdict n'est publié nulle part

`rapport-05-listes-publiees.md` ligne 62 ne donne que l'intervalle à 95 % : « rang moyen 0,59,
IC à 95 % [0,35 ; 0,83], sur 9 unités », verdict **indéterminée**.

Or `QUESTION-05.md` lignes 52–53 fait reposer la branche **rejetée** sur un autre intervalle :
« Rejetée si cet IC est sous 0,5, **ou si l'IC à 90 % tient dans [0,25 ; 0,75]** ». Cet
intervalle existe — `derives05.json`, `K1.ic90 = [0,3951 ; 0,7873]` — et une recherche dans les
deux versions du rapport en donne **zéro occurrence**.

Conséquence : le lecteur ne peut ni vérifier que la branche de rejet a été évaluée, ni voir
qu'elle a été manquée de peu, 0,7873 contre une borne à 0,75, soit trente-sept millièmes. Le
verdict « indéterminée » plutôt que « rejetée » tient à ce chiffre, et ce chiffre n'est pas
montré.

## Autres constats étayés

- **Grille de tailles non déclarée, deux valeurs sur quatre affichées**
  (`rapport-05-listes-publiees.md` 171–173). Les quatre tranches existent dans les résultats
  (0,7707 / 0,8752 / 0,9214 / 0,9660) ; le texte montre les deux extrêmes. La coupure n'est ni
  dans le pré-enregistrement ni dans un amendement daté. À décharge : la monotonie affirmée est
  vraie et les deux valeurs tues sont entre celles qui sont montrées, donc l'omission n'inverse
  rien. À charge : cette phrase n'est pas marquée « après coup » alors que ses voisines
  immédiates le sont.
- **Une colonne `W` qui recouvre deux niveaux d'agrégation dans la même section**
  (`rapport-04-structure-artefact.md`, tableaux des lignes 158–161 et 177–181). Le premier donne
  le `W` par grappe, le second le `W` par tissu, sans que l'un ou l'autre dise son niveau. La
  phrase de conclusion ligne 185 demande explicitement au lecteur de comparer les deux. L'écart
  numérique est petit et la conclusion ne bascule pas, mais le rapport distingue ces deux niveaux
  partout ailleurs, par des colonnes ou des lignes nommées.
- **La grille de tailles de la calibration 04 n'est pas traçablement antérieure à son calcul.**
  Le pré-enregistrement ne déclare que l'étendue, « de 30 à 500 gènes », jamais les cinq valeurs ;
  le script et son fichier de résultats sont entrés au dépôt dans le même commit. Cela compte
  parce que le seuil d'une hypothèse est interpolé sur cette grille et que deux signatures sont
  déclarées non jugeables parce qu'elles tombent hors de ses bords. Le dépôt sait faire cette
  déclaration ailleurs — trois scripts sont explicitement commités avant leur lancement ;
  l'exception n'est pas déclarée.

## Ce que cette relecture a vérifié sans rien trouver

- **Aucune erreur d'arithmétique en prose**, sur une trentaine de comptages, sous-totaux,
  médianes et interpolations recalculés à la main, cas limites compris.
- **Aucun tableau tronqué** parmi ceux vérifiés : le tableau des listes sans nul apparié est
  exhaustif, les tableaux de signatures montrent les treize, y compris celles qui dérangent.
- **Aucune réserve perdue à la traduction.** Les versions anglaises ont été comparées section par
  section ; les seuls écarts sont des séparateurs de milliers, et les quelques phrases
  supplémentaires du côté anglais **ajoutent** de la prudence au lieu d'en retirer.
- **Une affirmation d'ordre vérifiée et exacte** : le rapport 04 déclare qu'une stratification a
  été commitée après le lancement du calcul et non avant. C'est vrai, l'historique le confirme à
  la minute — et c'est le **pré-enregistrement** qui est faux sur ce point, en affirmant
  l'inverse. Le rapport corrige son propre protocole.
