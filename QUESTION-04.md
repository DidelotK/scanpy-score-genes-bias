# QUESTION 04 — L'artefact de pondération est-il prévisible à partir de la seule structure d'une liste de gènes ?

**Statut : pré-enregistrement, partie A.** Écrit le 2026-12-20, **avant** tout
calcul de l'analyse 04 et avant d'avoir téléchargé la moindre signature nouvelle.
Les données GTEx sont sur disque depuis l'analyse 02 et ne changent pas.

**Ce document ne fixe aucun seuil.** Les seuils seront ajoutés par un amendement
daté, après le travail de calibration décrit en section 5 et **avant** qu'une
seule signature publiée autre que SenMayo ait été scorée. C'est la contrainte la
plus importante de ce pré-enregistrement, et elle répare l'erreur de fond du
19 décembre : un seuil figé sur une statistique dont personne ne connaissait la
distribution nulle.

---

## 0. La prémisse du brief a bougé, et il faut le dire avant tout le reste

Le [brief du 19/12](BRIEF-04-multi-signatures.md) partait de ceci : le choix du
modèle nul fait passer SenMayo de 2 à 25 tissus significatifs, est-ce la méthode
ou est-ce SenMayo ? L'[analyse 03](rapport-03-variantes.md) a répondu avant que
l'analyse 04 commence : **c'était le défaut de pondération de scanpy**. Avec un
tirage des contrôles par gène, la discordance entre les deux nuls tombe de 17
tissus sur 49 à 0 sur 49, le décalage du nul passe sous la tolérance déclarée
partout, et le nombre de tissus significatifs revient de 25 à 2.

La question du brief, posée telle quelle, n'a donc plus d'objet : il n'y a plus
de « phénomène du choix du nul » à attribuer à la méthode ou à SenMayo. Garder
l'intitulé reviendrait à chercher la cause d'un effet qui n'existe pas.

**Ce qui reste ouvert, et qui est la vraie contribution, est ailleurs.** L'ampleur
de l'artefact a été mesurée sur **une seule liste de gènes**. Or le mécanisme du
défaut dit que cette ampleur ne peut pas être la même pour toutes les listes :
scanpy tire un jeu de contrôles **par classe d'abondance occupée**, donc chaque
classe occupée pèse autant dans le score, quel que soit le nombre de gènes de la
liste qu'elle contient. Une liste répartie uniformément sur ses classes n'en
souffre pas ; une liste concentrée en souffre beaucoup. SenMayo n'est qu'un point
dans cet espace.

La question devient donc : **l'ampleur de l'artefact est-elle prévisible à partir
d'une propriété structurelle de la liste, calculable sans jamais regarder l'âge ?**
Si oui, n'importe quel auteur peut savoir, avant de lancer le moindre calcul, si
sa signature est exposée — et la littérature qui score des signatures de gènes
avec `scanpy.tl.score_genes` devient auditable sans être refaite. C'est un
résultat sur l'instrument, ce que le brief voulait, avec la prémisse corrigée.

---

## 1. Le mécanisme, écrit avant la mesure

Pour une liste `L` de `k` gènes répartis sur `B` classes d'abondance occupées,
avec `n_b` gènes dans la classe `b` :

- la pondération **correcte** (Tirosh et al. 2016, Seurat, PR #4373) donne à
  chaque gène de la liste le poids `1/k`, donc à la classe `b` le poids `n_b/k` ;
- la pondération de **scanpy** tire un jeu de contrôles par classe occupée, donc
  donne à chaque classe le poids `1/B`, quel que soit `n_b`.

L'écart entre ces deux pondérations est entièrement déterminé par la structure de
la liste. On le résume par **la distance de variation totale**

```
W(L) = (1/2) * somme_sur_b | n_b/k  -  1/B |
```

`W` vaut 0 quand la liste est également répartie sur ses classes occupées, et
tend vers 1 quand elle est concentrée dans une poignée de classes parmi
beaucoup. `W` se calcule à partir de la **seule matrice d'expression**, sans âge,
sans score et sans tirage : c'est un diagnostic *a priori*, et c'est ce qui fait
son intérêt s'il prédit quelque chose.

**Ce que ce pré-enregistrement ne suppose pas** : que la relation entre `W` et
l'artefact soit linéaire, monotone, ou même existante. C'est exactement ce qui
est mis à l'épreuve.

---

## 2. Les quantités mesurées

Pour une liste `L` et un tissu `t`, on reprend sans modification le dispositif de
l'analyse 03 : score par échantillon, corrélation de Spearman avec la tranche
d'âge, p empirique contre 20 000 listes tirées au hasard, sous deux nuls —
apparié en abondance et uniforme. Graine 0.

- `décalage_A(L, t)` : moyenne du nul apparié sous la pondération **scanpy**.
- `décalage_B(L, t)` : la même sous la pondération **corrigée**.
- **`Δ(L)` = médiane sur les 49 tissus de `|décalage_A| − |décalage_B|`.** C'est
  la mesure de l'artefact pour la liste `L`, en une quantité.
- `D_A(L)`, `D_B(L)` : nombre de tissus sur 49 où la conclusion à 0,05 diffère
  entre nul apparié et nul uniforme, sous A et sous B respectivement.
- `W(L)` : la structure, définie en section 1.

Toutes ces quantités sont écrites sur disque par le script qui les produit, y
compris les diagnostics intermédiaires. Aucun nombre du rapport ne viendra d'une
console.

---

## 3. Hypothèses

**H1 — l'artefact est prévisible à partir de la structure seule.**
Sur des listes **tirées au hasard**, `Δ` est une fonction croissante de `W`. Mise
à l'épreuve par la corrélation de Spearman entre `W` et `Δ` sur les listes
aléatoires, à taille contrôlée, avec p par permutation.
*Falsifiable* : si `Δ` ne dépend pas de `W`, le diagnostic *a priori* n'existe
pas et l'analyse s'arrête là, ce qui sera écrit.

**H2 — les signatures publiées n'ont rien de spécial, à structure égale.**
Une signature publiée dont `W` et `k` sont donnés subit le même artefact qu'une
liste aléatoire de mêmes `W` et `k`. Mise à l'épreuve par l'écart entre le `Δ`
observé d'une signature et la distribution des `Δ` des listes aléatoires de `W`
et `k` appariés.
*Falsifiable dans les deux sens.* Si les signatures publiées s'écartent de cette
distribution, c'est que quelque chose dans leur construction — biais de sélection
sur l'expression, par exemple — ajoute au phénomène, et c'est un autre résultat,
à énoncer différemment.

**H3 — les signatures publiées occupent une région particulière de l'espace des
structures.** `W` des signatures publiées est dans la queue haute de la
distribution de `W` des listes aléatoires de même taille.
*Pourquoi cela compte* : H2 et H3 ensemble donnent l'énoncé publiable. H2 dit que
le défaut ne vise pas les signatures ; H3 dit que les signatures sont malgré tout
les plus exposées, parce qu'elles sont construites autour de gènes co-exprimés,
donc d'abondances voisines. La conjonction est plus informative que chacune.
*Falsifiable* : si `W` des signatures est dans le corps de la distribution, elles
ne sont pas particulièrement exposées et il faudra l'écrire.

**H4 — sous la pondération corrigée, le choix du nul ne change plus rien, pour
aucune liste.** `D_B = 0` pour toutes les listes, publiées comme aléatoires.
*Falsifiable* : si des listes gardent une discordance sous B, le choix du nul
pose un problème qui lui est propre, distinct du défaut de scanpy, et il faudra
caractériser lesquelles. L'analyse 03 a établi `D_B = 0` pour SenMayo seule ;
rien ne dit que cela vaille pour une liste quelconque.

---

## 4. Ce que ce travail ne prétendra pas établir

1. **Rien sur la sénescence comme phénomène biologique.** Ce travail porte sur un
   instrument de mesure. Aucune conclusion clinique.
2. **Rien sur la qualité des signatures étudiées.** Une signature très exposée à
   l'artefact n'est pas une mauvaise signature : elle est concentrée en abondance,
   ce qui est souvent le signe qu'elle est cohérente.
3. **Rien sur les analyses publiées nommément.** Le travail dira quelles
   structures sont exposées, pas quels articles se trompent. Vérifier ce que telle
   publication a réellement calculé demanderait de lire son code, ce qui n'est pas
   le périmètre.
4. **Rien au-delà de GTEx**, un seul jeu de données, une seule quantification, un
   âge en six tranches de dix ans.

---

## 5. Calibration — avant tout seuil, et avant toute signature

Dans cet ordre, sans exception :

1. **Caractériser la distribution de `W`** sur des listes aléatoires, pour une
   grille de tailles `k` allant de 30 à 500 gènes. C'est une statistique
   purement structurelle : elle ne demande aucun scoring.
2. **Caractériser la distribution de `Δ`** sur ces mêmes listes, pour un
   sous-échantillon couvrant l'étendue de `W`. C'est le calcul coûteux.
3. **Écrire ces distributions sur disque et les commiter**, avec le script qui
   les produit.
4. **Puis seulement** fixer les seuils de H1 à H4 — corrélation minimale pour H1,
   marge d'équivalence pour H2, quantile pour H3, tolérance pour H4 — dans un
   **amendement daté** à ce fichier, commité seul.
5. **Puis** télécharger et scorer les signatures publiées.

Les listes aléatoires de la calibration ne contiennent **aucune** des signatures
publiées, et la calibration ne regarde jamais un `Δ` de signature publiée. Si
l'ordre est rompu en cours de route, l'infraction sera écrite dans le rapport, pas
effacée.

**Une exception, déclarée ici parce qu'elle ne peut pas être annulée** : SenMayo
est déjà caractérisée par l'analyse 03, et je connais ses chiffres. Elle sert de
point de repère, jamais de test : toute statistique calculée sur SenMayo sera
rapportée comme non aveugle.

---

## 6. Périmètre des données

**GTEx uniquement**, celles déjà sur disque : 49 tissus, 948 sujets, l'ensemble
retenu par l'analyse 02, sans modification. Aucun téléchargement de cohorte.

**Signatures publiées** : plusieurs signatures de sénescence ou de vieillissement,
de tailles variées, chacune téléchargée depuis une source versionnée (MSigDB ou
le matériel supplémentaire de la publication), avec PMID, identifiant systématique
et somme de contrôle consignés dans un fichier de provenance — le dispositif de
`download_senmayo.py`, réutilisé tel quel. **Aucune composition de liste ne sera
reprise d'un résumé, d'une page secondaire ou de ma propre description.** Une
signature qui ne peut pas être sourcée proprement est écartée, et son exclusion
est comptée et dite.

Le nombre de signatures retenues sera celui des signatures sourçables, pas un
nombre choisi d'avance : fixer « cinq signatures » inviterait à en garder une mal
sourcée pour atteindre le compte.

---

## 7. Multiplicité, et la non-indépendance des tissus

Trois axes se multiplient : 49 tissus, plusieurs signatures, deux nuls. Règle
fixée ici, avant tout calcul :

- **FDR de Benjamini-Hochberg par famille**, une famille étant l'ensemble des
  tissus d'une même signature sous un même nul. C'est la règle de l'analyse 02,
  conservée pour que les chiffres restent comparables.
- **Les 49 tissus ne sont pas indépendants** — 13 régions cérébrales, 2 sites de
  peau, 3 artères, et les mêmes 948 sujets partout. Le FDR les traite pourtant
  comme indépendants, donc les q sont optimistes. Cette réserve vaudra pour
  **toutes** les p-values du rapport, pas seulement pour celles qui arrangent :
  l'analyse 02 invoquait la non-indépendance pour relativiser son FDR et pas pour
  le reste, et cette asymétrie ne sera pas reproduite.
- **Toute statistique agrégée sur les 49 tissus sera accompagnée d'un intervalle
  rééchantillonné à deux niveaux** : par tissu, et par grappe anatomique (29
  unités), comme `ic_grille_cprime.py` l'a fait pour l'analyse 03. Le second est
  le chiffre à citer.
- **Les comparaisons entre signatures et les intervalles post hoc** ne sont pas
  couverts par le FDR par famille. Ils seront déclarés comme non corrigés, et la
  taille réelle de la famille de tests sera énoncée dans le rapport.

---

## 8. Obligations de méthode

Héritées du brief, et chacune répare une erreur constatée :

1. **Chaque chiffre du rapport sort d'un fichier**, écrit par le script qui le
   produit. Les quantités dérivées affichées dans les tableaux sont persistées,
   pas recalculées à la volée dans la prose.
2. **Le vérificateur de rapport contrôle l'existence d'un nombre, jamais la
   grandeur qu'il désigne.** Il sera en place, avec son contrôle négatif chiffré,
   mais il ne sera jamais présenté comme une garantie : les relectures adverses du
   20 décembre ont trouvé trois chiffres justes désignant la mauvaise grandeur,
   dont un écrit à l'envers.
3. **La prose du rapport vit dans un fichier source** et les tableaux y sont
   insérés par un script d'assemblage, comme pour les rapports 06 et 07 du dépôt
   voisin. Aucun tableau recopié à la main.
4. **Tout garde-fou doit échouer quand il ne peut pas vérifier**, jamais passer.
5. **Relecture adverse obligatoire avant de déclarer le rapport fini**, par un
   agent à qui l'on ne dit ni les conclusions espérées ni les hypothèses, avec
   l'historique git comme outil d'attaque. Les trois relectures du 20 décembre ont
   trouvé deux défauts de code qu'aucun test n'attrapait ; ce n'est plus une
   option.

---

## 9. Interdits

Rien en ligne, aucun compte créé, aucun ticket ni commentaire déposé. Aucune
conclusion clinique. Aucune affirmation sur la sénescence comme phénomène
biologique. **La décision de publier ou de contribuer à une discussion publique
appartient à Kévin seul.**

---

## 10. Ce qui rendrait ce pré-enregistrement malhonnête

Écrit d'avance, pour que la liste existe avant la tentation :

- Fixer un seuil après avoir vu un `Δ` de signature publiée.
- Choisir la définition de `W` après avoir essayé plusieurs variantes et gardé
  celle qui corrèle le mieux. Si d'autres définitions sont essayées, **toutes**
  seront rapportées, avec leurs résultats.
- Écarter une signature parce que son résultat dérange, plutôt que parce que sa
  source est douteuse.
- Choisir après coup entre « par tissu » et « par grappe » selon celui qui
  conclut.
- Présenter H4 comme confirmée si `D_B` vaut zéro par manque de puissance plutôt
  que par absence d'effet.
- Transformer un « non établi » en « nul ». Le dépôt l'a fait deux fois et a dû
  se corriger deux fois.

---

# Amendement 1 — les seuils, fixés le 2026-12-20 au soir

**Position dans l'ordre imposé par la section 5.** Les étapes 1 à 3 sont faites et
commitées : la distribution de `W` en `76653cc`, celle de `Δ` en `434f43a`. Aucune
signature publiée autre que SenMayo n'a été téléchargée ni scorée à la date de cet
amendement — `git log` le montre, et c'est la vérification à faire si l'on doute.
Cet amendement est l'étape 4. L'étape 5 ne commence qu'après son commit.

## A1.1 Ce que la calibration a mesuré

51 listes, 1 000 réplicats nuls par liste et par tissu, 49 tissus, graine 0,
112,7 minutes. Les chiffres cités ici sortent de `results/gtex/calib_artefact04.json`
et de `results/gtex/calib_structure04.json`.

- `Δ` médiane par grappe anatomique (le chiffre à citer, section 7) va de **0,0037
  à 0,1031** sur les 50 listes aléatoires ; par tissu, de 0,0089 à 0,1096. Les deux
  agrégations diffèrent jusqu'à 0,0398 sur une même liste, ce qui justifie à
  posteriori d'avoir fixé d'avance lequel des deux se cite.
- **`Δ` est strictement positif pour les 50 listes**, au minimum à 2,46 erreurs
  types de Monte-Carlo (erreur type médiane 0,0026, maximale 0,0037). La
  pondération de scanpy décale le nul apparié davantage que la pondération
  corrigée pour *toutes* les structures testées, pas seulement pour SenMayo.
- `Δ` croît d'abord avec la taille : Spearman `k` ~ `Δ` = 0,77 (p = 8·10⁻¹¹).
  À taille contrôlée — résidus de `Δ` et de `W` après régression sur `log k` —
  Spearman `W` ~ `Δ` = **0,656** (p = 2,3·10⁻⁷) par grappe, 0,651 par tissu.
  La corrélation brute, tailles confondues, n'est que de 0,34 : sans contrôle de
  la taille, `W` seul prédit mal.
- Écart-type de `Δ` **à taille fixée** : 0,0124 / 0,0246 / 0,0188 / 0,0167 /
  0,0163 pour k = 30 / 60 / 124 / 250 / 500, par grappe.
- `W` des listes uniformes : médiane 0,2095 à 0,2262 selon la taille, bande
  5–95 % d'environ 0,19–0,24. Le vivier à structure forcée porte la plage
  effective à 0,150–0,543.
- Aucune liste écartée. Une liste (k = 250) n'a pas de nul apparié dans 2 tissus
  sur 49 ; sous la règle déclarée avant le calcul (écartement au-delà de 4 tissus
  sur 49), elle est conservée et le défaut est compté.
- **Repère non aveugle, jamais test** : SenMayo, `W` = 0,2767, `Δ` = 0,0327 par
  grappe et 0,0532 par tissu, aucun tissu sans nul apparié.

## A1.2 Une concession qu'il faut écrire avant les seuils : H1 est déjà consommée

La section 5 demandait de caractériser la distribution de `Δ` sur des listes
aléatoires avant de fixer les seuils. Or H1 **est** la corrélation entre `W` et `Δ`
sur des listes aléatoires. En faisant la calibration, j'ai donc exécuté le test de
H1 avant d'avoir le droit d'en fixer le seuil. Ce n'est pas rattrapable : fixer
maintenant un seuil de 0,40 en sachant que la mesure vaut 0,656 serait exactement
le premier élément de la section 10.

Ce qui est décidé ici, en conséquence :

1. **Le résultat de H1 est rapporté comme mesuré, pas comme un verdict contre un
   seuil.** Le rapport écrira la corrélation partielle, son p de permutation et sa
   dépendance au contrôle de la taille, en disant que le seuil n'a pas précédé la
   mesure et que H1 n'a donc pas la valeur probante des autres hypothèses.
2. **Une réplication sur un tirage indépendant est obligatoire** : même protocole,
   même grille de tailles, **graine 1**, 50 listes nouvelles, avant le rapport. Le
   seuil pour cette réplication est fixé ici et vaut pour elle seule :
   **corrélation partielle de Spearman ≥ 0,40 avec p de permutation < 0,01**.
   Elle ne teste que la reproductibilité du tirage, pas l'hypothèse — et le
   rapport le dira ainsi, sans la présenter comme une confirmation indépendante.
3. Si la réplication passe sous 0,40, **les deux chiffres sont rapportés**, et la
   conclusion devient que la relation n'est pas stable d'un tirage à l'autre.

## A1.3 Les seuils

Fixés maintenant, avant toute signature. Trois issues partout : **atteinte**,
**rejetée**, **indéterminée** — jamais deux.

**H1 (réplication seule).** Corrélation partielle de Spearman entre `W` et `Δ`,
résidus après régression sur `log k`, sur le tirage de graine 1.
Atteinte si ρ ≥ 0,40 et p de permutation < 0,01 ; rejetée si ρ < 0,20 ou p ≥ 0,05 ;
indéterminée entre les deux. 10 000 permutations, graine 1.

**H2 — marge d'équivalence.** Pour chaque signature, **au moins 30 listes
aléatoires appariées** sont tirées à sa taille `k` (± 10 %) et dans une bande de
`W` de ± 0,02 autour du sien, graine 2. Soient `m` et `s` la médiane et
l'écart-type de leurs `Δ` par grappe.
Atteinte si `Δ` de la signature est dans la bande 5–95 % des appariées **et**
`|Δ − m| ≤ 1,5 s` ; rejetée si hors de la bande **et** `|Δ − m| > 1,5 s` ;
indéterminée sinon.
La marge est auto-échelonnée sur la dispersion des listes appariées plutôt que
fixée en valeur absolue, parce que l'écart-type intra-taille varie du simple au
double entre k = 30 et k = 60. Elle est **large** : l'atteindre est une preuve
faible, et le rapport l'écrira — la seule référence disponible est la dispersion
des listes aléatoires elles-mêmes.
Si moins de 30 listes appariées sont tirables pour une signature (bande de `W`
trop extrême), H2 est **indéterminée** pour elle, et le nombre de listes
réellement obtenues est publié. Le garde-fou échoue, il ne complète pas.

**H3 — quantile.** `W` d'une signature est dans la queue haute si elle dépasse le
**95ᵉ centile** de `W` des listes aléatoires de même taille, interpolé entre les
tailles de la grille. Pour la collection de signatures : atteinte si une majorité
stricte les dépasse, avec test binomial contre l'attente de 5 % sous le hasard,
p < 0,01 ; rejetée si la proportion n'excède pas 5 % ; indéterminée sinon. Le
compte brut est publié dans tous les cas. SenMayo est hors du décompte.

**H4 — tolérance, et son contrôle de puissance.** `D_B = 0` pour toutes les
listes, publiées comme aléatoires. Atteinte si `D_B = 0` partout ; rejetée si une
seule liste a `D_B ≥ 1` ; pas d'état intermédiaire — la tolérance est zéro.
**Mais** : `D_A` est publié pour les mêmes listes comme contrôle positif. Si
`D_A ≤ 2` en médiane sur les listes, le dispositif n'a pas montré qu'il savait
détecter une discordance, et H4 est déclarée **indéterminée par manque de
puissance**, quoi que vaille `D_B`. C'est l'avant-dernier point de la section 10,
rendu opérationnel.

## A1.4 Deux faits de la calibration qui iront dans le rapport comme limites

**Le vivier n'est plus « au hasard » au sens du brief.** Les listes tirées
uniformément couvrent une plage de `W` de 0,19 à 0,23 seulement. Tester une
relation entre `W` et `Δ` sur cette plage n'aurait rien testé, et une absence de
corrélation y aurait été ininterprétable. La moitié du vivier est donc tirée avec
une structure forcée — échantillonnage autour d'une classe d'abondance centrale,
largeur variable — ce qui porte la plage à 0,150–0,543 et englobe SenMayo. Le
contenu reste aléatoire et sans rapport avec l'âge ; la structure, elle, est
choisie. Le rapport dira que la corrélation est mesurée sur une plage de `W`
construite, pas rencontrée, et que l'extrapolation hors de 0,15–0,54 n'est pas
couverte.

**Le nul apparié n'existe pas toujours.** Pour certaines listes, une classe
d'abondance ne contient que le gène de la liste : aucun contrôle apparié n'est
disponible et la garde du défaut 5 interrompt le tissu. C'est la première fois
qu'elle se déclenche hors test, et elle fait ce qu'on lui demande — échouer, au
lieu de rétrécir le nul en silence. C'est une limite du dispositif de nul apparié
lui-même, pas un incident de calcul, et elle sera énoncée comme telle.

---

# Correction 1 — le 2026-12-21, après relecture adverse

**Ajout, pas réécriture.** Les sections précédentes ne sont pas retouchées : ce qui
suit dit ce qu'elles affirmaient à tort et ce qui le remplace. Deux relectures
adverses, menées sur des angles séparés et sans connaître les hypothèses, ont
produit ces reproches ; chacun a été vérifié par recalcul avant d'être accepté.

## C1.1 L'affirmation centrale de A1.1 était invérifiable telle qu'écrite

**Ce que A1.1 disait** : « `Δ` est strictement positif pour les 50 listes, au
minimum à 2,46 erreurs types de Monte-Carlo (erreur type médiane 0,0026, maximale
0,0037) ». Deux défauts, et non un.

1. **Le 2,46 est pris sur le `Δ` par tissu**, sous une rubrique qui annonce « par
   grappe anatomique (le chiffre à citer) ». Recalculé : par grappe, le minimum
   tombe à **1,03**. Le §10 de ce document interdit de choisir après coup entre
   les deux niveaux ; c'est ce qui a été fait, dans le sens qui arrangeait.
2. **Le dénominateur ne mesurait pas ce que son nom annonçait.** Le champ
   `erreur_type_mc_mediane` valait la médiane des erreurs types par tissu de la
   pondération **A seule**. Pour `k30_s0` : 0,003622, quand la médiane de celles
   de B vaut 0,003707 et n'entrait nulle part, et que l'erreur type par tissu de
   l'écart lui-même vaut 0,005123. Le champ est renommé
   `mediane_erreur_type_mc_de_A_seule`, et l'erreur type de l'écart est publiée à
   côté.

**Ce qui remplace l'affirmation, et qui était déjà exigé par le §7.** « Toute
statistique agrégée sur les 49 tissus sera accompagnée d'un intervalle
rééchantillonné à deux niveaux. » `Δ` est une telle statistique et n'avait pas cet
intervalle : l'obligation n'était pas tenue, et l'erreur type en tenait lieu.
`ic_delta_calib04.py` les produit, 10 000 rééchantillonnages, graine 0, avec le
dispositif de `ic_grille_cprime.py` repris tel quel, et une garde qui échoue si la
médiane rééchantillonnée ne reproduit pas celle déjà publiée.

**Résultat : l'affirmation survit, et il faut dire à quel prix.** Les intervalles à
95 % excluent zéro pour **les 50 listes de la graine 0 et les 49 de la
réplication, aux deux niveaux**. Mais la borne basse de la liste la plus faible,
`k30_s0`, vaut **+0,000326** par grappe (médiane +0,0037, intervalle
[+0,0003 ; +0,0129]) : à un cheveu de zéro. L'énoncé correct est donc que `Δ` est
positif pour toutes les listes testées, et que pour les listes de 30 gènes cette
positivité tient de justesse. Repère non aveugle : SenMayo, médiane +0,0327,
intervalle [+0,0186 ; +0,0660].

## C1.2 `W` était corrélé à un niveau et `Δ` à l'autre

H1 corrélait le `W` **par tissu** avec le `Δ` **par grappe**, et
`test_h1_04.json` annonçait pourtant « par grappe anatomique ». H2 et H3 étaient
conformes : trois hypothèses, deux définitions de `W`. Corrigé —
`w_par_grappe_calib04.py` régénère les listes depuis la graine (leur composition
n'étant pas persistée) et **échoue si leur `W` par tissu ne reproduit pas celui
des fichiers commités** ; il le reproduit avec un écart maximal nul.

**Effet sur les conclusions : ρ passe de 0,6565 à 0,6608 (graine 0) et de 0,7304 à
0,7282 (réplication).** Le verdict de la réplication reste atteint et le statut de
la graine 0 reste « mesure, pas verdict ». Le défaut était réel ; son effet
numérique est de l'ordre de 0,003.

`p_permutation` valait `0.0`, un zéro qu'aucun tirage de permutation ne peut
produire. La convention `(compte+1)/(N+1)` du reste du dépôt est rétablie :
9,999·10⁻⁵, plancher assumé.

## C1.3 H2 était inéprouvable sur les signatures que H3 désigne

`vivier_apparie` tirait ses listes appariées uniformément. Mesuré : le `W`
maximal sur les 10 000 listes uniformes de la calibration structurelle est
**0,2833**, et pour **six** des treize signatures retenues le bord bas de la bande
exigée est au-dessus de ce maximum — jusqu'à 0,4249 pour FRIDMAN_SENESCENCE_UP.
Pour ces six, aucune liste appariée n'existait : H2 serait sortie
« indéterminée », et d'autant plus sûrement que H3 réussit sur la signature. Les
deux hypothèses s'asphyxiaient mutuellement.

**Aucun seuil n'est déplacé** : A1.3 fixe la bande (`k` ±10 %, `W` ±0,02) et le
nombre minimal de listes, pas la façon de les tirer. Les candidates sont
désormais tirées autour d'une classe d'abondance centrale avec une largeur
variable, comme `vivier_biaise`. Mesuré après correction : **les treize
signatures trouvent leurs listes appariées**, en 600 à 1 200 candidates. Leur
structure est choisie et leur contenu aléatoire ; le rapport le dira, comme pour
le vivier de la calibration.

Trois réglages du même lot : la graine des listes appariées passe de `SEED + 4` à
**2**, celle que A1.3 nomme ; elle est dérivée par signature, parce qu'un flux
unique faisait dépendre les listes de l'ordre de reprise ; et 40 listes sont
tirées pour 30 exigées, « au moins 30 » autorisant cette marge.

## C1.4 Ce que la relecture a trouvé et que ce document doit corriger sans détour

- **A1.1 attribue le défaut de nul apparié à « une liste (k = 250) »** : c'est
  `k500_s2`, et son `W` de 0,1787 est parmi les **moins** concentrés de sa taille.
  Le cas cité ne soutient donc pas le mécanisme que A1.4 en tire — « ce sont les
  listes les plus concentrées qui perdent leur nul apparié » reste vrai de la
  liste écartée de la réplication (`k500_s9`, `W` = 0,558), pas de celle-ci.
- **Cinq chiffres de A1.1 ne sont dans aucun fichier** : les 112,7 minutes, le
  2,46, le p de `k`~`Δ`, les cinq écarts-types à taille fixée, et le
  p = 2,3·10⁻⁷ — ce dernier étant de surcroît le p **asymptotique** là où §3 et
  A1.3 exigent un p de permutation. Le §8.1 promettait que chaque chiffre sorte
  d'un fichier. Les intervalles et les ρ sont désormais dans des fichiers ; les
  durées ne le sont pas encore, la calibration ne persistant ses temps que depuis
  `3e879c1`, et `--estimer` échoue en le disant plutôt que d'inventer.
- **La plage de `W` des listes uniformes annoncée en A1.4 (« 0,19 à 0,23 »)**
  vient d'un essai à vide non commité. `calib_structure04.json` donne 0,1347 à
  0,2833 selon la taille. L'erreur allait contre l'auteur : elle faisait paraître
  le vivier forcé plus artificiel qu'il ne l'est.
- **A1.4 ne mentionne pas la stratification.** Les dix listes par taille ne sont
  pas tirées mais **choisies une par décile de `W`** parmi 400. C'est déclaré dans
  le script commité avant le run, et c'est le choix qui pèse le plus sur ρ. H1
  reste énoncée au §3 comme portant « sur des listes tirées au hasard » : aucune
  des cinquante ne l'est, et le rapport devra l'énoncer autrement.

## C1.5 Trois reproches acceptés et non corrigés, parce qu'un seuil ne se déplace pas

- **Les zones de rejet de H3 et H4 sont inatteignables.** Pour H3 avec n = 11, la
  règle de rejet exige zéro réussite sur onze, et la clause binomiale est
  impliquée par la clause de majorité, donc ne contraint rien. Pour H4, la
  tolérance zéro exige aucune discordance sur environ 637 comparaisons dont les p
  flottent autour de 0,05. **Ces seuils restent tels quels** : ils sont
  pré-enregistrés, et les déplacer après avoir vu les résultats serait le premier
  point du §10. Ce qui sera écrit, c'est que ces deux verdicts portent peu
  d'information, et pourquoi.
- **Le binomial de H3 suppose les signatures indépendantes.** Elles ne le sont
  pas : REACTOME_CELLULAR_SENESCENCE contient intégralement quatre des autres jeux
  Reactome retenus, et cinq des dix réussites viennent d'une seule hiérarchie. Le
  §7 promettait que la réserve de non-indépendance vaudrait pour toutes les
  p-values et pas seulement celles qui arrangent ; elle a été reproduite sur l'axe
  des signatures. Le p de 1,03·10⁻¹² sera rapporté comme anticonservateur, avec le
  compte brut, et le nombre d'unités réellement indépendantes sera estimé.
- **H3 compare des listes curées à un tirage uniforme.** N'importe quel jeu MSigDB
  serait probablement au-dessus du 95ᵉ centile, pour la même raison. Le
  comparateur qui ferait de H3 un test — des jeux de taille appariée **sans
  rapport avec la sénescence**, tirés des mêmes collections — n'existe pas dans le
  dépôt et n'a pas été collecté. Ajouter ce comparateur maintenant serait ajouter
  une hypothèse après avoir vu le résultat de H3 : il sera donc **proposé comme
  travail distinct**, et la portée de H3 sera énoncée pour ce qu'elle est — « les
  signatures publiées ne sont pas des tirages uniformes », ce qui est beaucoup plus
  faible que ce que §3 laissait entendre.

---

# Correction 2 — le 2026-12-21, après le banc d'essai des seuils

**Ajout, pas réécriture**, comme la Correction 1. Aucun seuil n'est déplacé ici :
ce qui suit corrige la *description* d'un défaut, en ajoute un qui n'avait été vu
par aucune des deux relectures, et crée une obligation pour la suite.

`scripts/banc_seuils.py` simule chaque règle de décision sur des lois déclarées
plausibles et exige que **chaque branche du verdict soit vivante**. Il distingue
une branche *impossible* — faute de logique — d'une branche *morte en pratique* —
faute de calibration. Il échoue, code de sortie 1, dès qu'une branche n'est pas
vivante.

## C2.1 Ce que la Correction 1 a mal décrit : pour H4, c'est la branche ATTEINTE

C1.5 écrit « les zones de rejet de H3 et H4 sont inatteignables ». **C'est faux
pour H4.** A1.3 dit : « atteinte si `D_B = 0` partout ; rejetée si une seule liste
a `D_B ≥ 1` ». La branche morte est donc **atteinte**, et la branche de rejet est
au contraire triviale — le banc la trouve vivante à 0,896.

**Et c'est pire qu'une zone de rejet morte.** Une zone de rejet inatteignable
signifie qu'on ne pourra pas falsifier. Une zone d'*atteinte* inatteignable
doublée d'un rejet trivial signifie que **le rejet était acquis d'avance** : la
règle ne pouvait rendre que ce verdict-là. Le rapport doit l'écrire ainsi, et non
« le verdict porte peu d'information ».

Le balayage chiffre où la branche meurt : `P(atteinte) = (1 − taux)^637`, soit
0,275 pour un taux de discordance par comparaison de 0,2 %, 0,040 à 0,5 % et
**0,0013 à 1 %**. La branche n'était vivante que sous l'hypothèse d'un taux
inférieur à un demi pour cent, hypothèse que rien dans le dépôt n'étayait.

Le reproche de C1.5 sur H3 reste exact : avec n = 11, « proportion ≤ 5 % » veut
dire k = 0. Et le banc confirme mécaniquement que la clause binomiale est
impliquée par la clause de majorité — `p_binom(6, 11) = 5,80·10⁻⁶ < 0,01` — donc
qu'elle ne contraint rien.

**Les seuils ne bougent pas**, conformément à C1.5. Seule leur description change.

## C2.2 Un défaut que ni l'une ni l'autre relecture n'avait vu : la marge de H2

A1.3 rejette H2 si `Δ` est **hors de la bande 5–95 %** des appariées **et**
`|Δ − m| > 1,5 s`. Si les `Δ` appariés sont à peu près normaux, la bande vaut
±1,645 s, donc être hors bande **implique** être hors marge : vérifié, zéro
contre-exemple sur deux millions de points. La seconde clause ne contraint rien
dans la branche de rejet — exactement le même défaut que la clause binomiale de
H3, à un autre endroit.

**Réserve, et elle compte** : la bande est le 5–95ᵉ centile *empirique* des
appariées, pas ±1,645 s. Si leur distribution est dissymétrique, la bande peut
être plus étroite que 1,5 s d'un côté et la clause de marge y reprendrait un rôle.
**À vérifier sur le vivier réel quand H2 aura tourné**, et à ne pas affirmer avant.

## C2.3 La limite du banc, mesurée plutôt qu'annoncée

**Le banc laisse passer H3.** Il déclare sa branche de rejet vivante à 0,083,
alors qu'on sait qu'elle exige zéro réussite sur onze. Elle ne l'est que parce que
le prior uniforme sur [0, 1] passe du temps près de zéro. Sous un taux de réussite
par signature de 0,5 la branche tombe à 0,0005, et sous 0,7 à zéro — or des jeux
de gènes **annotés** sont biaisés en abondance, donc le taux réaliste est élevé.

Le banc attrape donc les fautes de logique et les fautes de calibration grossières,
pas les règles rendues vaines par un comparateur mal choisi. **Les sept lois
déclarées ici sont toutes `non_sourcee`**, et le banc l'imprime : un banc dont
aucune loi ne s'appuie sur une mesure antérieure ne vaut guère mieux qu'une
relecture attentive. Sa valeur viendra des pré-enregistrements futurs, où les lois
pourront être tirées des analyses déjà commitées.

Le banc ne dit pas non plus si une hypothèse est vraie ni si elle est
intéressante. H3 avait toutes ses branches vivantes et comparait pourtant des
listes curées à un tirage uniforme. **Un banc vert n'est pas une validation.**

## C2.4 Obligation pour la suite

Tout pré-enregistrement ultérieur de ce dépôt, et tout amendement qui fixe ou
modifie un seuil, passe par `banc_seuils.py` **avant son commit**, avec ses règles
et ses lois déclarées, chaque loi portant sa source et son antériorité. Si une
branche est morte, la règle est réécrite ou l'hypothèse abandonnée, et c'est dit.
**Déplacer un seuil pour faire passer le banc une fois les données vues serait le
premier point du §10** : le banc se lance avant, ou il ne sert à rien.

Le plancher de branche de 1 % est lui-même un seuil : le modifier demande un
amendement daté, au même titre que les autres.

---

# Amendement 2 — le 2026-12-22, après deux relectures adverses du rapport complet

Écrit **après** tous les résultats de l'analyse 04, et avant les calculs qu'il décrit.
**Il ne fixe aucun seuil, ne modifie aucun verdict et n'en rendra aucun** : tout ce qui en
sort est descriptif. Il répare des obligations de ce document restées sans exécution et sans
aveu, trouvées indépendamment par deux relectures.

## A2.1 Ce qui manquait

1. **H4 porte sur « toutes les listes, publiées comme aléatoires » (A1.3), et seules les
   treize signatures publiées ont été scorées.** Aucune liste aléatoire ne l'a été.
2. **Le FDR par famille de la section 7 n'a jamais été calculé**, alors que le rapport en
   discutait les limites comme s'il existait.
3. **L'intervalle à deux niveaux de la section 7** manque pour les `Δ` des signatures et pour
   `D_A` et `D_B`.
4. **Les listes appariées de H2 ont une taille décalée.** `vivier_apparie` tire un seul `k`
   par lot de candidates : pour dix signatures, les quarante appariées ont toutes la même
   taille, différente de celle de la signature. C'est dans la tolérance de ±10 %, donc
   conforme, mais `Δ` croît avec `k`. Ni la taille, ni `W`, ni l'origine (tirage uniforme ou
   structure forcée) des appariées n'étaient persistés.

## A2.2 Ce qui est calculé

- **H4 sur listes aléatoires** : vingt-six listes, deux par signature, à sa taille exacte.
  L'une est tirée uniformément ; l'autre est la première candidate dont `W` est à ±0,02 de
  celui de la signature. Mêmes 20 000 listes par nul. Sont rendus `D_A`, `D_B` et les écarts
  entre p, séparément pour les deux sortes.
- **H2 à taille exacte** : quarante appariées par signature au `k` exact, `W` à ±0,02, prises
  dans un ordre mélangé pour que l'origine ne dépende pas du rang. La règle d'A1.3 leur est
  appliquée **comme analyse de sensibilité** : le verdict de H2 reste celui du calcul
  d'origine, et tout désaccord entre les deux sera publié.
- **Composition des appariées d'origine**, régénérée à l'identique et persistée.
- **`Δ` par tissu des treize signatures**, avec intervalle rééchantillonné par tissu et par
  grappe ; mêmes intervalles pour `D_A`, `D_B` et leur rapport.
- **FDR de Benjamini-Hochberg** par signature et par nul, et les discordances comptées sur q.

## A2.3 Ce que ces calculs ne pourront pas faire

`Δ` ne dépend de la liste que par son profil de classes d'abondance et par l'exclusion de ses
propres gènes du nul. Il est aveugle à la co-expression et au lien de la liste avec l'âge.
**H2 ne pouvait donc détecter qu'un profil atypique, pas « quelque chose dans la construction »
d'une signature au sens large de la section 3.** Aucun calcul supplémentaire ne change cela.

## A2.4 Rectification, le même jour, avant réception des calculs

A2.1 (point 4) dit que la taille des appariées diffère de celle de la signature pour dix
signatures. C'est neuf : pour REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE, les quarante
appariées ont la taille exacte. Rien d'autre ne change.
