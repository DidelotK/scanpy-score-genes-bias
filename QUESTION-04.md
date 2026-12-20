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
