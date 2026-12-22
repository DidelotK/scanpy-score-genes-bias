# Rapport 02 — Le choix du modèle nul change la réponse sur 49 tissus GTEx

> ## Ce titre est faux, et l'analyse 03 l'a mesuré
>
> **Ajouté le 2026-12-20.** Tout ce que ce rapport attribue au *choix du
> modèle nul* vient en réalité d'un défaut d'implémentation de
> `scanpy.tl.score_genes`, que l'analyse 03 a isolé sur les mêmes 49 tissus.
> Avec un échantillonnage des contrôles par gène plutôt que par classe
> d'abondance, la discordance de **17 tissus sur 49** annoncée ci-dessous
> tombe à **0 sur 49**, le décalage du nul **passe sous la tolérance déclarée
> de 0,05** dans **49 tissus sur 49** — il ne s'annule pas pour autant, voir le
> §4 du rapport 03 —, et les **25** tissus significatifs après FDR se réduisent
> à **2**.
>
> Son pré-enregistrement [`QUESTION-03.md`](QUESTION-03.md) fixait le seuil
> `D_B ≤ 5` avant tout calcul et m'engageait, s'il était franchi, à l'écrire
> ici sans détour. `D_B = 0`.
>
> Ce qui survit : la méthode — apparier le nul sur l'abondance et non sur le
> seul nombre de gènes — reste la bonne question, et c'est elle qui a rendu le
> défaut visible ; un nul uniforme ne l'aurait jamais révélé. Le constat que
> markeR n'apparie que sur le nombre de gènes reste exact. Et SenMayo reste
> faiblement associé à l'âge dans la plupart des tissus GTEx (ρ médian
> +0,1371), ce que les trois variantes s'accordent à dire.
>
> Ce qui ne survit pas : l'ampleur, la significativité et l'interprétation.
> **Lire [`rapport-03-variantes.md`](rapport-03-variantes.md) avant ce
> rapport.** Celui-ci est conservé tel quel, avertissements compris, parce
> qu'effacer une conclusion fausse au lieu de la marquer rendrait le dépôt
> moins vérifiable, pas plus.

**Protocole pré-enregistré** dans [`QUESTION-02.md`](QUESTION-02.md), versionné
**sans ses résultats** (`b0dcf65`, 18:23, avec les deux scripts
`download_gtex.py` et `analyze_gtex.py`) deux heures avant eux (`a635124`,
20:30), et avant tout téléchargement d'expression.

**Une réserve sur cette antériorité, ajoutée le 2026-12-22.** Le commit des
résultats ajoute lui-même **24 lignes** à ce protocole : c'est l'amendement A1,
qui corrige la spécification du nul **uniforme** — l'un des deux objets que
comparent H1 et H3. Cet amendement est candide sur ses circonstances (défaut
trouvé par relecture du code pendant l'exécution, 49 tissus relancés
intégralement, première exécution conservée dans
`results/gtex/_avant_correction_nul_uniforme.json`), mais il n'a **pas
d'antériorité vérifiable sur les résultats**, et ce rapport ne le mentionnait
que dans sa section Reproductibilité, sans dire quand il avait été versionné.
Constat d'une relecture adverse.

**Chiffres** : tous issus de
[`results/gtex/resultats_gtex.json`](results/gtex/resultats_gtex.json) et des
deux JSON exploratoires, passés à `scripts/check_report_figures.py`.
**Ce contrôle n'est pas une garantie** : il vérifie qu'un nombre existe
*quelque part* dans les résultats, jamais qu'il désigne la bonne grandeur. Son
contrôle négatif, mesuré et versionné dans
[`results/controle_negatif_rapport-02-gtex.json`](results/controle_negatif_rapport-02-gtex.json),
est éloquent : les entiers sont détectés à **100 %**, mais les nombres à une
décimale à **0 %** et ceux à deux décimales à environ **10 %**. Le taux global
et le détail sont dans ce fichier ; ils se déplacent à chaque édition du
rapport, puisque le contrôle tire ses valeurs au format des nombres présents.
À lire comme un garde-fou contre les chiffres inventés ou périmés, rien de
plus.

---

## Verdict en une phrase

**Oui, et massivement** : sur 49 tissus, remplacer un modèle nul qui n'apparie
que le nombre de gènes par un modèle nul qui apparie aussi leur abondance fait
passer le nombre de tissus où SenMayo est significativement associé à l'âge
de **2 à 25** (après correction pour tests multiples). Les deux modèles se
contredisent sur **17 tissus sur 49** en p bruts et **23 sur 49** après
correction.

Mais le résultat le plus utile n'est pas celui-là. C'est le suivant : **le nul
apparié n'est pas centré sur zéro**, et dans les cas extrêmes il déclare
significative une corrélation de **ρ = +0,024**. Les deux modèles nuls ne
répondent pas à la même question, et aucun des deux ne répond à celle qu'on
croit poser.

> **Avertissement ajouté le 2026-12-19.** Le scoring utilisé ici réplique
> `scanpy.tl.score_genes`, dont la sélection des gènes de contrôle fait l'objet
> d'un défaut signalé et non corrigé
> ([scanpy#3845](https://github.com/scverse/scanpy/issues/3845),
> [PR#4373](https://github.com/scverse/scanpy/pull/4373) non fusionnée).
> Les chiffres de ce rapport décrivent donc le comportement du code tel qu'il
> est réellement utilisé, et non une propriété générale de l'appariement sur
> l'abondance. Voir la correction d'interprétation en section 4.

---

## 1. Pour un non-biologiste : de quoi parle-t-on

Une **signature** est une liste de gènes censée mesurer un phénomène. SenMayo
en compte 124 et prétend mesurer la **sénescence cellulaire** — ces cellules qui
cessent de se diviser sans mourir et déversent des facteurs inflammatoires,
soupçonnées d'être un moteur du vieillissement.

Pour tester une signature, on calcule un **score** par échantillon (en gros :
ces 124 gènes sont-ils plus actifs que la moyenne ?), puis on regarde si ce
score monte avec l'âge du donneur.

La question est : **une corrélation de 0,2 entre ce score et l'âge, c'est
beaucoup ?** Pour le savoir il faut un point de comparaison — un **modèle nul** :
que donnerait une liste de gènes *prise au hasard* ?

Il y a deux façons de tirer au hasard :

- **Nul uniforme** — 124 gènes au hasard dans tout le génome. C'est ce que fait
  markeR, la publication de référence sur GTEx.
- **Nul apparié** — 124 gènes au hasard, mais choisis pour être **aussi
  fortement exprimés** que ceux de SenMayo. Les gènes de SenMayo sont des
  gènes très actifs ; leur comparer des gènes pris n'importe où, c'est comparer
  des sprinteurs à la population générale.

Ce rapport mesure ce que ce choix change. Il ne porte pas sur la validité
biologique de SenMayo.

---

## 2. Les trois hypothèses pré-enregistrées

### H1 — Les deux nuls se contredisent : **confirmée**

| Mesure | Résultat | Seuil fixé d'avance |
|---|---|---|
| Tissus où les deux nuls divergent (p bruts) | **17 / 49** | ≥ 10 = change matériellement |
| Tissus où les deux nuls divergent (après FDR) | **23 / 49** | ≥ 10 = change matériellement |

Sur **15 des 17** divergences en p bruts, c'est le nul **apparié** qui déclare
significatif ce que le nul uniforme laisse passer — et non l'inverse.

### H2 — Le nul apparié n'est pas centré sur zéro : **confirmée**

**53 %** des tissus ont une moyenne de nul au-delà de |0,05|, pour un seuil
pré-enregistré de 25 %. La plage va de **−0,208** (amygdale) à **+0,148**
(tissu adipeux viscéral).

Autrement dit : dans l'amygdale, **n'importe quelle** liste de 124 gènes
d'abondance comparable corrèle avec l'âge à ρ ≈ −0,21. Les **13 régions
cérébrales sur 13** ont un nul négatif.

### H3 — Le sens du décalage n'est pas systématique : **confirmée**

L'appariement durcit le test dans **29 %** des tissus seulement — donc il
l'assouplit dans 71 %. Les seuils pré-enregistrés pour « systématique » étaient
≥ 90 % ou ≤ 10 %.

**La formulation « le nul non apparié est trop permissif » est donc fausse.**
Un nul non apparié n'est pas optimiste : il est non interprétable, parce que
l'erreur qu'il commet change de sens selon le tissu.

---

## 3. Le résultat le plus important, et le plus gênant

Le nul apparié rend **beaucoup plus de choses significatives** :

| | p < 0,05 bruts | q < 0,05 après FDR |
|---|---|---|
| Nul apparié | 26 / 49 | **25 / 49** |
| Nul uniforme | 13 / 49 | **2 / 49** |

On pourrait y lire un triomphe pour SenMayo. **Ce serait une erreur de lecture.**

Parmi les 25 tissus significatifs sous nul apparié, voici les **quatre plus
faibles corrélations observées** :

| Tissu | ρ observé | moyenne du nul | écart-type du nul | q (FDR) |
|---|---|---|---|---|
| Estomac | **+0,024** | −0,127 | 0,046 | 0,0023 |
| Cerveau — substance noire | **+0,060** | −0,142 | 0,054 | 0,0052 |
| Cerveau — moelle cervicale | **+0,080** | −0,029 | 0,049 | 0,0215 |
| Rein — cortex | **+0,108** | +0,001 | 0,034 | 0,0023 |

*(Correction du 2026-12-22 : ce tableau n'en montrait que trois, sous le libellé
« 3 ont une corrélation pratiquement nulle » — une expression non définie, sans
règle de sélection écrite, et dont la coupure implicite tombait exactement là où
le quatrième était exclu. Or le cortex rénal est le seul des quatre dont la
**moyenne du nul soit centrée** (+0,001) : il est déclaré significatif parce que
son nul est le plus **étroit** des quatre (0,034), pas parce qu'il est décalé.
C'est donc le seul que le mécanisme exposé juste après n'explique pas, et la
colonne d'écart-type est ajoutée pour qu'on puisse le voir. Le compte repris
plus loin, « au moins 3 tissus sur 49 », reste vrai et prudent par excès.
Constat d'une relecture adverse.)*

Dans l'estomac, le score SenMayo n'explique **rien** du tout de l'âge
(ρ = +0,024, soit 0,06 % de variance partagée). Le test le déclare pourtant
hautement significatif — parce qu'il ne pose pas la question qu'on croit.

> Le nul apparié répond à : **« cette liste se comporte-t-elle autrement qu'une
> liste aléatoire de même abondance ? »**
> Il ne répond pas à : **« cette liste est-elle un bon marqueur de l'âge ? »**

Ces deux questions sont confondues dans la littérature sur les signatures. Elles
donnent ici des réponses opposées dans au moins 3 tissus sur 49.

Pour mémoire, sur les 25 tissus significatifs, **12 seulement** atteignent
ρ ≥ 0,20. La médiane de ρ sur les 49 tissus est de **+0,120**, et 40 tissus
sur 49 ont un ρ positif.

---

## 4. D'où vient le décalage du nul — analyse exploratoire

**Cette section n'est pas pré-enregistrée.** Elle a été écrite après avoir vu
les résultats, pour tenter d'expliquer H2. Elle vaut comme piste, pas comme
démonstration.

### Le fait qui oriente tout

Le nul **uniforme** est centré sur zéro dans **49 tissus sur 49** (plage −0,012
à +0,028 ; aucun tissu au-delà de |0,05|). Le nul **apparié** dérive dans 53 %
des tissus. **C'est donc l'appariement sur l'abondance qui crée le décalage**,
pas le vieillissement.

### Première hypothèse : rejetée

J'ai supposé que le décalage venait de la différence de pondération entre la
liste (qui suit la répartition très inégale de SenMayo sur les classes
d'abondance) et ses contrôles (50 gènes par classe, donc une répartition plate).
Prédiction confrontée à l'observation sur les 49 tissus : **ρ = 0,210,
p = 0,148**. **Le modèle ne prédit pas le décalage** — il en sous-estime
l'ampleur d'un ordre de grandeur (−0,018 attendu contre −0,208 observé dans
l'amygdale).

### Seconde hypothèse : fortement soutenue

Le décalage du nul suit la **dérive d'ensemble du transcriptome avec l'âge**,
c'est-à-dire la corrélation entre la moyenne de *tous* les gènes du tissu et
l'âge :

**Spearman ρ = 0,756, p = 3,49 · 10⁻¹⁰** sur 49 tissus
(Pearson r = 0,757). Voir [`fig05_mecanisme.png`](results/gtex/fig05_mecanisme.png).

L'explication cohérente avec les deux faits : dans le nul uniforme, la liste et
ses contrôles ont la même composition en abondance, donc la dérive globale
s'annule exactement à la soustraction. Dans le nul apparié, la liste suit le
profil d'abondance de SenMayo alors que ses contrôles restent plats sur les
mêmes classes : les compositions diffèrent, la soustraction n'annule plus qu'une
partie de la dérive, et le nul en hérite le reste.

### Correction d'interprétation — ajoutée le 2026-12-19

**La version initiale de ce rapport attribuait le phénomène à l'appariement sur
l'abondance en général, et visait `scanpy.tl.score_genes` *et*
`Seurat::AddModuleScore`. Les deux affirmations étaient trop larges.** Après
lecture des deux codes sources et vérification de l'antériorité :

**1. Les deux implémentations diffèrent.** Dans `scanpy/tools/_score_genes.py`
(1.10.4), la ligne 241 itère sur les classes d'abondance *occupées* par la
signature, la ligne 249 y prend exactement `ctrl_size` gènes **par classe**, la
ligne 155 en fait une union et les lignes 163-167 une **moyenne unique et
plate** : la pondération est perdue. Dans `Seurat`, `R/utilities.R`, les lignes
287-298 d'`AddModuleScore` tirent `ctrl` gènes **pour chaque gène** de la
signature, donc avec la bonne pondération ; la ligne 299 (`unique()`) ne
l'écrase que partiellement. **Seurat n'est pas atteint de la même façon que
scanpy**, et l'écrire était une erreur de ma part.

**2. Le défaut de scanpy est déjà signalé, et la correction déjà écrite.**
[scverse/scanpy#3845](https://github.com/scverse/scanpy/issues/3845) (ouverte
le 23/10/2025, toujours ouverte, jalon 1.14.0) décrit exactement ce
comportement et sa déviation par rapport à Tirosh et al. 2016.
[scverse/scanpy#4373](https://github.com/scverse/scanpy/pull/4373) (21/09/2026,
**ouverte et non fusionnée**) implémente des contrôles appariés par gène sous
une option `ctrl_per_gene`. Je ne revendique donc ni la découverte du défaut,
ni la correction.

**3. Ce que cela change pour les chiffres de ce rapport.** Mon score primaire
réplique `scanpy.tl.score_genes` à 1,2 · 10⁻¹⁴ près, et mon nul apparié tire
lui aussi ses contrôles à plat par classe. **Il reproduit donc fidèlement le
défaut.** Le décalage mesuré en H2 peut être en grande partie cet artefact
logiciel connu, et non une propriété de l'appariement sur l'abondance. Les
chiffres restent exacts — ils décrivent le comportement du code **tel qu'il est
réellement utilisé**, la correction n'étant pas fusionnée — mais leur portée
est plus étroite que ce que j'avais écrit.

**4. Ce qui reste ouvert.** Ni l'issue ni la PR ne mesurent la conséquence sur
des données réelles : le reproducteur de l'issue est une matrice aléatoire, la
PR ne montre qu'une reproduction synthétique « with no intended biological
signal », et aucune des deux ne cite d'analyse publiée affectée. La question
« combien de la discordance 23/49 survit à la correction ? » reste donc sans
réponse. C'est l'objet de l'analyse 03.

Un débat méthodologique est par ailleurs ouvert chez les mainteneurs : le
28/09/2026, MLubetzki demande sur la PR « This was not implemented in the
Tirosh reference, no? », et l'auteur répond le même jour que « Tirosh et al.
don't actually describe any weighting ». La forme correcte du jeu de contrôles
n'est donc pas tranchée en amont.

### Ce qui subsiste du mécanisme

Je n'ai pas démontré ce mécanisme : ρ = 0,756 est une corrélation entre deux
quantités tirées des mêmes données, pas une preuve causale. Ce qu'il faudrait
pour trancher est en section 7.

---

## 5. Ce que cela dit de markeR, et ce que cela ne dit pas

markeR (*NAR Genom Bioinform* 8(2):lqag057, 2026) conclut sur GTEx avec un nul
qui n'apparie que le nombre de gènes. Ce travail montre que ce choix n'est pas
neutre : il change la réponse sur 17 à 23 tissus sur 49.

**Ce que je ne prétends pas** : je n'ai pas reproduit leur pipeline et je ne
chiffre aucune concordance avec eux. Leur liste tissu par tissu est dans des
figures supplémentaires que je n'ai pas pu lire, et leur critère de
significativité (score **et** enrichissement, ou **ou**) ne m'est pas clair
dans le texte publié. La comparaison reste qualitative, comme annoncé au
pré-enregistrement.

**Ce que je soutiens** : aucune des deux analyses — la leur ni la mienne — ne
mesure ce que le lecteur croit lire. La leur compare SenMayo à des gènes
d'abondance quelconque ; la mienne le compare à des gènes de même abondance,
mais avec un jeu de contrôles dont on sait depuis octobre 2025 qu'il est mal
pondéré. La bonne conclusion n'est pas « SenMayo marche mieux qu'on croyait »,
c'est **« le cadre d'évaluation des signatures ne permet pas de conclure en
l'état »** — et savoir laquelle des deux faiblesses pèse le plus demande
l'analyse 03.

---

## 6. Limites

- **L'âge GTEx est en 6 tranches de 10 ans**, avec énormément d'ex æquo, et la
  tranche 70-79 ne compte que 32 sujets sur les 948 retenus (33 sur les 980
  sujets GTEx avant déduplication). Même limite pour markeR.
- **GTEx est post-mortem et transversal.** Les causes et circonstances de décès
  varient avec l'âge et touchent le transcriptome, en particulier les gènes
  inflammatoires — soit exactement la nature de SenMayo. La dérive globale mise
  en évidence en section 4 pourrait en partie venir de là plutôt que du
  vieillissement.
- **Aucune correction de composition cellulaire.** markeR a vérifié ce point
  avec xCell2 et conclut à une faible influence ; ce n'est pas reproduit ici.
- **Les 49 tissus ne sont pas indépendants** : 13 régions cérébrales, 2 sites
  de peau, 3 artères, et les mêmes 948 sujets contribuent à de nombreux tissus.
  La correction FDR les traite comme indépendants, ce qui est faux et rend les
  q optimistes.
- **La section 4 est exploratoire**, écrite après avoir vu les résultats.
- **20 000 tirages** par nul et par tissu, soit une résolution de 5 · 10⁻⁵.
  Les p affichés à 0,0000 valent « < 5 · 10⁻⁵ », pas zéro.

---

## 7. Ce qu'il faudrait pour trancher

1. **Refaire les 49 tissus avec des contrôles appariés par gène**, selon la
   logique de [PR#4373](https://github.com/scverse/scanpy/pull/4373), et
   mesurer combien de la discordance 23/49 survit. C'est l'analyse 03, et c'est
   la seule façon de savoir si ce rapport décrit un artefact logiciel ou un
   problème propre à l'appariement. (Les points 1 et 2 de la version initiale
   de cette liste — démontrer le mécanisme, implémenter la correction — ont été
   retirés : l'un est dans l'issue #3845, l'autre dans la PR #4373.)
3. **Refaire la mesure sur une cohorte longitudinale vivante**, où ni la mort
   ni le délai post-mortem ne corrèlent avec l'âge.
4. **Lire la figure supplémentaire S7 de markeR** pour lever l'ambiguïté sur
   leur liste de tissus et rendre la comparaison quantitative.

---

## 8. Données et reproduction

| Source | Accession | Contenu retenu |
|---|---|---|
| GTEx v8 | `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz` | 49 tissus, 17 329 échantillons, 948 sujets |
| Signature | MSigDB `SAUL_SEN_MAYO` (M45803) | 124 gènes exposés (125 annoncés par la publication) |

GTEx Consortium, *Science* 369, 1318-1330 (2020), doi:10.1126/science.aaz1776.
Saul et al., *Nat Commun* 13:4827 (2022), PMID 35974106.

```
python scripts/download_senmayo.py
python scripts/download_gtex.py          # 1,6 Go, puis découpage par tissu
python scripts/analyze_gtex.py --device cuda --n-random 20000   # 31 min
python scripts/explore_mecanisme_nul.py --tendance              # exploratoire
```

Graine fixée à 0, versions épinglées dans `requirements.txt`. `data/` n'est pas
versionné. La première exécution, faite avec un nul uniforme mal spécifié
(amendement A1 de `QUESTION-02.md`), est conservée dans
`results/gtex/_avant_correction_nul_uniforme.json` : les trois verdicts y sont
identiques, seul H3 passe de 35 % à 29 %.
