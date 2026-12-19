# Rapport 02 — Le choix du modèle nul change la réponse sur 49 tissus GTEx

**Protocole pré-enregistré** dans [`QUESTION-02.md`](QUESTION-02.md), écrit avant
tout téléchargement d'expression. Tous les chiffres de ce rapport proviennent de
[`results/gtex/resultats_gtex.json`](results/gtex/resultats_gtex.json), vérifié
automatiquement par `scripts/check_report_figures.py`.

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

Parmi les 25 tissus significatifs sous nul apparié, **3 ont une corrélation
pratiquement nulle** :

| Tissu | ρ observé | moyenne du nul | q (FDR) |
|---|---|---|---|
| Estomac | **+0,024** | −0,127 | 0,0023 |
| Cerveau — substance noire | **+0,060** | −0,142 | 0,0052 |
| Cerveau — moelle cervicale | **+0,080** | −0,029 | 0,0215 |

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

**Spearman ρ = 0,756, p = 3,5 · 10⁻¹⁰** sur 49 tissus
(Pearson r = 0,757). Voir [`fig05_mecanisme.png`](results/gtex/fig05_mecanisme.png).

L'explication cohérente avec les deux faits : dans le nul uniforme, la liste et
ses contrôles ont la même composition en abondance, donc la dérive globale
s'annule exactement à la soustraction. Dans le nul apparié, la liste suit le
profil d'abondance de SenMayo alors que ses contrôles restent plats sur les
mêmes classes : les compositions diffèrent, la soustraction n'annule plus qu'une
partie de la dérive, et le nul en hérite le reste.

**Si cette lecture est juste, elle vise `scanpy.tl.score_genes` et
`Seurat::AddModuleScore` eux-mêmes** — pas SenMayo. Leur jeu de contrôles est
apparié en *appartenance* aux classes d'abondance mais plat en *pondération*,
ce qui ne neutralise pas une dérive globale pour une signature au profil
d'abondance déséquilibré. Ces deux fonctions sont utilisées dans des milliers
de publications.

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
d'abondance quelconque ; la mienne le compare à des gènes de même abondance
mais sur un nul qui dérive avec le tissu. La bonne conclusion n'est pas
« SenMayo marche mieux qu'on croyait », c'est **« le cadre d'évaluation des
signatures ne permet pas de conclure en l'état »**.

---

## 6. Limites

- **L'âge GTEx est en 6 tranches de 10 ans**, avec énormément d'ex æquo, et la
  tranche 70-79 ne compte que 33 sujets sur 948. Même limite pour markeR.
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

1. **Tester le mécanisme directement** : construire des signatures synthétiques
   de profil d'abondance contrôlé, et vérifier que le décalage du nul suit le
   déséquilibre du profil comme le prédit la section 4. C'est une expérience
   *in silico* pré-enregistrable, qui donnerait une réponse causale.
2. **Un contrôle qui pondère ses classes** comme la signature, au lieu de 50
   gènes par classe. Si le décalage disparaît, le défaut est bien dans
   `score_genes` et la correction est à une dizaine de lignes.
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
