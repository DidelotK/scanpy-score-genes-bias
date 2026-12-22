# scanpy-score-genes-bias

*Anciennement `horloges-vieillissement` : les anciens liens sont redirigés.*

**Ce dépôt mesure un défaut de `scanpy.tl.score_genes`, et l'effet de la correction
proposée en amont.** Il ne porte aucune conclusion biologique sur le vieillissement :
il évalue un **instrument de mesure**, pas un phénomène.

> **English summary.** `scanpy.tl.score_genes` builds its control set by sampling one
> control group **per occupied expression bin** instead of one **per signature gene**
> ([scverse/scanpy#3845](https://github.com/scverse/scanpy/issues/3845)). This biases the
> matched null. We measure that bias across 49 GTEx tissues and ~100 synthetic gene lists,
> under hypotheses committed before any computation (thresholds were set after a calibration
> on random lists and before any published gene set was scored). Main results: the matched
> null moves further from zero under the current weighting for **every** list structure
> tested; the size of the shift correlates with a structural property of the list,
> computable from the expression matrix, **once list size is controlled** (partial Spearman
> 0.66 and 0.73, on lists built to spread that property; the link is partly expected by
> construction, and it does not predict the shift of one given list); on 13 published
> senescence/ageing gene sets, the correction proposed in
> [PR #4373](https://github.com/scverse/scanpy/pull/4373) cuts the number of gene set ×
> tissue pairs where the choice of null flips the significance call **from 87 to 17** out
> of 637. In the remaining 17 the two p-values are close (all between 0.039 and 0.076), with
> a small systematic shift left. On 26 random lists of the same sizes the count goes from 61 to 10 out
> of 1,274, but 3 of those 10 oppose clearly different p-values. On 160 gene sets **drawn at random from MSigDB**, the same count
> goes **from 902 to 85** out of 7,837 (ratio 0.094; 0.149 outside brain, which carries 59 % of the
> disagreements). Tests are one-sided (score increasing with age), p-values are uncorrected,
> tissues share donors, and the nulls ignore co-expression, so these counts are not counts of
> true associations. Only
> open-access, de-identified data is used. No human outside the project has reviewed this
> yet. Full reports in English: [analysis 04](report-04-en.md) and [analysis 05](report-05-en.md);
> the French versions are the reference, and the pre-registrations are in French only.

Sous-projet de [`recherche-bio`](../README.md), dont les principes s'appliquent ici :
données publiques uniquement, reproductibilité d'abord, honnêteté des résultats,
**aucune conclusion clinique**.

## Le défaut, en une image

Pour savoir si une liste de gènes est associée à l'âge, on la compare à des listes
témoins tirées au hasard **à abondance appariée** : c'est le groupe témoin de
l'expérience. `score_genes` constitue ce témoin en tirant un jeu de contrôle **par
classe d'abondance occupée**, et non **un par gène de la signature**. Deux gènes de la
signature qui tombent dans la même classe comptent donc pour un seul tirage de contrôle,
et une classe qui n'en contient qu'un pèse autant qu'une classe qui en contient trente.
Le témoin ne reflète plus la composition de la liste qu'il est censé apparier.

Trois pondérations sont comparées dans ce dépôt :

| | pondération | rôle |
|---|---|---|
| **A** | `scanpy` actuel : un jeu de contrôle par classe occupée | le comportement publié |
| **B** | PR #4373, `ctrl_per_gene` : un jeu par gène de la signature | **primaire**, la correction proposée |
| **C** | Seurat | comparateur externe |

Le score primaire de ce dépôt est **vérifié identique à `scanpy.tl.score_genes`**
(scanpy 1.10.4, venv séparé, voir `requirements-scanpy-test.txt`) : ce qui est mesuré ici
est bien le comportement du logiciel, pas une réimplémentation approximative.

## Ce que ce dépôt établit

Quatre hypothèses, **commitées le 20 décembre 2026 avant tout calcul**
([`QUESTION-04.md`](QUESTION-04.md)). Leurs seuils ont été fixés le même soir, après une
calibration sur des listes synthétiques et **avant de scorer la moindre signature publiée**.
Une exception, qui compte : le seuil de H1 a été fixé en connaissant sa première mesure.
Aucun seuil n'a bougé ensuite ; les amendements sont additifs et datés.

| | question | verdict | chiffre principal |
|---|---|---|---|
| **H1** | le biais est-il prédictible depuis la seule structure de la liste ? | **atteinte** sur la réplication seule | ρ partiel 0,661 (mesure sans verdict), puis **0,728** sur un second tirage (seuil 0,40, fixé après la première mesure) |
| **H2** | à structure voisine, une signature publiée subit-elle le même biais qu'une liste aléatoire ? | **atteinte**, preuve faible | 13 signatures sur 13 ; seul un grand écart aurait été vu, et le test était presque acquis par construction |
| **H3** | les signatures de sénescence ont-elles cette structure ? | atteinte, **réserve sérieuse** | 10 jeux sur 11 jugeables au-dessus du 95ᵉ centile |
| **H4** | la correction supprime-t-elle **tout** désaccord entre les deux nuls ? | **rejetée**, mais les restes sont marginaux | 87 désaccords → **17** sur 637 ; 7 listes sur 13 en gardent |

**H1 — l'ampleur du biais suit la structure de la liste.** Pour les 99 listes des deux
tirages, le nul de `scanpy` s'éloigne de zéro **davantage** que le nul corrigé, en médiane
sur les tissus. Il n'a pas de sens constant : selon la liste et le tissu, il décale vers le
haut ou vers le bas. À taille contrôlée, son ampleur corrèle avec une quantité `W` qui se
calcule depuis la seule matrice d'expression, sans jamais regarder l'âge. *Réserve que nous
énonçons nous-mêmes* : `W` mesure la distance entre les deux pondérations comparées, donc
une relation était attendue par construction. C'est une vérification de cohérence, pas une
découverte.

**H2 — à structure voisine, le biais des 13 signatures est dans la plage de celui de listes
aléatoires.** Deux limites sérieuses. La marge est large : un biais doublé aurait été rejeté
pour 8 signatures sur 13, un biais divisé par deux pour 3 seulement. Et la mesure ne dépend
que de la répartition des gènes entre classes d'abondance, donc elle ne pouvait pas voir une
particularité biologique. Après coup, on constate aussi que `W` et la taille ne suffisent pas
à prévoir le biais d'une liste *particulière* : entre listes de structure voisine, il varie
encore d'un facteur 2 à 4,9.

**H4 — la correction fait l'essentiel du travail, sans tout supprimer.** Nous avions prédit
zéro désaccord ; il en reste, l'hypothèse est donc rejetée. 87 désaccords deviennent 17, de
façon très inégale selon les listes. Sous scanpy, l'écart médian entre les deux p d'un
désaccord est de 0,2214 ; sous la correction il est de **0,0144**, de part et d'autre de
0,05. Ce ne sont pas des conclusions opposées, mais ce n'est pas non plus du pur hasard : le
nul apparié garde un p le plus souvent un peu plus grand. Cette lecture a été faite **après
coup**, sur 13 signatures et des p non corrigés. Avec un FDR par liste, 70 désaccords deviennent 3.
Sur 26 listes aléatoires de mêmes tailles, calculées ensuite, 61 désaccords deviennent 10, mais
**3 de ces 10 opposent des p franchement différentes** : la correction peut laisser de vrais écarts. Le contrôle de puissance pré-enregistré est
satisfait (médiane de `D_A` à 4 > 2).

**H3 — à lire pour ce qu'elle dit.** Son énoncé honnête n'est pas « les signatures de
sénescence sont particulières » mais **« les ensembles de gènes annotés ne sont pas des
tirages uniformes »**, ce qui est beaucoup plus faible. Deux raisons, toutes deux écrites
dans le rapport : 4 des 13 signatures retenues sont **strictement incluses** dans une
autre, donc il y a au plus 9 unités indépendantes sur 13 et 8 sur 11 — le p binomial est
anticonservateur ; et le comparateur qui ferait de H3 un vrai test, des jeux de taille
appariée **sans rapport avec la sénescence**, manquait. L'analyse 05 l'a apporté : ce
déséquilibre est courant dans les listes publiées, et rien ne montre que celles de sénescence
soient à part.

**Analyse 05 — le même défaut, sur des listes publiées tirées au sort.** Règles commitées avant le
calcul ([`QUESTION-05.md`](QUESTION-05.md)), détail dans le
[rapport 05](rapport-05-listes-publiees.md).

| | question | verdict | chiffre principal |
|---|---|---|---|
| **K1** | les signatures de sénescence sont-elles plus déséquilibrées que des listes comparables ? | **indéterminée** | rang moyen 0,59 [0,35 ; 0,83], 9 unités seulement |
| **K2** | le déséquilibre est-il courant dans les listes publiées ? | **atteinte**, attendue | 84,8 % de 5 437 listes au-dessus du 95ᵉ centile |
| **K3** | le lien entre `W` et le biais tient-il sur des listes réelles ? | **atteinte**, en partie par construction | ρ partiel 0,637 [0,557 ; 0,710] |
| **K4** | la correction divise-t-elle au moins par deux les désaccords ? | **atteinte** | 902 → **85** sur 7 837 ; rapport 0,094, et 0,149 hors cerveau |
| **K5** | les désaccords restants opposent-ils des p voisines ? | **atteinte**, presque acquise | 84 sur 85 |

Le cerveau porte 59 % des désaccords de `scanpy`, pour 27 % des comparaisons. Face à des témoins
de même abondance, on compte 1 124 résultats à p < 0,05 avec le score actuel et 504 avec le score
corrigé ; ce ne sont pas des nombres d'associations vraies. **Tous les tests de H4, K4 et K5 sont
unilatéraux** : ils ne voient que les hausses avec l'âge. En bilatéral, la conclusion de K4 tient (1 123 → 132).

## Ce que ce dépôt ne dit pas

- **Rien sur la biologie du vieillissement ou de la sénescence.** Le sujet est un
  instrument de mesure. Aucune affirmation sur la sénescence comme phénomène biologique.
- **Aucune conclusion clinique**, sur quiconque. Ce n'est pas un avis médical.
- **Aucun jugement sur scanpy comme logiciel.** Le défaut est documenté publiquement par
  ses propres mainteneurs et une correction est proposée ; ce dépôt la mesure.
- **Rien sur les listes qu'il n'a pas testées.** Les règles d'inclusion sont écrites, les
  signatures écartées sont nommées et comptées, jamais complétées ou extrapolées.

## Vérifier un chiffre sans tout rejouer

Tout nombre d'un rapport doit se retrouver dans `results/` :

```powershell
.\.venv\Scripts\python.exe -I scripts\verifie_rapport04.py
```

Son contrôle négatif perturbe le dernier chiffre de chaque nombre et exige qu'au moins
75 % des coquilles soient rejetées — **un vérificateur qui accepte tout ne vérifie rien**.
Sa limite est écrite plus bas, et elle est importante : il vérifie qu'un nombre *existe*
dans les résultats, jamais que la phrase l'attache à la *bonne grandeur*.

## État d'avancement

Travail en cours, et le README le dit plutôt que de laisser croire à un résultat clos.

- **Analyse 04 : les quatre hypothèses sont mesurées**, sur 13 signatures
  ([rapport](rapport-04-structure-artefact.md), [en anglais](report-04-en.md)).
- **Analyse 05 : terminée**, sur 400 listes publiées tirées au sort
  ([rapport](rapport-05-listes-publiees.md), [en anglais](report-05-en.md)).
- **Portée.** Aucune des quatre hypothèses ne dit quelles
  conclusions publiées seraient à revoir : ce dépôt mesure un biais, pas ce qu'il invalide.
- **Compléments de l'analyse 04 : terminés.** Deux relectures adverses avaient trouvé des
  obligations de notre propre pré-enregistrement non tenues (H4 sur listes aléatoires, FDR,
  intervalles). Elles le sont depuis (amendement 2 de [`QUESTION-04.md`](QUESTION-04.md),
  tableaux 8 et 9 du rapport). Aucun verdict ne change ; H2 donne le même résultat à taille exacte.
- **Relecture humaine extérieure : aucune à ce jour.** C'est la limite la plus sérieuse de ce
  travail, et elle n'est pas technique.

## Analyse 01 — la signature de sénescence SenMayo se réplique-t-elle ?

- **La question, et ses critères de succès et d'échec** : [`QUESTION.md`](QUESTION.md)
  (pré-enregistrée avant toute donnée, amendements datés en fin de document).
- **Le verdict et ses limites** : [`rapport-01-replication.md`](rapport-01-replication.md).
- **Les chiffres bruts** : `results/resultats.json`, `results/resultats.csv`.

En une phrase : on teste si le score SenMayo est associé à l'âge **plus
fortement que des listes de gènes tirées au hasard, de même taille et de même
abondance**, sur trois cohortes publiques indépendantes et trois tissus.

## Rejouer l'analyse sur une machine vierge

Prérequis : Python 3.12 et une connexion réseau. Environ 110 Mo de
téléchargements, dont un fichier d'annotation de 86 Mo.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

```powershell
.\.venv\Scripts\python.exe -I scripts\download_senmayo.py
```

```powershell
.\.venv\Scripts\python.exe -I scripts\download_gse113957.py
```

```powershell
.\.venv\Scripts\python.exe -I scripts\download_gse164471.py
```

```powershell
.\.venv\Scripts\python.exe -I scripts\download_gse53890.py
```

```powershell
.\.venv\Scripts\python.exe -I scripts\analyze.py --device numpy
```

`data/` est dans `.gitignore` : aucune donnée n'est versionnée, tout est
re-téléchargé par les scripts. Chaque téléchargement inscrit sa taille et son
SHA256 dans `data/checksums.json`.

Les seeds sont fixés (`SEED = 0`) et les versions épinglées dans
`requirements.txt` : deux exécutions donnent des chiffres identiques.

### Variante GPU (facultative)

Le GPU n'est pas nécessaire et **n'accélère pas** cette analyse (voir plus bas).
Le chemin existe et est vérifié :

```powershell
.\.venv\Scripts\python.exe -m pip install torch --index-url https://download.pytorch.org/whl/cu128
```

```powershell
.\.venv\Scripts\python.exe -I scripts\analyze.py --device cuda
```

La RTX 5090 est une **Blackwell sm_120** : seuls les builds PyTorch CUDA 12.8+
ont des noyaux compilés pour cette architecture. Vérification :
`torch.cuda.get_device_capability(0)` doit renvoyer `(12, 0)`.

## Tests

```powershell
.\.venv\Scripts\python.exe -I scripts\test_concordance.py
```

Vérifie que les quatre chemins de calcul du contrôle négatif (boucle scipy de
référence, numpy vectorisé, torch CPU, torch CUDA) donnent le même résultat.
Mesuré : écart maximal **1,1·10⁻¹⁶**. Le même calcul en float32 sur GPU dévie
de 2,9·10⁻⁸, ce qui justifie le float64 imposé dans `permnull.py`.

```powershell
.\.venv-scanpy-test\Scripts\python.exe -I scripts\test_score_genes.py
```

Vérifie que le score primaire est numériquement identique à
`scanpy.tl.score_genes`. Mesuré : écart maximal **1,2·10⁻¹⁴** sur les trois
jeux. Ce test a besoin d'un environnement **sans torch** (voir ci-dessous) :

```powershell
python -m venv .venv-scanpy-test
```

```powershell
.\.venv-scanpy-test\Scripts\python.exe -m pip install -r requirements-scanpy-test.txt
```

**Ne jamais installer torch dans ce venv**, ni scanpy dans le venv principal :
les deux s'excluent (section suivante). C'est la raison pour laquelle
`requirements.txt` ne contient **que** ce qu'importe l'analyse — numpy, pandas,
scipy, matplotlib, pyarrow — et rien d'autre.

## Piège d'environnement : `pyarrow` et `torch` s'excluent à l'import

Constaté sur cette machine (Windows 11, torch 2.11.0+cu128, pyarrow 18.1.0),
**reproductible et non intermittent** :

```
python -c "import pyarrow; import torch"
-> OSError: [WinError 1114] Une routine d'initialisation d'une bibliothèque
   de liens dynamiques (DLL) a échoué. Error loading "...\torch\lib\c10.dll"

python -c "import torch; import pyarrow"   -> OK
```

Les deux paquets embarquent des DLL runtime incompatibles ; celui chargé en
second ne peut plus initialiser les siennes. La cause est **`pyarrow`**, pas
pandas : `import pandas` échoue seulement parce que pandas importe pyarrow, et
`import scanpy` / `import anndata` parce qu'ils importent pandas.

Deux conséquences, toutes deux traitées dans le dépôt :

1. Les scripts qui peuvent utiliser le GPU importent d'abord
   [`scripts/_torch_first.py`](scripts/_torch_first.py), qui charge torch avant
   tout le reste. Ce module ne lève jamais : sans torch, seuls les backends GPU
   deviennent indisponibles.
2. Le test d'équivalence avec scanpy tourne dans `.venv-scanpy-test`, un
   environnement séparé **sans torch**.

À ne pas confondre avec le **contrôle d'application de Windows**, qui produit un
message différent (« Une stratégie de contrôle d'application a bloqué ce
fichier ») et qui, lui, est bien intermittent : un blocage de ce type a été
observé une fois au premier import de `numba` juste après son installation,
puis ne s'est plus reproduit (5 imports consécutifs réussis).

## Ce que le GPU apporte ici : un facteur ~2, pas davantage

Mesuré par `scripts/bench_backends.py` (4 000 tirages, extrapolé à 100 000, sur
un nul et les trois jeux) :

| Étape | numpy (CPU) | torch CUDA (RTX 5090) |
|---|---|---|
| Tirage des indices aléatoires | 4,3 min | 4,3 min (identique, reste sur CPU) |
| Calcul des scores et des corrélations | 5,1 min | **0,1 min** |
| **Total** | **9,4 min** | **4,3 min** |

Deux enseignements, et le second compte plus que le premier.

**Le GPU accélère la partie qu'il touche d'un facteur ~85** (7,7 s → 0,09 s sur
GSE113957). Mais le gain global plafonne à ~2× parce que le **tirage des indices
aléatoires** s'exécute en numpy sur CPU dans les deux cas et domine désormais le
temps de paroi. Loi d'Amdahl, cas d'école.

**Le vrai gain n'était pas le GPU, c'était la vectorisation.** La première
version appelait `scipy.stats.spearmanr` et une indexation pandas une fois par
tirage ; la remplacer par un *gather* en bloc et un Spearman matriciel sur rangs
précalculés a donné environ **2 600× par tirage**, sur CPU, avant toute
considération de GPU. C'est ce qui a rendu les 100 000 tirages possibles.

Le tirage des indices pourrait aussi passer sur GPU, mais cela changerait le
flux de nombres aléatoires et ferait perdre l'accord **bit-à-bit** entre les
deux backends (mesuré : `max|delta| = 0,00e+00`). Cet accord exact vaut mieux
que quatre minutes, donc le tirage reste en numpy.

Par défaut, `--device numpy` suffit largement. Le chemin CUDA est vérifié et
servira surtout si l'analyse passe un jour sur des atlas single-cell
(`scvi-tools`), où les matrices changent d'ordre de grandeur.

```powershell
.\.venv\Scripts\python.exe -I scripts\bench_backends.py --n-sets 4000
```

## Organisation

```
QUESTION.md                  question pré-enregistrée + amendements datés
rapport-01-replication.md    verdict, jeux de données, limites
requirements.txt             versions épinglées
scripts/
  common.py                  téléchargement, checksums, parsing GEO
  _torch_first.py            contourne le conflit pyarrow/torch
  download_senmayo.py        signature SenMayo depuis MSigDB
  download_gse113957.py      fibroblastes dermiques
  download_gse164471.py      muscle squelettique
  download_gse53890.py       cortex frontal
  permnull.py                noyau vectorisé du contrôle négatif (numpy/torch)
  analyze.py                 pipeline d'analyse, écrit results/
  test_concordance.py        concordance des 4 backends
  test_score_genes.py        équivalence avec scanpy.tl.score_genes
data/                        gitignoré — re-téléchargeable intégralement
results/                     chiffres et figures produits par analyze.py
```

## Analyse 02 — GTEx, 49 tissus

Pré-enregistrement : [`QUESTION-02.md`](QUESTION-02.md).
Rapport : [`rapport-02-gtex.md`](rapport-02-gtex.md).

```powershell
python scripts/download_gtex.py        # 1,6 Go, decoupe en 49 parquet (2,3 Go)
python scripts/analyze_gtex.py --device cuda --n-random 20000   # ~31 min
python scripts/explore_mecanisme_nul.py --tendance              # exploratoire
python scripts/check_report_figures.py rapport-02-gtex.md results/gtex/resultats_gtex.json results/gtex/tendance_globale.json results/gtex/mecanisme_nul.json
```

Le choix du modèle nul fait passer le nombre de tissus où SenMayo est
significativement associé à l'âge de 2 à 25 sur 49 (après FDR). Le nul apparié
n'est pas centré sur zéro dans 53 % des tissus, alors que le nul uniforme l'est
dans 49 tissus sur 49.

> **Ce résultat est annulé par l'analyse 03.** Il mesurait un défaut
> d'implémentation de `scanpy.tl.score_genes`, pas une propriété des modèles
> nuls. Lire le rapport 03 avant celui-ci.

## Analyse 03 — à quoi tient le résultat de l'analyse 02 ?

Pré-enregistrement : [`QUESTION-03.md`](QUESTION-03.md), versionné seul avant
la première ligne du scoring corrigé.
Rapport : [`rapport-03-variantes.md`](rapport-03-variantes.md).

```powershell
python scripts/test_ctrlvariants.py                                  # verification des trois variantes
python scripts/analyze_gtex_variants.py --device cuda --n-random 20000   # ~180 min, reprise par tissu
python scripts/accord_variantes.py
python scripts/check_report_figures.py rapport-03-variantes.md results/gtex/resultats_variantes.json results/gtex/accord_variantes.json results/tests_variantes_controle.json --self-test
```

Les mêmes 49 tissus, notés sous trois façons de constituer les gènes de
contrôle : scanpy tel quel, la correction proposée par la PR #4373, et Seurat.
Le score observé ne change presque pas (corrélation des ρ = 0,9824), mais le
nul, lui, change tout : la discordance entre les deux modèles nuls passe de
17 tissus sur 49 à **0 sur 49**, et les tissus significatifs après FDR de
**25 à 2**. L'analyse 02 décrivait l'artefact logiciel.

> **Corrigé par l'analyse 04.** Ce « 0 sur 49 » ne vaut que pour SenMayo. Étendu à
> 13 autres signatures, il est **faux comme généralité** : 7 listes sur 13 gardent au
> moins un désaccord après correction, tous entre p-values voisines. La conclusion d'annulation complète
> était tirée d'une seule liste. Voir la section suivante.

## Analyse 04 — le biais est-il général, et la correction suffit-elle ?

Pré-enregistrement : [`QUESTION-04.md`](QUESTION-04.md), versionné seul avant tout
calcul, avec ses quatre hypothèses et **leurs clauses de falsification** ; les seuils sont
venus après la calibration (amendement 1). Amendements et corrections en fin de document,
additifs et datés.
Cadrage : [`BRIEF-04-multi-signatures.md`](BRIEF-04-multi-signatures.md).
Rapport : [`rapport-04-structure-artefact.md`](rapport-04-structure-artefact.md),
assemblé depuis [`rapport-04-source.md`](rapport-04-source.md).

```powershell
.\.venv\Scripts\python.exe -I scripts\calib_structure04.py                       # distribution de W
.\.venv\Scripts\python.exe -I scripts\calib_artefact04.py --device cuda          # calibration W/Delta, graine 0
.\.venv\Scripts\python.exe -I scripts\calib_artefact04.py --device cuda --graine 1   # second tirage
.\.venv\Scripts\python.exe -I scripts\w_par_grappe_calib04.py                    # W par grappe
.\.venv\Scripts\python.exe -I scripts\download_signatures04.py                   # signatures
.\.venv\Scripts\python.exe -I scripts\test_h1_04.py                              # H1
.\.venv\Scripts\python.exe -I scripts\ic_delta_calib04.py                        # intervalles bootstrap sur Delta
.\.venv\Scripts\python.exe -I scripts\score_signatures04.py --phase H3           # H3
.\.venv\Scripts\python.exe -I scripts\score_signatures04.py --phase H4 --device cuda   # H4, ~11 h, reprise par signature
.\.venv\Scripts\python.exe -I scripts\score_signatures04.py --phase H2 --device cuda   # H2
.\.venv\Scripts\python.exe -I scripts\complements04.py --phase h4alea --device cuda   # amendement 2 ; aussi composition, signatures, h2exact, synthese
.\.venv\Scripts\python.exe -I scripts\rederive04c.py                            # recalcul séparé des compléments
.\.venv\Scripts\python.exe -I scripts\tables04.py ; .\.venv\Scripts\python.exe -I scripts\assemble04.py
.\.venv\Scripts\python.exe -I scripts\verifie_rapport04.py
.\.venv\Scripts\python.exe -I scripts\assemble04_en.py                         # version anglaise, mêmes chiffres ou arrêt
```

Les phases longues reprennent là où elles s'arrêtent : chaque signature écrit son point
de reprise, et l'**empreinte** de ce point couvre les paramètres, l'univers de
gènes et la composition de la liste (et la graine, pour la calibration et les compléments ;
pour H2 et H4 elle est fixée dans le code et n'est pas couverte). Changer l'un d'eux invalide la reprise plutôt que de
mélanger deux calculs — un point de reprise n'est jamais ré-estampillé après coup.

Un **banc d'essai des seuils** ([`scripts/banc_seuils.py`](scripts/banc_seuils.py)) cherche
les règles pré-enregistrées qui auraient une branche de verdict inatteignable : une règle qui ne
peut pas échouer ne teste rien. Pour l'analyse 04 il a tourné **après coup**, et il a trouvé un
défaut dans nos propres règles (H4) ; il est obligatoire avant commit depuis. Sa
propre limite est écrite dans la correction 2.

## Analyse 05 — et sur des listes publiées quelconques ?

Pré-enregistrement : [`QUESTION-05.md`](QUESTION-05.md). Rapport :
[`rapport-05-listes-publiees.md`](rapport-05-listes-publiees.md), qui donne les commandes. Ses
chiffres ne sont pas tapés : `scripts/assemble05.py` les insère depuis des clés nommées des
fichiers de résultats, et refuse un nombre écrit à la main. Les p-values par liste et par tissu
sont publiées ([`p_par_tissu05.csv`](results/gtex/p_par_tissu05.csv)).

## Vérification des rapports

`scripts/check_report_figures.py` relit un rapport et signale tout nombre qui
n'existe dans aucun JSON de résultats. Les nombres légitimement absents
(seuils pré-enregistrés, références bibliographiques, numéros de ligne des
sources lues) sont déclarés un par un dans `ALLOWED`, avec leur origine. Code
de sortie 1 s'il reste un chiffre inexpliqué.

**Ce contrôle n'est pas une validation, et son option `--self-test` le
chiffre.** Il vérifie qu'un nombre existe *quelque part* dans les résultats,
jamais qu'il désigne la bonne grandeur : un p apparié écrit à la place d'un p
uniforme passe sans alerte. Le contrôle négatif tire des valeurs au hasard au
format des nombres du rapport et compte celles qui passent. Résultat mesuré :
les entiers inventés sont détectés à **100 %**, mais les nombres à une
décimale à **0 %**, parce que le lot des valeurs acceptées est enflé par les
variantes tolérées (×100, arrondis, mantisses) au point de saturer l'espace
possible à basse précision. Le test nomme les chiffres du rapport qui tombent
dans ces classes, pour qu'on sache exactement ce qui n'est pas vérifié.
Écrire un chiffre de résultat avec plus de décimales le rend vérifiable.

## Un chiffre rapporté n'est pas un résultat tant qu'il n'a pas été re-dérivé depuis les fichiers

Un nombre qui arrive par une prose — le compte rendu d'un agent, d'une autre
session, un message de commit, ou un message antérieur de celui qui rédige —
est une **affirmation sur les fichiers**, pas une mesure. Il n'entre dans un
rapport, un README ou un pré-enregistrement qu'après avoir été relu dans
`results/**/*.json`, et recalculé depuis les données quand il est dérivé. S'il
ne peut pas l'être, il n'est pas écrit ; si on l'écrit quand même, on écrit à
côté qu'il n'a pas été re-dérivé et ce qui manque pour le faire.

La règle vaut aussi, et surtout, pour les chiffres qu'on a produits soi-même
plus tôt : **la source d'un nombre est le fichier, jamais le souvenir qu'on en
a.** Lire l'avancement d'un calcul dans ses points de reprise plutôt que dans
la sortie de la tâche qui le lance relève de la même précaution.

**Pourquoi `check_report_figures.py` ne suffit pas.** Le vérificateur contrôle
qu'un nombre *existe* dans les résultats, jamais que la phrase l'attache à la
*bonne grandeur*. Une erreur d'écart-type, de périmètre, de niveau
d'agrégation ou de branche d'une règle y passe sans alerte. Les deux contrôles
sont complémentaires et aucun ne remplace l'autre.

**Ce que la règle a déjà attrapé ici.**

- Une erreur d'écart-type rapportée par une relecture de code, donnée comme
  *l'*erreur type de la médiane alors qu'elle n'en est que la composante
  Monte-Carlo, celle du tirage des nuls à tissu fixé. La dispersion qui compte
  pour un intervalle est celle **entre tissus**, et elle est plus grande. En
  re-dérivant depuis `results/gtex/calib_artefact04.json`, les 51 listes ont une
  erreur type Monte-Carlo de médiane **0,002585**, entre 0,000595 et 0,003646 :
  le chiffre rapporté tombait dans cette plage, ce qui le rendait
  vraisemblable, et il désignait quand même la mauvaise grandeur.
  - **Ce que cette re-dérivation a révélé en plus** : les Δ par tissu ne sont
    pas persistés, seuls leurs agrégats le sont. L'erreur type inter-tissus
    n'est donc pas re-dérivable depuis les résultats commités. C'est une lacune
    de ce que l'on enregistre, pas un détail de rédaction, et elle est notée
    ici plutôt que comblée en silence.
- Une erreur dans la correction 1 du pré-enregistrement 04, écrite de ma main
  et déjà commitée : elle déclarait inatteignable la zone de **rejet** de H4,
  alors que c'est sa zone d'**atteinte** qui est morte. Corrigée par ajout en
  C2.1, jamais par réécriture.
- Un test de garde-fou qui passait pour la mauvaise raison : la fausse table
  insérée pour éprouver `assemble04.py` ne correspondait pas au motif de titre
  que le script découpe, donc elle n'a jamais été vue comme une table. Le
  garde-fou était bon, c'était le test qui ne testait rien.

Une re-dérivation qui **confirme** le chiffre n'est pas une dépense inutile :
c'est le seul état dans lequel on sait qu'il est juste. Le compte
d'indépendance de H3 — **4 inclusions strictes**, donc au plus 9 unités sur 13
retenues et 8 sur 11 jugeables — a été recalculé depuis
`data/signatures04/provenance04.json` croisé avec
`results/gtex/signatures04_H3.json`, et il concordait. On ne le savait pas
avant de l'avoir fait.
