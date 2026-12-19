# horloges-vieillissement

Réanalyse de données omiques publiques sur le vieillissement.
Sous-projet de [`recherche-bio`](../README.md), dont les principes s'appliquent
ici : données publiques uniquement, reproductibilité d'abord, honnêteté des
résultats, aucune conclusion clinique.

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
