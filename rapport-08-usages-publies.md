# Rapport 08 — combien de travaux publiés emploient `score_genes` ?

> Source du rapport. Aucun chiffre n'est tapé ici : chaque nombre affiché est
> appelé par la clé qui le contient, et `scripts/assemble08.py` va le chercher.
> Règles figées dans [`QUESTION-08.md`](QUESTION-08.md), qui déclare aussi que
> **j'avais déjà vu ces comptes** en vérifiant que l'API répondait. Recensement
> du 2026-12-24, Europe PMC version 6.9. Ce rapport évalue la
> portée d'un **instrument de mesure** : aucune conclusion biologique ni
> clinique, aucun jugement sur les logiciels recensés ni sur leurs auteurs.

## 1. À lire avant les chiffres

Ces comptes recensent **des documents dont le texte indexé contient une chaîne
de caractères**, pas des travaux qui emploient la fonction. Un article qui
mentionne `score_genes` pour dire qu'il ne s'en est pas servi est compté.

Et ce sont **des bornes inférieures, de loin** : Europe PMC n'indexe le texte
intégral que des documents en accès ouvert, donc une mention dans les Méthodes
d'un article sous abonnement est introuvable. La part de faux positifs, elle,
est **inconnue et non estimée** : la mesurer demanderait de lire les articles,
ce que ce dossier ne fait pas.

Un outil plus cité n'est pas meilleur. Le compte sert à dimensionner la portée
d'un défaut, rien d'autre.

## 2. La réponse, en premier

**Ni trois articles, ni trois mille : quelques centaines, et ça monte.**
277 documents indexés
contiennent à la fois `score_genes` et `scanpy`, et
68 contiennent
`score_genes_cell_cycle`, la fonction dont l'effet mesuré est le plus net.
Rapporté aux 7 508 documents qui mentionnent
`scanpy`, cela fait 3,7 % d'entre
eux.

**Et voici le chiffre qui va contre notre propre propos, annoncé dans le
pré-enregistrement avant d'être publié ici.** `AddModuleScore`, la fonction
équivalente de `Seurat`, apparaît dans
5 753 documents — soit
**20,8 fois plus** que
`score_genes`. Pour le cycle cellulaire l'écart est encore plus large :
2 059 mentions de `CellCycleScoring`
contre 68, soit
**30,3 fois
plus**.

Or `Seurat` tire ses témoins **par gène** et n'est pas concerné par le défaut
(classé B par `audit-scoring`, citation de code à l'appui). **Le défaut touche
donc la moins employée des deux fonctions principales.** C'est une limite de
portée, et elle est à dire avant toute phrase sur un « outil très employé ».

## 3. Le recensement, requête par requête

Toutes les requêtes exécutées sont ici, y compris celles qui affaiblissent notre
propos. Aucune n'a été écartée après coup : la liste était figée en section 4 du
pré-enregistrement.

| Requête envoyée | Ce que c'est | Documents |
|---|---|---:|
| `"score_genes"` | `scanpy`, la chaine seule | 300 |
| `"score_genes" AND "scanpy"` | `scanpy`, **compte primaire** | 277 |
| `"score_genes_cell_cycle"` | `scanpy`, cycle cellulaire, chaine seule | 70 |
| `"score_genes_cell_cycle" AND "scanpy"` | `scanpy`, cycle cellulaire | 68 |
| `"scanpy"` | le denominateur | 7 508 |
| `"AddModuleScore"` | `Seurat`, chaine seule | 5 929 |
| `"AddModuleScore" AND "Seurat"` | `Seurat`, equivalent de `score_genes` | 5 753 |
| `"CellCycleScoring"` | `Seurat`, cycle cellulaire | 2 059 |
| `"AUCell"` | sans temoins | 4 813 |
| `"UCell"` | sans temoins | 1 617 |
| `"singscore"` | sans temoins | 685 |

La chaîne `score_genes` apparaît dans
7,7 % des cas **sans**
`scanpy` dans le même document. C'est pourquoi le compte primaire est la
conjonction : elle écarte ces emplois-là, au prix d'écarter aussi les articles
qui emploient la fonction sans nommer la bibliothèque.

## 4. Par année

Sur la requête primaire. La dernière année est incomplète au jour du
recensement, et l'index continue de grossir : ces nombres montent à chaque
exécution.

| Année | Documents |
|---|---:|
| 2022 | 22 |
| 2023 | 33 |
| 2024 | 33 |
| 2025 | 54 |
| 2026 | 119 |

## 5. Le code, qui est une autre population

La recherche de code de GitHub trouve
896 fichiers Python contenant
`score_genes_cell_cycle`. **Ce ne sont pas des publications** : un dépôt n'est
pas un article, et un même travail peut en occuper plusieurs ou aucun. Cette
mesure demande un compte GitHub, donc elle n'est pas reproductible par tout le
monde, et le script la rend facultative.

## 6. Ce que ce rapport ne dit pas

- **Il ne dit pas que ces travaux sont faux.** Il dit combien de travaux
  touchent la fonction où le défaut se trouve. Les analyses 01 à 07 montrent
  d'ailleurs que l'effet est très inégal d'un jeu de données à l'autre, et
  l'analyse 07 que personne ne peut dire d'avance qui est touché.
- **Il ne compare pas la qualité des outils.**
- **Il n'estime pas les faux positifs**, et ne prétend pas le faire.
- **Les comptes bougeront.** Le rapport porte sa date pour cette raison ; un
  écart entre deux exécutions n'est pas une erreur.
- **Aucune relecture humaine extérieure au projet.** Limite la plus sérieuse de
  tout ce dépôt, que ce dossier n'entame pas.

## 7. Reproduire

```
.venv\Scripts\python.exe -I scripts/usages08.py                # ou --sans-github
.venv\Scripts\python.exe -I scripts/assemble08.py
.venv\Scripts\python.exe -I scripts/assemble08.py --test
.venv\Scripts\python.exe -I scripts/verifie_rapport08.py
```

Le script s'arrête si une requête n'aboutit pas, si l'API dit avoir exécuté une
autre requête que celle posée, ou si elle change de version en cours de
recensement. Il ne rend jamais zéro faute d'avoir pu compter.
