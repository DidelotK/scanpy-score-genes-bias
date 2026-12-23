# Rapport 07 — la structure ne dit pas si le verdict bascule

> Source du rapport. Aucun chiffre de résultat n'est tapé ici : chaque nombre
> affiché est appelé par la clé qui le contient, et `scripts/assemble07.py`
> va le chercher. Question et seuils pré-enregistrés dans
> [`QUESTION-07.md`](QUESTION-07.md), commité **avant** le premier calcul de la
> quantité mesurée. Ce rapport évalue un **instrument de mesure** : il ne tire
> aucune conclusion biologique ni clinique.

## 1. La réponse, en premier

**Non.** La structure seule d'une liste de gènes sur une matrice ne permet pas
de dire si le choix du tirage des témoins va faire basculer une conclusion.
Trois des quatre hypothèses sont rejetées, la quatrième est indéterminée, et
aucune ne l'est de justesse.

Sur 7 837 comparaisons — 160 jeux de gènes MSigDB
sur 49 tissus GTEx — le verdict change entre la pondération
actuelle de `scanpy` et le tirage par gène dans 666 cas, soit
8,5 % des comparaisons. L'aire sous la courbe de `W`, la
statistique structurelle de ce projet, pour distinguer ces cas-là, vaut
**0,568**, IC à 95 % [0,519 ; 0,613]. Un
tirage à pile ou face vaut 0,5.

**Et voici le constat qui coûte le plus à ce dépôt : `W` prédit moins bien que
la simple taille de la liste.** L'aire de `k`, que n'importe qui lit sans rien
calculer, vaut **0,666**, contre 0,568 pour `W`. La
différence est de −0,098, IC [−0,148 ;
−0,046], **entièrement du mauvais côté de zéro**. L'hypothèse H3
demandait que `W` apporte quelque chose au-delà de la taille : elle est
**rejetée**.

Et la règle de décision ne sert à rien, pour une raison simple à lire : pour
attraper 90 % des bascules, elle doit en signaler
86 % de toutes les comparaisons. Un outil qui signale
presque tout n'épargne aucun travail à personne. H2 est **rejetée**.

## 2. Ce qui était écrit avant, et ce qui en sort

| | Hypothèse | Seuil pré-enregistré | Mesure | Verdict |
|---|---|---|---|---|
| **H1** | `W` discrimine les bascules | IC au-dessus de 0,70 | 0,568, IC [0,519 ; 0,613] | **indéterminée** |
| **H2** | une règle utilisable existe | sensibilité > 0,80 **et** part signalée < 0,50 | 0,899 et 0,862 | **rejetée** |
| **H3** | `W` bat la taille | IC de l'écart au-dessus de 0 | −0,098, IC [−0,148 ; −0,046] | **rejetée** |
| **H4** | la règle transfère aux cellules uniques | sensibilité > 0,80 | 0,375, IC [0,000 ; 0,700] | **rejetée** |

**H4 était attendue rejetée, et elle l'est** : l'hypothèse S5 de l'analyse 06
avait déjà établi que `W` ne transfère pas des données bulk aux cellules
uniques. L'attente est écrite en section 2 du pré-enregistrement, avant de
mesurer. Sur les 960 comparaisons de cellules uniques,
8 seulement portent une bascule, et l'intervalle sur une
poignée de cas est si large qu'il faut le lire pour ce qu'il est : cette
hypothèse-là manquait de matière autant que de transfert.

Aucun seuil n'a bougé après coup. Les cinq seuils de découpage appris sur les
cinq parts tiennent entre 0,228 et
0,233, donc la règle est stable — elle est simplement
inutile.

## 3. Pourquoi `W` échoue ici alors qu'il réussit ailleurs

C'est le point à retenir, et il n'invalide pas les analyses précédentes.

L'analyse 05 a mesuré une corrélation partielle de
0,637 entre `W` et **l'ampleur** du déplacement du biais, à
taille contrôlée. Ce résultat tient. Ce rapport mesure autre chose : la
**bascule d'un verdict**. Les deux ne sont pas la même quantité.

Un verdict bascule quand le déplacement traverse un seuil. Il dépend donc de
deux choses : de combien le score bouge — ce que `W` sait — et d'où la
p-valeur se trouvait par rapport à 0,05 — ce qu'aucune structure ne sait, parce
que cela dépend de la variable de sortie, des effectifs, du bruit. **Une
statistique structurelle ne peut pas savoir si vous étiez à 0,04 ou à 0,30.**

La mesure le montre d'ailleurs directement : 26 %
des bascules opposent deux p situées à moins de 0,01 du seuil. Ce sont des
quasi-égalités que rien de structurel ne pouvait annoncer.

**Et la taille, elle, en sait plus.** Une liste longue touche plus de classes
d'abondance, donc sa p-valeur bouge d'une façon qui dépend moins du découpage ;
une liste courte est plus instable des deux côtés. Le nombre de classes
occupées, encore plus simple à lire, fait
0,676 — mieux que `W` et
mieux que le modèle à deux variables mesuré hors part
(0,663,
IC [0,617 ;
0,704]), lui aussi
publié sans verdict comme le pré-enregistrement l'exigeait. **Aucun de ces
chiffres n'approche de quoi décider.**

L'étiquette secondaire donne le même tableau : sur les 902
comparaisons où le nul apparié et le nul uniforme se contredisent sous la
pondération actuelle, `W` fait 0,558 et la taille
0,653. Le choix de l'étiquette primaire, fait avant de mesurer,
n'a donc rien décidé du résultat.

## 4. Ce qui reste utilisable, et ce qui ne l'est pas

Ce dossier devait produire un test « mon résultat est-il affecté ? ». **Ce test
n'existera pas**, et le dire est le résultat.

Ce que [`scripts/affecte07.py`](scripts/affecte07.py) fait à la place ne
prédit rien : il **mesure**, sur la matrice et la liste qu'on lui donne, de
combien le score bouge entre les deux tirages. Ce n'est pas un pronostic, c'est
un calcul sur les données de celui qui le lance. L'outil lit ses propres
limites dans `results/gtex/regle07.json` et les affiche **avant** tout chiffre ;
il refuse de tourner si ce fichier manque, parce qu'un outil qui ne peut pas
énoncer ses limites ne doit pas rassurer.

## 5. Ce que ce rapport ne couvre pas

- **Une seule variable de sortie, un seul jeu bulk.** La bascule est définie sur
  la corrélation d'un score avec l'âge du donneur dans GTEx. Une autre question
  — une comparaison entre groupes, une survie — pourrait se comporter autrement,
  et rien ici ne le dit.
- **Le seuil de 0,05 n'est pas défendu comme bon** : il est repris parce que
  c'est celui qui décide dans la littérature concernée.
- **3 comparaisons n'ont pas de mesure** et
  sont nommées en section 6 : l'analyse 05 n'a pas pu y construire de nul
  apparié, une classe manquant de gènes. Elles portent des `W` élevés, donc les
  cas structurellement les plus extrêmes sont **absents de l'évaluation** — un
  biais de sélection qui joue plutôt en faveur de `W`, et qui ne le sauve pas.
- **Le nul apparié de ce dépôt n'est pas celui de `scanpy`** : c'est notre
  dispositif de mesure.
- **Aucune relecture humaine extérieure au projet.** C'est la limite la plus
  sérieuse de tout ce dépôt, et ce dossier ne l'entame pas.

## 6. Les comparaisons sans mesure

| Jeu de gènes | Tissu | `W` | Motif, lu dans l'analyse 05 |
|---|---|---:|---|
| WP_OXIDATIVE_PHOSPHORYLATION | adipose_subcutaneous | 0,416 | classe 24 demande 2 genes, le pool n'en offre que 1. Les listes du nul seraient plus petites que la signature (43 genes), donc non comparables au nul uniforme. Signature trop grande ou trop concentree pour ce jeu de donnees. |
| WP_OXIDATIVE_PHOSPHORYLATION | breast_mammary_tissue | 0,360 | classe 24 demande 6 genes, le pool n'en offre que 5. Les listes du nul seraient plus petites que la signature (43 genes), donc non comparables au nul uniforme. Signature trop grande ou trop concentree pour ce jeu de donnees. |
| WP_OXIDATIVE_PHOSPHORYLATION | liver | 0,505 | classe 24 demande 1 genes, le pool n'en offre que 0. Les listes du nul seraient plus petites que la signature (43 genes), donc non comparables au nul uniforme. Signature trop grande ou trop concentree pour ce jeu de donnees. |

## 7. Reproduire

```
.venv\Scripts\python.exe -I scripts/banc_seuils07.py   # avant tout : les trois branches
.venv\Scripts\python.exe -I scripts/regle07.py         # la mesure
.venv\Scripts\python.exe -I scripts/assemble07.py      # ce rapport
.venv\Scripts\python.exe -I scripts/assemble07.py --test
```

Le contrôle de ce rapport ne vérifie pas qu'un nombre existe quelque part dans
les résultats : il vérifie qu'il **vient de la clé écrite dans la source**. Un
nombre tapé à la main hors de la liste des constantes déclarées fait échouer
l'assemblage, comme une clé absente. Ce contrôle n'établit pas que la clé
appelée soit la **bonne pour la phrase** qui l'entoure — cela, seule une
relecture le dit.
