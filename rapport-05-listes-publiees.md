# Analyse 05 — le défaut de `score_genes` sur des listes publiées tirées au sort

> Assemblé par `scripts/assemble05.py` depuis `rapport-05-source.md`, qui insère chaque
> chiffre depuis les fichiers de résultats.

Règles écrites avant le calcul : [`QUESTION-05.md`](QUESTION-05.md). Analyse précédente :
[rapport 04](rapport-04-structure-artefact.md).

## 1. En bref

`scanpy.tl.score_genes` pondère mal ses gènes de contrôle
([scanpy#3845](https://github.com/scverse/scanpy/issues/3845)). L'analyse 04 l'avait mesuré sur
13 signatures choisies par nous. Ici, les listes sont **tirées au sort** dans quatre
collections de MSigDB, sans regarder leur sujet.

- **Avec le score actuel, la conclusion dépend bien plus souvent du choix des témoins** :
  902 désaccords sur 7 837 comparaisons liste × tissu,
  contre 85 avec la pondération proposée dans la
  [PR #4373](https://github.com/scverse/scanpy/pull/4373).
- **Face à des témoins de même abondance, le score actuel donne
  1 124 associations positives avec l'âge à p < 0,05, le
  score corrigé 504.** Totaux lus après coup.
- **L'effet est concentré dans le cerveau** : 59 % des
  désaccords du score actuel, pour 27 % des
  comparaisons. Il existe aussi ailleurs.
- **Rien ne permet de dire que les signatures de sénescence sont à part** : le test ne tranche
  pas, et le déséquilibre qu'on leur avait trouvé est courant dans les listes publiées.

Aucune conclusion biologique ni clinique : ce travail porte sur un instrument de mesure.

## 2. Ce qui est comparé

**Le défaut.** Le score d'une liste est la moyenne de ses gènes moins celle de gènes de contrôle
d'abondance voisine. Les gènes sont rangés en 25 classes d'abondance. Le score actuel tire 50
contrôles *par classe occupée* : une classe pèse autant qu'elle contienne un gène de la liste ou
trente. La correction en tire 50 *par gène de la liste*. Notre version corrigée reproduit cette
logique de tirage, pas le code de la PR, qui n'est pas fusionnée.

**`W`** mesure le déséquilibre d'une liste : `(1/2) · Σ_b |n_b/k − 1/B|`, avec `k` gènes, `B`
classes occupées et `n_b` gènes dans la classe `b`. **`Δ`** mesure de combien le score actuel
éloigne le nul apparié de zéro, en plus du score corrigé.

**Le test.** Le score est corrélé à l'âge, et cette corrélation est comparée à celle de listes
témoins : de mêmes classes d'abondance (**nul apparié**) ou tirées parmi tous les gènes (**nul
uniforme**). `score_genes` ne calcule aucune p-value : ce test est le nôtre. **Il est
unilatéral** : seule une hausse du score avec l'âge peut être significative. Ce choix vient de
l'analyse 01, où il se justifiait pour une signature ; `QUESTION-05.md` ne le rappelait pas.

Un **désaccord** est un tissu où l'un des nuls donne p < 0,05 et l'autre non : `D_A` avec le score
actuel, `D_B` avec le score corrigé. Données : GTEx, 49 tissus.

**Les listes.** MSigDB 2026.2, collections CGP, Reactome, WikiPathways et GO BP. Après exclusion
des signatures de l'analyse 04 et des noms évoquant le vieillissement, la population compte
5 437 listes de 30 à 500 gènes (dès 20 gènes pour les comparables de K1). On en tire
100 par collection pour `Δ`, dont 40 servent aux désaccords. Chaque liste est réduite aux gènes
présents dans les 49 tissus.

## 3. Les cinq verdicts

| | Énoncé | Verdict | Mesure |
|---|---|---|---|
| **K1** | les signatures de sénescence sont plus déséquilibrées que les listes comparables | **indéterminée** | rang moyen 0,59, IC à 95 % [0,35 ; 0,83], sur 9 unités |
| **K2** | une majorité des listes publiées dépasse le 95ᵉ centile de `W` d'un tirage uniforme | **atteinte** | de 79,4 % à 88,8 % selon la collection |
| **K3** | la relation entre `W` et `Δ` tient sur des listes réelles | **atteinte** | ρ partiel 0,637 [0,557 ; 0,710], sur 397 listes |
| **K4** | la correction divise au moins par deux les désaccords | **atteinte** | rapport 0,094 [0,073 ; 0,120], sur 160 listes |
| **K5** | les désaccords restants sont marginaux (écart entre les p < 0,05) | **atteinte** | 84 sur 85, IC de la part [0,963 ; 1,000] |

**Trois de ces « atteintes » étaient attendues.** K2 : le rapport 04 l'annonçait. K4 : ses 13
signatures montraient déjà une réduction bien plus forte que le seuil retenu. K5 : voir ci-dessous.

Par collection :

| | CGP | Reactome | WikiPathways | GO BP |
|---|---:|---:|---:|---:|
| K2, part au-dessus du 95ᵉ centile | 88,7 % | 88,8 % | 88,6 % | 79,4 % |
| K3, ρ partiel | 0,60 | 0,76 | 0,58 | 0,60 |
| K4, désaccords du score actuel | 320 | 133 | 184 | 265 |
| K4, désaccords du score corrigé | 24 | 14 | 21 | 26 |
| dont marginaux (K5) | 24 | 14 | 21 | 25 |
| Conclusions changées, nul apparié | 253 | 94 | 132 | 187 |
| Conclusions changées, nul uniforme | 99 | 35 | 75 | 102 |

## 4. K4 et K5 — ce que la correction change

Les totaux, le sens des désaccords et le décompte de K5 étaient prévus. **Tout le reste de cette
section a été calculé après avoir vu les verdicts.**

| | score actuel | score corrigé |
|---|---:|---:|
| Désaccords entre les deux nuls | 902 | 85 |
| dont écart entre les p inférieur à 0,05 | 78 | 84 |
| dont significatif sous le nul apparié seul | 862 | 20 |
| dont significatif sous le nul uniforme seul | 40 | 65 |
| Écart médian entre les p des désaccords | 0,270 | 0,012 |
| Écart maximal | 0,960 | 0,051 |
| Listes ayant au moins un désaccord, sur 160 | 132 | 57 |
| Maximum pour une liste, sur 49 tissus | 24 | 5 |

La réduction n'est pas universelle : 3 listes ont
davantage de désaccords après correction.

**K4 résiste aux contrôles demandés en relecture :**

| | score actuel | score corrigé | Rapport | IC à 95 % |
|---|---:|---:|---:|---|
| Règle pré-enregistrée | 902 | 85 | 0,094 | [0,073 ; 0,120] |
| Même calcul, listes et groupes de tissus rééchantillonnés ensemble | 902 | 85 | 0,094 | [0,059 ; 0,231] |
| Test bilatéral | 1 123 | 132 | 0,118 | [0,094 ; 0,145] |
| Hors cerveau | 368 | 55 | 0,149 | — |

**Le cerveau pèse lourd.** Ses 13 régions, prélevées en
partie chez les mêmes donneurs, portent 534 des
902 désaccords du score actuel. Nous n'en avons pas cherché la cause.

**K5 confirme une observation de l'analyse 04 sur d'autres listes**, mais elle était presque
acquise : avec le score corrigé, l'écart entre les deux p est inférieur à 0,05 dans
99,0 % de *toutes* les comparaisons. Le
critère n'est pas vide pour autant : avec le score actuel, 8,6 %
des désaccords seulement le satisfont. L'unique exception a un écart de
0,051, à peine au-delà de la limite.

**Ce qui reste n'est pas du pur hasard de tirage.** Deux nuls de 5 000 listes, à p vraies égales,
donneraient environ 33 désaccords ; on en
observe 85. Le nul apparié ramène les p vers 0,5 des deux côtés : quand les p
sont basses (moyenne sous 0,3), la sienne est la plus grande dans
1 906 cas contre
644 ; quand
elles sont hautes (au-dessus de 0,7), elle est la plus petite dans
2 248 cas contre
419. C'est ce
que donnerait un nul apparié légèrement plus étalé, ce que nous n'avons pas vérifié directement.

## 5. Combien de conclusions changent

À nul identique, passer du score actuel au score corrigé change la conclusion. Ce tableau était
prévu, sauf les deux dernières lignes :

| | nul apparié | nul uniforme |
|---|---:|---:|
| Conclusions changées, sur 7 837 | 666 | 311 |
| Listes concernées, sur 160 | 120 | 98 |
| Tissus concernés, sur 49 | 45 | 40 |
| Cessent d'être significatives | 643 | 32 |
| Le deviennent | 23 | 279 |

**L'effet s'inverse donc selon les témoins** : le score actuel donne plus de résultats significatifs
que le score corrigé avec le nul apparié, et moins avec le nul uniforme. Une partie de ces
changements vient simplement de p proches du seuil ; nous ne l'avons pas chiffrée.

Nombre de résultats significatifs, lu après coup :

| | score actuel | score corrigé |
|---|---:|---:|
| Nul apparié | 1 124 | 504 |
| Nul uniforme | 302 | 549 |
| Nul apparié, test bilatéral | 1 218 | 560 |
| Nul uniforme, test bilatéral | 567 | 654 |
| Nul apparié, FDR à 0,05 par liste | 464 | 20 |
| Nul uniforme, FDR à 0,05 par liste | 14 | 21 |

**Ce que ces nombres ne disent pas.** Ils ne comptent pas des associations vraies, même avec le
score corrigé. Les gènes d'une liste publiée varient souvent ensemble, ceux d'une liste témoin
beaucoup moins : la corrélation d'une liste publiée avec l'âge est donc plus dispersée, et ce test
peut dépasser 5 % de résultats « significatifs » sans lien propre avec l'âge. Une conclusion qui
disparaît n'est pas non plus un faux positif démontré. Enfin, beaucoup d'analyses qui utilisent
`score_genes` ne comparent pas leur score à des listes aléatoires.

## 6. K1 et K2 — les signatures de sénescence sont-elles à part ?

**K2** : 4 612 des 5 437 listes, soit
84,8 %, dépassent le 95ᵉ centile d'un tirage uniforme. La part monte avec la
taille, sur les quatre tranches calculées (calcul fait après coup, aucune tranche n'étant
pré-enregistrée) : 77,1 % de 30 à 59 gènes,
87,5 % de 60 à 119, 92,1 %
de 120 à 249 et 96,6 % de 250 à 500. L'hypothèse H3 de l'analyse
04, qui trouvait les signatures de sénescence au-dessus de ce seuil, décrivait donc une propriété
courante des listes publiées.

**K1** compare chaque signature, de sénescence ou de vieillissement, aux listes de même collection
et de taille proche. Un rang de 0,5 est le milieu.

| Signature | Gènes | `W` | Listes comparables | `W` médian des comparables | Rang | Incluse dans une autre |
|---|---:|---:|---:|---:|---:|---|
| FRIDMAN_SENESCENCE_UP | 74 | 0,445 | 210 | 0,300 | 0,952 | non |
| DEMAGALHAES_AGING_UP | 53 | 0,393 | 206 | 0,290 | 0,937 | non |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 0,390 | 25 | 0,331 | 0,920 | non |
| GOBP_CELLULAR_SENESCENCE | 78 | 0,325 | 178 | 0,289 | 0,764 | non |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 0,270 | 99 | 0,256 | 0,672 | oui |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 0,265 | 218 | 0,263 | 0,505 | non |
| REACTOME_CELLULAR_SENESCENCE | 127 | 0,358 | 35 | 0,367 | 0,486 | non |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 0,303 | 99 | 0,311 | 0,465 | oui |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 0,258 | 127 | 0,261 | 0,457 | oui |
| LY_AGING_PREMATURE_DN | 29 | 0,244 | 184 | 0,250 | 0,432 | non |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0,278 | 64 | 0,320 | 0,203 | oui |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0,254 | 206 | 0,290 | 0,184 | non |
| KAMMINGA_SENESCENCE | 37 | 0,234 | 210 | 0,271 | 0,140 | non |

Seules les 9 signatures qu'aucune autre ne contient comptent ;
5 sont au-dessus du milieu.

**La branche de rejet a bien été évaluée, et elle a été manquée de peu.** La règle pré-enregistrée
rejette K1 si l'IC à 95 % est sous 0,5, **ou si l'IC à 90 % tient dans [0,25 ; 0,75]**. Cet IC à
90 % vaut [0,3951 ; 0,7873] : sa borne haute passe au-dessus de 0,75, donc la
seconde condition n'est pas remplie — de justesse. C'est ce dépassement qui sépare ici
« indéterminée » de « rejetée », et il n'était imprimé nulle part dans les versions précédentes de
ce rapport.

**L'indétermination n'est pas
une preuve d'absence** : avec la dispersion observée, un rang moyen vrai de 0,7 n'aurait été
détecté qu'environ 40 % du temps. Le même calcul a porté sur
une seconde valeur, dans la même boucle : un rang moyen vrai de 0,8 aurait été détecté
71 % du temps. Les deux sont publiées parce que la seconde
borne ce que la première laisse croire : le dispositif est aveugle à un écart modeste au milieu,
pas à un écart un peu plus grand. (Calcul fait après coup ; aucune analyse de puissance n'était
pré-enregistrée, et aucune règle écrite ne désignait ces deux valeurs plutôt que d'autres.)

## 7. K3 — `W` et `Δ` sur des listes réelles

À taille contrôlée, plus une liste est déséquilibrée, plus le score actuel décale son nul.
L'analyse 04 l'avait vu sur des listes construites pour étaler `W` ; la relation tient sur des
listes ordinaires, dans chaque collection. `Δ` est positif pour 397 listes
sur 397, de médiane 0,032.

- **C'est une vérification de cohérence** : `W` et `Δ` sont apparentés par construction.
- **La taille compte davantage que `W`.** Corrélations avec `Δ` : 0,82
  pour la taille et 0,78 pour `W` ; chacune à l'autre
  fixée, 0,77 et
  0,64. Dans ces listes, taille et `W` sont liés
  (0,52) : sans contrôle de la taille, `W` paraît donc plus prédictif qu'il ne l'est.
- **`Δ` ne dit pas le sens du décalage.** Il varie, mais il est le plus souvent vers le bas :
  71 % des couples liste × tissu. Un nul décalé vers le
  bas fait paraître une hausse avec l'âge plus rare qu'elle n'est, d'où les
  862 désaccords significatifs sous le nul apparié seul.

3 listes sont écartées, comme la règle le prévoyait, faute de nul apparié dans
plus de 4 tissus : 19,
22 et
6 tissus. Deux portent sur la chaîne respiratoire,
la troisième sur le métabolisme des nucléotides ; toutes trois sont nettement déséquilibrées. Le
nul apparié peut donc manquer pour certaines des listes où il importe le plus.

## 8. Limites

1. **Un seul jeu de données et un seul trait** : GTEx, tissus entiers, l'âge. Rien n'est mesuré sur
   des cellules uniques, l'usage principal de scanpy.
2. **Un test unilatéral et un nul qui ignore la co-expression** (sections 2 et 5).
3. **Des comparaisons dépendantes** : mêmes donneurs dans plusieurs tissus, listes qui partagent des
   gènes. Les intervalles des règles ne traitent que les tissus d'une même liste comme solidaires ;
   ils sont un peu optimistes. Celui qui croise listes et groupes de tissus est en section 4 ; pour K5,
   il vaut [0,929 ; 1,000].
4. **Des p-values non corrigées** dans K4 et K5, comme la règle le voulait. Avec un FDR par liste, les
   désaccords passent de 452 à 5
   (après coup).
5. **`D_A` et `D_B` mesurent un accord entre deux nuls, pas une justesse.** Deux nuls peuvent
   s'accorder et se tromper ensemble.
6. **Exclure par le nom ne garantit pas l'absence de rapport avec le vieillissement** : l'échantillon
   contient par exemple `LAU_APOPTOSIS_CDKN2A_UP`.
7. **Trois comparaisons manquent** : le nul apparié n'existe pas dans tous les tissus pour
   `WP_OXIDATIVE_PHOSPHORYLATION`.
8. **Aucun humain extérieur au projet n'a relu ce travail.** Un relecteur indépendant l'a fait le 22
   décembre, mais c'est un modèle d'IA, comme l'un des auteurs. Il n'a trouvé aucun verdict faux ; il
   a fait ajouter le test unilatéral, le poids du cerveau, la co-expression et des résultats promis
   puis oubliés.

## 9. Refaire et vérifier

Calculé le 22 décembre 2026. Tous les verdicts ont été recalculés par un second script, qui
n'importe rien du premier et s'arrête au premier désaccord. Il repart des p-values et des `Δ` par
liste : il ne revérifie ni leur calcul, ni celui de `W`, qui sont ceux de l'analyse 04.

Les phases `delta` et `desaccords` demandent un GPU (`--device cuda`, par défaut). Pour relire les
résultats sans rien relancer, les p-values et les nuls moyens par liste et par tissu sont publiés
dans [`p_par_tissu05.csv`](results/gtex/p_par_tissu05.csv) et
[`delta_par_tissu05.csv`](results/gtex/delta_par_tissu05.csv).

```powershell
.\.venv\Scripts\python.exe -I scripts\msigdb05.py --phase population
.\.venv\Scripts\python.exe -I scripts\msigdb05.py --phase structure
.\.venv\Scripts\python.exe -I scripts\msigdb05.py --phase delta
.\.venv\Scripts\python.exe -I scripts\msigdb05.py --phase desaccords
.\.venv\Scripts\python.exe -I scripts\msigdb05.py --phase verdicts
.\.venv\Scripts\python.exe -I scripts\rederive05.py
.\.venv\Scripts\python.exe -I scripts\assemble05.py --test
```

Résultats : [`verdicts05.json`](results/gtex/verdicts05.json),
[`derives05.json`](results/gtex/derives05.json),
[`structure05.json`](results/gtex/structure05.json).
