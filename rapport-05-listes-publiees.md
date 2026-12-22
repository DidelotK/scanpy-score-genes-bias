# Analyse 05 — le défaut de `score_genes` sur des listes publiées tirées au sort

> Assemblé par `scripts/assemble05.py` depuis `rapport-05-source.md`, qui insère chaque
> chiffre depuis les fichiers de résultats.

Règles écrites avant le calcul : [`QUESTION-05.md`](QUESTION-05.md). Analyse précédente :
[rapport 04](rapport-04-structure-artefact.md).

## 1. En bref

`scanpy.tl.score_genes` choisit mal ses gènes de contrôle
([scanpy#3845](https://github.com/scverse/scanpy/issues/3845)). L'analyse 04 l'avait mesuré sur
13 signatures choisies par nous. Ici, les listes sont **tirées au sort** dans quatre
collections de MSigDB, sans regarder leur sujet.

- **Le choix du nul change bien plus souvent la conclusion avec scanpy qu'avec la
  correction proposée** ([PR #4373](https://github.com/scverse/scanpy/pull/4373)) :
  902 désaccords contre 85, sur 7 837
  comparaisons liste × tissu.
- **Avec des témoins de même abondance, scanpy déclare
  1 124 associations à l'âge sous le seuil de 0,05, la
  version corrigée 504.** Lecture faite après coup.
- **Les désaccords qui restent opposent des p-values voisines**, à une exception près.
- **Rien ne permet de dire que les signatures de sénescence sont à part** : le test ne tranche
  pas, et le déséquilibre qu'on leur avait trouvé est courant dans les listes publiées.

Aucune conclusion biologique ni clinique : ce travail porte sur un instrument de mesure.

## 2. Ce qui est comparé

Une liste de gènes reçoit un score par échantillon, corrélé à l'âge. Pour savoir si cette
corrélation dépasse le hasard, on la compare à des listes témoins, tirées de deux façons :

- **nul apparié** : mêmes classes d'abondance que la liste ;
- **nul uniforme** : n'importe quels gènes.

Un **désaccord** est un tissu où l'un des nuls donne p < 0,05 et l'autre non. `D_A` les compte
avec scanpy actuel, `D_B` avec la correction. `W` mesure le déséquilibre d'une liste entre
classes d'abondance ; `Δ` mesure de combien scanpy éloigne le nul apparié de zéro, en plus de
la version corrigée. Données : GTEx, 49 tissus.

**Listes.** MSigDB 2026.2, collections CGP, Reactome, WikiPathways et GO BP. Après exclusion
des signatures de l'analyse 04 et des noms évoquant le vieillissement, la population compte
5 437 listes de 30 à 500 gènes. On en tire 100 par collection pour `Δ`, dont 40
servent aux désaccords.

## 3. Les cinq verdicts

| | Énoncé | Verdict | Mesure |
|---|---|---|---|
| **K1** | les signatures de sénescence sont plus déséquilibrées que les listes comparables | **indéterminée** | rang moyen 0,59, IC à 95 % [0,35 ; 0,83], sur 9 unités |
| **K2** | une majorité des listes publiées dépasse le 95ᵉ centile de `W` d'un tirage uniforme | **atteinte** | de 79,4 % à 88,8 % selon la collection |
| **K3** | la relation entre `W` et `Δ` tient sur des listes réelles | **atteinte** | ρ partiel 0,637 [0,557 ; 0,710], sur 397 listes |
| **K4** | la correction divise au moins par deux les désaccords | **atteinte** | rapport 0,094 [0,073 ; 0,120], sur 160 listes |
| **K5** | les désaccords restants sont marginaux (écart entre les p < 0,05) | **atteinte** | 84 sur 85, IC de la part [0,963 ; 1,000] |

## 4. K4 et K5 — ce que la correction change

| | scanpy actuel | corrigé |
|---|---:|---:|
| Désaccords entre les deux nuls | 902 | 85 |
| dont écart entre les p inférieur à 0,05 | 78 | 84 |
| dont significatif sous le nul apparié seul | 862 | 20 |
| dont significatif sous le nul uniforme seul | 40 | 65 |
| Écart médian entre les p des désaccords | 0,270 | 0,012 |
| Écart maximal | 0,960 | 0,051 |
| Listes ayant au moins un désaccord, sur 160 | 132 | 57 |
| Maximum pour une liste, sur 49 tissus | 24 | 5 |

Par collection, de scanpy à la version corrigée : CGP 320 →
24, Reactome 133 →
14, WikiPathways
184 → 21,
GO BP 265 → 26.
Le seuil de K4 (diviser par deux) était prudent : l'analyse 04 avait déjà montré une réduction
bien plus forte sur ses signatures, et nous le savions en l'écrivant. La réduction n'est pas
universelle : 3 listes ont
davantage de désaccords après correction.

**K5 confirme une observation de l'analyse 04 sur d'autres listes.** Sa portée est limitée : sous
la correction, l'écart entre les deux p est inférieur à 0,05 dans
99,0 % de *toutes* les comparaisons, donc
K5 était presque acquise dès lors que les deux nuls s'accordaient. Le critère n'est pas vide pour
autant : sous scanpy, 8,6 % des désaccords seulement le
satisfont.

**Ce qui reste n'est pas du pur hasard de tirage.** Deux nuls de 5 000 listes, à p vraies égales,
donneraient environ 33 désaccords ; on en
observe 85, le plus souvent avec un p apparié plus grand. Un petit écart
systématique subsiste donc près du seuil. Sur l'ensemble des comparaisons, c'est l'inverse : le p
apparié est plus petit dans 4 262 cas et plus grand
dans 3 522. La cause n'a pas été cherchée.

## 5. Combien de conclusions changent

Section descriptive, sans verdict. Nombre de comparaisons sous p < 0,05, sur
7 837 :

| | scanpy actuel | corrigé |
|---|---:|---:|
| Nul apparié | 1 124 | 504 |
| Nul uniforme | 302 | 549 |
| Nul apparié, FDR à 0,05 par liste | 464 | 20 |
| Nul uniforme, FDR à 0,05 par liste | 14 | 21 |

Pour repère, si aucune liste n'avait de lien avec l'âge, un test bien calibré donnerait environ
392 résultats sous 0,05 par hasard.

Avec le nul apparié, passer de scanpy à la version corrigée change
666 conclusions :
643 cessent d'être significatives,
23 le deviennent. Avec le nul uniforme, le même passage
en change 311 : le défaut ne touche donc pas que
les analyses à nul apparié.

**Ce que ces nombres ne disent pas.** Nous ne savons pas lesquelles de ces associations sont
vraies : une conclusion qui disparaît n'est pas forcément un faux positif démontré. Et beaucoup
d'analyses qui utilisent `score_genes` ne comparent pas leur score à des listes aléatoires.

## 6. K1 et K2 — les signatures de sénescence sont-elles à part ?

**K2** : 4 612 des 5 437 listes, soit
84,8 %, dépassent le 95ᵉ centile d'un tirage uniforme. L'hypothèse H3 de
l'analyse 04, qui trouvait les signatures de sénescence au-dessus de ce seuil, décrivait donc une
propriété banale des listes publiées.

**K1** compare chaque signature aux listes de même collection et de taille proche. Un rang de 0,5
est le milieu.

| Signature | Gènes | `W` | Listes comparables | `W` médian des comparables | Rang | Incluse dans une autre |
|---|---:|---:|---:|---:|---:|---|
| FRIDMAN_SENESCENCE_UP | 74 | 0,445 | 210 | 0,300 | 0,95 | non |
| DEMAGALHAES_AGING_UP | 53 | 0,393 | 206 | 0,290 | 0,94 | non |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 0,390 | 25 | 0,331 | 0,92 | non |
| GOBP_CELLULAR_SENESCENCE | 78 | 0,325 | 178 | 0,289 | 0,76 | non |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 0,270 | 99 | 0,256 | 0,67 | oui |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 0,265 | 218 | 0,263 | 0,50 | non |
| REACTOME_CELLULAR_SENESCENCE | 127 | 0,358 | 35 | 0,367 | 0,49 | non |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 0,303 | 99 | 0,311 | 0,46 | oui |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 0,258 | 127 | 0,261 | 0,46 | oui |
| LY_AGING_PREMATURE_DN | 29 | 0,244 | 184 | 0,250 | 0,43 | non |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0,278 | 64 | 0,320 | 0,20 | oui |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0,254 | 206 | 0,290 | 0,18 | non |
| KAMMINGA_SENESCENCE | 37 | 0,234 | 210 | 0,271 | 0,14 | non |

Seules les 9 signatures qu'aucune autre ne contient comptent.
5 sont au-dessus du milieu. **L'indétermination n'est pas
une preuve d'absence** : avec si peu d'unités, seul un écart net pouvait être vu.

## 7. K3 — `W` et `Δ` sur des listes réelles

À taille contrôlée, plus une liste est déséquilibrée, plus scanpy décale son nul. L'analyse 04
l'avait vu sur des listes construites pour étaler `W` ; la relation tient sur des listes
ordinaires, et dans chaque collection (ρ de 0,58 à
0,76). `Δ` est positif pour
397 listes sur 397, de médiane
0,032.

Trois réserves. `W` et `Δ` sont apparentés par construction : c'est une vérification de cohérence.
La taille compte au moins autant (ρ brut de 0,82 avec `Δ`). Et `Δ` ne dit
pas le sens du décalage, qui varie avec la liste et le tissu.

3 listes sont écartées, comme la règle le prévoyait, faute de nul apparié dans
plus de 4 tissus : 19,
22 et
6 tissus. Deux portent sur la chaîne respiratoire,
la troisième sur le métabolisme des nucléotides ; toutes trois sont nettement déséquilibrées. Le
nul apparié peut donc manquer pour certaines des listes où il importe le plus.

## 8. Limites

1. **Un seul jeu de données et un seul trait** : GTEx, tissus entiers, l'âge. Rien n'est mesuré sur
   des cellules uniques, l'usage principal de scanpy.
2. **Les comparaisons ne sont pas indépendantes.** Les mêmes donneurs sont dans plusieurs tissus et
   des listes partagent des gènes. Rééchantillonner les tissus plutôt que les listes donne, pour K4,
   [0,071 ; 0,131] : la conclusion
   ne change pas. Aucun des deux intervalles ne traite les deux dépendances à la fois.
3. **Les p-values de K4 et K5 ne sont pas corrigées**, comme la règle le voulait. Avec un FDR par
   liste, les désaccords passent de 452 à
   5 (calcul fait après coup).
4. **Lu après les verdicts**, donc à prendre comme description : la section 5, sauf le nombre de
   conclusions qui changent, dont la publication était prévue ; le FDR ; la part de hasard des
   tirages ; les résultats de `Δ` et de K3 par collection.
5. **`D_A` et `D_B` mesurent un accord entre deux nuls, pas une justesse.** Deux nuls peuvent
   s'accorder et se tromper ensemble.
6. **Exclure par le nom ne garantit pas l'absence de rapport avec le vieillissement.**
7. **Aucun humain extérieur au projet n'a relu ce travail.**

## 9. Refaire et vérifier

Calculé le 22 décembre 2026. Tous les verdicts ont été recalculés par un second script, qui
n'importe rien du premier et s'arrête au premier désaccord. Il repart des p-values et des `Δ` par
liste : il ne revérifie pas leur calcul, qui est celui de l'analyse 04.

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
