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
  {{V.K4.D_A_total|n}} désaccords contre {{V.K4.D_B_total|n}}, sur {{V.K4.n_comparaisons|n}}
  comparaisons liste × tissu.
- **Avec des témoins de même abondance, scanpy déclare
  {{D.apres_coup.significatifs.A_apparie|n}} associations à l'âge sous le seuil de 0,05, la
  version corrigée {{D.apres_coup.significatifs.B_apparie|n}}.** Lecture faite après coup.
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
{{D.K2.n_total|n}} listes de 30 à 500 gènes. On en tire 100 par collection pour `Δ`, dont 40
servent aux désaccords.

## 3. Les cinq verdicts

| | Énoncé | Verdict | Mesure |
|---|---|---|---|
| **K1** | les signatures de sénescence sont plus déséquilibrées que les listes comparables | **indéterminée** | rang moyen {{V.K1.rang_moyen|2}}, IC à 95 % [{{D.K1.ic95.0|2}} ; {{D.K1.ic95.1|2}}], sur {{V.K1.n_unites|n}} unités |
| **K2** | une majorité des listes publiées dépasse le 95ᵉ centile de `W` d'un tirage uniforme | **atteinte** | de {{V.K2.par_collection.GOBP.proportion|%1}} à {{V.K2.par_collection.REACTOME.proportion|%1}} selon la collection |
| **K3** | la relation entre `W` et `Δ` tient sur des listes réelles | **atteinte** | ρ partiel {{V.K3.rho_partiel|3}} [{{V.K3.ic95.0|3}} ; {{V.K3.ic95.1|3}}], sur {{V.K3.n_listes|n}} listes |
| **K4** | la correction divise au moins par deux les désaccords | **atteinte** | rapport {{V.K4.rapport|3}} [{{V.K4.ic95.0|3}} ; {{V.K4.ic95.1|3}}], sur {{V.K4.n_listes|n}} listes |
| **K5** | les désaccords restants sont marginaux (écart entre les p < 0,05) | **atteinte** | {{V.K5.D_B_marginales|n}} sur {{V.K5.D_B_total|n}}, IC de la part [{{V.K5.ic95.0|3}} ; {{V.K5.ic95.1|3}}] |

## 4. K4 et K5 — ce que la correction change

| | scanpy actuel | corrigé |
|---|---:|---:|
| Désaccords entre les deux nuls | {{V.K4.D_A_total|n}} | {{V.K4.D_B_total|n}} |
| dont écart entre les p inférieur à 0,05 | {{D.apres_coup.D_A_marginales|n}} | {{V.K5.D_B_marginales|n}} |
| dont significatif sous le nul apparié seul | {{D.apres_coup.D_A_apparie_seul|n}} | {{D.apres_coup.D_B_apparie_seul|n}} |
| dont significatif sous le nul uniforme seul | {{D.apres_coup.D_A_uniforme_seul|n}} | {{D.apres_coup.D_B_uniforme_seul|n}} |
| Écart médian entre les p des désaccords | {{D.apres_coup.ecart_p_median_desaccords_A|3}} | {{D.apres_coup.ecart_p_median_desaccords_B|3}} |
| Écart maximal | {{D.apres_coup.ecart_p_max_desaccords_A|3}} | {{D.apres_coup.ecart_p_max_desaccords_B|3}} |
| Listes ayant au moins un désaccord, sur 160 | {{D.apres_coup.listes_avec_D_A|n}} | {{D.apres_coup.listes_avec_D_B|n}} |
| Maximum pour une liste, sur 49 tissus | {{D.apres_coup.D_A_max_par_liste|n}} | {{D.apres_coup.D_B_max_par_liste|n}} |

Par collection, de scanpy à la version corrigée : CGP {{D.apres_coup.par_collection.CGP.D_A|n}} →
{{D.apres_coup.par_collection.CGP.D_B|n}}, Reactome {{D.apres_coup.par_collection.REACTOME.D_A|n}} →
{{D.apres_coup.par_collection.REACTOME.D_B|n}}, WikiPathways
{{D.apres_coup.par_collection.WIKIPATHWAYS.D_A|n}} → {{D.apres_coup.par_collection.WIKIPATHWAYS.D_B|n}},
GO BP {{D.apres_coup.par_collection.GOBP.D_A|n}} → {{D.apres_coup.par_collection.GOBP.D_B|n}}.
Le seuil de K4 (diviser par deux) était prudent : l'analyse 04 avait déjà montré une réduction
bien plus forte sur ses signatures, et nous le savions en l'écrivant. La réduction n'est pas
universelle : {{D.apres_coup.listes_D_B_superieur_a_D_A|n}} listes ont
davantage de désaccords après correction.

**K5 confirme une observation de l'analyse 04 sur d'autres listes.** Sa portée est limitée : sous
la correction, l'écart entre les deux p est inférieur à 0,05 dans
{{D.apres_coup.part_toutes_comparaisons_B_ecart_sous_0,05|%1}} de *toutes* les comparaisons, donc
K5 était presque acquise dès lors que les deux nuls s'accordaient. Le critère n'est pas vide pour
autant : sous scanpy, {{D.apres_coup.part_D_A_marginales|%1}} des désaccords seulement le
satisfont.

**Ce qui reste n'est pas du pur hasard de tirage.** Deux nuls de 5 000 listes, à p vraies égales,
donneraient environ {{D.apres_coup.D_B_attendus_du_seul_hasard_des_nuls|0}} désaccords ; on en
observe {{V.K4.D_B_total|n}}, le plus souvent avec un p apparié plus grand. Un petit écart
systématique subsiste donc près du seuil. Sur l'ensemble des comparaisons, c'est l'inverse : le p
apparié est plus petit dans {{D.apres_coup.p_apparie_inferieur_a_uniforme_B|n}} cas et plus grand
dans {{D.apres_coup.p_apparie_superieur_a_uniforme_B|n}}. La cause n'a pas été cherchée.

## 5. Combien de conclusions changent

Section descriptive, sans verdict. Nombre de comparaisons sous p < 0,05, sur
{{V.K4.n_comparaisons|n}} :

| | scanpy actuel | corrigé |
|---|---:|---:|
| Nul apparié | {{D.apres_coup.significatifs.A_apparie|n}} | {{D.apres_coup.significatifs.B_apparie|n}} |
| Nul uniforme | {{D.apres_coup.significatifs.A_uniforme|n}} | {{D.apres_coup.significatifs.B_uniforme|n}} |
| Nul apparié, FDR à 0,05 par liste | {{D.apres_coup.BH_par_liste.significatifs.A_apparie|n}} | {{D.apres_coup.BH_par_liste.significatifs.B_apparie|n}} |
| Nul uniforme, FDR à 0,05 par liste | {{D.apres_coup.BH_par_liste.significatifs.A_uniforme|n}} | {{D.apres_coup.BH_par_liste.significatifs.B_uniforme|n}} |

Pour repère, si aucune liste n'avait de lien avec l'âge, un test bien calibré donnerait environ
{{D.apres_coup.n_attendu_sous_0,05_si_rien|0}} résultats sous 0,05 par hasard.

Avec le nul apparié, passer de scanpy à la version corrigée change
{{D.apres_coup.changements_A_vers_B_nul_apparie|n}} conclusions :
{{D.apres_coup.dont_perdus_nul_apparie|n}} cessent d'être significatives,
{{D.apres_coup.dont_gagnes_nul_apparie|n}} le deviennent. Avec le nul uniforme, le même passage
en change {{D.apres_coup.changements_A_vers_B_nul_uniforme|n}} : le défaut ne touche donc pas que
les analyses à nul apparié.

**Ce que ces nombres ne disent pas.** Nous ne savons pas lesquelles de ces associations sont
vraies : une conclusion qui disparaît n'est pas forcément un faux positif démontré. Et beaucoup
d'analyses qui utilisent `score_genes` ne comparent pas leur score à des listes aléatoires.

## 6. K1 et K2 — les signatures de sénescence sont-elles à part ?

**K2** : {{D.K2.n_au_dessus_total|n}} des {{D.K2.n_total|n}} listes, soit
{{D.K2.proportion_totale|%1}}, dépassent le 95ᵉ centile d'un tirage uniforme. L'hypothèse H3 de
l'analyse 04, qui trouvait les signatures de sénescence au-dessus de ce seuil, décrivait donc une
propriété banale des listes publiées.

**K1** compare chaque signature aux listes de même collection et de taille proche. Un rang de 0,5
est le milieu.

{{TABLE_K1}}

Seules les {{V.K1.n_unites|n}} signatures qu'aucune autre ne contient comptent.
{{D.K1.n_unites_au_dessus_de_la_mediane|n}} sont au-dessus du milieu. **L'indétermination n'est pas
une preuve d'absence** : avec si peu d'unités, seul un écart net pouvait être vu.

## 7. K3 — `W` et `Δ` sur des listes réelles

À taille contrôlée, plus une liste est déséquilibrée, plus scanpy décale son nul. L'analyse 04
l'avait vu sur des listes construites pour étaler `W` ; la relation tient sur des listes
ordinaires, et dans chaque collection (ρ de {{D.K3.rho_partiel_par_collection.WIKIPATHWAYS|2}} à
{{D.K3.rho_partiel_par_collection.REACTOME|2}}). `Δ` est positif pour
{{V.K3.n_delta_positifs|n}} listes sur {{V.K3.n_listes|n}}, de médiane
{{V.K3.delta_quantiles.0,5|3}}.

Trois réserves. `W` et `Δ` sont apparentés par construction : c'est une vérification de cohérence.
La taille compte au moins autant (ρ brut de {{D.K3.rho_taille_delta|2}} avec `Δ`). Et `Δ` ne dit
pas le sens du décalage, qui varie avec la liste et le tissu.

{{V.K3.n_ecartees|n}} listes sont écartées, comme la règle le prévoyait, faute de nul apparié dans
plus de 4 tissus : {{D.K3.ecartees.0.n_tissus_sans_nul_apparie|n}},
{{D.K3.ecartees.1.n_tissus_sans_nul_apparie|n}} et
{{D.K3.ecartees.2.n_tissus_sans_nul_apparie|n}} tissus. Deux portent sur la chaîne respiratoire,
la troisième sur le métabolisme des nucléotides ; toutes trois sont nettement déséquilibrées. Le
nul apparié peut donc manquer pour certaines des listes où il importe le plus.

## 8. Limites

1. **Un seul jeu de données et un seul trait** : GTEx, tissus entiers, l'âge. Rien n'est mesuré sur
   des cellules uniques, l'usage principal de scanpy.
2. **Les comparaisons ne sont pas indépendantes.** Les mêmes donneurs sont dans plusieurs tissus et
   des listes partagent des gènes. Rééchantillonner les tissus plutôt que les listes donne, pour K4,
   [{{D.apres_coup.ic95_K4_par_tissu.0|3}} ; {{D.apres_coup.ic95_K4_par_tissu.1|3}}] : la conclusion
   ne change pas. Aucun des deux intervalles ne traite les deux dépendances à la fois.
3. **Les p-values de K4 et K5 ne sont pas corrigées**, comme la règle le voulait. Avec un FDR par
   liste, les désaccords passent de {{D.apres_coup.BH_par_liste.D_A|n}} à
   {{D.apres_coup.BH_par_liste.D_B|n}} (calcul fait après coup).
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
