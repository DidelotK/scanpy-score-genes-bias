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
  {{V.K4.D_A_total|n}} désaccords sur {{V.K4.n_comparaisons|n}} comparaisons liste × tissu,
  contre {{V.K4.D_B_total|n}} avec la pondération proposée dans la
  [PR #4373](https://github.com/scverse/scanpy/pull/4373).
- **Face à des témoins de même abondance, le score actuel donne
  {{D.apres_coup.significatifs.A_apparie|n}} associations positives avec l'âge à p < 0,05, le
  score corrigé {{D.apres_coup.significatifs.B_apparie|n}}.** Totaux lus après coup.
- **L'effet est concentré dans le cerveau** : {{D.apres_relecture.cerveau.part_D_A|%0}} des
  désaccords du score actuel, pour {{D.apres_relecture.cerveau.part_comparaisons|%0}} des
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
{{D.K2.n_total|n}} listes de 30 à 500 gènes (dès 20 gènes pour les comparables de K1). On en tire
100 par collection pour `Δ`, dont 40 servent aux désaccords. Chaque liste est réduite aux gènes
présents dans les 49 tissus.

## 3. Les cinq verdicts

| | Énoncé | Verdict | Mesure |
|---|---|---|---|
| **K1** | les signatures de sénescence sont plus déséquilibrées que les listes comparables | **indéterminée** | rang moyen {{V.K1.rang_moyen|2}}, IC à 95 % [{{D.K1.ic95.0|2}} ; {{D.K1.ic95.1|2}}], sur {{V.K1.n_unites|n}} unités |
| **K2** | une majorité des listes publiées dépasse le 95ᵉ centile de `W` d'un tirage uniforme | **atteinte** | de {{V.K2.par_collection.GOBP.proportion|%1}} à {{V.K2.par_collection.REACTOME.proportion|%1}} selon la collection |
| **K3** | la relation entre `W` et `Δ` tient sur des listes réelles | **atteinte** | ρ partiel {{V.K3.rho_partiel|3}} [{{V.K3.ic95.0|3}} ; {{V.K3.ic95.1|3}}], sur {{V.K3.n_listes|n}} listes |
| **K4** | la correction divise au moins par deux les désaccords | **atteinte** | rapport {{V.K4.rapport|3}} [{{V.K4.ic95.0|3}} ; {{V.K4.ic95.1|3}}], sur {{V.K4.n_listes|n}} listes |
| **K5** | les désaccords restants sont marginaux (écart entre les p < 0,05) | **atteinte** | {{V.K5.D_B_marginales|n}} sur {{V.K5.D_B_total|n}}, IC de la part [{{V.K5.ic95.0|3}} ; {{V.K5.ic95.1|3}}] |

**Trois de ces « atteintes » étaient attendues.** K2 : le rapport 04 l'annonçait. K4 : ses 13
signatures montraient déjà une réduction bien plus forte que le seuil retenu. K5 : voir ci-dessous.

Par collection :

| | CGP | Reactome | WikiPathways | GO BP |
|---|---:|---:|---:|---:|
| K2, part au-dessus du 95ᵉ centile | {{V.K2.par_collection.CGP.proportion|%1}} | {{V.K2.par_collection.REACTOME.proportion|%1}} | {{V.K2.par_collection.WIKIPATHWAYS.proportion|%1}} | {{V.K2.par_collection.GOBP.proportion|%1}} |
| K3, ρ partiel | {{D.K3.rho_partiel_par_collection.CGP|2}} | {{D.K3.rho_partiel_par_collection.REACTOME|2}} | {{D.K3.rho_partiel_par_collection.WIKIPATHWAYS|2}} | {{D.K3.rho_partiel_par_collection.GOBP|2}} |
| K4, désaccords du score actuel | {{D.apres_coup.par_collection.CGP.D_A|n}} | {{D.apres_coup.par_collection.REACTOME.D_A|n}} | {{D.apres_coup.par_collection.WIKIPATHWAYS.D_A|n}} | {{D.apres_coup.par_collection.GOBP.D_A|n}} |
| K4, désaccords du score corrigé | {{D.apres_coup.par_collection.CGP.D_B|n}} | {{D.apres_coup.par_collection.REACTOME.D_B|n}} | {{D.apres_coup.par_collection.WIKIPATHWAYS.D_B|n}} | {{D.apres_coup.par_collection.GOBP.D_B|n}} |
| dont marginaux (K5) | {{D.apres_relecture.K5_par_collection.CGP.0|n}} | {{D.apres_relecture.K5_par_collection.REACTOME.0|n}} | {{D.apres_relecture.K5_par_collection.WIKIPATHWAYS.0|n}} | {{D.apres_relecture.K5_par_collection.GOBP.0|n}} |
| Conclusions changées, nul apparié | {{D.apres_relecture.changements.apparie.CGP|n}} | {{D.apres_relecture.changements.apparie.REACTOME|n}} | {{D.apres_relecture.changements.apparie.WIKIPATHWAYS|n}} | {{D.apres_relecture.changements.apparie.GOBP|n}} |
| Conclusions changées, nul uniforme | {{D.apres_relecture.changements.uniforme.CGP|n}} | {{D.apres_relecture.changements.uniforme.REACTOME|n}} | {{D.apres_relecture.changements.uniforme.WIKIPATHWAYS|n}} | {{D.apres_relecture.changements.uniforme.GOBP|n}} |

## 4. K4 et K5 — ce que la correction change

Les totaux, le sens des désaccords et le décompte de K5 étaient prévus. **Tout le reste de cette
section a été calculé après avoir vu les verdicts.**

| | score actuel | score corrigé |
|---|---:|---:|
| Désaccords entre les deux nuls | {{V.K4.D_A_total|n}} | {{V.K4.D_B_total|n}} |
| dont écart entre les p inférieur à 0,05 | {{D.apres_coup.D_A_marginales|n}} | {{V.K5.D_B_marginales|n}} |
| dont significatif sous le nul apparié seul | {{D.apres_coup.D_A_apparie_seul|n}} | {{D.apres_coup.D_B_apparie_seul|n}} |
| dont significatif sous le nul uniforme seul | {{D.apres_coup.D_A_uniforme_seul|n}} | {{D.apres_coup.D_B_uniforme_seul|n}} |
| Écart médian entre les p des désaccords | {{D.apres_coup.ecart_p_median_desaccords_A|3}} | {{D.apres_coup.ecart_p_median_desaccords_B|3}} |
| Écart maximal | {{D.apres_coup.ecart_p_max_desaccords_A|3}} | {{D.apres_coup.ecart_p_max_desaccords_B|3}} |
| Listes ayant au moins un désaccord, sur 160 | {{D.apres_coup.listes_avec_D_A|n}} | {{D.apres_coup.listes_avec_D_B|n}} |
| Maximum pour une liste, sur 49 tissus | {{D.apres_coup.D_A_max_par_liste|n}} | {{D.apres_coup.D_B_max_par_liste|n}} |

La réduction n'est pas universelle : {{D.apres_coup.listes_D_B_superieur_a_D_A|n}} listes ont
davantage de désaccords après correction.

**K4 résiste aux contrôles demandés en relecture :**

| | score actuel | score corrigé | Rapport | IC à 95 % |
|---|---:|---:|---:|---|
| Règle pré-enregistrée | {{V.K4.D_A_total|n}} | {{V.K4.D_B_total|n}} | {{V.K4.rapport|3}} | [{{V.K4.ic95.0|3}} ; {{V.K4.ic95.1|3}}] |
| Même calcul, listes et groupes de tissus rééchantillonnés ensemble | {{V.K4.D_A_total|n}} | {{V.K4.D_B_total|n}} | {{V.K4.rapport|3}} | [{{D.apres_relecture.ic95_K4_listes_x_grappes.0|3}} ; {{D.apres_relecture.ic95_K4_listes_x_grappes.1|3}}] |
| Test bilatéral | {{D.apres_relecture.bilateral.D_A|n}} | {{D.apres_relecture.bilateral.D_B|n}} | {{D.apres_relecture.bilateral.rapport|3}} | [{{D.apres_relecture.bilateral.ic95_par_liste.0|3}} ; {{D.apres_relecture.bilateral.ic95_par_liste.1|3}}] |
| Hors cerveau | {{D.apres_relecture.hors_cerveau.D_A|n}} | {{D.apres_relecture.hors_cerveau.D_B|n}} | {{D.apres_relecture.hors_cerveau.rapport|3}} | — |

**Le cerveau pèse lourd.** Ses {{D.apres_relecture.cerveau.n_tissus|n}} régions, prélevées en
partie chez les mêmes donneurs, portent {{D.apres_relecture.cerveau.D_A|n}} des
{{V.K4.D_A_total|n}} désaccords du score actuel. Nous n'en avons pas cherché la cause.

**K5 confirme une observation de l'analyse 04 sur d'autres listes**, mais elle était presque
acquise : avec le score corrigé, l'écart entre les deux p est inférieur à 0,05 dans
{{D.apres_coup.part_toutes_comparaisons_B_ecart_sous_0,05|%1}} de *toutes* les comparaisons. Le
critère n'est pas vide pour autant : avec le score actuel, {{D.apres_coup.part_D_A_marginales|%1}}
des désaccords seulement le satisfont. L'unique exception a un écart de
{{D.apres_coup.ecart_p_max_desaccords_B|3}}, à peine au-delà de la limite.

**Ce qui reste n'est pas du pur hasard de tirage.** Deux nuls de 5 000 listes, à p vraies égales,
donneraient environ {{D.apres_coup.D_B_attendus_du_seul_hasard_des_nuls|0}} désaccords ; on en
observe {{V.K4.D_B_total|n}}. Le nul apparié ramène les p vers 0,5 des deux côtés : quand les p
sont basses (moyenne sous 0,3), la sienne est la plus grande dans
{{D.apres_relecture.p_B_apparie_plus_grand_que_uniforme.p_moyen_sous_0_3.plus_grand|n}} cas contre
{{D.apres_relecture.p_B_apparie_plus_grand_que_uniforme.p_moyen_sous_0_3.plus_petit|n}} ; quand
elles sont hautes (au-dessus de 0,7), elle est la plus petite dans
{{D.apres_relecture.p_B_apparie_plus_grand_que_uniforme.p_moyen_sur_0_7.plus_petit|n}} cas contre
{{D.apres_relecture.p_B_apparie_plus_grand_que_uniforme.p_moyen_sur_0_7.plus_grand|n}}. C'est ce
que donnerait un nul apparié légèrement plus étalé, ce que nous n'avons pas vérifié directement.

## 5. Combien de conclusions changent

À nul identique, passer du score actuel au score corrigé change la conclusion. Ce tableau était
prévu, sauf les deux dernières lignes :

| | nul apparié | nul uniforme |
|---|---:|---:|
| Conclusions changées, sur {{V.K4.n_comparaisons|n}} | {{D.apres_coup.changements_A_vers_B_nul_apparie|n}} | {{D.apres_coup.changements_A_vers_B_nul_uniforme|n}} |
| Listes concernées, sur 160 | {{D.apres_relecture.changements.apparie.listes|n}} | {{D.apres_relecture.changements.uniforme.listes|n}} |
| Tissus concernés, sur 49 | {{D.apres_relecture.changements.apparie.tissus|n}} | {{D.apres_relecture.changements.uniforme.tissus|n}} |
| Cessent d'être significatives | {{D.apres_coup.dont_perdus_nul_apparie|n}} | {{D.apres_relecture.changements_nul_uniforme_perdus|n}} |
| Le deviennent | {{D.apres_coup.dont_gagnes_nul_apparie|n}} | {{D.apres_relecture.changements_nul_uniforme_gagnes|n}} |

**L'effet s'inverse donc selon les témoins** : le score actuel donne plus de résultats significatifs
que le score corrigé avec le nul apparié, et moins avec le nul uniforme. Une partie de ces
changements vient simplement de p proches du seuil ; nous ne l'avons pas chiffrée.

Nombre de résultats significatifs, lu après coup :

| | score actuel | score corrigé |
|---|---:|---:|
| Nul apparié | {{D.apres_coup.significatifs.A_apparie|n}} | {{D.apres_coup.significatifs.B_apparie|n}} |
| Nul uniforme | {{D.apres_coup.significatifs.A_uniforme|n}} | {{D.apres_coup.significatifs.B_uniforme|n}} |
| Nul apparié, test bilatéral | {{D.apres_relecture.bilateral.significatifs.A_apparie|n}} | {{D.apres_relecture.bilateral.significatifs.B_apparie|n}} |
| Nul uniforme, test bilatéral | {{D.apres_relecture.bilateral.significatifs.A_uniforme|n}} | {{D.apres_relecture.bilateral.significatifs.B_uniforme|n}} |
| Nul apparié, FDR à 0,05 par liste | {{D.apres_coup.BH_par_liste.significatifs.A_apparie|n}} | {{D.apres_coup.BH_par_liste.significatifs.B_apparie|n}} |
| Nul uniforme, FDR à 0,05 par liste | {{D.apres_coup.BH_par_liste.significatifs.A_uniforme|n}} | {{D.apres_coup.BH_par_liste.significatifs.B_uniforme|n}} |

**Ce que ces nombres ne disent pas.** Ils ne comptent pas des associations vraies, même avec le
score corrigé. Les gènes d'une liste publiée varient souvent ensemble, ceux d'une liste témoin
beaucoup moins : la corrélation d'une liste publiée avec l'âge est donc plus dispersée, et ce test
peut dépasser 5 % de résultats « significatifs » sans lien propre avec l'âge. Une conclusion qui
disparaît n'est pas non plus un faux positif démontré. Enfin, beaucoup d'analyses qui utilisent
`score_genes` ne comparent pas leur score à des listes aléatoires.

## 6. K1 et K2 — les signatures de sénescence sont-elles à part ?

**K2** : {{D.K2.n_au_dessus_total|n}} des {{D.K2.n_total|n}} listes, soit
{{D.K2.proportion_totale|%1}}, dépassent le 95ᵉ centile d'un tirage uniforme. La part monte avec la
taille, sur les quatre tranches calculées (calcul fait après coup, aucune tranche n'étant
pré-enregistrée) : {{D.apres_relecture.K2_par_taille.30_59|%1}} de 30 à 59 gènes,
{{D.apres_relecture.K2_par_taille.60_119|%1}} de 60 à 119, {{D.apres_relecture.K2_par_taille.120_249|%1}}
de 120 à 249 et {{D.apres_relecture.K2_par_taille.250_500|%1}} de 250 à 500. L'hypothèse H3 de l'analyse
04, qui trouvait les signatures de sénescence au-dessus de ce seuil, décrivait donc une propriété
courante des listes publiées.

**K1** compare chaque signature, de sénescence ou de vieillissement, aux listes de même collection
et de taille proche. Un rang de 0,5 est le milieu.

{{TABLE_K1}}

Seules les {{V.K1.n_unites|n}} signatures qu'aucune autre ne contient comptent ;
{{D.K1.n_unites_au_dessus_de_la_mediane|n}} sont au-dessus du milieu.

**La branche de rejet a bien été évaluée, et elle a été manquée de peu.** La règle pré-enregistrée
rejette K1 si l'IC à 95 % est sous 0,5, **ou si l'IC à 90 % tient dans [0,25 ; 0,75]**. Cet IC à
90 % vaut [{{D.K1.ic90.0|4}} ; {{D.K1.ic90.1|4}}] : sa borne haute passe au-dessus de 0,75, donc la
seconde condition n'est pas remplie — de justesse. C'est ce dépassement qui sépare ici
« indéterminée » de « rejetée », et il n'était imprimé nulle part dans les versions précédentes de
ce rapport.

**L'indétermination n'est pas
une preuve d'absence** : avec la dispersion observée, un rang moyen vrai de 0,7 n'aurait été
détecté qu'environ {{D.apres_relecture.K1_puissance.0,7|%0}} du temps. Le même calcul a porté sur
une seconde valeur, dans la même boucle : un rang moyen vrai de 0,8 aurait été détecté
{{D.apres_relecture.K1_puissance.0,8|%0}} du temps. Les deux sont publiées parce que la seconde
borne ce que la première laisse croire : le dispositif est aveugle à un écart modeste au milieu,
pas à un écart un peu plus grand. (Calcul fait après coup ; aucune analyse de puissance n'était
pré-enregistrée, et aucune règle écrite ne désignait ces deux valeurs plutôt que d'autres.)

## 7. K3 — `W` et `Δ` sur des listes réelles

À taille contrôlée, plus une liste est déséquilibrée, plus le score actuel décale son nul.
L'analyse 04 l'avait vu sur des listes construites pour étaler `W` ; la relation tient sur des
listes ordinaires, dans chaque collection. `Δ` est positif pour {{V.K3.n_delta_positifs|n}} listes
sur {{V.K3.n_listes|n}}, de médiane {{V.K3.delta_quantiles.0,5|3}}.

- **C'est une vérification de cohérence** : `W` et `Δ` sont apparentés par construction.
- **La taille compte davantage que `W`.** Corrélations avec `Δ` : {{D.apres_relecture.correlations_avec_delta.taille_brut|2}}
  pour la taille et {{D.apres_relecture.correlations_avec_delta.W_brut|2}} pour `W` ; chacune à l'autre
  fixée, {{D.apres_relecture.correlations_avec_delta.taille_partiel_a_W_fixe|2}} et
  {{V.K3.rho_partiel|2}}. Dans ces listes, taille et `W` sont liés
  ({{D.K3.rho_taille_W|2}}) : sans contrôle de la taille, `W` paraît donc plus prédictif qu'il ne l'est.
- **`Δ` ne dit pas le sens du décalage.** Il varie, mais il est le plus souvent vers le bas :
  {{D.apres_relecture.part_decalages_A_negatifs|%0}} des couples liste × tissu. Un nul décalé vers le
  bas fait paraître une hausse avec l'âge plus rare qu'elle n'est, d'où les
  {{D.apres_coup.D_A_apparie_seul|n}} désaccords significatifs sous le nul apparié seul.

{{V.K3.n_ecartees|n}} listes sont écartées, comme la règle le prévoyait, faute de nul apparié dans
plus de 4 tissus : {{D.K3.ecartees.0.n_tissus_sans_nul_apparie|n}},
{{D.K3.ecartees.1.n_tissus_sans_nul_apparie|n}} et
{{D.K3.ecartees.2.n_tissus_sans_nul_apparie|n}} tissus. Deux portent sur la chaîne respiratoire,
la troisième sur le métabolisme des nucléotides ; toutes trois sont nettement déséquilibrées. Le
nul apparié peut donc manquer pour certaines des listes où il importe le plus.

## 8. Limites

1. **Un seul jeu de données et un seul trait** : GTEx, tissus entiers, l'âge. Rien n'est mesuré sur
   des cellules uniques, l'usage principal de scanpy.
2. **Un test unilatéral et un nul qui ignore la co-expression** (sections 2 et 5).
3. **Des comparaisons dépendantes** : mêmes donneurs dans plusieurs tissus, listes qui partagent des
   gènes. Les intervalles des règles ne traitent que les tissus d'une même liste comme solidaires ;
   ils sont un peu optimistes. Celui qui croise listes et groupes de tissus est en section 4 ; pour K5,
   il vaut [{{D.apres_relecture.ic95_K5_listes_x_grappes.0|3}} ; {{D.apres_relecture.ic95_K5_listes_x_grappes.1|3}}].
4. **Des p-values non corrigées** dans K4 et K5, comme la règle le voulait. Avec un FDR par liste, les
   désaccords passent de {{D.apres_coup.BH_par_liste.D_A|n}} à {{D.apres_coup.BH_par_liste.D_B|n}}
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
