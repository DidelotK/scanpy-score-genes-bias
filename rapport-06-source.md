# Analyse 06 — le défaut de `score_genes` sur des matrices de cellules uniques

> Assemblé par `scripts/assemble06.py` depuis `rapport-06-source.md`, qui insère chaque
> chiffre depuis les fichiers de résultats.

Règles écrites avant le calcul : [`QUESTION-06.md`](QUESTION-06.md). Analyse précédente :
[rapport 05](rapport-05-listes-publiees.md).

## 1. En bref

`scanpy.tl.score_genes` pondère mal ses gènes de contrôle
([scanpy#3845](https://github.com/scverse/scanpy/issues/3845)). Les cinq analyses précédentes
l'ont mesuré sur du bulk. Ici, pour la première fois, sur des **matrices de cellules uniques** :
{{V.n_unites|n}} types cellulaires d'un atlas immunitaire de {{I.n_donneurs|n}} donneurs, avec
les mêmes listes de gènes que l'analyse 05.

- **Le défaut existe sur cellules uniques, et la correction y aide clairement.** Le score actuel
  donne {{V.S3.D_A_total|n}} désaccords entre nuls sur {{V.S3.n_comparaisons|n}} comparaisons
  liste × type cellulaire, le score corrigé {{V.S3.D_B_total|n}} — soit un rapport de
  {{V.S3.rapport|3}}, IC à 95 % [{{V.S3.ic95.0|3}} ; {{V.S3.ic95.1|3}}]. C'est la seule des cinq
  hypothèses atteinte.
- **Mais le biais est bien plus petit qu'en bulk, pas plus grand.** `Δ` médian vaut
  {{V.S2.delta_median_sc|5}} sur cellules uniques contre {{V.S2.delta_median_bulk|5}} en bulk,
  pour les **mêmes** listes. Sur {{V.S2.n_paires|n}} listes appariées,
  {{V.S2.n_sc_superieur|n}} ont un `Δ` plus grand sur cellules uniques. J'attendais l'inverse.
- **`W`, calibré sur du bulk, ne se transporte pas.** Le modèle bulk surestime le `Δ` des
  cellules uniques d'un facteur voisin de cinq : rapport médian {{V.S5.rapport_median|3}}, IC à
  95 % [{{V.S5.ic95.0|3}} ; {{V.S5.ic95.1|3}}], contre une bande d'équivalence de 0,75 à 1,33.
- **Un résultat contredit le projet, et il porte sur ma propre règle.** S1 supposait que la
  rareté des cellules uniques tasserait les gènes dans moins de classes d'abondance. C'est faux :
  les classes y sont au contraire **parfaitement régulières**, et l'écart de `W` mesuré par S1
  vient presque entièrement d'une convention de découpage, pas du régime de données
  (§ 7). `W` n'est pas une propriété de la seule liste de gènes.

Aucune conclusion biologique ni clinique : ce travail porte sur un instrument de mesure.

## 2. Pourquoi cette analyse

Les cinq analyses précédentes mesurent toutes le même défaut sur du **bulk** : GTEx, 49 tissus,
un échantillon par donneur et par tissu. Le README le disait sans détour comme la limite la plus
sérieuse du travail — rien n'était mesuré sur des cellules uniques, l'usage principal de
`scanpy`. Une matrice de cellules uniques est creuse, et ses gènes se répartissent tout autrement
dans les classes d'abondance. Le défaut pouvait donc y être pire, comparable, ou presque nul.

## 3. Ce qui est comparé

**Le défaut.** Le score d'une liste de gènes est la moyenne de ses gènes moins celle de gènes de
contrôle d'abondance voisine. Les gènes sont rangés en 25 classes d'abondance. Le score actuel de
`scanpy` tire 50 contrôles *par classe occupée* : une classe pèse autant qu'elle contienne un
gène de la liste ou trente ([scanpy#3845](https://github.com/scverse/scanpy/issues/3845)). La
correction proposée en tire 50 *par gène de la liste*
([PR #4373](https://github.com/scverse/scanpy/pull/4373), non fusionnée). Notre version reproduit
cette logique de tirage, pas le code de la PR.

**`W`** mesure le déséquilibre d'une liste sur les classes d'abondance :
`(1/2) · Σ_b |n_b/k − 1/B|`, avec `k` gènes, `B` classes et `n_b` gènes dans la classe `b`. Il se
calcule sans jamais regarder l'âge. **`Δ`** mesure de combien le score actuel éloigne de zéro la
moyenne du nul apparié, en plus du score corrigé.

**Le test.** Le score est corrélé à l'âge (Spearman), et cette corrélation est comparée à celle de
listes témoins : de mêmes classes d'abondance (**nul apparié**) ou tirées parmi tous les gènes
(**nul uniforme**). `score_genes` ne calcule aucune p-value : ce test est le nôtre, et il est
unilatéral, par continuité avec l'analyse 01. Un **désaccord** est une unité où l'un des nuls
donne p < 0,05 et l'autre non : `D_A` avec le score actuel, `D_B` avec le score corrigé.

## 4. Les données

**Human Immune Health Atlas**, Allen Institute for Immunology (Gong *et al.*, *Nature* 2025,
[`doi:10.1038/s41586-025-09686-5`](https://doi.org/10.1038/s41586-025-09686-5)), publié sur CZ
CELLxGENE Discover, schéma 7.1.0, 10x 3′ v3. {{I.n_cellules|n}} cellules de
{{I.n_donneurs|n}} donneurs sains, {{I.n_types_cellulaires|n}} types cellulaires annotés, âges de
11 à 65 ans. Les sept fichiers de lignage téléchargés partitionnent exactement l'atlas : leurs
effectifs s'additionnent au total publié, ce que `scripts/download_iha06.py` vérifie plutôt que de
le supposer.

**Choix du jeu de données.** Tabula Sapiens couvre plus de tissus mais compte 3 à 15 donneurs par
tissu, trop peu pour une question d'âge ; sa page de dépôt porte en outre une clause de
restriction de publication. L'atlas immunitaire a été retenu pour ses {{I.n_donneurs|n}} donneurs et pour l'âge
porté par cellule.

**Licence, ce qui est vérifié et ce qui ne l'est pas.** Les conditions d'utilisation de CELLxGENE
ne mentionnent aucune licence Creative Commons : elles décrivent une permission accordée au
Biohub pour héberger et dériver, pas une licence au réutilisateur. **Ce dépôt n'affirme donc pas
« CC BY 4.0 ».** Ce qui est vérifié : accès libre sans compte, données dépersonnalisées (le schéma
interdit les identifiants directs), article publié, et chaîne de citation lue dans `uns/citation`
de chaque fichier. Les données de séquence brutes à accès contrôlé (dbGaP phs003841) ne sont pas
utilisées.

**Les unités.** L'analogue d'un tissu GTEx est ici un **type cellulaire**. Un type est retenu s'il
compte au moins 3 000 cellules et 50 donneurs : {{V.n_unites|n}} types sur
{{I.n_types_cellulaires|n}} passent, tous avec l'âge complet de 11 à 65 ans. Les autres sont
nommés dans `results/sc06/unites06.json`. Chaque unité est ramenée à 1 500 cellules par un tirage
stratifié par donneur, proportionnel, avec au moins une cellule par donneur.

**L'univers de gènes.** La règle du bulk — détecté dans ≥ 20 % des échantillons — ne laisserait
que {{I.univers_de_genes_par_regle.min_20pct_regle_bulk.n_genes|n}} gènes sur
{{I.univers_de_genes_par_regle.min_3_cellules.n_genes|n}} détectés, et effacerait précisément le
régime qu'on veut mesurer. La règle retenue est celle de la pratique en cellules uniques, ≥ 1 %
des cellules, soit {{I.univers_de_genes_par_regle.min_1pct.n_genes|n}} gènes. Les quatre tailles
candidates sont publiées :

{{TABLE_UNIVERS}}

**Les listes de gènes.** Aucune nouvelle sélection : ce sont les listes MSigDB déjà tirées au sort
(graine 5) et pré-enregistrées par l'analyse 05, réduites aux gènes présents dans l'univers des
cellules uniques. `Δ` est donc une comparaison **appariée** bulk / cellules uniques, liste par
liste.

## 5. Les cinq verdicts

{{TABLE_VERDICTS}}

**S1 — l'écart structurel est-il plus grand sur cellules uniques ? Rejetée, et la règle
était mal posée.** `W` de listes aléatoires est **plus petit** sur cellules uniques à chacune des
cinq tailles, et l'écart se creuse avec la taille :

{{TABLE_S1}}

**Ce que la colonne « classes occupées » compte ici, et ce qu'elle ne compte pas.** C'est le nombre
médian de classes qu'une liste **tirée au hasard** de cette taille occupe, mesuré sur les
{{T.n_listes_sous_echantillon_classes_occupees|n}} premières des
{{T.n_listes_par_taille|n}} listes de chaque taille — un sous-échantillon de coût, qui n'était
déclaré ni ici ni dans le pré-enregistrement. Ce n'est **pas** la grandeur que S4 corrèle plus bas :
celle-là porte sur les jeux de gènes **réels** scorés dans chaque unité. Les deux séries ne sont pas
comparables et portaient jusqu'ici le même nom. *(Précisions ajoutées le 22 décembre 2026, constats
d'une relecture adverse.)*

Le mécanisme est maintenant clair, et il n'a rien à voir avec la rareté. `scanpy` découpe ses
classes d'abondance **par les rangs** : sur cellules uniques, où l'univers de tirage est aussi
celui sur lequel les classes sont coupées, les {{I.univers_de_genes_par_regle.min_1pct.n_genes|n}}
gènes se répartissent en classes d'effectif pratiquement égal. Une liste tirée au hasard y est donc
proche de l'uniforme par construction, et son `W` est petit. En bulk, les analyses 02 à 05 coupent
les classes sur tous les gènes du tissu puis tirent les listes dans l'intersection des 49 tissus :
l'occupation des classes y est inégale dans l'univers de tirage, ce qui gonfle le `W` des listes
aléatoires. Le § 7 le décompose.

**« Inégale » veut dire inégale en effectif, pas en nombre de classes** — et c'est une précision
ajoutée le 22 décembre 2026, parce que la colonne du bulk manquait au tableau ci-dessus. Les deux régimes
occupent à peu près le même nombre de classes à chaque taille ; ce qui les sépare est la taille des
classes dans l'univers de tirage. En bulk, la plus petite classe compte
{{X.variantes.A_convention_du_depot.500.effectif_classe_min_max.0|n}} gènes et la plus grande
{{X.variantes.A_convention_du_depot.500.effectif_classe_min_max.1|n}} ; sur cellules uniques, la
plus grande en compte {{T.unites.Be cell.plus_grande_classe|n}} pour
{{T.unites.Be cell.n_classes_non_vides|n}} classes non vides, soit un partage presque exactement
égal. *(La demi-colonne manquante était celle du comparateur, et le mécanisme énoncé juste au-dessus
s'appuyait sur elle sans la montrer. Constat d'une relecture adverse.)*

**S2 — le biais `Δ` est-il plus grand sur cellules uniques, à jeu de gènes égal ? Rejetée,
franchement, et dans l'autre sens.** Différence médiane {{V.S2.difference_mediane|5}}, IC à 95 %
[{{V.S2.ic95.0|5}} ; {{V.S2.ic95.1|5}}] ; le rapport médian est de
{{V.S2.rapport_median|3}}. Sur {{V.S2.n_paires|n}} listes appariées,
{{V.S2.n_sc_superieur|n}} ont un `Δ` plus grand sur cellules uniques. Aucune n'a été écartée faute
de nul apparié
({{V.S2.n_ecartes_faute_de_nul_apparie|n}}).

**S3 — la correction divise-t-elle au moins par deux les désaccords ? Atteinte.** C'est le seul
verdict atteint, et c'est le plus utile : il porte sur ce qui change une conclusion, pas sur
l'amplitude d'un biais. Sur cellules uniques, {{V.S3.D_A_total|n}} désaccords deviennent
{{V.S3.D_B_total|n}}. En bulk, l'analyse 05 avait mesuré
{{V.S3.bulk_analyse_05.D_A_total|n}} → {{V.S3.bulk_analyse_05.D_B_total|n}} sur
{{V.S3.bulk_analyse_05.n_comparaisons|n}} comparaisons, soit un rapport de
{{V.S3.bulk_analyse_05.rapport|3}}, IC à 95 %
[{{V.S3.bulk_analyse_05.ic95.0|3}} ; {{V.S3.bulk_analyse_05.ic95.1|3}}]. **Les deux intervalles ne
se recouvrent pas** : la borne basse des cellules uniques est au-dessus de la borne haute du bulk.
La correction retire donc une part plus faible des désaccords ici qu'en bulk. Ce qui produit cet
écart n'est pas isolé par cette analyse — les deux régimes diffèrent par le tissu, la technologie,
l'univers de gènes et le nombre de comparaisons autant que par la rareté — et rien ici ne permet de
l'attribuer. Ce qui est établi est que la correction aide dans les deux cas. Sur les {{V.S3.D_B_total|n}} désaccords qui subsistent après correction,
{{V.S3.D_B_marginales|n}} sont marginaux, c'est-à-dire que les deux p-values s'écartent de moins
de 0,05.

Un biais plus petit mais des désaccords tout de même nombreux n'est pas une contradiction : ce qui
retourne une conclusion n'est pas l'amplitude absolue du biais, c'est son amplitude rapportée à la
dispersion du nul.

**S4 — le nombre de classes occupées des jeux de gènes réels prédit-il le biais d'une unité à
l'autre ? Rejetée, et la mesure manque de matière.** La règle exigeait un lien négatif d'au moins 0,40 ; la corrélation
observée est **positive**, ρ = {{V.S4.rho_classes_occupees_delta|3}}, p de permutation
{{V.S4.p_permutation|3}}, IC à 95 % [{{V.S4.ic95.0|3}} ; {{V.S4.ic95.1|3}}]. Il faut ajouter une
réserve qui pèse plus que le verdict : sur les {{V.S4.n_unites|n}} unités, le nombre médian de
classes occupées ne va que de {{V.S4.classes_occupees_min_max.0|n}} à
{{V.S4.classes_occupees_min_max.1|n}}. Il n'y a presque aucune variation à corréler, et je n'aurais
pas dû poser une règle de corrélation sur une quantité dont je n'avais pas vérifié qu'elle variait.
Le taux de zéros, lui, varie beaucoup — de {{V.S4.taux_de_zeros_min_max.0|%1}} à
{{V.S4.taux_de_zeros_min_max.1|%1}} — et sa corrélation avec `Δ` vaut
{{V.S4.rho_taux_de_zeros_delta_sans_verdict|3}}, sans verdict attaché : la règle ne portait pas sur
lui.

**S5 — `W` transfère-t-il d'un régime à l'autre ? Rejetée.** Le modèle `log(Δ) ~ 1 + W + log(k)`
ajusté sur les {{Y.n_listes_bulk|n}} listes bulk de l'analyse 05
(r² = {{V.S5.ajustement_bulk.r2|3}}) surestime le `Δ` des cellules uniques : rapport médian
{{V.S5.rapport_median|3}}, IC à 95 % [{{V.S5.ic95.0|3}} ; {{V.S5.ic95.1|3}}] sur
{{V.S5.n_jugeables|n}} listes. {{V.S5.n_hors_plage_de_W|n}} listes sont hors de la plage de `W` du
modèle et ne sont pas jugées ; elles sont nommées dans les résultats plutôt qu'extrapolées.

**Ces exclusions sont toutes du même côté, et c'est à dire.** La plage de `W` du modèle bulk va de
{{V.S5.ajustement_bulk.W_min_max.0|4}} à {{V.S5.ajustement_bulk.W_min_max.1|4}} ; les
{{V.S5.n_hors_plage_de_W|n}} listes écartées tombent **toutes sous la borne basse**, aucune
au-dessus, et ce sont des listes longues. La règle d'exclusion était pré-enregistrée et n'a pas
bougé ; mais un lecteur qui lit « hors de la plage » suppose des écarts des deux côtés, et ce n'est
pas le cas. Ce que cette unilatéralité fait au rapport médian n'a pas été calculé et n'est pas
deviné ici. *(Précision ajoutée le 22 décembre 2026, constat d'une relecture adverse.)*

## 6. Le bras par donneur

L'âge d'une cellule est celui de son donneur : le bras principal est donc
pseudo-répliqué. Les deux nuls partagent exactement cette pseudo-réplication, ce qui laisse `D_A`
et `D_B` comparables — c'est pourquoi S3 reste lisible. Un bras secondaire ramène chaque donneur à
une observation, sans verdict attaché.

Sur {{V.bras_par_donneur_sans_verdict.n_comparaisons|n}} comparaisons, la conclusion à p < 0,05
change entre les deux niveaux d'agrégation pour
{{V.bras_par_donneur_sans_verdict.total_par_ponderation.A_scanpy_bin|n}} unités avec le score
actuel et {{V.bras_par_donneur_sans_verdict.total_par_ponderation.B_pr4373_gene|n}} avec le score
corrigé. Autrement dit, agréger par cellule plutôt que par donneur change la conclusion environ une
fois sur dix. Ce n'est pas le sujet de cette analyse, mais c'est un ordre de grandeur à connaître
pour quiconque lit un score de signature sur des cellules uniques.

## 7. La convention de découpage, et ce qu'elle emporte

Les deux contrôles déclarés par amendement après coup, sans verdict, répondent à la même question :
l'écart mesuré entre bulk et cellules uniques est-il un fait sur les données, ou un effet de la
façon dont les classes d'abondance ont été construites ?

**Pour `W` (amendement 1).** La décomposition sépare trois parts : la convention de découpage
(A→B), la taille de l'univers (B→C), et le reste, seul imputable au régime de données.

{{TABLE_DECOMPOSITION}}

**Pourquoi la colonne A de ce tableau ne redonne pas exactement le `W` bulk du § 5.** C'est la même
grandeur, mesurée deux fois avec deux tirages de listes différents : le § 5 lit
`calib_structure04.json`, ce tableau lit le recalcul du contrôle, dont le garde-fou n'exige qu'une
reproduction à {{X.garde_reproduction_de_A.tolerance|3}} près, pas à l'identique. Les écarts
constatés valent {{X.garde_reproduction_de_A.ecarts.124|4}} à k = 124 et
{{X.garde_reproduction_de_A.ecarts.250|4}} à k = 250 — d'où, à ces deux tailles, trois parts qui ne
somment pas tout à fait à l'écart du § 5. Le lecteur qui additionne les colonnes doit le savoir. *(Précision ajoutée le 22 décembre 2026,
constat d'une relecture adverse.)*

La convention emporte presque tout l'écart ; la taille de l'univers n'en prend qu'une miette ; il
ne reste quasi rien pour le régime. **S1, telle qu'elle était posée, ne séparait pas le régime de
sa plomberie.** Je le dis comme un défaut de ma règle, pas comme un résultat : la règle a été
écrite en croyant `W` défini par la seule liste de gènes, ce qui est faux. La variante A recalculée
reproduit le fichier commité par l'analyse 04, sans quoi le contrôle aurait échoué.

**Pour `Δ` (amendement 2).** La même confusion menaçait S5, qui ajuste son modèle sur des `W` de la
convention du dépôt et prédit à partir d'un `W` de la convention des cellules uniques. Le contrôle
recalcule les {{Y.n_listes_bulk|n}} `W` bulk sous la convention alignée et réajuste le modèle.
Résultat : **la convention ne déplace presque rien ici.** Sur ces listes réelles, les deux
conventions donnent des `W` corrélés à {{Y.W_bulk.correlation_de_spearman_A_B|3}} (Spearman), de
médianes {{Y.W_bulk.A_convention_du_depot.median|4}} et
{{Y.W_bulk.B_convention_des_cellules_uniques.median|4}}, et le rapport de S5 passe de
{{Y.comparaisons.0.rapport_median|4}} à {{Y.comparaisons.1.rapport_median|4}}. **Le rejet de S5
n'est donc pas un artefact de convention.**

Pourquoi la convention compte beaucoup pour S1 et presque pas pour S5 ? Parce que S1 mesure des
listes **tirées au hasard**, dont le `W` est dominé par l'occupation des classes dans l'univers de
tirage, tandis que S5 porte sur des listes **réelles**, plus courtes et réellement déséquilibrées,
dont le `W` est dominé par ce déséquilibre-là. Le garde-fou du contrôle a passé : le `W` de
convention A recalculé retombe exactement sur celui que l'analyse 05 avait commité (écart médian
{{Y.garde_reproduction_de_W_A.ecart_median|n}}).

## 8. Ce que cela change pour les analyses précédentes

**Les analyses 04 et 05 ne sont pas remises en cause.** À l'intérieur d'une même étude la
convention est constante, donc les comparaisons entre listes restent valides, et c'est tout ce dont
leurs conclusions avaient besoin.

**En revanche, un `W` publié n'est pas transportable tel quel.** Il dépend de la façon dont
l'univers de gènes et les classes d'abondance ont été construits. Les seuils de `W` calibrés par
l'analyse 04 valent pour la convention de ce dépôt et pour du bulk ; S5 montre qu'ils ne prédisent
pas le biais sur un autre régime. Quiconque voudrait réutiliser `W` doit donc dire sa convention.

## 9. Ce que cette analyse dit de `scanpy`

Rien sur `scanpy` comme logiciel, et aucune conclusion biologique. Sur l'instrument : le défaut de
pondération se manifeste bien sur des matrices de cellules uniques, et la correction proposée par
la PR #4373 y réduit nettement le nombre de conclusions qui dépendent du choix des témoins. Son
amplitude y est en revanche plus petite qu'en bulk, et les repères chiffrés établis sur du bulk
n'y sont pas valides.

## 10. Limites

**Un seul jeu de données, un seul tissu d'origine.** Un atlas immunitaire de sang
périphérique. Les types cellulaires y sont nombreux mais ils partagent un même compartiment ; rien
ici ne vaut pour un tissu solide dissocié, pour du nucléaire isolé, ni pour une autre technologie
que 10x 3′ v3.

**Un seul trait, l'âge**, comme dans toutes les analyses précédentes de ce dépôt. Rien ici ne dit
ce que donnerait une autre variable de sortie.

**Les unités ne sont pas indépendantes, et les intervalles de S1 et S4 sont donc optimistes.** Les
{{V.n_unites|n}} types cellulaires viennent des mêmes {{I.n_donneurs|n}} donneurs, et plusieurs sont
des états voisins d'un même lignage — quatre sous-types de lymphocytes T CD4, trois de monocytes. Le
rééchantillonnage par unité les traite comme échangeables, ce qu'elles ne sont pas. Cela vaut en
particulier pour les intervalles très serrés du tableau de S1.

**Les jeux de gènes se recouvrent**, et le rééchantillonnage par jeu ne traite pas les jeux
apparentés comme solidaires : ses intervalles sont eux aussi un peu optimistes. Même réserve que K4
de l'analyse 05.

**Les p-values ne sont pas corrigées** pour la multiplicité, et un désaccord entre nuls n'est pas
une erreur dans une publication donnée.

**`W` et `Δ` sont apparentés par construction** : S5 vérifie un transport entre régimes, pas une loi.

**Un seul protocole de normalisation.** CP10K puis log2(x+1) depuis les comptages bruts. La base du
logarithme est sans effet sur les classes d'abondance comme sur Spearman, mais un autre protocole
— SCTransform, par exemple — n'a pas été essayé.

**Une variable de sortie à la pseudo-réplication assumée.** Voir le § 6. Le bras par donneur montre
que le choix du niveau d'agrégation change la conclusion environ une fois sur dix.

**Aucun donneur dans la quarantaine.** La tranche d'âge 40–49 est absente de l'atlas : l'âge va
bien de 11 à 65 ans, mais avec ce trou.

**Un sous-échantillonnage à 1 500 cellules par unité.** Stratifié par donneur, proportionnel, au
moins une cellule par donneur, graine fixée. Il rend les unités comparables entre elles et le
calcul finissable, mais il jette de l'information : les {{V.n_unites|n}} unités comptent de 3 000 à
plusieurs centaines de milliers de cellules avant tirage.

**`Δ` n'a pas été décomposé comme `W`.** Le contrôle de l'amendement 2 ne recalcule que les `W`
bulk sous la convention alignée ; les {{Y.n_listes_bulk|n}} `Δ` bulk restent ceux de l'analyse 05,
produits sous la convention du dépôt. Une décomposition complète de `Δ` exigerait de refaire tous
les calculs GPU de l'analyse 05. Ce n'est pas fait.

**Les règles S1 et S4 étaient mal posées, et je le dis plutôt que de les réécrire.** S1 confondait
régime et convention ; S4 posait une corrélation sur une quantité dont je n'avais pas vérifié
qu'elle variait. Les deux verdicts énoncés sont ceux des règles pré-enregistrées, sans
rattrapage. Les deux contrôles qui éclairent ces défauts ont été déclarés par amendement daté,
ajouté en fin de `QUESTION-06.md`, avant d'être lancés.

**{{V.n_jeux_ecartes|n}} listes écartées, {{V.n_jeux_retenus|n}} retenues** par le critère de
taille après réduction à l'univers des cellules uniques : une liste pré-enregistrée par l'analyse
05 peut tomber sous 30 gènes ici. Le critère était fixé d'avance. La population de départ est la
somme des deux, soit celle de l'analyse 05. *(Rédaction corrigée le 22 décembre 2026 : « écartées
**sur** … retenues » se lisait « sur un total de », et faisait donc calculer au lecteur une
attrition de moitié là où elle vaut un tiers. Les deux nombres sont les mêmes ; c'est le mot qui les
reliait qui était faux. Constat d'une relecture adverse.)*

## 11. Refaire et vérifier

```
python scripts/download_iha06.py          # 7 fichiers h5ad, SHA-256 et citation
python scripts/inventaire06.py            # effectifs, âges, univers de gènes
python scripts/test_sc06.py               # épreuves du code neuf
python scripts/banc_seuils06.py           # aucune branche de verdict morte
python scripts/sc06.py --phase unites     # matrices par type cellulaire
python scripts/sc06.py --phase structure  # W, classes, taux de zéros
python scripts/sc06.py --phase delta --device cuda
python scripts/sc06.py --phase desaccords --device cuda
python scripts/sc06.py --phase verdicts
python scripts/controle_univers06.py      # amendement 1
python scripts/controle_s5_06.py          # amendement 2
python scripts/rederive06.py              # re-dérivation indépendante
python scripts/assemble06.py              # ce rapport
```

Les phases `delta` et `desaccords` acceptent `--part i/6` pour tourner en parallèle, et reprennent
où elles en étaient grâce à une empreinte qui couvre les paramètres, la composition de l'univers
de gènes et celle de la liste. Les matrices par unité ne sont pas commitées : elles se
régénèrent depuis les `h5ad` et la graine.

**Où trouver le détail que ce rapport n'imprime pas, et ce qui manque.** La section 5 de
`QUESTION-06.md` annonce comme publiés sans verdict « les résultats par collection et par unité ».
Le détail **par unité** est dans `results/sc06/verdicts06.json`, clé `unites`, et dans
`results/sc06/structure06.json` ; les jeux de gènes écartés et ceux hors plage y sont nommés avec
leur motif. Le détail **par collection**, en revanche, n'existe que sous forme d'étiquette jeu par
jeu : **aucun agrégat par collection n'a été calculé**, et ce rapport n'en publie donc aucun. C'est
une promesse du pré-enregistrement qui n'est pas tenue, et il vaut mieux l'écrire que la laisser
chercher. *(Constaté le 22 décembre 2026 par une relecture adverse ; le détail par unité n'était
renvoyé à aucun fichier non plus.)*

**Un chiffre rapporté n'est pas un résultat tant qu'il n'a pas été re-dérivé depuis les
fichiers.** `scripts/rederive06.py` n'importe ni `sc06.py` ni `verdicts06.py` : il réimplémente
`W` naïvement, recompte `D_A` et `D_B` depuis les p-values par unité au lieu de lire le champ
stocké, recalcule les médianes, et réécrit les cinq règles. Il s'arrête au premier désaccord.
Il a tourné : {{D.n_ecarts|n}} désaccord.
