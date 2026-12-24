# Rapport 09 — calibrer `W` en cellules uniques : la liste, oui ; la matrice, non démontré

> Source du rapport. Aucun chiffre de résultat n'est tapé ici : chaque nombre
> affiché est appelé par la clé qui le contient, et `scripts/assemble09.py` va
> le chercher. Question et seuils pré-enregistrés dans
> [`QUESTION-09.md`](QUESTION-09.md), écrit **avant** le premier calcul de la
> quantité mesurée, banc d'essai lancé avant lui. Ce rapport évalue un
> **instrument de mesure** : il ne tire aucune conclusion biologique ni
> clinique, il ne dit rien de la sénescence comme phénomène biologique, il ne
> juge ni les logiciels audités ni leurs auteurs, et il ne dit pas laquelle des
> deux pondérations a raison.

## 1. La réponse, en premier

L'analyse 06 avait rejeté son hypothèse S5 : la relation entre la structure `W`
d'une liste et l'ampleur `Δ` du biais, ajustée sur du tissu entier, prédit en
cellules uniques un biais **{{S.S5.rapport_median|3}} fois** celui qu'on
observe — autrement dit elle le surestime d'un facteur proche de cinq. Ce
dossier refait la calibration **dans le régime**, au lieu de l'y importer.

**Recalibrer répare le niveau.** Sur les mêmes jeux de gènes, le rapport médian
observé/prédit passe de **{{R.C3.rapport_median_importe|3}}** sous la
calibration importée du bulk à **{{R.C3.rapport_median_recalibre|3}}** sous la
calibration faite en régime, mesurée hors échantillon. Le gain médian sur
l'écart logarithmique vaut {{R.C3.gain_median|3}}, IC à 95 %
[{{R.C3.ic95.0|3}} ; {{R.C3.ic95.1|3}}] : C3 est **{{R.C3.verdict|v}}**. Ce
n'était pas un pari — le pré-enregistrement annonce cette issue — mais
l'ampleur, elle, n'était pas connue d'avance.

**Et recalibrer transporte vers une liste qu'on n'a pas vue.** Avec
{{R.n_parts|n}} parts par jeu de gènes, le rapport médian hors échantillon vaut
{{R.C2.rapport_median|3}}, IC [{{R.C2.ic95.0|3}} ; {{R.C2.ic95.1|3}}], dans la
bande d'acceptation [{{R.C2.bande.0|2}} ; {{R.C2.bande.1|3}}] : C2 est
**{{R.C2.verdict|v}}**.

**Mais elle ne transporte pas, de façon démontrée, vers une matrice qu'on n'a
pas vue — et c'est la question de l'utilisateur, qui n'a qu'une matrice.**
En ajustant sur les 23 autres unités de travail, puis en prédisant dans
l'unité laissée de côté, le rapport
médian vaut {{R.C4.rapport_median|3}}, mais son IC
[{{R.C4.ic95.0|3}} ; {{R.C4.ic95.1|3}}] déborde la bande des deux côtés : C4 est
**{{R.C4.verdict|v}}**. D'une unité à l'autre, le rapport va de
{{R.C4.unite_la_plus_surestimee.rapport_median|2}} — où le modèle surestime le
biais d'un facteur cinq — à
{{R.C4.unite_la_plus_sousestimee.rapport_median|2}}, soit une étendue de
**{{R.C4.etendue_des_rapports_par_unite|1}}** entre les deux extrêmes. Les
unités concernées sont nommées en section 4.

La réponse courte tient donc en une phrase : **il existe une calibration de `W`
pour ce régime, elle vaut beaucoup mieux que celle du bulk, et rien ne montre
qu'elle vaut pour un type cellulaire qu'elle n'a pas vu.**

## 2. Ce qui était écrit avant, et ce qui en sort

| | Hypothèse | Seuil pré-enregistré | Mesure | Verdict |
|---|---|---|---|---|
| **C1** | en régime, `W` garde un lien avec `Δ` | IC au-dessus de 0,30 | {{R.C1.rho|3}}, IC [{{R.C1.ic95.0|3}} ; {{R.C1.ic95.1|3}}] | **{{R.C1.verdict|v}}** |
| **C2** | transport vers une liste non vue | IC dans [{{R.C2.bande.0|2}} ; {{R.C2.bande.1|3}}] | {{R.C2.rapport_median|3}}, IC [{{R.C2.ic95.0|3}} ; {{R.C2.ic95.1|3}}] | **{{R.C2.verdict|v}}** |
| **C3** | recalibrer bat importer | IC au-dessus de 0 | {{R.C3.gain_median|3}}, IC [{{R.C3.ic95.0|3}} ; {{R.C3.ic95.1|3}}] | **{{R.C3.verdict|v}}** |
| **C4** | transport vers une matrice non vue | IC dans [{{R.C4.bande.0|2}} ; {{R.C4.bande.1|3}}] | {{R.C4.rapport_median|3}}, IC [{{R.C4.ic95.0|3}} ; {{R.C4.ic95.1|3}}] | **{{R.C4.verdict|v}}** |

Aucun seuil n'a bougé. La bande d'acceptation et le plancher de jugeabilité ne
sont pas les nôtres : ce sont ceux de S5, **importés** de la fonction même qui
l'a rejetée, pour que « recalibré » et « importé » soient jugés à la même aune.

## 3. Ce que la recalibration change dans la relation elle-même

| | Constante | Coefficient de `W` | Coefficient de `log(k)` |
|---|---:|---:|---:|
| Bulk, {{R.C3.coefficients_bulk.n_listes|n}} listes publiées (analyse 05) | {{R.C3.coefficients_bulk.constante|3}} | {{R.C3.coefficients_bulk.W|3}} | {{R.C3.coefficients_bulk.log_k|3}} |
| Cellules uniques, {{R.n_jeux|n}} jeux de gènes (ce dossier) | {{R.C2.ajustement_sur_tout_le_regime.constante|3}} | {{R.C2.ajustement_sur_tout_le_regime.W|3}} | {{R.C2.ajustement_sur_tout_le_regime.log_k|3}} |

La pente en `W` est presque trois fois plus raide en cellules uniques qu'en
tissu entier, et celle de la taille plus de deux fois. **Ce ne sont pas deux
ajustements du même phénomène à un décalage près : ce sont deux relations
différentes.** C'est la lecture mécanique du rejet de S5, et elle dit pourquoi
aucun ajustement de niveau n'aurait suffi. La part de variance expliquée dans le
régime vaut {{R.C2.ajustement_sur_tout_le_regime.r2|3}}, contre
{{S.S5.ajustement_bulk.r2|3}} pour l'ajustement bulk sur ses propres données.

### La distribution de référence de `W`, et les seuils qui en découlent

Ce tableau est le livrable structurel du dossier, et il est publié **sans
verdict**. Pour chaque taille de liste, il donne les quantiles de `W` qu'une
liste **quelconque** de cette taille atteint dans ce régime, médiane sur les
{{R.n_unites|n}} unités, sur {{R.n_listes_reference|n}} listes uniformes par
unité et par taille. Un `W` lu sur une matrice de cellules uniques se situe
là-dedans, et non dans la grille du bulk.

{{TABLE_SEUILS}}

Les {{R.n_jeux|n}} jeux de gènes occupent
{{R.distribution_de_W.tailles_observees|c}} tailles distinctes, et la référence
est tirée à chacune d'elles dans chaque unité. Le tableau dit l'essentiel : `W`
décroît fortement avec la taille de la liste — la médiane de référence tombe de
plus de moitié entre la plus petite et la plus grande taille de la grille.
Comparer deux `W` de tailles différentes n'a donc pas de sens, en cellules
uniques moins encore qu'en bulk.

**Et les jeux de gènes publiés ne sont pas des listes quelconques.** Le `W`
médian des couples observés vaut {{R.distribution_de_W.W_observe_median|3}}
(du minimum {{R.distribution_de_W.W_observe_min|3}} au maximum
{{R.distribution_de_W.W_observe_max|3}}), ce qui les place au rang
**{{R.distribution_de_W.rang_median_des_jeux_dans_la_reference|%1}}** de la
distribution de référence de leur propre taille :
{{R.distribution_de_W.part_des_couples_au_dessus_du_95e_centile|%1}} des
{{R.n_couples|n}} couples dépassent le 95ᵉ centile des listes uniformes. Le
nombre de classes d'abondance qu'un couple occupe va de
{{R.distribution_de_W.classes_occupees_min_max.0|n}} à
{{R.distribution_de_W.classes_occupees_min_max.1|n}}, sur les 25 classes du
découpage de `scanpy`.
Ce rang dit « atypique pour sa taille dans cette matrice » ; il ne dit pas
« biaisé », et il ne faut pas lui faire dire l'autre.

## 4. Ce qui dessert ce dossier

Cette section n'est pas une précaution de style. Chacun de ces points a été
mesuré ici, et aucun n'est adouci.

**1. C1 est indéterminée, et de justesse par le bas.** Le Spearman partiel entre
`W` et `Δ` à taille contrôlée vaut {{R.C1.rho|3}} sur les {{R.C1.n_jeux|n}} jeux
de gènes, donc du même ordre que le {{R.C1.comparateur_bulk_K3_analyse_05|3}} de
l'hypothèse K3 en bulk — mais la borne basse de son IC,
{{R.C1.ic95.0|3}}, tombe **au-dessous** du seuil pré-enregistré de 0,30. Avec
{{R.C1.n_jeux|n}} jeux de gènes au lieu des
{{R.C3.coefficients_bulk.n_listes|n}} listes du bulk, l'intervalle est trop
large pour trancher. Le dossier publie donc une
calibration dont le prédicteur n'est pas établi comme lié à ce qu'il prédit.

**2. Par couple, le lien est nettement plus faible que par jeu de gènes.** Sur
les {{R.C1.sans_verdict_par_couple.n_couples|n}} couples (liste, matrice), pris
un par un et non agrégés, le même Spearman partiel ne vaut plus que
{{R.C1.sans_verdict_par_couple.rho|3}}, IC
[{{R.C1.sans_verdict_par_couple.ic95.0|3}} ;
{{R.C1.sans_verdict_par_couple.ic95.1|3}}]. Or c'est l'échelle du couple qui est
celle de l'utilisateur. Agréger sur {{R.n_unites|n}} unités lisse le bruit et
flatte la corrélation ; cette ligne-là est publiée sans verdict, et c'est la
moins favorable du dossier.

**3. C2 est atteinte, et le pré-enregistrement dit pourquoi cela ne prouve pas
grand-chose.** Réajuster une régression dans le régime y recentre les résidus
par construction : le rapport médian **devait** tomber près de 1. C2 ne mesure
donc que la dispersion entre jeux de gènes, et son IC
[{{R.C2.ic95.0|3}} ; {{R.C2.ic95.1|3}}] touche presque la borne haute de la
bande. Cette réserve était écrite avant la mesure, pas après.

**4. L'étendue entre unités est de {{R.C4.etendue_des_rapports_par_unite|1}}.**
Le modèle surestime le plus le biais dans l'unité
« {{R.C4.unite_la_plus_surestimee.unite|s}} »
(rapport {{R.C4.unite_la_plus_surestimee.rapport_median|2}}) et le sous-estime
le plus dans « {{R.C4.unite_la_plus_sousestimee.unite|s}} »
(rapport {{R.C4.unite_la_plus_sousestimee.rapport_median|2}}). Aucune unité
n'est écartée faute de matière — elles sont
{{R.C4.n_unites_jugeables|n}} sur {{R.n_unites|n}} à être jugées — donc ce n'est
pas un défaut d'effectif : c'est l'hétérogénéité réelle du régime.

{{TABLE_UNITES}}

**5. La sélection sur `Δ` positif favorise les hypothèses.** Un `Δ` négatif n'a
pas de logarithme : {{R.C2.n_ecartes_delta_non_positif|n}} jeux de gènes sur
{{R.n_jeux|n}} sortent du calcul, et
{{R.sans_verdict.part_des_couples_a_delta_positif|%1}} seulement des couples ont
un `Δ` strictement positif. Tronquer une distribution par le bas tire la médiane
du rapport vers le haut, c'est-à-dire **dans le sens qui arrange** C2 et C4. La
correction n'existe pas dans ce dispositif ; le compte est publié.

{{TABLE_ECARTES}}

**6. Ce dossier ne répare pas l'analyse 07.** `W` prédit mal **qu'un verdict
bascule** — aire sous la courbe de {{R7.H1.valeur|3}} en bulk, inférieure aux
{{R7.Y1.auroc_k|3}} de la simple taille de la liste, et le seuil ajusté sur le
bulk n'attrape que {{R7.H4.sensibilite|%1}} des bascules des
{{R7.H4.n_comparaisons|n}} comparaisons de cellules uniques, qui n'en portent
que {{R7.H4.n_positifs|n}}. Tout cela reste vrai après ce dossier, qui calibre une
**amplitude** et rien d'autre. Un lecteur qui veut savoir si sa conclusion à
0,05 va basculer n'a toujours pas d'outil.

**7. Les {{R.n_unites|n}} unités n'en sont pas {{R.n_unites|n}}.** Elles
viennent des mêmes donneurs et plusieurs sont des états voisins d'un même
lignage. Le rééchantillonnage par unité les traite comme échangeables, ce
qu'elles ne sont pas : **l'IC de C4 est optimiste**, et c'est l'IC de
l'hypothèse qui compte. De même, les jeux de gènes se recouvrent, donc les IC de
C1, C2 et C3 le sont aussi.

## 5. Par collection MSigDB, sans verdict

| Collection | Jeux de gènes | `W` médian | Rapport médian recalibré |
|---|---:|---:|---:|
| CGP | {{R.sans_verdict.par_collection.CGP.n_jeux|n}} | {{R.sans_verdict.par_collection.CGP.W_median|3}} | {{R.sans_verdict.par_collection.CGP.rapport_median_recalibre|3}} |
| GOBP | {{R.sans_verdict.par_collection.GOBP.n_jeux|n}} | {{R.sans_verdict.par_collection.GOBP.W_median|3}} | {{R.sans_verdict.par_collection.GOBP.rapport_median_recalibre|3}} |
| REACTOME | {{R.sans_verdict.par_collection.REACTOME.n_jeux|n}} | {{R.sans_verdict.par_collection.REACTOME.W_median|3}} | {{R.sans_verdict.par_collection.REACTOME.rapport_median_recalibre|3}} |
| WIKIPATHWAYS | {{R.sans_verdict.par_collection.WIKIPATHWAYS.n_jeux|n}} | {{R.sans_verdict.par_collection.WIKIPATHWAYS.W_median|3}} | {{R.sans_verdict.par_collection.WIKIPATHWAYS.rapport_median_recalibre|3}} |

Le `Δ` médian par couple vaut {{R.sans_verdict.delta_median_par_couple|5}} et son
95ᵉ centile {{R.sans_verdict.delta_centile_95_par_couple|5}} : ce sont des
déplacements petits en valeur absolue, sur une échelle de score, et c'est leur
rapport entre pondérations qui est l'objet du dépôt, pas leur taille.

## 6. Les garde-fous, et ce qu'ils ont attrapé

**Deux contrôles de reprise, qui arrêtent l'analyse au lieu de l'arranger.**
Le `W` médian par jeu de gènes recalculé ici retombe sur celui de l'analyse 06 à
{{R.controle_reprise.ecart_max_W_jeu_analyse_06|1}} près — exactement, donc, au
chiffre près de la machine. Le tirage de référence, qui remplace le tirage
explicite de listes par la loi hypergéométrique qu'il suit, retombe sur le `W`
médian de l'analyse 06 à {{R.controle_reprise.ecart_max_mediane_grille_structure06|4}}
près dans la pire des {{R.n_unites|n}} unités, pour une tolérance déclarée de
{{R.controle_reprise.tolerance|2}}.

**Le banc d'essai a tourné avant le pré-enregistrement**, sur les fonctions de
verdict elles-mêmes. Sous des lois larges et déclarées non sourcées, la branche
`atteinte` ne se déclenche que dans
{{B.frequences_sous_les_lois_declarees.C2.atteinte|%1}} des tirages pour C2 et
C4, contre {{B.frequences_sous_les_lois_declarees.C1.atteinte|%1}} pour C1 et
{{B.frequences_sous_les_lois_declarees.C3.atteinte|%1}} pour C3 : une bande
d'équivalence est une règle sévère, et c'était annoncé. Aucune des douze
branches n'est morte : le banc en compte {{B.branches_mortes|c}}.

**Le banc a été saboté huit fois et a attrapé les huit** : verdict toujours
`atteinte`, règle sans branche indéterminée, `W` calculé sur les classes de la
matrice au lieu des classes occupées, rééchantillonnage des observations au lieu
des groupes, parts tirées sans grouper par jeu de gènes, `Δ` non positifs jetés
en silence, tirage de référence avec remise. Le dernier n'était d'abord attrapé
que par un garde-fou annexe — avec remise ou sans, `W` est presque le même quand
la liste est petite devant la matrice — et une épreuve a été ajoutée **avant** le
pré-enregistrement, qui regarde la loi plutôt que son effet : une classe de deux
gènes ne peut pas recevoir trois gènes d'une liste.

**Le rapport lui-même** est assemblé par `scripts/assemble09.py` depuis
`rapport-09-source.md`, où aucun chiffre de résultat n'est tapé ;
`scripts/verifie_rapport09.py` reparcourt chaque clé, refait la mise en forme
avec une **seconde implémentation écrite séparément**, et rejoue un contrôle
négatif : un chiffre perturbé dans le rapport doit être refusé.

**Ce garde-fou a lui aussi été saboté quatre fois, et il a attrapé les quatre** :
un chiffre modifié à la main dans le rapport assemblé, une valeur modifiée dans
le fichier de résultats sans réassembler, une clé qui n'existe pas appelée par
la source, et la mise en forme de l'assembleur faussée par une troncature au
lieu d'un arrondi — c'est ce dernier qui éprouve la seconde implémentation, et
il a fait nommer les rendus divergents un par un. Il a aussi révélé un défaut du
vérificateur lui-même : en affichant un rendu négatif, il s'arrêtait sur une
erreur d'encodage de console au lieu de nommer la divergence qu'il venait de
voir. Un garde-fou qui voit une faute et meurt en la disant ne la dit pas ; il
est corrigé.

## 7. Limites

Celles de `QUESTION-09.md` section 8, inchangées, et en premier lieu : un seul
compartiment immunitaire circulant, un seul trait, une convention d'univers de
gènes et un plafond de cellules par unité qui sont ceux de l'analyse 06, une
amplitude et non un verdict, et **aucune relecture humaine extérieure au
projet** — qui reste la limite la plus sérieuse de tout le dépôt.

Un point mérite d'être dit à part, parce qu'il touche l'usage. Les seuils de la
section 3 sont des quantiles de `W` pour des listes **uniformes**. Aucun jeu de
gènes publié n'est une liste uniforme, et ce dossier montre justement qu'ils sont
très au-dessus de cette référence. Ces seuils situent une liste ; ils ne disent
pas ce qu'il faut en faire.

## 8. Provenance et rejeu

Aucun calcul lourd n'a été refait : les unités de travail, leurs classes
d'abondance et les `Δ` par unité sont lus dans le cache de l'analyse 06. La
mesure entière tient en {{R.sans_verdict.secondes|0}} secondes sur un
processeur, sans GPU, graine {{R.graine|n}}, {{R.n_boot|n}} tirages de
rééchantillonnage.

```
.venv\Scripts\python.exe -I scripts/banc_seuils09.py
.venv\Scripts\python.exe -I scripts/regle09.py
.venv\Scripts\python.exe -I scripts/assemble09.py --test
.venv\Scripts\python.exe -I scripts/verifie_rapport09.py
```

Les quantités de ce rapport viennent de
[`results/sc09/regle09.json`](results/sc09/regle09.json),
[`results/banc_seuils09.json`](results/banc_seuils09.json),
[`results/sc06/verdicts06.json`](results/sc06/verdicts06.json) et
[`results/gtex/regle07.json`](results/gtex/regle07.json). La correction
amont discutée par tout le dépôt est la PR `#4373` de `scanpy`, non fusionnée ;
ce dossier ne dit pas qu'elle a raison, seulement ce que son adoption
déplacerait dans notre dispositif de mesure.
