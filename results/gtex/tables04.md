<!-- Généré par scripts/tables04.py. Ne pas éditer à la main. -->

### Tableau 1 — périmètre, signatures sourcées, et tout ce qui en a été retiré

| | |
|---|---|
| Données | GTEx, celles de l'analyse 02, **rien de retéléchargé** |
| Tissus | 49 |
| Grappes anatomiques | 29 |
| Gènes de l'univers commun aux tissus | 25 474 |
| Classes d'abondance | 25 |
| Noms de signatures candidats | 20 |
| Téléchargées avec provenance complète | 18 |
| Écartées au téléchargement | 2 |
| Écartées par la règle d'inclusion (taille dans l'univers GTEx) | 5 |
| **Signatures retenues** | **13** |
| Écartées au total | 7 |

Le détail des exclusions, dans l'ordre du fichier de provenance :

| Signature écartée | Gènes MSigDB | Gènes dans l'univers GTEx | Motif |
|---|---:|---:|---|
| GOBP_AGING | — | — | telechargement impossible : HTTP Error 400:  |
| GOBP_CELL_AGING | — | — | telechargement impossible : HTTP Error 400:  |
| FRIDMAN_SENESCENCE_DN | 13 | 11 | 11 genes dans l'univers GTEx, hors de 20-600 (regle d'inclusion 3) |
| GOBP_REPLICATIVE_SENESCENCE | 14 | 13 | 13 genes dans l'univers GTEx, hors de 20-600 (regle d'inclusion 3) |
| COURTOIS_SENESCENCE_TRIGGERS | 4 | 4 | 4 genes dans l'univers GTEx, hors de 20-600 (regle d'inclusion 3) |
| DEMAGALHAES_AGING_DN | 16 | 15 | 15 genes dans l'univers GTEx, hors de 20-600 (regle d'inclusion 3) |
| LY_AGING_OLD_UP | 7 | 6 | 6 genes dans l'univers GTEx, hors de 20-600 (regle d'inclusion 3) |

**La sélection des candidats est un échantillon de convenance, et le pré-enregistrement ne le prévoyait pas ainsi.** Le fichier de provenance l'écrit : « echantillon de convenance de noms MSigDB, pas un recensement exhaustif : MSigDB n'expose pas d'enumeration mecanique sans compte, et les interdits du pre-enregistrement excluent d'en creer un. Liste commitee avant le premier telechargement. » La liste de noms est commitée avant le premier téléchargement, ce qui empêche de la choisir après coup, mais ne la rend pas exhaustive pour autant.

Le repère non aveugle, SAUL_SEN_MAYO, est exclu des candidats : ses chiffres étaient connus avant l'analyse 04 et il ne sert jamais de test.

### Tableau 2 — la structure W des listes tirées uniformément, par taille

| k | W médian par tissu | W médian par grappe | 5ᵉ centile (grappe) | 95ᵉ centile (grappe) | min–max par tissu | Classes occupées (médiane) |
|---:|---:|---:|---:|---:|---|---:|
| 30 | 0,2095 | 0,2095 | 0,2000 | 0,2333 | 0,1784 – 0,2667 | 17,0 |
| 60 | 0,2262 | 0,2262 | 0,2076 | 0,2500 | 0,1944 – 0,2833 | 21,0 |
| 124 | 0,2135 | 0,2139 | 0,1909 | 0,2419 | 0,1653 – 0,2703 | 23,0 |
| 250 | 0,1960 | 0,1986 | 0,1737 | 0,2268 | 0,1497 – 0,2657 | 24,0 |
| 500 | 0,1807 | 0,1867 | 0,1643 | 0,2100 | 0,1347 – 0,2383 | 24,0 |

2 000 listes par taille, graine 0. **Aucun score, aucun âge, aucun seuil** : calibration STRUCTURELLE : aucun score, aucun age, aucun seuil.

Sur l'ensemble des tailles, `W` des listes uniformes va de **0,1347 à 0,2833**. L'amendement 1 annonçait « 0,19 à 0,23 », chiffre venu d'un essai à vide non commité ; la correction 1 le rectifie. L'erreur allait contre son auteur : elle faisait paraître le vivier à structure forcée plus artificiel qu'il ne l'est.

La colonne « W médian par tissu » et la suivante diffèrent par le niveau d'agrégation, non par la définition. Les trois hypothèses qui lisent `W` utilisent désormais le même niveau — la grappe —, ce qui n'était pas le cas avant la correction 1.

### Tableau 3 — l'artefact Δ sur les deux tirages de calibration, avec ses intervalles

| Tirage | Listes retenues | Écartées | k | W par grappe | Δ par grappe | IC 95 % excluant zéro (tissu / grappe) |
|---|---:|---:|---|---|---|---|
| graine 0 | 50 | 0 | 30 – 500 | 0,1607 – 0,5403 | 0,0037 – 0,1031 | 50 / 50 sur 50 |
| graine 1 | 49 | 1 | 30 – 500 | 0,1500 – 0,5738 | 0,0078 – 0,1068 | 49 / 49 sur 49 |

1 000 réplicats nuls par liste et par tissu, 49 tissus. Les intervalles sont rééchantillonnés 10 000 fois, graine 0, aux deux niveaux exigés par la section 7 du pré-enregistrement ; **c'est la grappe qui se cite**.

| Tirage | Liste à la borne basse la plus faible | k | Médiane par grappe | IC 95 % par grappe |
|---|---|---:|---:|---:|
| graine 0 | `k30_s0` | 30 | 0,0037 | [0,0003 ; 0,0102] |
| graine 1 | `k30_s1` | 30 | 0,0080 | [0,0026 ; 0,0134] |
| **repère non aveugle** | `senmayo_non_aveugle` | 111 | 0,0327 | [0,0142 ; 0,0598] |

**L'affirmation « Δ est strictement positif pour toutes les listes » survit, et il faut dire à quel prix.** Les intervalles à 95 % excluent zéro pour toutes les listes testées des deux tirages, aux deux niveaux. Mais la borne basse de la liste la plus faible vaut 0,0003 par grappe pour la graine 0 : à un cheveu de zéro. L'énoncé correct est que `Δ` est positif pour toutes les listes testées, et que pour les listes de 30 gènes cette positivité tient de justesse.

La version précédente de cette affirmation la fondait sur un multiple d'« erreurs types de Monte-Carlo », pris sur le `Δ` **par tissu** sous une rubrique annonçant la grappe, et divisé par un dénominateur qui mesurait l'erreur type de la pondération A seule. Le fichier d'intervalles publie désormais les trois grandeurs sous trois noms distincts : « le champ erreur_type_mc_mediane, dont le nom annoncait l'incertitude du Delta median et dont le calcul rendait la mediane des erreurs types par tissu de la ponderation A seule ».

Limite du fichier, écrite dans le fichier lui-même : « les Delta par tissu ne vivent que dans les points de reprise, gitignores : les chiffres ci-dessous sont commites, leurs entrees non, mais elles sont regenerables »

| Tirage | Liste | k | W par tissu | Tissus sans nul apparié | Écartée ? |
|---|---|---:|---:|---:|---|
| graine 0 | `k500_s2` | 500 | 0,1787 | 2 | non |
| graine 1 | `k250_s2` | 250 | 0,1927 | 1 | non |
| graine 1 | `k500_s9` | 500 | 0,5580 | 6 | **oui** |

**Le nul apparié n'existe pas toujours**, et la règle d'écartement est celle qui était déclarée avant le calcul : « liste sans nul apparie dans plus de 4 tissus sur 49 ; ecartee et comptee, jamais completee ». C'est une limite du dispositif de nul apparié lui-même, pas un incident de calcul : quand une classe d'abondance offre moins de contrôles que la liste n'y a de gènes, l'appariement est impossible, et la garde interrompt le tissu au lieu de rétrécir le nul en silence.

**L'amendement 1 attribuait ce défaut à « une liste (k = 250) », ce qui est faux pour le tirage qu'il décrivait.** Les listes concernées sont celles de ce tableau, et leur `W` dit que la perte du nul apparié ne va pas seulement aux listes les plus concentrées.

*(Correction du 2026-12-22 : les deux colonnes `W` de cette section portaient le même en-tête alors qu'elles ne sont pas au même niveau d'agrégation — par grappe dans le premier tableau, par tissu dans celui-ci, l'écart médian entre les deux niveaux valant 0,0043. Le niveau est désormais nommé dans chaque en-tête, comme il l'est partout ailleurs dans ce rapport. Aucune conclusion ne bascule. Constat d'une relecture adverse.)*

### Tableau 4 — H1, la corrélation entre la structure W et l'artefact Δ

| | graine 0 | graine 1 (réplication) |
|---|---:|---:|
| ρ partiel, W et Δ par grappe | **0,6608** | **0,7282** |
| ρ partiel, W par tissu (niveau non conforme, publié) | 0,6565 | 0,7304 |
| Écart entre les deux niveaux de W | 0,0043 | 0,0022 |
| ρ brut, tailles confondues | 0,3855 | 0,4250 |
| ρ entre la taille k et Δ | 0,7860 | 0,7169 |
| p de permutation (bilatéral) | 9,9990·10⁻⁵ | 9,9990·10⁻⁵ |
| Permutations | 10 000 | 10 000 |
| Listes retenues | 50 | 49 |
| Statut | **mesure, pas verdict** | **atteinte** |

Seuils de l'amendement 1, fixés le 2026-12-20, avant que ce calcul existe (vrai du second tirage ; le premier était déjà mesuré) : atteinte si rho >= 0.4 et p < 0.01, rejetée si rho < 0.2 ou p >= 0.05, indéterminée entre les deux.

**Le chiffre de la graine 0 n'est pas un verdict, et le pré-enregistrement le dit avant le résultat.** MESURE, pas verdict : la calibration a execute le test de H1 avant que son seuil puisse etre fixe (amendement 1, section A1.2). Aucun seuil ne lui est applique.

**Et le verdict de la réplication ne confirme pas l'hypothèse.** ne teste que la reproductibilite du tirage, pas l'hypothese : le seuil a ete fixe en connaissant la mesure de graine 0. L'écart entre les deux ρ vaut 0,0674.

Le p de permutation vaut son plancher aux deux tirages : « (compte + 1) / (N + 1), plancher 1/(N+1) = 0.00010 ; le bilateral decide ». La version précédente publiait `0.0`, un zéro qu'aucun tirage de permutation ne peut produire.

La définition exacte de ce qui est corrélé : « Spearman entre W par grappe et Delta par grappe, residus apres regression sur log k, p par permutation ; les deux quantites sont au MEME niveau d'agregation, ce qui n'etait pas le cas avant la correction du 21/12 »

**La corrélation brute, tailles confondues, est bien plus basse que la corrélation partielle** : sans contrôle de la taille, `W` seul prédit mal. C'est `Δ` qui croît d'abord avec k, et le ρ de la ligne correspondante le chiffre.

Le `W` par grappe des listes de calibration n'était persisté nulle part : il est régénéré depuis la graine par un script dont la garde « echoue si le W par tissu regenere ne reproduit pas celui des fichiers commites, liste par liste », à la tolérance `1e-12`. Pire écart de reproduction constaté : 0,0 pour la graine 0, 0,0 pour la graine 1.

### Tableau 5 — H2, les signatures publiées comparées à des listes de structure appariée

| Signature | k | W | Δ signature | Médiane appariées | Bande 5–95 % | Écart-type | Dans la bande ? | Dans la marge ? | Appariées utilisables | Candidates tirées | Verdict |
|---|---:|---:|---:|---:|---|---:|---|---|---:|---:|---|
| FRIDMAN_SENESCENCE_UP | 74 | 0,4449 | 0,0404 | 0,0487 | [0,0326 ; 0,1035] | 0,0272 | **oui** | **oui** | 40 | 1 800 | **atteinte** |
| REACTOME_CELLULAR_SENESCENCE | 127 | 0,3578 | 0,0639 | 0,0580 | [0,0431 ; 0,1020] | 0,0171 | **oui** | **oui** | 40 | 600 | **atteinte** |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 0,3032 | 0,0278 | 0,0346 | [0,0227 ; 0,0704] | 0,0157 | **oui** | **oui** | 40 | 600 | **atteinte** |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 0,2698 | 0,0190 | 0,0151 | [0,0061 ; 0,0300] | 0,0072 | **oui** | **oui** | 40 | 600 | **atteinte** |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0,2778 | 0,0287 | 0,0325 | [0,0213 ; 0,0701] | 0,0167 | **oui** | **oui** | 40 | 600 | **atteinte** |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 0,2576 | 0,0148 | 0,0194 | [0,0125 ; 0,0370] | 0,0081 | **oui** | **oui** | 40 | 600 | **atteinte** |
| GOBP_CELLULAR_SENESCENCE | 78 | 0,3252 | 0,0423 | 0,0431 | [0,0220 ; 0,0758] | 0,0175 | **oui** | **oui** | 40 | 1 200 | **atteinte** |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 0,3905 | 0,0459 | 0,0532 | [0,0370 ; 0,0980] | 0,0223 | **oui** | **oui** | 40 | 600 | **atteinte** |
| KAMMINGA_SENESCENCE | 37 | 0,2342 | 0,0161 | 0,0137 | [0,0066 ; 0,0221] | 0,0043 | **oui** | **oui** | 40 | 600 | **atteinte** |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 0,2646 | 0,0186 | 0,0180 | [0,0116 ; 0,0390] | 0,0083 | **oui** | **oui** | 40 | 600 | **atteinte** |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0,2539 | 0,0229 | 0,0211 | [0,0138 ; 0,0274] | 0,0051 | **oui** | **oui** | 40 | 600 | **atteinte** |
| DEMAGALHAES_AGING_UP | 53 | 0,3933 | 0,0452 | 0,0350 | [0,0226 ; 0,0838] | 0,0184 | **oui** | **oui** | 40 | 1 200 | **atteinte** |
| LY_AGING_PREMATURE_DN | 29 | 0,2440 | 0,0155 | 0,0151 | [0,0087 ; 0,0207] | 0,0036 | **oui** | **oui** | 40 | 600 | **atteinte** |

Seuils de l'amendement 1, fixés le 2026-12-20 (amendement 1) : au moins 30 listes appariées, tolérance de ±0,1 sur k, bande de W de ±0,02, marge de 1,5 écart-type, graine 2.

**la marge est large : l'atteindre est une preuve faible, la seule reference disponible etant la dispersion des listes aleatoires elles-memes.**

**Les listes appariées ne sont pas « au hasard » au sens du brief** : structure CHOISIE, contenu ALEATOIRE. Un tirage uniforme ne depasse pas W = 0,2833 et ne pouvait apparier six des treize signatures ; les candidates sont donc tirees autour d'une classe d'abondance centrale avec une largeur variable. Le contenu reste sans rapport avec l'age, ce qui est la seule propriete dont H2 a besoin d'elles. Ce ne sont pas des listes « au hasard » au sens du brief, et le rapport le dira.

**Ce texte, écrit par le script de calcul, est inexact sur deux points** relevés en relecture. Les candidates sont moitié uniformes, moitié à structure forcée. Et la valeur citée est un maximum par tissu, comparé à des bandes par grappe : à cette aune, cinq signatures sont hors d'atteinte d'un tirage uniforme, une sixième est à la limite.

**Ce que la règle pouvait rejeter — vérification exigée par la correction 2 (C2.2), hors verdict.** Un Δ n'est rejeté qu'en dehors de l'intervalle des deux dernières colonnes.

| Signature | Bord bas de la bande, en écarts-types | Bord haut, en écarts-types | Appariées de Δ inférieur | Rejet au-dessous de | Rejet au-dessus de |
|---|---:|---:|---:|---:|---:|
| FRIDMAN_SENESCENCE_UP | 0,59 | 2,01 | 7 | 0,0079 | 0,1035 |
| REACTOME_CELLULAR_SENESCENCE | 0,87 | 2,57 | 31 | 0,0323 | 0,1020 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 0,76 | 2,29 | 9 | 0,0111 | 0,0704 |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 1,26 | 2,07 | 30 | 0,0044 | 0,0300 |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 0,67 | 2,25 | 14 | 0,0075 | 0,0701 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 0,85 | 2,18 | 8 | 0,0072 | 0,0370 |
| GOBP_CELLULAR_SENESCENCE | 1,21 | 1,88 | 19 | 0,0169 | 0,0758 |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 0,73 | 2,02 | 11 | 0,0198 | 0,0980 |
| KAMMINGA_SENESCENCE | 1,63 | 1,92 | 28 | 0,0066 | 0,0221 |
| TANG_SENESCENCE_TP53_TARGETS_UP | 0,77 | 2,55 | 22 | 0,0056 | 0,0390 |
| TANG_SENESCENCE_TP53_TARGETS_DN | 1,43 | 1,24 | 24 | 0,0135 | 0,0287 |
| DEMAGALHAES_AGING_UP | 0,67 | 2,66 | 31 | 0,0074 | 0,0838 |
| LY_AGING_PREMATURE_DN | 1,80 | 1,55 | 21 | 0,0087 | 0,0207 |

**Lecture post hoc, hors verdict.** Tout est rapporté à la médiane des listes appariées de la même signature.

| Signature | Δ signature / médiane | Rejet au-dessous de | Rejet au-dessus de | 95ᵉ / 5ᵉ centile des appariées |
|---|---:|---:|---:|---:|
| FRIDMAN_SENESCENCE_UP | 0,83 | 0,16 | 2,12 | 3,2 |
| REACTOME_CELLULAR_SENESCENCE | 1,10 | 0,56 | 1,76 | 2,4 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 0,81 | 0,32 | 2,04 | 3,1 |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 1,26 | 0,29 | 1,98 | 4,9 |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 0,88 | 0,23 | 2,15 | 3,3 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 0,76 | 0,37 | 1,91 | 3,0 |
| GOBP_CELLULAR_SENESCENCE | 0,98 | 0,39 | 1,76 | 3,5 |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 0,86 | 0,37 | 1,84 | 2,7 |
| KAMMINGA_SENESCENCE | 1,17 | 0,48 | 1,61 | 3,3 |
| TANG_SENESCENCE_TP53_TARGETS_UP | 1,03 | 0,31 | 2,17 | 3,4 |
| TANG_SENESCENCE_TP53_TARGETS_DN | 1,09 | 0,64 | 1,36 | 2,0 |
| DEMAGALHAES_AGING_UP | 1,29 | 0,21 | 2,40 | 3,7 |
| LY_AGING_PREMATURE_DN | 1,03 | 0,58 | 1,37 | 2,4 |

Signatures sous la médiane de leurs appariées : 6 sur 13. Rang moyen parmi les appariées : 0,49 (0,50 attendu sans penchant).

### Tableau 6 — H3, les signatures publiées occupent-elles la queue haute de W ?

| Signature | k | W par grappe | W par tissu | 95ᵉ centile interpolé | Au-dessus ? | Jugeable ? |
|---|---:|---:|---:|---:|---|---|
| FRIDMAN_SENESCENCE_UP | 74 | 0,4449 | 0,4344 | 0,2482 | **oui** | **oui** |
| REACTOME_CELLULAR_SENESCENCE | 127 | 0,3578 | 0,3578 | 0,2416 | **oui** | **oui** |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 0,3032 | 0,3032 | 0,2450 | **oui** | **oui** |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 0,2698 | 0,2597 | — | — | non |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0,2778 | 0,2845 | 0,2496 | **oui** | **oui** |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 0,2576 | 0,2657 | 0,2350 | **oui** | **oui** |
| GOBP_CELLULAR_SENESCENCE | 78 | 0,3252 | 0,3154 | 0,2477 | **oui** | **oui** |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 0,3905 | 0,3775 | 0,2448 | **oui** | **oui** |
| KAMMINGA_SENESCENCE | 37 | 0,2342 | 0,2369 | 0,2372 | non | **oui** |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 0,2646 | 0,2646 | 0,2344 | **oui** | **oui** |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0,2539 | 0,2476 | 0,2461 | **oui** | **oui** |
| DEMAGALHAES_AGING_UP | 53 | 0,3933 | 0,3836 | 0,2461 | **oui** | **oui** |
| LY_AGING_PREMATURE_DN | 29 | 0,2440 | 0,2361 | — | — | non |
| **SAUL_SEN_MAYO** (repère non aveugle, **hors décompte**) | 111 | 0,2838 | 0,2767 | 0,2436 | **oui** | **oui** |

**Verdict : atteinte.** 10 signatures sur 11 jugeables dépassent le 95ᵉ centile de `W` des listes uniformes de même taille, règle « majorite stricte ET p binomial < 0,01 », p binomial 1,0254·10⁻¹². 2 signatures sont **non jugeables** et comptées comme telles.

**Un défaut de mes propres règles, et il n'est pas rattrapé après coup** : « la regle d'inclusion 3 accepte 20 a 600 genes, la grille de calibration de W ne couvre que 30 a 500 : les deux ont ete ecrites a un jour d'intervalle sans se parler. Une signature dans l'ecart est indeterminee sur H3, comptee et dite, jamais extrapolee. »
- `REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE` : k = 28 hors de la grille de calibration de W (30 a 500) : l'amendement 1 n'autorise pas l'extrapolation
- `LY_AGING_PREMATURE_DN` : k = 29 hors de la grille de calibration de W (30 a 500) : l'amendement 1 n'autorise pas l'extrapolation

**Le test binomial suppose les signatures indépendantes, et elles ne le sont pas.** Sur les compositions MSigDB telles que téléchargées, 4 relations d'inclusion stricte existent entre signatures retenues : `REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE` ⊂ `REACTOME_CELLULAR_SENESCENCE` ; `REACTOME_ONCOGENE_INDUCED_SENESCENCE` ⊂ `REACTOME_CELLULAR_SENESCENCE` ; `REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE` ⊂ `REACTOME_CELLULAR_SENESCENCE` ; `REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP` ⊂ `REACTOME_CELLULAR_SENESCENCE`.

Le nombre d'unités réellement indépendantes est donc au plus le nombre de jeux qu'aucun autre ne contient : **9 sur 13** parmi les signatures retenues, **8 sur 11** parmi les jugeables. Le p binomial est à lire comme **anticonservateur** ; le compte brut, lui, est publié dans tous les cas. L'inclusion est calculée sur les compositions MSigDB, avant restriction à l'univers GTEx : c'est la borne la plus défavorable à l'argument d'indépendance, donc celle qu'il faut citer.

### Tableau 7 — H4, le choix du nul sous la pondération corrigée

| Signature | k | D_A (scanpy) | D_B (corrigée) | Tissus utilisés | Tissus sans nul apparié |
|---|---:|---:|---:|---:|---:|
| FRIDMAN_SENESCENCE_UP | 74 | 22 | 1 | 49 | 0 |
| REACTOME_CELLULAR_SENESCENCE | 127 | 13 | 4 | 49 | 0 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 11 | 2 | 49 | 0 |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 1 | 0 | 49 | 0 |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0 | 0 | 49 | 0 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 5 | 4 | 49 | 0 |
| GOBP_CELLULAR_SENESCENCE | 78 | 3 | 1 | 49 | 0 |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 19 | 0 | 49 | 0 |
| KAMMINGA_SENESCENCE | 37 | 0 | 0 | 49 | 0 |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 4 | 3 | 49 | 0 |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0 | 0 | 49 | 0 |
| DEMAGALHAES_AGING_UP | 53 | 8 | 2 | 49 | 0 |
| LY_AGING_PREMATURE_DN | 29 | 1 | 0 | 49 | 0 |
| **médiane** | — | 4,0 | 1,0 | — | — |
| **total** | — | 87 | 17 | — | — |

**Verdict : rejetee.** 7 signature(s) gardent une discordance sous la ponderation corrigee

Seuils de l'amendement 1, fixés le 2026-12-20 (amendement 1) : tolérance 0, contrôle de puissance « D_A median > 2 ». D_A est le **contrôle positif** : sans discordance détectée sous la pondération fautive, un D_B nul ne démontrerait rien.

**Décomposition des discordances — lecture post hoc, hors verdict.**

| | Pondération scanpy | Pondération corrigée |
|---|---:|---:|
| Comparaisons signature × tissu | 637 | 637 |
| Discordances | 87 | 17 |
| dont significatives sous le nul apparié seul | 87 | 2 |
| dont significatives sous le nul uniforme seul | 0 | 15 |
| Écart médian entre les deux p, discordances seules | 0,2214 | 0,0144 |
| Écart maximal entre les deux p, discordances seules | 0,8373 | 0,0276 |
| Écart médian entre les deux p, toutes comparaisons | 0,0901 | 0,0093 |

Les discordances qui subsistent sous la pondération corrigée, une par une :

| Signature | Tissu | p apparié | p uniforme |
|---|---|---:|---:|
| DEMAGALHAES_AGING_UP | `kidney_cortex` | 0,0485 | 0,0629 |
| DEMAGALHAES_AGING_UP | `pituitary` | 0,0503 | 0,0427 |
| FRIDMAN_SENESCENCE_UP | `prostate` | 0,0610 | 0,0450 |
| GOBP_CELLULAR_SENESCENCE | `lung` | 0,0594 | 0,0421 |
| REACTOME_CELLULAR_SENESCENCE | `adipose_subcutaneous` | 0,0753 | 0,0495 |
| REACTOME_CELLULAR_SENESCENCE | `brain_caudate_basal_ganglia` | 0,0511 | 0,0395 |
| REACTOME_CELLULAR_SENESCENCE | `nerve_tibial` | 0,0701 | 0,0426 |
| REACTOME_CELLULAR_SENESCENCE | `whole_blood` | 0,0539 | 0,0464 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | `artery_tibial` | 0,0616 | 0,0443 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | `brain_amygdala` | 0,0516 | 0,0390 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | `cells_ebv_transformed_lymphocytes` | 0,0578 | 0,0471 |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | `nerve_tibial` | 0,0689 | 0,0413 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | `brain_cortex` | 0,0712 | 0,0447 |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | `brain_frontal_cortex_ba9` | 0,0683 | 0,0489 |
| TANG_SENESCENCE_TP53_TARGETS_UP | `brain_hippocampus` | 0,0525 | 0,0455 |
| TANG_SENESCENCE_TP53_TARGETS_UP | `esophagus_mucosa` | 0,0556 | 0,0463 |
| TANG_SENESCENCE_TP53_TARGETS_UP | `small_intestine_terminal_ileum` | 0,0491 | 0,0502 |

### Tableau 8 — complément à H2 : intervalles des Δ, et appariées de taille exacte

| Signature | k | Δ par grappe | IC 95 % par grappe | IC 95 % par tissu | Tissus où le nul de scanpy est décalé vers le haut | Δ / médiane à taille exacte | Règle de H2 à taille exacte |
|---|---:|---:|---|---|---:|---:|---|
| FRIDMAN_SENESCENCE_UP | 74 | 0,0404 | [0,0326 ; 0,0862] | [0,0381 ; 0,1134] | 10 sur 49 | 0,8605 | atteinte |
| REACTOME_CELLULAR_SENESCENCE | 127 | 0,0639 | [0,0155 ; 0,0766] | [0,0485 ; 0,1116] | 10 sur 49 | 1,0349 | atteinte |
| REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | 51 | 0,0278 | [0,0166 ; 0,0570] | [0,0213 ; 0,0861] | 9 sur 49 | 0,8178 | atteinte |
| REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | 28 | 0,0190 | [0,0117 ; 0,0286] | [0,0147 ; 0,0349] | 10 sur 49 | 1,1956 | atteinte |
| REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE | 63 | 0,0287 | [0,0164 ; 0,0498] | [0,0287 ; 0,0935] | 8 sur 49 | 0,9329 | atteinte |
| REACTOME_ONCOGENE_INDUCED_SENESCENCE | 33 | 0,0148 | [0,0082 ; 0,0184] | [0,0146 ; 0,0446] | 9 sur 49 | 0,8717 | atteinte |
| GOBP_CELLULAR_SENESCENCE | 78 | 0,0423 | [0,0177 ; 0,0570] | [0,0301 ; 0,0809] | 11 sur 49 | 0,8595 | atteinte |
| WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER | 101 | 0,0459 | [0,0312 ; 0,1045] | [0,0359 ; 0,1186] | 10 sur 49 | 0,9440 | atteinte |
| KAMMINGA_SENESCENCE | 37 | 0,0161 | [0,0070 ; 0,0262] | [0,0157 ; 0,0511] | 10 sur 49 | 0,9912 | atteinte |
| TANG_SENESCENCE_TP53_TARGETS_UP | 32 | 0,0186 | [0,0156 ; 0,0281] | [0,0165 ; 0,0446] | 10 sur 49 | 1,0472 | atteinte |
| TANG_SENESCENCE_TP53_TARGETS_DN | 53 | 0,0229 | [0,0173 ; 0,0341] | [0,0173 ; 0,0341] | 43 sur 49 | 0,9700 | atteinte |
| DEMAGALHAES_AGING_UP | 53 | 0,0452 | [0,0278 ; 0,0652] | [0,0348 ; 0,0899] | 11 sur 49 | 1,4342 | atteinte |
| LY_AGING_PREMATURE_DN | 29 | 0,0155 | [0,0130 ; 0,0207] | [0,0141 ; 0,0368] | 12 sur 49 | 1,1580 | atteinte |

Quarante appariées par signature, toutes à la taille exacte. Signatures sous la médiane de leurs appariées : 8 sur 13. Dans le calcul d'origine, l'écart de taille des appariées et la position de la signature étaient liés : ρ = -0,69 sur 13 signatures.

### Tableau 9 — complément à H4 : listes aléatoires, intervalles et FDR

| | 13 signatures publiées | 13 listes uniformes | 13 listes de structure voisine |
|---|---:|---:|---:|
| Comparaisons | 637 | 637 | 637 |
| Désaccords, scanpy → corrigée | 87 → **17** | 16 → **3** | 45 → **7** |
| Listes avec au moins un désaccord, scanpy → corrigée | 10 → 7 | 11 → 3 | 10 → 4 |
| Rapport | 0,1954 | 0,1875 | 0,1556 |
| IC 95 % du rapport, par tissu | [0,1226 ; 0,2911] | [0,0000 ; 0,5457] | [0,0556 ; 0,3000] |
| IC 95 % du rapport, par grappe | [0,1250 ; 0,5152] | [0,0000 ; 0,5000] | [0,0625 ; 0,5000] |
| IC 95 % du rapport, par liste | [0,0806 ; 0,4098] | [0,0000 ; 0,4545] | [0,0385 ; 0,3333] |
| Désaccords **après FDR**, scanpy → corrigée | 70 → **3** | 0 → **0** | 17 → **0** |
| Écart médian entre les deux p d'un désaccord, corrigée | 0,0144 | 0,0033 | 0,0279 |
| Écart maximal, corrigée | 0,0276 | 0,0042 | 0,1456 |
| p apparié plus grand / plus petit que p uniforme, corrigée | 401 / 232 | 307 / 326 | 419 / 218 |

Au total, sur les listes aléatoires : 61 désaccords sous scanpy, 10 sous la pondération corrigée, pour 1 274 comparaisons. Les 10 qui restent, chaque liste étant nommée d'après la signature dont elle a la taille :

| Sorte | Liste | Tissu | p apparié | p uniforme |
|---|---|---|---:|---:|
| uniforme | FRIDMAN_SENESCENCE_UP | `small_intestine_terminal_ileum` | 0,0490 | 0,0509 |
| uniforme | GOBP_CELLULAR_SENESCENCE | `brain_nucleus_accumbens_basal_ganglia` | 0,0531 | 0,0489 |
| uniforme | REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE | `brain_spinal_cord_cervical_c_1` | 0,0475 | 0,0508 |
| appariee | DEMAGALHAES_AGING_UP | `brain_nucleus_accumbens_basal_ganglia` | 0,0584 | 0,0493 |
| appariee | FRIDMAN_SENESCENCE_UP | `cells_cultured_fibroblasts` | 0,0292 | 0,0531 |
| appariee | FRIDMAN_SENESCENCE_UP | `muscle_skeletal` | 0,0392 | 0,0671 |
| appariee | FRIDMAN_SENESCENCE_UP | `nerve_tibial` | 0,0242 | 0,1289 |
| appariee | REACTOME_ONCOGENE_INDUCED_SENESCENCE | `ovary` | 0,0502 | 0,0415 |
| appariee | REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | `adipose_subcutaneous` | 0,0263 | 0,1720 |
| appariee | REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP | `artery_aorta` | 0,0329 | 0,1159 |

