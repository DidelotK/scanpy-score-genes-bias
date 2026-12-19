# QUESTION 02 — Le choix du modèle nul change-t-il la conclusion, à l'échelle de GTEx ?

**Statut : pré-enregistrement.** Écrit le 2026-12-19, **avant** d'avoir
téléchargé la moindre matrice d'expression GTEx. Seuls ont été inspectés à ce
stade : la disponibilité des fichiers, le format d'en-tête du GCT, la
distribution des tranches d'âge, et le nombre d'échantillons par tissu. Aucune
valeur d'expression, aucune association.

---

## 0. D'où vient cette question

L'[analyse 01](rapport-01-replication.md) a produit une observation inattendue
sur 3 jeux de données seulement :

- le nul apparié sur l'abondance **n'est pas centré sur zéro** (dans le muscle,
  des listes de gènes tirées au hasard mais appariées en abondance corrèlent en
  moyenne à ρ = +0,123 avec l'âge) ;
- et l'appariement **ne durcit pas systématiquement** le test : il durcit dans
  le muscle (p 0,114 contre 0,021), il assouplit dans la peau (0,043 contre
  0,121).

Trois tissus, c'est trop peu pour savoir si c'est général ou accidentel. GTEx
permet de trancher sur 49 tissus, et c'est exactement le jeu de données sur
lequel markeR (*NAR Genom Bioinform* 8(2):lqag057, 2026) a conclu en faveur de
SenMayo — avec un nul qui n'apparie que sur le **nombre** de gènes.

**Ce n'est donc pas une réplication de markeR, c'est un test de sa méthode.**

---

## 1. La question, en une phrase falsifiable

> **Sur les 49 tissus de GTEx v8, la conclusion sur l'association SenMayo–âge
> dépend-elle du modèle nul employé — listes aléatoires appariées sur
> l'abondance contre listes aléatoires de même taille seulement ?**

Il ne s'agit pas de savoir si SenMayo « marche ». Il s'agit de mesurer de
combien la réponse bouge quand on change un choix méthodologique que les
publications traitent comme un détail.

---

## 2. Hypothèses et critères, décidés avant les données

Pour chaque tissu *t* : score SenMayo par échantillon, ρ de Spearman avec
l'âge, et deux p empiriques — `p_apparié` (nul apparié sur l'abondance) et
`p_uniforme` (nul de même taille seulement, type markeR).

### H1 — Les deux nuls se contredisent

**Mesure** : `D` = nombre de tissus où les deux nuls ne s'accordent pas sur la
significativité à 0,05, c'est-à-dire où `(p_apparié < 0,05)` diffère de
`(p_uniforme < 0,05)`. Calculé sur les p bruts **et** après correction FDR
(Benjamini-Hochberg sur les 49 tissus, appliquée séparément à chaque nul).

| Résultat | Interprétation, fixée d'avance |
|---|---|
| **D ≥ 10** sur 49 (≥ 20 %) | Le choix du nul **change matériellement** la réponse. L'observation de l'analyse 01 se généralise. |
| **D ≤ 4** sur 49 (< 10 %) | Le choix du nul est **largement indifférent** à cette échelle. L'observation de l'analyse 01 était un accident de petit échantillon, et il faudra le dire. |
| **5 ≤ D ≤ 9** | Intermédiaire. Rapporté comme tel, sans forcer la conclusion. |

### H2 — Le nul apparié n'est pas centré sur zéro

**Mesure** : `m_t` = moyenne des ρ du nul apparié dans le tissu *t*.
Sous l'intuition naïve (« des gènes au hasard ne corrèlent pas avec l'âge »),
`m_t` devrait valoir 0 partout.

- **Soutenue** si **≥ 25 % des tissus** ont `|m_t| > 0,05`.
- **Réfutée** si **< 10 % des tissus** ont `|m_t| > 0,05`.

### H3 — Le sens du décalage est-il systématique ?

**Mesure** : `f` = proportion de tissus où `p_apparié > p_uniforme`
(l'appariement durcit le test).

- `f ≥ 0,90` → l'appariement est **systématiquement plus sévère**. Formulation
  « le nul non apparié est trop permissif » justifiée.
- `f ≤ 0,10` → systématiquement plus permissif.
- `0,10 < f < 0,90` → **non systématique**. C'est ce que suggère l'analyse 01,
  et dans ce cas la seule formulation défendable est : un nul non apparié
  n'est pas « optimiste », il est **non interprétable**.

### Résultat secondaire, descriptif

Nombre de tissus où SenMayo montre une association positive significative sous
chaque nul, à comparer qualitativement aux ~8 tissus rapportés par markeR.

**Cette comparaison restera qualitative** : la liste tissu par tissu de markeR
est dans des figures supplémentaires que je n'ai pas pu lire, et le texte publié
ne dit pas clairement si leur critère exige la significativité en score **et**
en enrichissement, ou **ou**. Je ne prétendrai donc à aucune concordance
chiffrée avec eux.

---

## 3. Données et traitement, figés avant analyse

- **Source** : GTEx **v8** (et non v10), parce que c'est la version utilisée par
  markeR. Fichiers publics, aucun accès contrôlé.
  - Expression : `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz`
    (56 200 gènes × 17 382 échantillons).
  - `GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt` (tissu, type de dosage).
  - `GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt` (âge, sexe).
- **Échantillons retenus** : `SMAFRZE == "RNASEQ"`. Tissu = `SMTSD` (détaillé).
- **Tissus retenus** : ceux comptant **≥ 70 échantillons**. Vérifié avant
  analyse : 49 tissus passent ce seuil (le plus petit retenu en compte 85, le
  plus grand exclu en compte 21), ce qui reproduit le périmètre de markeR sans
  avoir eu à l'ajuster.
- **Un échantillon par sujet et par tissu** ; en cas de doublon, le premier par
  ordre alphabétique de `SAMPID`. Sujet = les deux premiers champs de `SAMPID`.
- **Âge** : GTEx ne publie l'âge qu'en **6 tranches de 10 ans**. On utilise le
  milieu de tranche (25, 35, 45, 55, 65, 75). Le ρ de Spearman est insensible à
  ce choix (il ne dépend que de l'ordre des tranches).
- **Normalisation** : `log2(TPM + 1)`.
- **Filtrage des gènes** : un gène doit être détecté dans ≥ 20 % des
  échantillons du tissu, appliqué **tissu par tissu**, avant toute constitution
  des listes de contrôle.
- **Identifiants** : symbole de gène (colonne `Description` du GCT) ; en cas de
  doublon, le gène le plus exprimé en moyenne est conservé — même règle que
  l'analyse 01.
- **Scores** : identiques à l'analyse 01. Primaire = contrôle soustrait
  (équivalent vérifié de `scanpy.tl.score_genes`), secondaire = z-moyen.
- **Seed** fixé à 0, versions épinglées, `data/` non versionné.

### Nombre de tirages : 20 000, et pourquoi pas 100 000

L'analyse 01 utilisait 100 000 tirages pour 3 jeux. Ici il y a 49 tissus, dont
certains comptent 800 échantillons : le coût est d'un autre ordre.

**20 000 tirages** donnent une résolution de 5·10⁻⁵. Le plus petit p qui change
quoi que ce soit dans cette analyse est de l'ordre de 0,05/49 ≈ 10⁻³ (seuil de
Bonferroni le plus strict qu'on puisse envisager sur 49 tissus) : la résolution
est donc **20 fois plus fine que nécessaire**.

Ce choix est fait **maintenant, avant les données**, et pour une raison de coût
de calcul énoncée à l'avance — pas après avoir vu un p qui arrangerait.

---

## 4. Ce qui ne comptera pas

- Changer le seuil de 0,05 après avoir vu la distribution des p.
- Retirer des tissus non prévus (par exemple parce qu'ils « se comportent mal »).
  Les 49 tissus retenus par la règle ci-dessus sont rapportés, tous, quel que
  soit leur résultat.
- Conclure sur la validité biologique de SenMayo. **Cette analyse ne porte pas
  sur SenMayo**, elle porte sur la méthode d'évaluation des signatures. Un
  résultat où SenMayo s'en sort très bien ne contredirait pas H1, et un
  résultat où il s'effondre ne la confirmerait pas non plus.

---

## 5. Limites connues d'avance

- **L'âge GTEx est en 6 tranches**, avec énormément d'ex æquo, et la tranche
  70-79 ne compte que 33 sujets sur les 980 de GTEx, soit 32 sur les 948
  retenus après déduplication. La résolution en âge est faible, et
  elle l'était tout autant pour markeR.
- **GTEx est post-mortem et transversal.** Les causes et circonstances de décès
  varient avec l'âge et influencent le transcriptome, en particulier pour les
  gènes inflammatoires — ce qui est précisément la nature de SenMayo.
- **Aucune correction de composition cellulaire.** markeR a vérifié ce point
  avec xCell2 et conclut à une faible influence ; ce n'est pas reproduit ici.
- **Les 49 tissus ne sont pas indépendants** : plusieurs régions cérébrales,
  deux sites de peau, trois artères, et surtout les mêmes sujets contribuent à
  de nombreux tissus. La correction FDR traite les tests comme indépendants,
  ce qui est faux, et sera rappelé dans le rapport.

---

# AMENDEMENTS

## A1 — 2026-12-19 : correction du nul uniforme, avant publication du résultat

Même correction que l'amendement A6 de [`QUESTION.md`](QUESTION.md) : dans le
nul **uniforme**, les gènes de contrôle sont tirés dans **toutes** les classes
d'abondance, et non dans les seules classes occupées par SenMayo.

Ici l'enjeu est plus grand que dans l'analyse 01, parce que le nul uniforme est
**l'un des deux objets comparés** par les hypothèses H1 et H3. Une première
exécution complète des 49 tissus avait été lancée avec la version mal
spécifiée ; elle a été **relancée intégralement** après correction, et c'est la
seconde qui est rapportée.

Les deux jeux de chiffres sont conservés : `results/gtex/resultats_gtex.json`
(corrigé, celui du rapport) et
`results/gtex/_avant_correction_nul_uniforme.json` (première exécution), pour
que l'effet de la correction soit vérifiable et non seulement affirmé.

Le défaut a été trouvé **par relecture du code pendant l'exécution**, avant tout
examen des résultats.


## A2 — 2026-12-19 : deux chiffres de la motivation sont périmés ou fragiles

La section 0 de ce pré-enregistrement cite deux résultats de l'analyse 01 pour
motiver la question. Les deux ont bougé depuis, et le texte d'origine est
conservé tel quel — on n'amende pas un pré-enregistrement en silence.

**1. Le p uniforme du muscle.** La section 0 écrit « il durcit dans le muscle
(p 0,114 contre 0,021) ». La valeur 0,021 est antérieure à l'amendement A6 de
[`QUESTION.md`](QUESTION.md), qui corrige un défaut de spécification du nul
uniforme et la remplace par **0,03704**. Le sens de la phrase est inchangé —
l'appariement durcit bien dans le muscle — mais le chiffre cité est périmé.

**2. Le décalage du nul dans le muscle était en grande partie un artefact de
filtrage.** La section 0 écrit que « dans le muscle, des listes de gènes
tirées au hasard mais appariées en abondance corrèlent en moyenne à ρ = +0,123
avec l'âge ». C'est l'observation qui a motivé toute cette analyse.

Or le filtre de détection de l'analyse 01 prenait pour seuil le minimum global
de la matrice, ce qui laissait **36 913 gènes non détectés** dans GSE164471.
Mesuré depuis (`scripts/measure_filter_defect.py`,
`results/defaut_filtre.json`) : avec un vrai seuil, le nul du muscle passe de
**+0,124 à +0,002**. L'observation de départ était donc, pour ce jeu, largement
un artefact.

**Cela n'invalide pas l'analyse 02**, pour une raison vérifiable : les matrices
GTEx sont des TPM de minimum 0, où la règle de filtrage employée équivaut
exactement à « exprimé dans au moins 20 % des échantillons » et retire environ
40 % des gènes (33 855 conservés sur 54 592 dans l'amygdale). Le défaut est
propre aux jeux de l'analyse 01.

Mais la motivation énoncée en section 0 est affaiblie : une des deux
observations qui ont fait naître cette question ne tenait pas. Les résultats
des 49 tissus, eux, sont obtenus sur des données non concernées et restent
valides.
