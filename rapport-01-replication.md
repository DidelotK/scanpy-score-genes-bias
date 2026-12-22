# Rapport 01 — La signature de sénescence SenMayo résiste-t-elle à un contrôle apparié sur l'abondance ?

**Date** : 2026-12-19

> ## Ce rapport n'est pas destiné à publication
>
> **Décision du 2026-12-19.** Son protocole n'a pas d'antériorité vérifiable :
> `QUESTION.md`, `rapport-01-replication.md`, `results/resultats.json` et tous
> les scripts ont été versionnés **dans le même commit**, `f0cdaef` à 17:44.
> `git log --follow -- QUESTION.md` ne montre aucun commit antérieur à ses
> propres résultats.
>
> **Quatre des cinq amendements** figuraient dans cette première version, pas
> cinq : `git show f0cdaef:QUESTION.md` contient A1 à A4 et **pas A5**. A5 est
> arrivé douze minutes plus tard, dans `11695db` à 17:56, donc **après la lecture
> des premiers résultats** — et c'est précisément la règle de décision
> conservatrice qui conduit le verdict de ce rapport à INDÉCIDABLE. Ce même
> commit a régénéré les résultats et la figure 2 ; les seuls champs qui y
> changent dans `results/resultats.json` sont deux durées
> (`seconds_matched_null`, `seconds_uniform_null`) et la seule modification de
> `scripts/analyze.py` est un titre de figure : aucune statistique, aucun
> verdict n'y bouge.
>
> *(Correction du 2026-12-22 : cet encadré annonçait « les amendements A1 à A5 ».
> C'était faux, et faux dans le sens qui arrange, puisque l'argument de probité
> de ce dépôt est chronologique. Constat relevé par une relecture adverse et
> vérifié dans l'historique.)*
>
> J'ai bien écrit le protocole avant de charger la moindre matrice
> d'expression, mais **le dépôt ne permet pas de le corroborer**, et c'est le
> dépôt qui fait foi. S'y ajoute ce que relate l'amendement A3 : un premier
> résultat INDÉCIDABLE a été lu, deux défauts du code ont été corrigés, et le
> verdict est devenu RÉPLIQUE. C'est exactement la séquence qu'un
> pré-enregistrement sert à rendre impossible.
>
> Ce document reste au dépôt comme travail interne et comme source des
> méthodes réutilisées ensuite. **Ne pas le citer comme une étude
> pré-enregistrée.** La contribution défendable de ce dépôt est
> l'[analyse 02](rapport-02-gtex.md), dont le pré-enregistrement est versionné
> **sans ses résultats** (`b0dcf65`, 18:23, avec deux scripts) deux heures avant
> eux (`a635124`, 20:30) — sous la réserve, énoncée en tête de ce rapport-là,
> que le commit des résultats ajoute 24 lignes au protocole.

**Protocole** : [`QUESTION.md`](QUESTION.md), versionné en même temps que les
résultats — voir l'encadré ci-dessus ; amendements datés à la fin de ce
document-là.
**Chiffres** : `results/resultats.json`, `results/resultats.csv` — tous issus de
`scripts/analyze.py`, aucun saisi à la main.

---

## Verdict

> **INDÉCIDABLE** — et le motif est précis : la réplication dépend entièrement
> du choix de la méthode de score, alors que le pré-enregistrement exigeait
> qu'elle n'en dépende pas.

Appliqué à la lettre, le critère de décision du pré-enregistrement (section 3,
sur le score primaire) donne **RÉPLIQUE dans 2 jeux sur 3**. Mais :

1. les deux réplications passent de justesse — p apparié = **0,0426** et
   **0,0450**, pour un seuil à 0,05 ;
2. le contrôle de robustesse prévu en section 6.4 **échoue** : appliqué au score
   secondaire, le même critère ne donne plus **RÉPLIQUE** mais **INDÉCIDABLE**
   (un seul jeu réplique, un échoue, un ne fait ni l'un ni l'autre) ;
3. un des trois jeux (le muscle) échoue dans les deux cas.

Un résultat qui bascule selon qu'on moyenne des expressions brutes ou des
expressions z-scorées n'est pas une réplication. Je ne présente donc pas ce
travail comme une confirmation de SenMayo, ni comme une réfutation.

**Ce qui est solide, en revanche, n'est pas le verdict mais la mesure de
l'erreur** : voir « Le résultat le plus transportable » plus bas.

---

## 1. Pour un non-biologiste : ce qui est testé, et pourquoi c'est subtil

Une cellule **sénescente** a cessé de se diviser sans mourir, et sécrète un
cocktail inflammatoire (le **SASP**). L'hypothèse dominante est qu'elles
s'accumulent avec l'âge — c'est le socle des « sénolytiques », médicaments
censés les éliminer.

On ne sait pas les compter dans un tissu humain. On utilise donc des
**signatures** : une liste de gènes dont on moyenne l'expression, en supposant
que « liste plus allumée » = « plus de cellules sénescentes ». **SenMayo** est la
plus citée : ~125 gènes, dont **83 facteurs sécrétés du SASP**.

Le piège est là. Un score de signature n'est qu'une moyenne sur une liste de
gènes. Pour savoir s'il mesure quelque chose, il faut le comparer à ce que
donnerait **une liste quelconque de même nature**. Et « de même nature » est le
point dur : les gènes du SASP sont des gènes **très exprimés et très variables
entre individus**. Si on les compare à des gènes tirés au hasard dans tout le
transcriptome — donc majoritairement faiblement exprimés et bruités — on compare
un panel soigné à du bruit, et on gagne sans rien démontrer.

Ce travail compare SenMayo à des listes tirées au hasard **mais appariées sur
l'abondance** : même nombre de gènes, et même répartition en classes de niveau
d'expression moyen. C'est le seul contrôle qui réponde à la question « ce panel
fait-il mieux qu'un panel comparable ? ».

---

## 2. Ce qui était déjà publié

La question large est **déjà traitée**, et ce rapport ne la repose pas.

| Travail | Ce qu'il établit |
|---|---|
| **Saul et al. 2022**, *Nat Commun* 13:4827, PMID 35974106 | Introduit SenMayo. Association à l'âge dans **l'os**, sur deux cohortes de femmes âgées (p = 0,002 et 0,003), plus des tissus de souris. Analyse des auteurs eux-mêmes, un seul tissu, un seul sexe. |
| **Martins-Silva et al. 2026** (markeR), *NAR Genom Bioinform* 8(2):lqag057 | Score SenMayo sur **les 49 tissus de GTEx v8**. Association à l'âge **dépendante du tissu** ; dans certains tissus le score **baisse** avec l'âge. Les auteurs qualifient leurs résultats d'« exploratoires », mais concluent plutôt **en faveur** de SenMayo, jugé robuste face à d'autres gene sets. |
| **Atlas single-cell du poumon humain 2026**, *Nat Commun*, PMID 41571679 | Section intitulée mot pour mot « **SenMayo does not correlate with age** ». « the SenMayo score was not significantly increased with age in any cell type in our dataset (p > 0.05) », sur **199 400 cellules de 60 donneurs**, 25 types cellulaires. **Non-réplication indépendante.** |
| **Sen-Age / HRS 2025**, *Innov Aging* 9(Suppl 2):igaf122.2967, PMC12760898 | Sous-ensemble de 97 gènes SenMayo sélectionnés par Lasso **contre l'âge** sur 3 076 participants, corrélation 0,46 avec l'âge chez 609 survivants de cancer. **Résumé de congrès** : pas de section Méthodes consultable. |

**Conséquence sur la nouveauté de ce travail.** Des non-réplications de SenMayo
existent déjà — il serait faux d'écrire « personne n'a vérifié ». L'apport est
plus étroit et plus précis :

> Aucun de ces travaux ne teste l'association à l'âge contre un nul **apparié sur
> l'abondance**.

- markeR tire ses 100 listes aléatoires en n'appariant que sur le **nombre** de
  gènes (« random selection of the same number of genes ») ; son seul chiffre de
  taux de faux positifs (FPR = 0,09) porte sur sénescence-vs-quiescence
  *in vitro*, pas sur l'âge, et son nul pour l'âge est une permutation de la
  variable d'âge, pas un nul de gene set.
- L'atlas pulmonaire utilise `AddModuleScore` de Seurat, qui soustrait bien des
  gènes de contrôle appariés en abondance **au niveau du score**, mais ne teste
  pas l'association à l'âge contre une distribution nulle de listes appariées.
- Le résumé Sen-Age ne décrit aucun contrôle d'abondance ni aucune permutation.

*Réserve de lecture* : le compte de « 8 tissus » attribué à SenMayo dans markeR
provient d'un résumé automatique du texte publié, pas d'une lecture verbatim ; le
texte ne précise pas non plus clairement si le critère exige la significativité
en score **et** en enrichissement, ou en score **ou** en enrichissement. Ce point
mériterait une relecture directe des figures supplémentaires S7 avant toute
citation définitive.

---

## 3. Jeux de données

Trois cohortes indépendantes, trois tissus, trois plateformes, **aucune n'est
GTEx** — donc aucun recouvrement avec markeR.

| Accession | Tissu | Plateforme | n analysé | Âges | Gènes SenMayo retrouvés |
|---|---|---|---|---|---|
| **GSE113957** | Fibroblastes dermiques (peau, **en culture**) | RNA-seq, FPKM | 133 | 1–96 ans | 108 / 124 |
| **GSE164471** | Muscle squelettique (*vastus lateralis*) | RNA-seq, comptages | 53 | 22–83 ans | 120 / 124 |
| **GSE53890** | Cortex frontal (cerveau) | Microarray Affymetrix GPL570 | 41 | 24–106 ans | 122 / 124 |

Citations :

- **GSE113957** — Fleischer JG, Schulte R, Tsai HH, et al. *Predicting age from
  the transcriptome of human dermal fibroblasts.* Genome Biology 19:221 (2018).
  doi:10.1186/s13059-018-1599-6
- **GSE164471** — Tumasian RA 3rd, Harish A, Kundu G, et al. *Skeletal muscle
  transcriptome in healthy aging.* Nature Communications 12:2014 (2021).
  doi:10.1038/s41467-021-22168-2
- **GSE53890** — Lu T, Aron L, Zullo J, et al. *REST and stress resistance in
  ageing and Alzheimer's disease.* Nature 507:448–454 (2014).
  doi:10.1038/nature13163
- **Signature** — SenMayo = `SAUL_SEN_MAYO`, MSigDB M45803, issue de
  « Supplementary Data 1 » de Saul et al. 2022.

Exclusions, toutes **prévues avant analyse** : 10 patients progeria
(Hutchinson-Gilford) dans GSE113957, dont l'âge chronologique ne reflète pas
l'état biologique. Aucun échantillon Alzheimer n'a été trouvé dans GSE53890
(l'exclusion prévue était sans objet).

**La publication annonce 125 gènes, MSigDB en expose 124.** L'écart d'un gène
(vraisemblablement un symbole déprécié non remappé) n'a pas été comblé à la
main ; il est tracé dans `data/senmayo/senmayo_genes.json`.

---

## 4. Résultats

Score primaire = `scanpy.tl.score_genes` (expression moyenne de la signature
moins celle de gènes de contrôle de même abondance). Score secondaire = moyenne
des expressions z-scorées. **100 000 listes aléatoires** appariées par nul.

### 4.1 Score primaire — le critère de décision

| Jeu | ρ(score, âge) | p nominal | **p apparié** | p uniforme (type markeR) |
|---|---|---|---|---|
| GSE113957 (peau) | **+0,355** | 2,7·10⁻⁵ | **0,0426** | 0,121 |
| GSE164471 (muscle) | +0,268 | 0,052 | **0,114** | 0,037 |
| GSE53890 (cerveau) | **+0,544** | 2,3·10⁻⁴ | **0,0450** | 0,051 |

### 4.2 Score secondaire — le contrôle de robustesse, qui échoue

| Jeu | ρ(score, âge) | p nominal | **p apparié** |
|---|---|---|---|
| GSE113957 (peau) | +0,089 | 0,31 | 0,0076 |
| GSE164471 (muscle) | +0,167 | 0,23 | 0,056 |
| GSE53890 (cerveau) | +0,452 | 0,0030 | 0,019 |

Appliquer le même critère à ce tableau donne **INDÉCIDABLE**, et non plus
RÉPLIQUE : seul le cerveau réplique, le muscle échoue (p apparié = 0,056 ≥ 0,05),
et la peau ne fait **ni l'un ni l'autre**. Même données, même signature, même
critère : seule la façon de moyenner les gènes a changé.

Le cas de la peau mérite d'être relevé, parce qu'il est contre-intuitif et qu'il
n'est pas un défaut des critères mais un fait : avec le score z-moyen, SenMayo y
**bat nettement le nul apparié** (p apparié = 0,0076) tout en étant **non
significatif au test de Spearman ordinaire** (ρ = +0,089, p nominal = 0,31). Les
deux énoncés sont compatibles : le nul apparié **du score z-moyen** est centré
sur ρ = −0,241 dans ce jeu (`null_matched_sec_mean_rho`), si bien qu'un ρ
faiblement positif est déjà inhabituel pour une liste de gènes de cette
abondance.

*(Correction du 2026-12-22 : ce paragraphe citait −0,140, qui est la moyenne du
nul du score **primaire** — celle du tableau 4.3 — alors qu'il raisonne sur le
score secondaire. Le chiffre juste est plus négatif, donc l'argument tient plus
fortement et non moins ; il n'en était pas moins le mauvais, et la valeur du
score secondaire n'était affichée nulle part. Constat d'une relecture adverse.)* Un test dit que l'association n'est pas
distinguable de zéro ; l'autre dit qu'elle n'est pas distinguable de zéro mais
l'est d'un panel comparable. Ils ne répondent pas à la même question.

### 4.3 Le nul apparié n'est pas centré sur zéro

> **Avertissement ajouté le 2026-12-19.** Le score primaire de ce rapport
> réplique `scanpy.tl.score_genes` à 1,2 · 10⁻¹⁴ près, et le nul apparié tire
> ses gènes de contrôle de la même façon : `ctrl_size` gènes par classe
> d'abondance occupée, moyennés à plat. Cette sélection fait l'objet d'un
> défaut signalé et non corrigé
> ([scanpy#3845](https://github.com/scverse/scanpy/issues/3845), ouverte le
> 23/10/2025 ; [PR#4373](https://github.com/scverse/scanpy/pull/4373),
> non fusionnée), qui lui reproche de ne pas pondérer les classes par le
> nombre de gènes de la signature qu'elles contiennent.
>
> Le décalage décrit ci-dessous peut donc provenir en partie de ce défaut
> plutôt que de l'appariement sur l'abondance lui-même. Les chiffres restent
> exacts et décrivent le comportement du code tel qu'il est réellement
> utilisé, la correction n'étant pas fusionnée. L'analyse 03 mesure la part
> qui survit à la correction.

C'est l'observation la plus instructive du lot.

| Jeu | moyenne du nul apparié **(score primaire)** | écart-type | moyenne du nul uniforme | écart-type du nul uniforme | q95 (apparié) | écart-type supposé par le p nominal |
|---|---|---|---|---|---|---|
| GSE113957 | −0,140 | **0,265** | −0,004 | 0,284 | +0,338 | 0,088 |
| GSE164471 | **+0,123** | 0,119 | −0,005 | 0,150 | +0,323 | 0,141 |
| GSE53890 | −0,039 | **0,346** | −0,009 | 0,344 | +0,534 | 0,162 |

La dernière colonne vaut 1/√(n−3), la convention de Fisher annoncée en
section 5 de `QUESTION.md`.

Deux choses à lire ici.

**D'abord, dans le muscle, des listes de gènes tirées au hasard mais appariées
en abondance corrèlent positivement avec l'âge, en moyenne ρ = +0,123.** Le
ρ = +0,268 de SenMayo s'inscrit donc en bonne partie dans un gradient que
n'importe quel panel de même abondance capterait. Ce n'est pas un artefact de
SenMayo, c'est une propriété du jeu de données — mais c'est exactement ce que le
p nominal ignore.

**Ensuite, l'écart-type du nul apparié ne vaut pas celui que suppose le test de
Spearman — et il n'en diffère pas dans un sens constant.** Dans la peau il est
3 fois plus large (0,265 contre 0,088), dans le cerveau 2 fois (0,346 contre
0,162), mais dans le muscle il est au contraire **plus étroit** (0,119 contre
0,141). Le p nominal traite une liste de gènes comme un échantillon
indépendant ; une liste de gènes co-régulés et abondants n'en est pas un, et
l'erreur qui en résulte ne va pas toujours dans le même sens.

**Et cette largeur n'est pas imputable à l'appariement.** Le nul uniforme, qui
ne s'apparie sur rien, est aussi large que l'apparié : plus large dans la peau
(0,284 contre 0,265) et dans le muscle (0,150 contre 0,119), à peine plus étroit
dans le cerveau (0,344 contre 0,346). Ce que l'appariement sur l'abondance
déplace est le **centre** du nul, pas sa dispersion — les moyennes du nul
uniforme sont à peu près nulles dans les trois jeux là où celles du nul apparié
s'en écartent. L'explication avancée au paragraphe précédent vaut donc pour
n'importe quelle liste de gènes, et ces chiffres ne permettent pas de la
départager de l'appariement sur l'abondance.

*(Correction du 2026-12-22 : les deux colonnes du nul uniforme existaient dans
`results/resultats.json` et n'étaient pas affichées. Ce sont elles qui montrent
que l'élargissement n'est pas propre au nul apparié ; l'explication avancée
restait donc indépartageable de l'observation tant qu'elles manquaient. Constat
d'une relecture adverse.)*

Là où l'écart-type est sous-estimé, l'effondrement des p est spectaculaire :
2,7·10⁻⁵ → 0,043 dans la peau, soit **un facteur ~1 500**.

*(Correction : une version antérieure de ce rapport affirmait un écart-type
« 2 à 3 fois supérieur » dans les trois jeux, et calculait la dernière colonne
avec 1/√(n−1) au lieu de 1/√(n−3). Le muscle contredisait déjà cette
affirmation dans les chiffres publiés. Le [rapport 02](rapport-02-gtex.md)
mesure la chose sur 49 tissus et confirme qu'elle va dans les deux sens.)*

### 4.4 Le nul apparié n'est pas systématiquement plus sévère — mon hypothèse de départ était fausse

Je m'attendais à ce que l'appariement sur l'abondance durcisse toujours le test.
C'est faux :

- **muscle** : apparié 0,114 contre uniforme 0,037 → l'appariement **durcit**,
  comme prévu ;
- **peau** : apparié 0,043 contre uniforme 0,121 → l'appariement **assouplit**,
  contre toute attente ;
- **cerveau** : 0,045 contre 0,051 → sans effet notable.

La conclusion correcte n'est donc pas « le nul de markeR est trop permissif »,
mais la version plus faible et plus défendable : **le choix du nul change la
réponse, d'un facteur qui atteint 3 dans ces trois jeux, et dans les deux
sens.** Un nul non apparié n'est pas « optimiste », il est simplement **non
interprétable** : il mesure l'abondance autant que la biologie.

*(Correction du 2026-12-22 : cette phrase disait « un facteur qui peut dépasser
5 ». Aucun chiffre affiché ne l'atteint — les trois rapports énumérés juste
au-dessus valent 2,85, 3,09 et 1,13. Le facteur d'environ 1 500 cité en
section 4.3 porte sur une autre comparaison, le p nominal contre le p apparié,
explicitement distincte. Constat d'une relecture adverse.)*

### 4.5 Contrôle descriptif : inflammation ou sénescence ?

ρ avec l'âge des sous-ensembles cytokines/chimiokines contre le reste (score
z-moyen ; **descriptif, pas un critère de verdict**) :

| Jeu | cytokines | reste de SenMayo |
|---|---|---|
| GSE113957 (peau) | **+0,341** (n=27) | **−0,089** (n=81) |
| GSE164471 (muscle) | +0,113 (n=40) | +0,188 (n=80) |
| GSE53890 (cerveau) | +0,330 (n=40) | +0,484 (n=82) |

Dans les fibroblastes, **tout le signal d'âge vient du sous-ensemble
inflammatoire**, le reste de la signature étant légèrement négatif. C'est
cohérent avec la critique récurrente selon laquelle SenMayo mesure surtout de
l'« inflammaging ». Dans le cerveau, en revanche, le signal n'est pas
spécifiquement inflammatoire. À ne pas sur-interpréter : ce découpage est défini
mécaniquement par préfixe de symbole de gène, pas par une annotation experte.

---

## 5. Le résultat le plus transportable

Indépendamment du sort de SenMayo, ce travail mesure une chose nette et
réutilisable :

> **Un p nominal d'association signature–âge peut être anticonservatif de
> plusieurs ordres de grandeur.** Dans la peau, un p nominal de 2,7·10⁻⁵
> devient 0,043 une fois mesuré contre un nul apparié en abondance.

**Correction du 2026-12-19.** Cette formulation disait auparavant que
« l'écart-type réel de ρ vaut 2 à 3 fois celui que suppose un test de
Spearman », puis étendait la conclusion à « n'importe quelle signature et
n'importe quel phénotype continu ». Les deux affirmations étaient fausses.
Elles contredisaient la note de la section 4.3 de ce même rapport, et le muscle
les contredisait dans les chiffres publiés : son écart-type de nul vaut 0,119
contre 0,141 supposé, soit **plus étroit**, et non deux à trois fois plus large.
Un seul des trois jeux ne permet d'ailleurs aucune extension à « n'importe
quelle signature ». Le rapport 02 mesure la chose sur 49 tissus et montre que
l'écart va dans les deux sens.

---

## 6. Limites

Elles sont nombreuses et aucune n'est rhétorique.

1. **Puissance insuffisante sur deux des trois jeux.** |ρ| minimal détectable :
   0,24 (peau, n=133), **0,38** (muscle, n=53), **0,43** (cerveau, n=41). Le
   muscle et le cerveau ne peuvent pas détecter un effet modéré. Une absence de
   significativité n'y vaut pas preuve d'absence.
2. **Les fibroblastes sont en culture, pas en tissu frais.** La culture induit sa
   propre sénescence réplicative, indépendante de l'âge du donneur. GSE113957 ne
   teste donc pas tout à fait la même question que les deux autres.
3. **Trois tissus, ce n'est pas « les tissus humains ».** markeR en couvre 49.
   Nos trois jeux ne permettent aucune généralisation inter-tissus.
4. **Le verdict dépend de la méthode de score** (section 4.2). C'est déclaré
   comme résultat, mais cela signifie que ce travail ne tranche pas.
5. **Un écart au protocole a été corrigé après lecture d'un premier résultat**,
   et la correction a changé le verdict. La chronologie complète est déclarée
   dans l'amendement A3 de `QUESTION.md`. Le lecteur doit en tenir compte.
6. **Trois plateformes hétérogènes** (FPKM, comptages, microarray) normalisées
   différemment. Les comparaisons inter-jeux de ρ sont donc indicatives.
7. **Aucune correction de composition cellulaire.** Un tissu dont la proportion
   de cellules immunitaires change avec l'âge produira une association sans
   qu'aucune cellule ne devienne sénescente. markeR a vérifié ce point avec
   xCell2 et conclut à une faible influence ; nous ne l'avons pas reproduit.
8. **L'âge chronologique n'est pas l'âge biologique**, et aucun de ces jeux ne
   mesure directement une charge sénescente. On teste une corrélation avec un
   proxy, pas une quantité d'intérêt.
9. **Un gène manquant sur 125**, et 16 gènes absents sur 124 dans les
   fibroblastes après filtrage d'expression.
10. **Aucune conclusion clinique.** Rien ici ne dit quoi que ce soit sur
    l'intérêt ou l'inutilité des sénolytiques.

---

## 7. Ce que je ferais ensuite

- Relire directement les figures supplémentaires S7 de markeR pour lever
  l'ambiguïté sur le compte de tissus et sur le critère exact.
- Étendre à GTEx, non pas pour refaire markeR, mais pour **rejouer son analyse
  avec un nul apparié** et chiffrer tissu par tissu l'écart entre les deux nuls.
  C'est le test direct de la section 4.4, sur 49 tissus au lieu de 3.
- Tester d'autres signatures de sénescence (HernandezSegura, CellAge, SenSet,
  SeneQuest) avec le même contrôle, pour savoir si la fragilité est propre à
  SenMayo ou générale aux signatures de ce type.
- Ajouter une correction de composition cellulaire par déconvolution.

---

## 8. Reproductibilité

Tout est rejouable de bout en bout sur une machine vierge ; la marche à suivre
est dans [`README.md`](README.md). `data/` n'est pas versionné et se
re-télécharge intégralement par script, chaque fichier inscrivant sa taille et
son SHA256 dans `data/checksums.json`. Seeds fixés, versions épinglées.

Deux vérifications accompagnent les chiffres de ce rapport :

- **`scripts/test_score_genes.py`** — le score primaire est numériquement
  **identique à `scanpy.tl.score_genes`**, écart maximal **1,2·10⁻¹⁴** sur les
  trois jeux. L'algorithme pré-enregistré est donc bien celui qui tourne, même
  si scanpy n'est pas importé (motif en amendement A2).
- **`scripts/test_concordance.py`** — les quatre chemins de calcul du contrôle
  négatif (boucle scipy de référence, numpy vectorisé, torch CPU, torch CUDA)
  coïncident à **1,1·10⁻¹⁶**. Le même calcul en float32 sur GPU dévie de
  2,9·10⁻⁸, d'où le float64 imposé.
