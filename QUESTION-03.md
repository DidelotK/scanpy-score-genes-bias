# QUESTION 03 — Combien de l'analyse 02 survit à la correction de scanpy ?

**Statut : pré-enregistrement.** Écrit le 2026-12-19, **avant** d'avoir écrit la
moindre ligne du scoring corrigé et avant tout calcul. Les données GTEx sont
déjà sur disque depuis l'analyse 02 et ne changent pas ; seule la façon de
constituer le jeu de gènes de contrôle change.

---

## 0. Pourquoi cette question se pose

L'[analyse 02](rapport-02-gtex.md) a mesuré, sur 49 tissus, que le choix du
modèle nul fait passer de 2 à 25 le nombre de tissus où SenMayo est
significativement associé à l'âge. Mais son scoring réplique
`scanpy.tl.score_genes`, dont la sélection des contrôles est l'objet d'un
défaut signalé :

- [scverse/scanpy#3845](https://github.com/scverse/scanpy/issues/3845),
  ouverte le 23/10/2025, toujours ouverte, jalon 1.14.0 : scanpy tire un jeu de
  contrôles **par classe d'abondance occupée** au lieu d'**un par gène de la
  signature**, ce qui dévie de Tirosh et al. 2016 et de Seurat.
- [scverse/scanpy#4373](https://github.com/scverse/scanpy/pull/4373), ouverte
  le 21/09/2026, **non fusionnée** : ajoute `ctrl_per_gene`, qui tire un jeu
  apparié pour chaque gène et pondère l'union de sorte que chaque gène pèse
  autant.

**Ni l'issue ni la PR ne mesurent la conséquence sur des données réelles.** Le
reproducteur de l'issue est une matrice aléatoire ; la PR ne montre qu'une
reproduction synthétique « with no intended biological signal » ; aucune des
deux ne cite d'analyse publiée affectée.

Un débat est de plus ouvert sur la forme correcte du contrôle. Le 28/09/2026,
MLubetzki demande sur la PR « This was not implemented in the Tirosh reference,
no? » ; l'auteur répond le même jour que « Tirosh et al. don't actually
describe any weighting ».

---

## 1. La question, en une phrase falsifiable

> **Sur les 49 tissus de GTEx v8, quelle part de la discordance entre les deux
> modèles nuls mesurée par l'analyse 02 subsiste lorsque les gènes de contrôle
> sont appariés par gène plutôt que par classe d'abondance ?**

---

## 2. Les trois variantes de scoring comparées

Toutes trois calculent `moyenne(signature) − moyenne(contrôles)`. Elles ne
diffèrent que par la constitution et la pondération des contrôles.

| | Variante | Contrôles | Statut |
|---|---|---|---|
| **A** | `scanpy` actuel | `ctrl_size` gènes par classe **occupée**, union, moyenne plate | ce qu'ont utilisé les analyses 01 et 02 ; le code réellement installé |
| **B** | PR #4373 `ctrl_per_gene` | un jeu de `ctrl_size` gènes par **gène** de la signature, chaque gène pesant autant | **primaire** : la correction proposée en amont |
| **C** | `Seurat::AddModuleScore` | un tirage de `ctrl` gènes par gène, **mis en commun puis dédupliqué** (`unique()`), moyenne plate | secondaire : l'implémentation de référence, et l'objet du débat B contre C |

La variante C est incluse parce que le désaccord entre MLubetzki et l'auteur de
la PR porte exactement sur B contre C. Elle est **secondaire** : aucun verdict
de ce pré-enregistrement n'en dépend.

**Vérification obligatoire avant usage** : chaque variante vectorisée sera
confrontée à une implémentation de référence naïve, écrite séparément, sur les
mêmes données. Tolérance 10⁻¹⁰. Si l'écart la dépasse, l'analyse s'arrête et
le rapport le dit — comme pour l'équivalence à scanpy de l'analyse 01.

---

## 3. Hypothèses et seuils, fixés avant tout calcul

Tout le reste est identique à l'analyse 02 : mêmes 49 tissus, mêmes
échantillons, `log2(TPM+1)`, même filtrage, graine 0, 20 000 tirages par nul.
Seule la constitution des contrôles change. La comparaison est donc appariée
tissu par tissu.

Rappel des valeurs de l'analyse 02, sous la variante A :
`D_A = 17` en p bruts, `23` après FDR ; 53 % des tissus à nul décalé ;
25 tissus significatifs après FDR sous nul apparié.

### H1 — La discordance entre les deux nuls survit-elle ?

`D_B` = nombre de tissus sur 49 où `(p_apparié < 0,05)` diffère de
`(p_uniforme < 0,05)`, sous la variante **B**. Rapporté en p bruts et après FDR.

| Résultat | Interprétation, fixée d'avance |
|---|---|
| **D_B ≤ 5** | La discordance **s'effondre**. L'analyse 02 décrivait pour l'essentiel l'artefact logiciel de scanpy, et son rapport devra le dire sans détour. |
| **D_B ≥ 12** | La discordance **persiste**. L'appariement sur l'abondance pose un problème qui lui est propre, distinct du défaut de scanpy. |
| **6 ≤ D_B ≤ 11** | Intermédiaire : les deux causes contribuent. Rapporté comme tel. |

### H2 — Le décalage du nul disparaît-il ?

`F_B` = proportion des 49 tissus dont la moyenne du nul apparié dépasse
|0,05| en valeur absolue, sous la variante **B**.

| Résultat | Interprétation |
|---|---|
| **F_B < 0,15** | Le décalage était **causé par le défaut** de pondération. |
| **F_B ≥ 0,35** | Le décalage **n'est pas** un artefact de pondération ; il tient à l'appariement sur l'abondance lui-même. |
| **0,15 ≤ F_B < 0,35** | Intermédiaire. |

### H3 — La conclusion biologique sur SenMayo change-t-elle ?

`S_B` = nombre de tissus significatifs après FDR sous nul apparié, variante B,
à comparer aux 25 de la variante A. **Descriptif, sans seuil** : cette mesure
sert à dire si un lecteur de l'analyse 02 aurait été induit en erreur sur
SenMayo, pas à trancher une hypothèse.

---

## 4. Ce qui ne comptera pas

- Changer un seuil ci-dessus après avoir vu `D_B` ou `F_B`.
- Conclure que l'une des trois variantes est « la bonne ». Ce travail mesure
  **l'écart entre elles sur des données réelles** ; la question de savoir
  laquelle est conforme à Tirosh et al. est ouverte chez les mainteneurs et ne
  sera pas tranchée ici.
- Présenter la variante C comme départageant le débat de la PR : elle est
  descriptive et secondaire.
- Tirer une conclusion sur la biologie de la sénescence. Comme l'analyse 02,
  celle-ci porte sur la méthode.

---

## 5. Limites connues d'avance

- Toutes les limites de l'analyse 02 demeurent : âge GTEx en 6 tranches,
  données post-mortem et transversales, aucune correction de composition
  cellulaire, 49 tissus non indépendants.
- Les trois variantes partagent le même découpage en classes d'abondance
  (`rank(method="min") // n_items`, 25 classes). Un défaut de ce découpage les
  affecterait toutes et ne serait pas visible ici.
- `ctrl_size` vaut 50 pour A et B (défaut de scanpy) ; C utilise le défaut de
  Seurat, `ctrl = 100` et `nbin = 24`, car reproduire Seurat avec les
  paramètres de scanpy n'aurait aucun sens. Les variantes B et C diffèrent donc
  par deux choses à la fois, ce qui sera rappelé dans le rapport.

---

## 6. Engagements

- Aucun chiffre du rapport ne sera écrit à la main : `check_report_figures.py`
  vérifiera que chacun provient des JSON de résultats.
- Les résultats de la variante A (analyse 02) sont conservés et ne seront pas
  réécrits : le rapport 03 les cite comme point de comparaison.
- **Rien ne sera publié, soumis ni commenté en ligne.** Aucun compte ne sera
  ouvert. Le matériel est préparé ; la décision de contribuer à la discussion
  amont appartient à Kévin.

---

## A1 — 2026-12-20 : variante C′, et sa marge d'équivalence

**Écrit après les résultats des variantes A, B et C, et avant la première
ligne de calcul de C′.** Les chiffres de A, B et C cités ci-dessous sont donc
connus de moi au moment où j'écris ; ceux de C′ ne le sont pas. Ce n'est pas
un pré-enregistrement aveugle, et le dire est la condition pour qu'il vaille
quelque chose.

### La question

Le rapport 03 constate que la variante C (Seurat) se place entre A et B. Mais
C diffère de B par **trois** choses — déduplication par `unique()`,
`ctrl = 100` au lieu de 50, `nbin = 24` au lieu de 25, et pas d'exclusion des
gènes de la signature — et rien ne permet d'attribuer l'écart à l'une d'elles.

**C′ isole la déduplication** : `ctrl = 50`, `nbin = 25`, exclusion activée,
union dédupliquée au lieu de pondérée. Tout le reste identique à B.

La question est celle posée publiquement le 28/09/2026 sous la PR #4373 par un
mainteneur de scanpy, restée sans réponse : *la déduplication suffit-elle à
reproduire la pondération que la PR ajoute explicitement ?* L'auteur de la PR
reconnaît que Tirosh ne décrit aucune pondération. Ce n'est pas un défaut
caché, c'est **une ambiguïté de la référence** que deux implémentations ont
tranchée différemment.

### Pourquoi une marge, et pourquoi elle doit être écrite maintenant

C'est une question d'**équivalence**, pas de différence. Un test de différence
non significatif ne démontre jamais une équivalence : il constate seulement
qu'on n'a pas assez de puissance pour trancher. Il faut donc déclarer
**avant** le calcul quel écart sera tenu pour négligeable, sous peine de le
choisir après coup en fonction de ce qui arrange.

### Sur quelle grandeur, et pourquoi pas sur le p

**Je calibre sur les propriétés du nul, pas sur le p apparié ni sur le nombre
de tissus significatifs.** Raison : le p apparié est une fonction non linéaire
et discontinue de la position du score dans le nul ; près du seuil de 0,05 il
s'effondre, et loin de lui il est insensible. Une marge posée dessus mesurerait
pour l'essentiel la position des tissus par rapport à un seuil arbitraire, pas
la ressemblance entre deux façons de tirer des contrôles. Le nombre de tissus
significatifs après FDR est pire encore, puisqu'il dépend des 48 autres tissus.

Le décalage et la largeur du nul sont au contraire les grandeurs que le défaut
altère directement, et ce sont elles que la correction vise.

### Sur les deux grandeurs, et non une seule

Le défaut de pondération abîme le nul de deux façons qui se composent, et les
mesures des variantes A et C montrent que **ces deux défauts ne sont pas
corrigés dans la même proportion** :

| | écart-type du nul, rapport à B | décalage absolu médian |
|---|---|---|
| A (scanpy) | 0,7535 — plus étroit dans 49/49 tissus | 0,0530 |
| C (Seurat) | 0,9783 — plus étroit dans 46/49 tissus | 0,0177 |
| B (référence) | 1 par construction | 0,0053 |

La déduplication de Seurat rétablit donc **presque entièrement la largeur**
tout en laissant un décalage encore plus de trois fois celui de B. Une marge
portant sur la seule moyenne conclurait à la non-équivalence en ignorant que
la largeur, elle, est rétablie ; une marge sur le seul écart-type conclurait à
l'équivalence en ignorant le décalage résiduel.

**La marge porte donc sur les deux, et l'équivalence exige que les deux soient
satisfaites.**

### Les seuils, fixés maintenant

Sur les 49 tissus, en comparant C′ à B tissu par tissu :

- `M` = médiane sur 49 tissus de `|moyenne_nul(C′) − moyenne_nul(B)|`
- `R` = médiane sur 49 tissus de `écart-type_nul(C′) / écart-type_nul(B)`

| condition | lecture |
|---|---|
| **`M < 0,005` ET `0,95 ≤ R ≤ 1,05`** | La déduplication **suffit** : elle reproduit la pondération aux deux grandeurs que le défaut altère. |
| **`M ≥ 0,020` OU `R < 0,90` OU `R > 1,10`** | La déduplication **ne suffit pas**. |
| tout le reste | **Indéterminé**, rapporté comme tel, sans conclusion. |

**D'où viennent ces nombres.**

`M < 0,005` : c'est le dixième du seuil de 0,05 qui définit un nul « décalé »
dans ce document depuis sa rédaction initiale, et environ cinq fois le
plancher de bruit — l'erreur-type de la moyenne d'un nul à 20 000 tirages vaut
0,00086 pour la variante B. La marge est donc à la fois atteignable et
exigeante. `M ≥ 0,020` pour la non-équivalence : **quatre fois la marge
d'équivalence**, et rien d'autre.

`0,95 ≤ R ≤ 1,05` : un nul 5 % plus étroit déplace un score standardisé de
5 %. Pour un tissu juste au seuil (z ≈ 1,96, p ≈ 0,050), cela donne z ≈ 2,06
et p ≈ 0,039 — un écart réel mais qui ne renverse aucune conclusion. À 10 %,
z ≈ 2,18 et p ≈ 0,029, ce qui en renverse. D'où la bande d'équivalence à 5 %
et la bande de non-équivalence au-delà de 10 %.

### Ce que ce résultat ne dira pas

**C′ n'est pas Seurat.** C'est la variante B dont on a remplacé la pondération
par une déduplication, c'est-à-dire **une variante construite pour isoler un
mécanisme**, et non une réimplémentation de `AddModuleScore`. Si C′ s'avère
équivalente à B, cela ne dira pas que Seurat est équivalent à la PR #4373 —
Seurat diffère encore par `ctrl`, `nbin` et l'absence d'exclusion. Si C′ s'en
écarte, cela ne dira pas que Seurat est fautif, puisque Tirosh ne tranche pas.

Le résultat portera sur un seul mécanisme, nommé, dans un pipeline unique, sur
un seul jeu de données.

### Ce qui invaliderait cet amendement

- Changer `M`, `R` ou leurs seuils après avoir vu un résultat de C′.
- Rapporter l'équivalence sur une seule des deux grandeurs.
- Présenter C′ comme une mesure de Seurat.


### La divulgation ci-dessus appelle sa défense, et un test

J'ai écrit plus haut que les chiffres de A, B et C m'étaient connus en fixant
ces seuils. Un relecteur ira au bout du raisonnement : **la grille a-t-elle
été taillée pour que C′ atterrisse dans la case voulue ?**

**La défense : aucun des quatre seuils ne dérive d'une mesure de C.**

- `R` à 5 % et 10 % vient d'une conséquence arithmétique — un nul 5 % plus
  étroit porte un p de 0,050 à 0,039, un nul 10 % plus étroit à 0,029. Ce
  calcul ne contient aucune donnée de ce dépôt.
- `M < 0,005` vient du dixième du seuil de 0,05 déclaré dans ce document avant
  tout calcul, et se compare au plancher de bruit mesuré, 0,00086.
- `M ≥ 0,020` vaut quatre fois la marge d'équivalence.

**Le test, applicable tout de suite** : puisque je connais les chiffres de C,
je peux le passer dans la grille avant que C′ existe. Si la grille était
taillée pour produire un verdict confortable, elle classerait C proprement.

| | mesuré pour C | seuil d'équivalence | seuil de non-équivalence |
|---|---|---|---|
| `M` | **0,0163** | < 0,005 — échoue | ≥ 0,020 — n'atteint pas |
| `R` | **0,9783** | 0,95–1,05 — satisfait | hors 0,90–1,10 — non |

**Verdict de la grille pour C : indéterminé.** Elle ne le classe ni d'un côté
ni de l'autre.

C'est la preuve demandée, et il faut dire pourquoi elle vaut quelque chose :
si j'avais voulu une grille commode, il me suffisait de poser le seuil de
non-équivalence à 0,015 au lieu de 0,020. C eût alors été déclaré non
équivalent, et le résultat de C′ en aurait paru écrit d'avance. Le seuil
dérivé de la marge, lui, laisse C dans la zone inconfortable — et laisse donc
C′ libre de tomber dans n'importe laquelle des trois cases.

Je note aussi, puisque cela joue contre moi, que `M` pour C vaut 0,0163, soit
**à peine 18 % sous** le seuil de non-équivalence. Si C′ se comporte comme C,
il sera lui aussi indéterminé, et je devrai le rapporter comme tel sans
chercher à trancher.