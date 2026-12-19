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
