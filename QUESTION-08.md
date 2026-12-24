# Question 08 — combien de travaux publiés emploient `score_genes` ?

> Pré-enregistrement. Document daté, amendements ajoutés **en fin de fichier**
> uniquement. Ce dossier évalue la portée d'un **instrument de mesure** : il ne
> tire aucune conclusion biologique ni clinique, et ne porte aucun jugement sur
> les logiciels recensés ni sur leurs auteurs.

## 1. Pourquoi

Les analyses 01 à 07 décrivent un défaut de `scanpy.tl.score_genes` et mesurent
son effet. Aucune ne dit **combien de travaux sont concernés**. Tant que ce
chiffre manque, la phrase « un défaut d'un outil très employé », qui revient
dans nos propres notes, n'est appuyée sur rien. Elle pourrait désigner trois
articles comme trois mille.

Ce dossier compte, et seulement cela.

## 2. Où je ne suis pas aveugle, et c'est le point à lire en premier

**J'ai déjà vu les comptes.** En vérifiant que l'API publique d'Europe PMC
répondait, le 24 décembre 2026, j'ai exécuté les requêtes listées en section 4
et lu leurs résultats. Un pré-enregistrement écrit après coup ne peut donc pas
prétendre à l'aveuglement.

Ce qu'il fait quand même, et qui est le risque réel ici : **il fige la liste des
requêtes**. Le danger d'un recensement n'est pas qu'on mesure mal, c'est qu'on
choisisse après coup la requête qui donne le nombre le plus flatteur et qu'on
taise les autres. Les requêtes de la section 4 sont **toutes** celles que j'ai
exécutées pendant le sondage, sans exception, et **toutes** seront rapportées,
y compris celles qui affaiblissent notre propos.

Et l'une d'elles l'affaiblit franchement, elle est donc nommée ici avant le
rapport : la fonction équivalente de `Seurat`, `AddModuleScore`, apparaît dans
**beaucoup plus** de travaux que `score_genes`. Or `Seurat` tire par gène et
n'est pas concerné par le défaut. Autrement dit, le défaut touche la moins
employée des deux fonctions principales. Cela sera écrit dans le rapport en
toutes lettres.

## 3. Ce que ce compte est, et ce qu'il n'est pas

- **Il compte des documents dont le texte indexé contient une chaîne de
  caractères**, pas des travaux qui emploient la fonction. Un article qui cite
  `score_genes` pour dire qu'il ne l'a pas utilisée est compté.
- **C'est une borne inférieure, et de loin.** Europe PMC n'indexe le texte
  intégral que des documents en accès ouvert ; une mention dans la section
  Méthodes d'un article sous abonnement n'est pas trouvable. Une grande part de
  la littérature concernée échappe donc au compte.
- **Aucune vérification manuelle d'un échantillon n'est faite.** Je ne mesure
  donc pas la part de faux positifs, et je ne l'estime pas : je déclare qu'elle
  est inconnue. Une estimation demanderait de lire les articles, ce que ce
  dossier ne fait pas.
- **Aucune comparaison de qualité entre outils.** Un outil plus cité n'est pas
  meilleur, et un outil moins cité n'est pas moins bon. Le compte sert à
  dimensionner la portée d'un défaut, rien d'autre.
- **Aucun verdict, aucune hypothèse, aucun seuil.** Il n'y a rien à atteindre ni
  à rejeter : on compte. Comme aucun seuil n'est fixé, aucun ne peut être
  déplacé, et c'est pourquoi ce document est court.

## 4. Les requêtes, figées

Source : l'API REST publique d'Europe PMC, `search`, `resultType=idlist`, dont
seul `hitCount` est lu. Client automatisé **générique** : aucune donnée
personnelle n'est transmise — ni nom, ni adresse — et il n'y en aura pas, même
si l'API en réclame une pour les clients automatisés.

Requêtes de recensement, exactement telles qu'elles seront envoyées :

1. `"score_genes"`
2. `"score_genes" AND "scanpy"` — **compte primaire pour `scanpy`**, parce que
   la conjonction écarte les emplois de la chaîne hors de ce contexte
3. `"score_genes_cell_cycle"` — la fonction dont l'analyse 01 d'`audit-scoring`
   mesure l'effet le plus net
4. `"score_genes_cell_cycle" AND "scanpy"`
5. `"scanpy"` — le dénominateur
6. `"AddModuleScore"` et `"AddModuleScore" AND "Seurat"` — l'équivalent de
   `Seurat`, qui tire par gène
7. `"CellCycleScoring"` — l'équivalent `Seurat` pour le cycle cellulaire
8. `"AUCell"`, `"UCell"`, `"singscore"` — les outils sans témoins, recensés par
   `audit-scoring`

Répartition par année de publication pour la requête 2, de 2022 à l'année
courante, par `AND PUB_YEAR:<année>`.

Second décompte, **sur une population différente et dit comme tel** : la
recherche de code de GitHub, `score_genes_cell_cycle language:python`, qui
compte des fichiers de code et non des publications. Elle demande un compte
GitHub, donc elle n'est pas reproductible par tout le monde ; le script la rend
facultative et consigne si elle a tourné.

## 5. Ce qui compte comme fini

Un fichier de résultats portant, pour chaque requête, sa chaîne exacte, son
`hitCount`, la date et la version de l'API ; un rapport assemblé **par clé
déclarée**, dont aucun nombre n'est tapé à la main ; un vérificateur qui
reparcourt chaque clé et refait la mise en forme par une implémentation
distincte.

Les comptes bougeront : Europe PMC indexe de nouveaux documents chaque jour. Le
rapport porte donc sa date, et le script est rejouable — un écart entre deux
exécutions n'est pas une erreur, c'est l'index qui a changé.

## 6. Règles de conduite

Rien en ligne, aucun compte créé, aucun ticket ni commentaire déposé. Les
requêtes sont des lectures d'une API publique, et rien n'y est écrit. Aucune
conclusion clinique. Aucune affirmation sur la sénescence comme phénomène
biologique. Aucun jugement sur les logiciels recensés ni sur leurs auteurs. La
décision de publier appartient à Kévin seul.
