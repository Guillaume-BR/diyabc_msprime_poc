# Notes d'exploration — diyabc/diyabc

## Sémantique de MERGE (vérifiée dans particuleC.cpp, verifytree(), ~ligne 2163)

`t merge a b` (header.txt) → pop = a, pop1 = b (history.cpp, parsing)

Exécution réelle (particuleC.cpp) :
    popleine[pop]  = true   // a SURVIT
    popleine[pop1] = false  // b DISPARAÎT (fusionne dans a)

Donc : "merge a b" signifie "b fusionne dans a, a continue d'exister".
Équivalent msprime : add_population_split(time=t, derived=[b], ancestral=a)

Vérifié par cohérence interne sur le scénario 1 de human/header.txt :
  t1 merge 2 1   -> pop 1 disparaît dans pop 2
  t2 merge 3 4   -> pop 4 disparaît dans pop 3
  t3 merge 2 3   -> pop 3 disparaît dans pop 2
  t4 varNe 2 Na  -> cohérent : pop 2 est la seule encore active


## Découverte : le bloc scénario peut déborder dans la section suivante

split_scenario_blocks() découpe sur le motif "scenario N [...] (...)",
donc chaque bloc va jusqu'au scénario suivant OU la fin du texte. Pour le
DERNIER scénario du fichier, le bloc engloutit aussi "historical parameters
priors (...)" et tout ce qui suit. Pas un bug en pratique : ces lignes ne
matchent aucun mot-clé connu (sample/merge/varNe/split) et lèvent
NotImplementedError au parsing -> le bloc est juste rejeté entièrement.
A garder en tête si on ajoute un mot-clé qui pourrait matcher par erreur
du texte de la section suivante.
Correction apportée : on s'arrêt à : "historical parameters priors"

## scenario 4 de human/header.txt passe sans modification du code

Même vocabulaire (merge/varNe) que le scénario 1, juste une numérotation
différente des temps (t11..t44 au lieu de t1..t4). Bonne preuve que le
découpage par mot-clé d'action (plutôt que par scénario) généralise bien.

## Format de l'en-tête de section "historical parameters priors (N,C)"

N = nombre de priors déclarés, C = nombre de contraintes d'ordre (lignes
avec ">"). Vérifié sur human/header.txt : (21,4) correspond exactement à
21 lignes de prior + 4 lignes "X>Y" avant DRAW UNTIL. Utile comme
assertion de validation après parsing (si len(priors) != N, le parsing a
raté quelque chose).

## Mapping indice de population (header.txt) <-> nom réel (fichier .snp)

Aucun nom n'est déclaré dans header.txt -- seulement des indices (1,2,3,4).
Vérifié : popname (data.cpp) n'est jamais croisé avec les indices du
scénario dans le code. Le mapping réel est implicite : pop i du scénario
= i-ème population rencontrée dans l'ORDRE D'APPARITION du fichier .snp.
Vérifié sur human : ASW(1) YRI(2) CHB(3) GBR(4), chacune avec un bloc
de 30 lignes consécutives.

## Choix de ploidy=2 pour human

Confirmé : human/header.txt déclare ses 51250 loci A (autosomal),
cohérent avec une transmission diploïde classique. ploidy=2 (valeur par
défaut de msprime.sim_ancestry) est donc le bon choix : chaque "sample
individual" = 2 lignées génomiques, et l'échelle de temps de la
coalescence est calée en générations diploïdes -- cohérent avec les bornes
des priors de temps (UN[1,30], UN[100,10000]), qui sont en générations.
À revoir si on traite un jour un locus <H>/<X>/<Y>/<M> dans un autre
dataset (mitochondrial par exemple, qui serait haploïde, ploidy=1).

## Reproductibilité de sim_ancestry avec num_replicates

Vérifié empiriquement (pas dans la doc) : sim_ancestry(samples=N,
num_replicates=K, random_seed=S) dérive correctement K graines distinctes
à partir d'une seule seed S -- les réplicats sont statistiquement
indépendants entre eux, ET toute la séquence de K réplicats est
reproductible si on relance avec la même seed S. Pas besoin de générer
et passer un tableau de graines à la main (contrairement à l'exemple de
la doc orienté parallélisation multi-process).

## Format condensé "loci description" pour fichiers SNP -- confirmé (header.cpp::readHeaderLoci, branche SNP)

Syntaxe : n1 type1 [n2 type2 ...] groupe from indice

- Chaque paire (n_i, type_i) = n_i loci consécutifs de ce type d'héritage
  (A,H,X,Y,M), pris dans l'ordre d'apparition du fichier .snp
- "from N" (1-based dans le fichier) = indice de départ dans dataobs.locus[]
  (converti en 0-based : prem = N - 1)
- Somme des n_i = nombre total de loci de ce groupe à extraire

Exemple human : "5000 A G1 from 1" = prendre les 5000 PREMIERS loci
(indices 0 à 4999) du fichier .snp, tous A, assignés au groupe G1.

Exemple théorique : "70 A 10 X 10 M 10 Y G1 from 1" = prendre
les 100 loci à partir de 1, positions 0-69
=A, puis les 10 premiers X, puis les 10 premiers Y et enfin les 10 premiers M.

IMPORTANT : le FICHIER .snp peut contenir bien plus de loci (51250 pour
human) que ce qui est réellement simulé/comparé (5000 pour le scénario
de header.txt) -- "loci description" est un FILTRE/SOUS-ÉCHANTILLONNAGE
des colonnes du fichier de données, pas une description de tout le fichier.

## Modèle de mutation SNP correct (doc DIYABC section 2.4.3) : algorithme de Hudson

Confirmé par la doc utilisateur DIYABC : pour les SNP, "il est supposé
qu'il y a eu une et une seule mutation dans l'arbre de coalescence" --
PAS un processus de Poisson à taux variable. C'est l'algorithme "-s"
de Hudson (2002). La première approche (msprime.sim_mutations à
taux fixe, BinaryMutationModel) était donc structurellement incorrecte
pour les SNP, pas seulement approximative.

Implémentation validée empiriqfloat(uement (20000 tirages, proportions
observées vs attendues alignées à <1%) : pour chaque locus,
1. tirer une branche de l'arbre, avec probabilité proportionnelle à sa
   longueur (tree.branch_length(u) / tree.total_branch_length)
2. tous les échantillons descendants de cette branche (tree.samples(u))
   portent l'allèle dérivé (1), les autres l'allèle ancestral (0)

Garantit par construction : exactement une mutation, donc le locus est
TOUJOURS polymorphe (jamais besoin de filtrer les monomorphes a
posteriori, contrairement à notre ancienne approche par taux de Poisson).

## Filtre MAF (Minor Allele Frequency) -- pas nécessaire pour human, à prévoir pour d'autres datasets

Doc DIYABC (section MAF) : <MAF=hudson> = algorithme de Hudson standard,
SANS filtrage supplémentaire -- notre implémentation actuelle
(simulate_snp_genotypes, une mutation par locus) est déjà correcte pour
ce cas. Confirmé : human/human_snp_all22chr_maf5.snp déclare bien
<MAF=hudson> en première ligne -- malgré le suffixe "maf5" dans le NOM
du fichier (qui semble faire référence à un prétraitement déjà appliqué
aux données OBSERVÉES réelles avant export, pas à la simulation).

Pour MAF=N% (non rencontré sur human, mais prévu par la doc) : il
faudrait calculer la MAF du locus simulé (fréquence de l'allèle le moins
fréquent, toutes populations confondues) après chaque tirage Hudson, et
RESIMULER (rejeter et retirer) si elle est sous le seuil -- jusqu'à
obtenir num_loci loci valides. Pas implémenté : à ajouter si on traite
un dataset avec MAF != hudson.

## Colonne SEX du fichier .snp -- valeur arbitraire acceptée sans élucidation complète

Décision pragmatique : on écrit "9" (valeur observée dans human réel)
pour tous les individus simulés, sans avoir confirmé dans le C++ que
cette colonne n'est jamais lue pour des loci A (autosomaux). Justifié
par : (1) aucune des 6 catégories de stats SNP listées dans la doc
DIYABC (ML, HW/HB, FST, F3/F4, Nei, AML) ne mentionne le sexe comme
paramètre ; (2) readheaderdata (data.cpp) ne semble utiliser SEX que
pour la DÉTECTION du format de fichier, jamais comme donnée individuelle
exploitée -- vérification incomplète, fonction de lecture ligne-par-ligne
non localisée avec certitude. À revoir si un résultat statistique
incohérent apparaît plus tard.

## Validation empirique de l'architecture "déléguer au C++" -- SUCCÈS

Test manuel réussi : header.txt modifié (5000->10 loci) + .snp généré
depuis nos génotypes simulés msprime + RNG_state_0000.bin, dans un même
dossier, lancé avec le vrai binaire `general -p ./ -R "FST1;ML1" -r 1
-g 50 -m -t 1`. statobsRF.txt produit des valeurs ML1p_1..4 cohérentes
et DIFFÉRENTES de celles obtenues sur les vraies données humaines --
preuve que le calcul tourne bien sur NOS données simulées.

Confirme : ML1p peut être < 1 même avec un locus garanti polymorphe
GLOBALEMENT par l'algorithme de Hudson -- le polymorphisme global
n'implique pas le polymorphisme PAR POPULATION (la mutation peut être
confinée à une seule population selon la branche tirée).

Prochaine étape : automatiser ce processus manuel (appel subprocess à
`general`, parsing de statobsRF.txt) dans bridge/, plutôt que des
scripts/chemins ad hoc.

## compute_summary_statistics validé empiriquement sur les 112 statistiques

Premier appel complet réussi avec stats_filter="ALL" : les 112 colonnes
attendues (ML1/ML2/ML3, HW, HB, FST1-4, NEI, AML, F3, F4) sont produites
par le vrai binaire C++, sur des données simulées par notre pipeline.

Note : des valeurs légèrement négatives apparaissent (ex: FST1m_3=-0.22)
-- NORMAL pour un estimateur de Fst avec peu de loci (variance
d'échantillonnage), contrairement au -1.19 aberrant obtenu lors de notre
tentative de réimplémentation Python (qui était un vrai bug de formule,
pas du bruit statistique légitime).

## "112" dans header.txt != nombre réel de stats produites par general -R "ALL"

header.txt déclare "group summary statistics (112)" avec un vocabulaire
ancien (HP0/HM1/HV1/HMO/FP0...), retrouvé en tant que TABLEAU COMMENTÉ
(stat_type0, désactivé) dans general.cpp -- vestige d'une version
antérieure du format. Le binaire general actuel, avec -R "ALL", produit
en réalité 130 statistiques avec le vocabulaire moderne (ML1-3, HW, HB,
FST1-4, NEI, AML, F3, F4) -- confirmé empiriquement (compute_summary_
statistics, test pytest). Ne jamais se fier au nombre annoncé dans
header.txt pour ce champ -- toujours vérifier empiriquement contre la
sortie réelle de statobsRF.txt.

## Détournement architectural : .snp intermédiaire pour calculer les stats sur données SIMULÉES

IMPORTANT, à ne pas oublier : dans le vrai DIYABC, calstatobs() (header.cpp)
est conçu pour calculer les stats sur les VRAIES données OBSERVÉES,
lues UNE SEULE FOIS depuis un fichier .snp sur disque. Les stats sur
données SIMULÉES sont normalement calculées directement en mémoire
(ParticleC, sans jamais réécrire sur disque), des milliers de fois.

Notre pipeline détourne ce mécanisme : on écrit nos génotypes SIMULÉS
dans un faux fichier .snp, pour réutiliser calstatobs() sans toucher au
C++. Ça fonctionne (validé empiriquement), mais introduit un coût I/O
(écriture + relecture disque) à CHAQUE particule -- absent du vrai
DIYABC. Acceptable pour ce POC (objectif : prouver la faisabilité),
mais à corriger avant toute mise en production réelle (nécessiterait
soit une vraie modification du C++ pour accepter des données simulées
en mémoire depuis Python, soit reproduire intégralement les formules
en C++/Python sans repasser par le format .snp).

## Découverte majeure : incohérence interne au dépôt diyabc entre header.txt et le binaire general actuel

header.txt (tests/datasets/human/) déclare encore l'ANCIEN format de
stats (group summary statistics (112), vocabulaire HP0/HM1/HV1/HMO...).
Le binaire `general` compilé depuis CE MÊME dépôt calcule en réalité
130 stats au format MODERNE (ML/HW/HB/FST/NEI/AML/F3/F4) avec -R "ALL".

readReftable.R suppose la cohérence entre le texte de header.txt et
nstat (lu depuis le fichier binaire) pour calculer paramsname --
head(allcolspre, -nstat). Avec nstat=130 mais header.txt n'offrant que
133 tokens totaux (21 params + 112 anciennes stats), le calcul produit
un résultat absurde (3 paramsname au lieu de 21), provoquant l'erreur
"indice hors limites" plus loin.

PREUVE : notre reftable.bin est structurellement CORRECT -- vérifié
manuellement (lecture binaire instrumentée en R, ligne par ligne, sans
passer par readRefTable) : nrec/nscen/nparam/nstat cohérents, parambyscenh
et lparams s'alignent parfaitement (16 valeurs, bon ordre). Le bug est
une incohérence PRÉEXISTANTE dans le dépôt diyabc lui-même (header.txt
obsolète vs binaire actuel), pas un défaut de notre pipeline Python.

C'est un succès complet, et c'est exactement ce qu'on espérait depuis le début de cette longue investigation.
Décortiquons ce résultat, point par point
Colonnes params : les 21 noms attendus, dans le bon ordre — exactement la même structure que ce qu'on avait obtenu avec le vrai DIYABC sur ce même dataset, tout au début du projet.
Dimensions stats: 5 130 : 5 lignes (nos 5 particules), 130 colonnes de statistiques — cohérent avec nrec=5 et le calcul réel via -R "ALL".
Première ligne de params : les 16 paramètres du scénario 1 (N1...Na) ont des valeurs numériques cohérentes, et ra, t11, t22, t33, t44 sont NA — exactement le comportement attendu, puisque ces 5 paramètres n'appartiennent pas au scénario 1 (rappelle-toi, c'est précisément ce qu'on avait observé avec le vrai reftableRF.bin de DIYABC tout au début du projet, à l'identique).
C'est la preuve définitive
Le reftable.bin produit par notre pipeline Python (header.txt → msprime → algorithme de Hudson → délégation au C++ pour les stats → écriture binaire) est structurellement et fonctionnellement identique à ce que produit le vrai DIYABC — vérifié par l'outil de référence indépendant readReftable.R, avec exactement le même comportement de filtrage des paramètres non utilisés par scénario.

## Découverte critique de performance : -g est la taille de batch interne, jamais notre besoin

-g <n> (general.cpp) contrôle nenr, la taille du batch de particules
simulées en une fois par dosimultabref() AVANT de vérifier la condition
d'arrêt (nrecneeded > rt.nrec). On utilisait -g 50 (copié de notre tout
premier test manuel) alors qu'on ne veut qu'UNE particule par appel
subprocess (notre boucle externe gère déjà l'itération côté Python).

Conséquence mesurée : -g 50 calculait 50 particules complètes par appel,
dont on ne gardait qu'une seule -- facteur ~29x de ralentissement
(343s -> 7.4-12s par particule sur 5000 loci). Corrigé : -g 1.

Pour nrec=1000 particules (5000 loci, scénario 1, -R "ALL") :
  estimation ~200 minutes en séquentiel, ~25 minutes avec parallélisation
  (ProcessPoolExecutor, 8 workers) -- à valider empiriquement.

## Notes du 03/07/2026
Création de deux fichiers txt contenant les résumés statistiques d'une simulation de 1000 particules pour 5000 loci sur le scenario 1 de human. Le premier fichier est issu de la simualtion via diyabc : "time ./diyabc -p ./ -R ALL -r 1000 -g 1000 -m -t 16" (temps de calcul 2 min 17). L'autre provient de la simulation via msprime avec calcul des résumés statistiques via l'implémentation en Python. Note : cette implémentation en Python à prouver que l'on obtenait les mêmes résultats qu'avec le calcul via msprime validant ainsi notre implémentation des formules. 

**Comparaison statistiques de ces deux fichiers :** pour chaque indicateurs (priors, statistiques) calcul de la moyenne, écart-type, médiane et calcul des différences et différences relatives. Puis Détermination des variables ayant une différence relative de la moyenne supérieure à 5%. Résultat : 124 variables sur 125 ont un seuil supérieur. Si on pousse l'analyse un peu plus loin, on se rend compte que pour un test de Kolmogorov-Smirnov à deux échantillons où l'hypothèse nulle serait "les deux distributions sont-elles compatibles avec la même loi ?", 126 variables ont une p-value inférieur à 0.05 rejetant ainsi l'hypothèse nulle. 

**Conclusion :** Les deux simulateurs ne semblent pas donner des simulations identiques. Cela reste à discuter avec les experts pour voir si les moyennes proches peuvent tout de même être interprétées comme allant dans le même sens. 


## Notes du 06/07/2026
Dans certains header.txt, les variations de population efficace sont notées "varne" et "parfois "varNe" ! Il faudra faire en sorte d'éliminer cette difficulté.

## Notes du 07/07/26
Problème qqpart car la comparaison des statistiques de sorties montrent qu'il y a un vrai écart entre les simulations faites par msprime et celles faites par diyabc. Les pistes écartées : 
- 1. Échelle de Ne (k(k-1)/(4N)) — identique à msprime.
- 2. Modèle de mutation Hudson (placement direct pondéré par longueur de branche, sans rejet, sans filtre
  MAF/populationnel caché) — identique au nôtre, vérifié deux fois en détail.
- 3. Arbre de coalescence partagé entre loci — chaque locus autosomal retire bien sa propre généalogie
  indépendante.
- 4. Approximation continue vs discrète du coalescent — écartée par calcul ET confirmée par test
  empirique (biais identique après ×10 sur N).
- 5. Propagation du génotype (quels échantillons héritent de l'allèle muté) — parcours topologique
  standard, rien d'anormal.
- 6. Doublons de branches / MRCA artificiel — arbre binaire propre, rien d'anormal.

## Notes du 08/07/26

Ajout de l'option "initially_active = True" dans le modèle de démographie : a permis d'avoir des valeurs cohérentes avec diyabc pour ML1, ML2... 

## Notes du 09/07/26

Ce qui est confirmé propre : j'ai testé le fix sur une dizaine de points fixes très variés — N
  minuscule (100) avec ta/ts énormes, N minuscule avec ta/ts du même ordre de grandeur, ta≈ts (10
  générations d'écart sur 10000), N1 très petit vs N2/N3 énormes, et les valeurs exactes tirées par 
  DIYABC lui-même pour les lignes les plus aberrantes de son reftable (ex: ligne avec N1=1744, N2=19984,
  ta=24641, ts=25586). À chaque fois, en moyennant sur 1000 répliques du même point, DIYABC et msprime
  tombent d'accord au pourcent près. Le fix initially_active est donc solide partout où je l'ai testé
  ponctuellement.

  Ce qui ne colle pas : en comparant les deux reftables complets (1000 particules à priors tirés
  indépendamment, une seule réplique par particule), HWm_2 et HWm_3 divergent nettement (DIYABC≈0.022,
  msprime≈0.086) alors que HWm_1 est correct. Et ce n'est pas du bruit d'échantillonnage — les
  écarts-types sont petits (SEM≈0.0003-0.001, écart observé = 0.064, donc >50 SEM).

  Le vrai signal que j'ai trouvé : dans le reftable réel de DIYABC, HWm_2 et HWm_3 sont quasi 
  indépendants de N2/N3 (corr≈-0.18/-0.19, alors qu'on attend une corrélation positive forte), alors que
  HWm_1 corrèle bien avec N1 (0.34) — et msprime montre la corrélation attendue et correcte pour les 3
  populations (0.82 / 0.70 / 0.46). Pourtant, mon test contrôlé (ne faire varier que N2, ta/ts fixes)
  montre que DIYABC sait parfaitement faire varier HWm_2 avec N2 quand on isole la variable. Autrement
  dit : DIYABC scale correctement avec N en isolation, mais dans le vrai reftable à tous les paramètres
  tirés simultanément, cette dépendance disparaît spécifiquement pour les populations "dérivées" (2 et 3,
  qui disparaissent chacune dans une fusion) — jamais pour la population "ancestrale" (1, qui survit aux
  deux fusions).

  Je n'ai pas encore d'explication ferme — ça ressemble à un problème côté binaire DIYABC réel (pas notre
  port msprime) spécifique à ce header avec contrainte ts>ta par rejet sur intervalles superposés, mais
  je ne peux pas l'affirmer sans regarder le code source plus près. Tu veux que je creuse ça côté C++
  (particuleC.cpp/history.cpp) pour voir si ts>ta DRAW UNTIL a un effet de bord sur N2/N3, ou on met ça
  de côté pour l'instant ?

## Note du 10/07/26

Correction du bug : une différence de lecture du header par notre implémentation en Python et celle de Diyabc. Notre implémentaiton utilise la première partie pour déterminer la liste des priors et des stat tandis que diyabc utilise la dernière ligne qui fait office de référence. Ainsi il y avait un décalage qui faussait les calculs et donc les interprétations. 

Il reste des écarts relatifs qui peuvent paraître important mais rien de comparable avec ce que l'on avait précédemment. Les tests de Kolmogorov-Smirnov passent par contre tous validant ainsi l'hypothèse d'égalité des distributions de nos sumstats. Ceci a été testé sur le dataset human avec 5000 loci dans la version avec plusieurs scénarios.

## Note du 17/07/26 -- le "biais résiduel" n'est pas un vrai désaccord DIYABC/msprime

** `reference/toy_example5_1000loci/compare_reftables_te5_1000loci.ipynb`**
(rejeu exact des tirages RÉELS de DIYABC via
`scripts/replay_diyabc_priors.py` -- comparaison appariée, mêmes
N1..r pour chaque particule des deux côtés, 1000 particules x 650 loci
= 500 `<A>` + 50 `<X>` + 50 `<M>` + 50 `<Y>`). 
Le test avec  70 `<A>` + 10 `<X>` + 10 `<M>` + 10 `<Y>` donne des résultats
décevants certainement du fait du faible nombre de loci simulés. 
L'exécution complète du notebook (~8s) : priors identiques des deux côtés à 0.0 près (rdiff=0,
KS=0, p=1.0 -- confirme l'appariement), et sur les 50 statistiques,
écart relatif moyen 3.6% (max -7.7% sur F3v_3.1.2), **0 statistique
avec p<0.05** (KS, min p=0.12). C'est le même ordre de grandeur que le
"biais résiduel 5-16%" documenté le 10/07, mais désormais confirmé
non significatif statistiquement sur 650 loci.

## Note du 20/07/26 -- écart de performance DIYABC/msprime : le coût par particule est quasi identique, le vrai plafond est la parallélisation + le surcoût tskit par locus

Point de départ : sur `human_modif_scenario1_5000loci` (rejeu des
priors réels DIYABC via `replay_diyabc_priors.py`, 1000 particules,
5000 loci, scénario 1, `max_workers=16`), le pipeline msprime/Python
met **384s** contre **137s** pour le vrai DIYABC sur la même config
(`time ./diyabc -p ./ -R ALL -r 1000 -g 1000 -m -t 16`, mesuré le
03/07) -- un facteur **~2.8x**. Investigation pour savoir si ça vient
du simulateur, des formules de stats, ou d'autre chose.

**1. Coût par particule en séquentiel (mesuré, valeurs réelles DIYABC
rejouées, 5000 loci)** :
- Simulation seule (coalescence msprime + mutation Hudson) : 2.12s
- `compute_summary_statistics_from_values` complet (simulation + 130
  stats + I/O) : 2.35-2.4s -- le calcul des stats + la lecture des
  fichiers ne pèsent donc que ~0.25s (~10%), pas le goulot.
- Comparé au coût DIYABC équivalent par particule (137s x 16 threads /
  1000 particules ~= 2.19s) : **quasi identique** (facteur ~1.1x). Le
  simulateur/les formules ne sont PAS le problème.

**2. D'où vient alors le facteur ×2.8 ?** -- de la mise à l'échelle
parallèle, pas du coût unitaire. Test empirique de `max_workers` sur
128 particules réelles (mêmes conditions) :

| max_workers | temps réel | idéal (linéaire depuis le seq.) | efficacité |
|---|---|---|---|
| 16 | 44.9s | 18.8s | 42% |
| 8  | 54.5s | 37.6s | 69% |
| 7  | 60.8s | 43.0s | 71% |

16 workers reste le MEILLEUR choix en absolu malgré une "efficacité"
plus faible -- donc `max_workers=16` (déjà utilisé) n'est pas un
mauvais réglage. Cause identifiée via `lscpu` : la machine a **8 cœurs
physiques / 16 threads logiques** (Xeon W-11955M, hyperthreading). Le
calcul est purement numérique (msprime + numpy), qui tire peu de
bénéfice de l'hyperthreading -- donc 16 workers Python se disputent en
réalité 8 cœurs physiques. C'est un plafond matériel de la machine de
dev, pas un défaut de notre code ou de son réglage.

**3. Où va le temps DANS la simulation** (profil détaillé d'une
particule via `cProfile`) -- ~93% du temps total est dans
`simulate_snp_genotypes` (boucle sur les 5000 loci), décomposé
ainsi :
- ~30% moteur de simulation msprime en C (`Simulator.run`/`reset`/
  `finalise_tables`) -- difficilement compressible, c'est le vrai
  calcul de coalescence.
- **~40% construction/inspection des objets Python `tskit.TreeSequence`/
  `Tables` PAR LOCUS** (dont le décodage du metadata des populations,
  refait pour CHACUN des 5000 loci alors qu'il est strictement
  identique à chaque fois) -- le plus gros poste, et le plus évitable.
- ~15% l'algorithme de Hudson (tirage de la mutation, déjà vectorisé
  sur les tables d'edges).

Cohérent avec l'archi : DIYABC en C++ reste dans une boucle serrée sans
jamais recréer d'objets haut niveau par locus, alors que nous
matérialisons une vraie `TreeSequence` Python complète (avec décodage
de schéma de métadonnées) 5000 fois par particule.

**Petit à-côté relevé au passage, pas encore corrigé** :
`build_samples_argument` (parsing du `.snp`, 12 Mo) est appelé DEUX
fois par particule au lieu d'une (une fois dans
`run_poc_for_directory_with_values`, une fois dans
`compute_summary_statistics_from_values`) -- redondant, ~0.1s/particule
(~4% du total), pas le facteur principal mais un gain facile.

**Conclusion** : l'écart de perf n'est ni un problème de nos formules
de stats (quasi identiques en coût unitaire à DIYABC), ni un mauvais
choix de `max_workers` -- c'est le plafond des 8 cœurs physiques de la
machine de dev combiné au surcoût Python/tskit de recréer un objet
`TreeSequence` complet par locus (5000x par particule). Pour l'objectif
du POC (démontrer la faisabilité, déjà acquis), pas bloquant. Une
vraie optimisation nécessiterait de réduire ce surcoût tskit par locus
(ex: éviter le redécodage du metadata des populations à chaque
itération, dédupliquer le double appel à `build_samples_argument`) --
un chantier réel à part entière, pas un réglage rapide. Reste à faire
si on veut industrialiser au-delà du POC.

## Note du 20/07/26 (suite) -- optimisation du cache population/samples dans simulate_snp_genotypes, gain mesuré

Implémentation de la première piste identifiée ci-dessus : dans
`simulate_snp_genotypes` (`bridge/ancestry_simulation.py`), la liste
(nom de population, IDs d'échantillons) était recalculée à CHAQUE locus
(`ts.tables.populations`, décodage du metadata, `ts.samples(population=
...)`) alors qu'elle est strictement identique pour tous les réplicats
d'un même appel à `simulate_independent_loci`/`simulate_shared_
ancestry_loci` -- seule la topologie coalescente varie d'un locus à
l'autre, jamais l'assignation des noeuds échantillons aux populations.
Vérifié empiriquement avant de coder (5 loci, 4 populations : IDs
d'échantillons et noms de population identiques sur tous les loci).

Changement : cette liste est maintenant calculée une seule fois, au
premier locus consommé par le générateur, et réutilisée pour tous les
suivants (le tirage de la mutation et le calcul de `derived_samples`
restent bien par-locus, seule la structure pop->samples est mise en
cache).

**Gain mesuré** (mêmes conditions que l'investigation ci-dessus,
`human_modif_scenario1_5000loci`) :
- Séquentiel : 2.35s -> **1.96s**/particule (~17%)
- Parallèle réel (128 particules, `max_workers=16`) : 44.9s -> **36.4s**
  (~19%)
- Extrapolé sur les 1000 particules réelles : 384s -> **~284s**
  (~26% de temps en moins sur le run complet)

Suite de tests complète (62/62) toujours verte après le changement.

**Limite** : ce cache ne profite qu'au chemin rapide `maf=0.0`
(`<MAF=hudson>` ou tag absent, cas de `human`) où `simulate_snp_
genotypes` est appelée UNE FOIS sur tous les loci d'un coup. Le chemin
`with_maf_filter`/`with_maf_filter_shared_ancestry` avec un vrai seuil
MAF numérique (boucle de rejet) appelle `simulate_snp_genotypes` locus
par locus (un seul élément à chaque appel) -- le cache ne s'y active
donc pas tel quel, il faudrait restructurer la boucle de rejet pour
partager ce cache entre tentatives si on veut aussi optimiser ce
chemin-là. Pas fait pour l'instant.

L'écart résiduel avec DIYABC (~284s vs 137s) reste la partie
incompressible : plafond des 8 cœurs physiques + coût de matérialiser
une `TreeSequence` par locus (nécessaire de toute façon pour y tirer la
mutation).

## Note du 20/07/26 (suite 2) -- cache étendu à with_maf_filter (maf>0), gain marginal cette fois

Extension de l'optimisation précédente au chemin `maf>0.0` (boucle de
rejet, `with_maf_filter`/`with_maf_filter_shared_ancestry`) :
`simulate_snp_genotypes` accepte maintenant un paramètre optionnel
`population_layout` (factorisé dans un nouveau helper
`_population_layout(ts)`) -- si fourni par l'appelant, jamais
recalculé. Les deux boucles de rejet le calculent une seule fois (au
premier `ts` généré pour `with_maf_filter`, à partir de l'arbre partagé
déjà unique pour `with_maf_filter_shared_ancestry`) et le réutilisent à
travers toutes les tentatives suivantes, acceptées ou rejetées.

**Gain mesuré** (avant/après par patch réversible sur le seul fichier
`ancestry_simulation.py`, `toy_example3_scenario1`, `<MAF=0.05>`, 300
loci acceptés) : **0.69s -> 0.67s, soit ~2-3% seulement** -- beaucoup
plus faible que les ~17% obtenus sur le chemin `maf=0.0` de `human`.

Explication : dans la boucle de rejet, chaque tentative simule déjà un
seul locus via son propre appel à `simulate_independent_loci(num_loci=
1, ...)` -- l'essentiel du coût par tentative est là (création d'un
nouveau générateur `sim_ancestry` à chaque tentative), pas dans le
décodage du metadata des populations qu'on élimine ici. Ce dernier
pesait lourd sur `human` parce qu'un SEUL appel traitait 5000 loci d'un
coup (4 populations x 5000 décodages redondants économisés en une
fois) ; ici chaque tentative ne fait qu'UN seul décodage de toute façon,
il n'y a donc qu'un tout petit nombre d'économies à faire par tentative.

Le changement reste correct (0 régression, 62/62 tests toujours verts,
y compris les tests qui valident sémantiquement le filtre MAF --
`test_with_maf_filter_rejects_low_maf_loci`,
`test_with_maf_filter_shared_ancestry_rejects_low_maf_loci`) et gratuit
à garder, mais ne pas s'attendre à un gain comparable à celui du chemin
`maf=0.0` si ce dataset redevient un sujet de perf.

## Note du 20/07/26 (suite 3) -- dédup de build_samples_argument (double scan interne + double appel pipeline.py)

Dernière piste facile identifiée dans l'investigation initiale : le
`.snp` (12 Mo pour `human`) était scanné en trop DEUX FOIS
différentes :

1. **En interne à `build_samples_argument`** (`ancestry_simulation.py`)
   : la fonction appelait `sample_index_to_name(snp_file_path)` --
   qui appelle lui-même `count_samples_per_population` -- PUIS
   rappelait `count_samples_per_population(snp_file_path)` une seconde
   fois, indépendamment, juste pour les comptes. Corrigé : un seul
   appel à `count_samples_per_population`, l'indice 1-based se déduit
   directement de la position dans ses clés (même ordre garanti).
2. **Entre `pipeline.py` et `ancestry_simulation.py`** : comme identifié
   le 20/07 (suite 1), `compute_summary_statistics(_from_values)`
   rappelait `build_samples_argument(snp_path)` juste pour obtenir
   `population_names = list(samples.keys())`, alors que
   `genotypes_list` (déjà calculé juste avant) contient EXACTEMENT ces
   mêmes noms comme clés de chaque dict par locus (produits par
   `simulate_snp_genotypes`/`_population_layout`, mêmes noms "pop1"..
   "popN" dans le même ordre). Nouveau helper `_population_names`
   (`pipeline.py`) : prend les clés du premier locus déjà simulé --
   zéro I/O supplémentaire -- avec repli sur `build_samples_argument`
   si `genotypes_list` est vide (cas dégénéré `num_loci=0`, n'arrive
   pas en pratique).

**Gain mesuré** (cumulé avec les deux optimisations précédentes de la
même journée, `human_modif_scenario1_5000loci`) :
- Séquentiel : 1.96s -> **~1.84s**/particule (~6% de plus)
- Parallèle réel (128 particules, `max_workers=16`) : 36.4s -> **34.0s**
- Extrapolé 1000 particules (depuis l'échantillon de 128) : 284s -> ~265s

**Confirmation en conditions réelles** : rejeu complet des 1000
particules réelles (pas un échantillon) de `human_modif_scenario1_
5000loci` par l'utilisateur -- **300s**, contre 384s avant les 3
optimisations du jour, soit un **gain réel de ~22%** (un peu en dessous
du ~31% extrapolé depuis l'échantillon de 128, ce qui est normal --
une extrapolation depuis un sous-échantillon reste approximative). Ce
chiffre (300s), mesuré sur le run complet, est plus fiable que
l'extrapolation et remplace le ~265s ci-dessus comme référence.

**Bilan cumulé de la journée (3 optimisations)** : 384s -> **300s**
(mesuré sur les 1000 particules réelles), soit **~22% de temps en
moins** sur le run complet `human_modif_scenario1_5000loci`, pour 0
régression (62/62 tests toujours verts à chaque étape). L'écart
résiduel avec DIYABC (~300s vs 137s, facteur ~2.2x) reste la partie
incompressible identifiée dès la première note du jour : plafond des 8
cœurs physiques de la machine de dev + coût de matérialiser une
`TreeSequence` par locus.

## Note du 21/07/2026
Codage de simulate_poolseq_reads() dans ancestry_simulaiton.py. Utilisation d'un zip qui va s'arrêter silencieusement dès que l'un des deux mutables, tree_sequence ou observed_reads_per_locus, est consommé. 
A voir si cela pose problème, sinon utilisé itertools.zip_longest(tree_sequence, obeserved_reads_per_locus, fillvalue=_SENTINEL)

Codage de la simulation des reads avec filtre MRC et tests correspondants.

## Note du 23/07/2026 -- perf PoolSeq

Signalement : la simulation PoolSeq est ~6x plus lente que DIYABC sur
`toy_example4` (100 loci, MRC=5) -- bien plus que l'écart connu côté
IndSeq (~2,2-2,8x, voir note du 20/07). Profilage (cProfile, 1 particule) :

1. **~22-24% du temps** : `observed_reads()` (`observed_data.py`)
   re-scannait et re-purgeait (MRC) les 30000 loci du `.snp` observé à
   CHAQUE particule, alors que le résultat ne dépend que du fichier
   (jamais de la graine/démographie tirées). Corrigé : arrêt anticipé du
   scan dès que `num_loci` loci ont passé le filtre MRC (nouveau
   paramètre `num_loci=None`, `None` = comportement inchangé/scan
   complet) -- 0.092s -> 0.005s sur `toy_example4` (~20x), résultat
   identique vérifié (tous les appelants tronquaient déjà à `num_loci`
   après coup). Câblé en paramètre optionnel `observed_reads_per_locus`
   à travers toute la chaîne (`simulate_poolseq_reads_with_mrc_filter` ->
   `compute_summary_statistics(_from_values)` -> `reftable_loop.py`),
   calculé UNE SEULE FOIS par run avant `ProcessPoolExecutor(...)` au
   lieu d'une fois par particule (nouvelle fonction publique
   `prepare_poolseq_observed_reads`).
2. **~5%** : `simulate_poolseq_reads` recalculait `_population_layout(ts)`
   à chaque locus/tentative, sans le paramètre de cache que
   `simulate_snp_genotypes` a déjà côté IndSeq (20/07). Même fix porté
   ici (`population_layout=None`, cache externe à travers les tentatives
   dans `with_mrc_filter`, même principe que `with_maf_filter`).
3. **~70%, pas un bug** : le rejet-resimulation MRC=5 redessine en
   moyenne ~1,8 fois par locus (279 appels msprime bas niveau pour 100
   loci) -- coût fixe par appel `sim_ancestry` (construction du
   `Simulator`, provenance JSON) qui domine d'autant plus qu'il y a peu
   de loci. Même mécanisme que le filtre MAF déjà en place côté IndSeq,
   pas spécifique à PoolSeq, pas traité (pas facile à réduire sans
   changer l'algorithme).

**3 bugs attrapés en review avant qu'ils ne passent**, tous la même
famille Python (nom de variable/fonction locale masquant un nom
englobant -> `UnboundLocalError`) : `_passes_mrc` appelée avant sa
propre définition dans la boucle, le test MRC imbriqué dans la mauvaise
boucle (lignes ajoutées plusieurs fois, incomplètes), et
`observed_reads = observed_reads(...)` dans le nouveau helper (variable
locale masquant la fonction importée). Un 4e bug, plus grave, a aussi été
attrapé : en câblant `observed_reads_per_locus` dans `pipeline.py`,
l'appel réel à `simulate_poolseq_reads_with_mrc_filter` (la simulation
msprime) a été supprimé par erreur, remplacé par un calcul direct des
stats sur les données OBSERVÉES -- aurait rendu toutes les particules
PoolSeq d'un reftable identiques entre elles. Passé inaperçu par la
suite de tests existante (aucun test ne couvrait la branche PoolSeq de
`compute_summary_statistics(_from_values)`) -- comblé après coup par 2
nouveaux tests (`test_pipeline.py`) qui vérifient que deux graines/jeux
de paramètres différents donnent des statistiques différentes, vérifiés
en réintroduisant le bug pour confirmer qu'ils l'auraient attrapé.

**Gain mesuré** (run réel `run_reftable_simulation`, 100 particules x
100 loci, `toy_example4`, `max_workers=8`, comparaison via `git worktree`
sur le commit précédent) : **~32.3s -> ~27.6s, ~14-16% de gain** sur le
point 1. Le point 2 (cache `_population_layout`) a un effet non
mesurable isolément (bruit système ±10-15% > gain attendu ~5%, confirmé
par un test en double aveugle à charge égale) -- gardé pour sa
cohérence avec le reste du code, pas pour un gain chiffrable. 73/73
tests verts.

## Note du 24/07
Mesure de temps d'exécution pour un PoolSeq avec 100 loci : toy_example4:
- Avec un mrc = 1 : diyabc : 34s et msprime : 133s (x3.9)
- Avec un mrc = 5 : diyabc : 80s et msprime : 282s (x3.5)

Mesure de temps d'execution pour un IndSeq avec 5000 loci d'un seul type autosomaux : human
- Sans maf : diyabc : 114s et msprime : 243s (x2.13) 

Mesure de temps d'execution pour un IndSeq avec 100 loci de type autosomal : toy_example3
- Avec maf = 0.05 : diyabc : 2s et msprime : 224s (x112) !!!!!!!!!!!!!!!!
- 500 loci et maf = 0.05 : 5s et msprime : 1126s (x225) !!!!!!!!!!!!!!!!!

Mesure de temps d'execution pour un IndSeq avec 100 loci  : toy_example5
- multitype 70 A ; 10 X ; 10 M ; 10 Y : diyabc : 0.6s et msprime : 4.3 (x7)
- multitype 350 A ; 50 X ; 50 M ; 50 Y : diyabc : 2.7s et msprime : 13.7 (x5)

Après sur le temps avec maf, on est 2.4s par particules pour les deux benchmarks. On a une progression linéaire du temps de simulation. Mais on peut faire un appel msprime.sim_ancestry par petit batch au lieu de faire un appel pour chaque tentive et chaque rejet.via num_replicates 

après modification du code de with_maf_filter et with_mrc_filter : 

Mesure de temps d'exécution pour un PoolSeq avec 100 loci : toy_example4:
- Avec un mrc = 1 : diyabc : 34s et msprime : 105s (x3.1)
- Avec un mrc = 5 : diyabc : 80s et msprime : 114s (x1.4)

Mesure de temps d'execution pour un IndSeq avec 100 loci de type autosomal : toy_example3
- Avec maf = 0.05 : diyabc : 2s et msprime : 15s (x7.5) 
- 500 loci et maf = 0.05 : diyabc : 5s et msprime : 65s (x13)

On essaie d'améliorer encore les choses en optimisant le nombre de batch pour le maf. On garde 20 pour les petits nombres de loci et nb_loci/4 sinon. 

Mesure de temps d'execution pour un IndSeq avec 100 loci de type autosomal : toy_example3
- Avec maf = 0.05 : diyabc : 2s et msprime : 13s (x6.5) 
- 500 loci et maf = 0.05 : diyabc : 5s et msprime : 40s (x8)

Pour le mrc, on va faire un pool partagé sur tous les locus car avant la boucle recrée un lot à chaque locus même si le locus n'avait besoin que d'une tentative pour passer le mrc.

Mesure de temps d'exécution pour un PoolSeq avec 100 loci : toy_example4:
- Avec un mrc = 1 : diyabc : 34s et msprime : 22s (x0.6)
- Avec un mrc = 5 : diyabc : 80s et msprime : 44s (x0.55)

Possibilité de jouer encore sur la taille du batch en mrc pour gagner encore un peu de temps, compromis vitess/mémoire à trouver. Pourrait dépendre à terme de la valeur du mrc.

## Note du 28/07
Attaque des microsat
- parsing du header : loci, priors, stats
- parameter_sampling : 
 * implémentation des différentes lois selon le mécanisme de diyabc
 * gestion des priors dépendants dans le tirage des valeurs selon les lois de groupe

## Note du 29/07 — modèle de mutation microsat/séquences, msprime vs DIYABC

Recherche (pas d'implémentation) pour préparer la suite du chantier
microsat/sequences-mut : est-ce que les modèles de mutation déjà
intégrés à msprime (`msprime.SMM`, `msprime.JC69`/`HKY`/`GTR`) peuvent
remplacer un algorithme écrit à la main, comme on l'a fait pour Hudson
côté SNP ?

**Microsat : `msprime.SMM` NE correspond PAS au modèle DIYABC** (vérifié
dans `particuleC.cpp::ParticleC::mute`, branche `type<5`,
lignes ~1682-1699). `SMM` (doc msprime) est un stepwise strict : ±1
avec proba 50/50, et une mutation qui sortirait de `[lo,hi]` n'a
simplement aucun effet (bornes absorbantes). Le vrai modèle DIYABC est
plus riche sur trois points :
1. Deux processus mélangés par événement de mutation : "SNI" (toujours
   exactement ±1, taux `sni_rate`) vs "GSM" (taux `mut_rate`), choisis
   avec probabilité `sni_rate/(sni_rate+mut_rate)`.
2. Le GSM autorise des sauts de plus d'un pas : taille `d` tirée d'une
   loi **géométrique** de paramètre `Pgeom` (= la valeur tirée du prior
   `MEANP`/`GAMP` du groupe) — `d = 1 + floor(log(ra)/log(Pgeom))`,
   `d=1` si `Pgeom<=0.001` — puis déplacement `± d * motif_size`.
3. Bornes `[kmin,kmax]` (dérivées de `motif_size`/`motif_range`, voir
   `header.cpp:2014-2017`) **clampées**, pas absorbantes : la mutation a
   quand même lieu, juste plafonnée, contrairement à `SMM` qui annule
   la mutation entière si elle sort de l'intervalle.

Conclusion : `msprime.SMM` ne peut représenter ni le mélange SNI/GSM, ni
`Pgeom`, ni le clamping — pas un problème de paramétrage, un modèle
structurellement plus pauvre. Il faudra écrire l'algorithme à la main
(même esprit que `_draw_single_mutation_edge_child`/Hudson pour le SNP),
pas s'appuyer sur `msprime.SMM`. Le nombre d'événements de mutation par
branche reste un processus de Poisson standard (`put_mutations`,
`mutrate = mut_rate + sni_rate`, taux constant), c'est la mécanique de
CHAQUE événement qui diverge de `SMM`.

**Séquences ADN : les modèles msprime correspondent bien, cette fois.**
`comp_matQ` (`particuleC.cpp:1121-1166`) construit une matrice de
transition 4×4 (choix du nouveau nucléotide, CONDITIONNEL à un événement
de mutation déjà survenu via un Poisson séparé sur `mus_rate *
dnalength`) selon `grouplist[gr].mutmod` :
- `mutmod=0` (JK/Jukes-Cantor) : matrice non modifiée (taux/fréquences
  égaux après normalisation ligne par ligne) → `msprime.JC69()` exact,
  aucun paramètre.
- `mutmod=1` (K2P) : transitions (A↔G, C↔T) pondérées par `k1`, pas de
  `pi_X` → `msprime.HKY(kappa=k1, equilibrium_frequencies=[0.25]*4)`
  (msprime n'a pas de classe `K2P` dédiée, mais K2P = HKY à fréquences
  égales).
- `mutmod=2` (HKY) : `matQ[i][j] = pi_j * (k1 si transition sinon 1)` —
  construction HKY85 standard → `msprime.HKY(kappa=k1,
  equilibrium_frequencies=[pi_A,pi_C,pi_G,pi_T])` terme à terme.
- `mutmod=3` (TN/Tamura-Nei) : comme HKY mais deux kappas différents
  (`k1`/`k2` selon la paire de transition) → pas de classe `TN93`
  dédiée dans msprime, mais représentable via `msprime.GTR(relative_
  rates=..., equilibrium_frequencies=[pi_A,pi_C,pi_G,pi_T])` en
  construisant la matrice de taux relatifs à la main.
Classes msprime vérifiées disponibles (introspection directe,
`diyabc_msprime` env, msprime 1.4.2) : `JC69`, `HKY(kappa,
equilibrium_frequencies)`, `F84`, `GTR(relative_rates,
equilibrium_frequencies)` — pas de `K2P`/`TN93` nommées, d'où les
équivalences ci-dessus.

**Origine de `pi_A`/`pi_C`/`pi_G`/`pi_T`** (vérifié `data.cpp:1533-1568`) :
fréquence EMPIRIQUE, calculée PAR LOCUS (`this->locus[loc].pi_A`, pas
une valeur globale partagée entre loci) en comptant les bases sur
TOUTES les séquences observées de ce locus (toutes populations/individus
confondus) au chargement du `.mss` observé — jamais tirées d'un prior,
jamais recalculées par particule. Implique un nouveau module de lecture
des séquences ADN observées (même famille que `observed_data.py` pour
le SNP/PoolSeq : `count_samples_per_population`/`observed_reads`), pas
encore écrit.

**Reste ouvert, à reprendre dans une prochaine session** :
- `gams`/`p_fixe` (les deux valeurs de la ligne `MODEL K2P 10 2.00` du
  header) : proportion de sites invariants + hétérogénéité de taux
  entre sites (looks like une loi Gamma, terminologie phylogénétique
  standard) — pas encore tracé dans le C++, pas géré par `comp_matQ`
  lui-même. À voir si `msprime.sim_mutations` supporte nativement un
  taux variable par site, ou s'il faut simuler les sites invariants à
  part.
- Le module de lecture des séquences ADN observées (pour `pi_A..T`) —
  pas commencé.
- L'algorithme de mutation microsat lui-même (SNI/GSM/Pgeom) — pas
  commencé, à écrire à la main.

## DNA sequence summary statistics (started 2026-08-24, mentor mode — user-driven, reviewed/debugged with the assistant)

*(Entrée migrée verbatim depuis CLAUDE.md le 23/09/2026 ; CLAUDE.md n'en garde qu'un verdict condensé. Rédigée en anglais à l'origine, conservée telle quelle.)*

Picked up right after the ploidy/demography fix above. Goal: reproduce
the 13 DNA-sequence-specific statistics from `sumstat.cpp` (`cal_nha1p`/
`2p`, `cal_nss1p`/`2p`, `cal_mpd1p`, `cal_vpd1p`, `cal_mpw2p`, `cal_mpb2p`,
`cal_dta1p`, `cal_pss1p`, `cal_mns1p`, `cal_vns1p`, `cal_fst2p` —
confirmed against `toy_example2_ms_dna/headerRF.txt`'s `group summary
statistics` section, which requests exactly these 13 under the names
`NHA`/`NSS`/`MPD`/`VPD`/`DTA`/`PSS`/`MNS`/`VNS` per-population and
`NH2`/`NS2`/`MP2`/`MPB`/`HST` per-pair) in `bridge/summary_statistics.py`,
building on the mutated `TreeSequence`s from `dna_mutation_simulation_
per_locus`. Distinct from the MicroSat-specific `NAL`/`HET`/`VAR`/`MGW`/
`FST`/`LIK`/`DAS`/`DM2` stats declared in the same header's `G1` group —
those need allele-size arithmetic, not tskit genotypes, and are out of
scope here.

- **`compute_population_layout`** (`ancestry_simulation.py`, renamed
  from the private `_population_layout` since `summary_statistics.py`
  now needs it too) hit a real name-shadowing bug when made public: four
  call sites inside `simulate_snp_genotypes`/`with_maf_filter_shared_
  ancestry` (which both also have a **parameter** named `population_layout`)
  did `population_layout = population_layout(ts)` — the local parameter
  shadowed the module-level function, so this became `None(ts)` whenever
  the parameter defaulted to `None`, breaking 24 tests across three test
  files. Fixed by renaming the function only (not the parameter, which is
  documented at length in multiple docstrings) — see
  `feedback_name_shadowing_pattern` project memory, same bug class
  recurring.

- **`_genotype_matrix_by_population`** (`summary_statistics.py`): one
  `TreeSequence` (one DNA sequence locus) → `{pop_name: matrix}`, matrix
  shape `(n_sites, n_samples_pop)` — tskit's native `genotype_matrix()`
  convention, sliced per population via `compute_population_layout`.
  `genotype_matrix()` called once per `TreeSequence`, not once per
  sample (an early draft rebuilt the whole matrix per sample). Tested on
  both an `<A>` and an `<M>` locus of `toy_example2_ms_dna`: correct
  `n_sites`/`n_samples` shapes, no sample lost/duplicated across
  populations, and the 2:1 sample-count ratio between `<A>`/`<M>`
  confirms it composes correctly with the 2026-08-24 ploidy fix above.

- **Two-tier pattern established for the per-population ("1p") stats**,
  mirroring `sumstat.cpp`'s own per-locus/per-group split (`cal_*pl` +
  `cal_*1p` with an `nl` denominator): a `_count_*(matrix)` brick
  (one locus, one population → a scalar) plus a `mean_*_per_group
  (tree_sequences, population_names)` aggregator (mean over a **single**
  header `group Gx`'s loci — never loci from two different groups mixed
  together, since each group computes its own independent stat).
  Aggregators pre-fill `{pop_name: 0.0 for pop_name in population_names}`
  before accumulating, matching the C++'s `res = 0.0` declared before its
  `if (nl > 0)` guard — so every expected population always has a value,
  even for an empty `tree_sequences` list, rather than a population
  silently missing from the result dict. Documented, not fixed: this
  assumes every population in `population_names` is present on every
  locus of the group (divides by `len(tree_sequences)`, not a real
  per-population `nl` count) — true on `toy_example2_ms_dna` (checked
  empirically), not guaranteed in general; violating it raises `KeyError`
  rather than silently excluding that locus, unlike the C++.
  - `NSS` (`_count_segregating_sites` + `mean_segregating_sites_per_group`,
    `cal_nsspl`/`cal_nss1p`): a site is segregating for a population if
    not all its samples share the same base — vectorized as
    `np.any(matrix != matrix[:, [0]], axis=1)`, correct for any number of
    distinct values per site since "differs from sample 0" is equivalent
    to "not all identical" (not just "exactly 2 alleles").
  - `NHA` (`_count_distinct_haplotypes` + `mean_distinct_haplotypes_per_group`,
    `cal_nha1p`): number of distinct haplotypes = distinct **columns** of
    the matrix (`np.unique(matrix, axis=1)`). Bug caught and fixed: an
    early draft returned `.shape[0]` (number of *sites*) instead of
    `.shape[1]` (number of distinct haplotypes) — both happened to be
    `3` on the first hand-picked test matrix, masking the bug until a
    second matrix with `n_sites != n_distinct_haplotypes` was tried.
    `np.unique` on a `(0, n_samples)` matrix (locus with zero variable
    sites) correctly returns exactly 1 unique column for free, matching
    `cal_nha1p`'s explicit `dnavar == 0` → 1-haplotype special case
    without needing an explicit branch.
  - Both `_count_segregating_sites`/`_count_distinct_haplotypes` raise
    `ValueError` on `matrix.shape[1] == 0` (population with zero samples
    on a locus) rather than crashing obscurely or returning a silently
    wrong count — deliberately checked against `shape[1]` (samples), not
    `matrix.size` (an earlier draft used `.size`, which also triggers
    incorrectly on the *valid* `n_sites == 0` case, a locus with no
    mutations at all — see `feedback_control_flow_chaining_bugs`-style
    edge-case conflation).
  - A `ValueError` was independently added and removed **twice** from
    `mean_segregating_sites_per_group`'s empty-list handling during this
    session — once genuinely misplaced (inside `if num_loci > 0` instead
    of `else`, so it fired on the *normal* case), once syntactically
    correct but reintroduced the very "raise instead of 0.0-default"
    design this whole two-tier pattern was built to avoid. Kept as
    `0.0`-default, confirmed explicitly with the user both times — if
    this `raise` reappears a third time, check for an editor/autosave
    restoring a stale buffer rather than assuming it's an intentional
    edit.

- **`_pairwise_hamming_distances`** (`summary_statistics.py`, brick for
  `MPD`/`VPD`/`cal_mpdpl`/`cal_vpd1p`): one matrix → the 1D vector of
  Hamming distances for all `C(n_samples, 2)` pairs, via
  `(matrix[:, :, None] != matrix[:, None, :]).sum(axis=0)` then
  `np.triu_indices(..., k=1)` to keep `i < j` pairs only (no double-count,
  no diagonal). Verified against a hand-computed matrix. Same
  `matrix.shape[1] == 0` → `ValueError` guard added for consistency with
  `_count_segregating_sites`/`_count_distinct_haplotypes` (an initial
  draft silently returned `[]` instead, which would have propagated into
  `nan` + a numpy `RuntimeWarning` from `mean()`/`var()` on an empty
  array rather than a clear error at the source).

- **`MPD`/`VPD`** (`mean_pairwise_differences_per_group`/`variance_
  pairwise_differences_per_group`, `cal_mpd1p`/`cal_vpd1p`) needed a
  different exclusion regime than `NSS`/`NHA`: instead of a flat
  `num_loci` denominator, a **per-population** `valid_loci_count` dict,
  because a locus only contributes if it has at least 1 pair (`MPD`,
  `nd > 0`) or at least 2 pairs (`VPD`, `nd > 1`) — `_pairwise_hamming_
  distances` on a 1-sample matrix returns an empty vector, and
  `.mean()`/`.var()` on that gives `nan`, which would otherwise silently
  poison the whole group's sum. Not a bug in practice on this project's
  datasets (20-40 samples/population always) but the C++'s own guard
  reproduced for fidelity. A `> 1` vs `> 0` threshold confusion on
  `VPD`'s **final division** guard was flagged as a possible bug and
  turned out to be a false alarm — dividing by 1 is a no-op, so the two
  thresholds are numerically indistinguishable in every case; still
  switched to `> 0` for readability/consistency with the rest of the
  file, not because the `> 1` version was wrong.

- **`DTA`** (`_tajima_d_per_locus` + `mean_tajima_d_per_group`,
  `cal_dta1pl`/`cal_dta1p`) is the classic Tajima's D neutrality
  statistic, built directly on top of `MPD` (π) and `NSS` (S) — no new
  per-site logic needed beyond `_tajima_constants(n_samples)` (the
  `a1`/`e1`/`e2` coefficients, pure functions of sample size). Caught
  before commit: a parenthesization bug, `(n+1) / ((n-1)/3.0)` instead
  of `(n+1)/(n-1)/3.0`, made `b1` exactly 9× too large (verified
  numerically). **Two distinct, easy-to-conflate exclusion cases**:
  `n_samples < 2` excludes the locus entirely (`_tajima_d_per_locus`
  returns `None`, matching `OKK = false`); `n_samples >= 2` but `S == 0`
  (no segregating sites → the formula's denominator is 0) still
  **includes** the locus in the group average with a contributed value
  of `0.0` — the C++ never resets `OKK` in that second case (`cal_
  dta1pl` lines 1579/1594-1598). An initial draft used the wrong input
  shape entirely (SNP-style `genotypes_per_locus: list[dict]`, treating
  "number of loci" as "number of samples") before being rewritten to
  match the `tree_sequences`-based two-tier pattern of every other stat
  here.

- **`PSS`** (`_private_segregating_sites_per_locus` + `mean_private_
  segregating_sites_per_group`, `cal_pss1p`) is the one per-population
  stat that needs **every** population's matrix at once, not just the
  target's — a site counts as "private" to population `i` only if it's
  segregating in `i` and fixed in **every other population of the whole
  dataset** (not just the target's group). Required factoring a reusable
  `_segregating_sites_mask(matrix)` boolean helper out of `_count_
  segregating_sites` (previously computed the count directly). Since all
  populations' matrices for one locus come from the same underlying
  `genotype_matrix()` (just column-sliced), row `i` means the same
  physical site for every population — booleans compare directly by
  position, no index-matching search needed (the C++ does need one,
  `ssa[sample][j] == ssa[sa][k]`, because its per-population variable-
  site index lists are separate dynamic arrays). `nl` increments
  unconditionally every locus in `cal_pss1p` (no `samplesize > 0` guard
  at all, unlike `NSS`/`NHA`) — simple `num_loci` denominator.

- **`MNS`/`VNS`** (`_minor_allele_counts_at_segregating_sites` +
  `mean_minor_allele_count_per_group`/`variance_minor_allele_count_per_
  group`, `afs`/`cal_mns1p`/`cal_vns1p`): at each segregating site,
  `min(counts of each distinct base actually present)` — reproduces the
  C++'s "sort 4 slots ascending, skip zeros" (`afs`) via `np.unique(site,
  return_counts=True).min()` when `len(values) > 1`, simpler because
  `np.unique` only ever returns actually-present values (no need to
  handle the zero-slots explicitly). **`VNS` is a BIASED variance
  (`ddof=0`, division by `n` not `n-1`)** — confirmed against `cal_
  vns1p`'s `v = (sx2 - sx*sx/a) / a`, deliberately different from `VPD`'s
  `ddof=1`, easy to get wrong by pattern-matching against `VPD`. Both
  stats use the flat `num_loci` denominator (`nl` increments
  unconditionally in both `cal_mns1p`/`cal_vns1p`, like `PSS`) — no
  per-population exclusion needed.

- **Pairwise ("2p") stats reuse the 1p bricks on pooled/cross
  matrices**, all following the same aggregator skeleton (`{pair_key:
  0.0}` pre-filled, `num_loci` denominator, `"{i+1}.{j+1}"` keys via a
  plain double loop — not `_half_arrangements`, see below):
  - **`NH2`** (`mean_distinct_haplotypes_per_group_pairwize`, `cal_
    nha2p`): `_count_distinct_haplotypes` on `np.hstack(matrix_a,
    matrix_b)` — the two populations' matrices are column-slices of the
    same `genotype_matrix()`, so concatenation along the sample axis
    needs no realignment.
  - **`NS2`** (`mean_segregating_sites_per_group_pairwize`, `cal_
    nss2p`): identical trick with `_count_segregating_sites` instead.
  - **`MP2`** ("mean pairwise **within**",
    `mean_pairwise_differences_per_group_pairwize`, `cal_mpw2p`):
    `_pairwise_hamming_distances` computed **separately** on each
    population's own matrix (never concatenated), then pooled as a
    ratio of sums (`(sum_di_a + sum_di_b) / (nd_a + nd_b)`) — NOT a
    simple average of the two populations' own `MPD` values; only
    equal to that average when both populations have the same sample
    size (as they happen to in `toy_example2_ms_dna`).
  - **`MPB`** ("mean pairwise **between**",
    `mean_pairwise_differences_between_per_group_pairwize`, `cal_
    mpb2p`): new brick `_pairwise_hamming_distances_between(matrix_a,
    matrix_b)` — full cross-product `(matrix_a[:,:,None] !=
    matrix_b[:,None,:]).sum(axis=0)`, shape `(n_a, n_b)`, **no
    triangle extraction needed** (unlike the "within" case) since every
    `(p in a, q in b)` pair is valid, never a self-comparison. An early
    draft's docstring claimed this returned a flattened 1D vector of
    length `n_a*n_b`; it actually returns the 2D `(n_a, n_b)` matrix —
    `.mean()` on it is still numerically correct either way (numpy
    averages all elements regardless of shape), but a downstream `len(...)
    > 0` guard was checking the wrong thing (`n_a`, not `n_a*n_b`) —
    harmless in practice only because the brick's own guard already
    rejects 0-sample inputs before that check is ever reached.
  - **`HST`** (`mean_hst_per_group_pairwize`, `cal_fst2p` — note the
    lowercase C++ name, easy to confuse with MicroSat's unrelated
    `cal_Fst2p`): `(Hb - Hw) / Hb` where `Hb` = `MPB`-per-locus, `Hw` =
    `MP2`-per-locus. **Breaks the "mean over loci" pattern used by every
    other DNA stat** — it's a *ratio of sums* accumulated separately per
    pair across the whole group (`num[pair]`, `den[pair]`, divided once
    at the very end), the same style as `_fst_wc` (SNP side, already in
    this file), not `sum_of_per_locus_values / num_loci`. Took two
    attempts to get right: a per-pair aggregator needs `num`/`den` as
    **dicts keyed by pair**, not shared scalars reset once per locus —
    with a shared scalar, N>2 populations silently mix different pairs'
    contributions and only the last pair visited by the inner loop ever
    gets its dict entry updated (every other pair stays stuck at its
    `0.0` default). Completely invisible on this project's only real
    DNA-sequence dataset (2 populations = 1 pair, so "the shared scalar"
    and "the only pair" are the same thing by coincidence) — caught only
    via a synthetic 3-population mock test
    (`unittest.mock.patch` on `_genotype_matrix_by_population`). See
    `feedback_pairwise_accumulator_bug` project memory; the same bug
    class could in principle recur in `NH2`/`NS2`/`MP2`/`MPB` if ever
    exercised on a 3+ population dataset, even though those four
    happened to be written correctly.
  - `_half_arrangements` (built for `AML`/`F3`/`F4`'s asymmetric HALF
    ordering, where element order matters) was briefly misapplied to
    generate `NH2`'s plain symmetric pairs — not numerically wrong for
    `r=2` (its HALF filter happens to keep only the ascending-index
    permutation), but semantically confusing and needlessly expensive;
    switched to the plain double loop `compute_HW_HB`/`compute_FST2`
    already use elsewhere in this file.

**Resolved 2026-08-25**: the column-collision question below WAS a real
issue and IS handled — see `compute_all_statistics_dna` in the same
file, which embeds the group index in every column name
(`stats_group_parser.parse_requested_statistic_names` was fixed
alongside it), exactly mirroring how the real DIYABC reftable itself
names these columns (`NSS_2_1` for group G2, `NSS_3_1` for group G3,
never a bare `NSS_1`) — verified byte-for-byte against real `diyabc`
output on `toy_example2_ms_dna`. `compute_all_statistics_dna(header_text,
tree_sequences_by_locus, population_names)` is the top-level DNA entry
point (mirrors `compute_all_statistics`), now wired into `pipeline.py`
(see "DIYABC-replay pipeline for DNA sequences" below) — the
`stats_group_parser.py` docstring's old "dedup deferred, unclear if
legitimate" framing is stale, ignore it.

**Resolved 2026-09-11**: MicroSat's own stats (`NAL`/`HET`/`VAR`/`MGW`/
`N2P`/`H2P`/`V2P`/`FST`/`LIK`/`DAS`/`DM2`) are now implemented too — see
"MicroSat summary statistics" above. They needed a different data shape
than tskit genotype matrices (allele sizes from `_length_by_population`,
plus individual/ploidy-aware genotypes for `FST`/`LIK` specifically),
confirming the original note below was right that this wasn't a simple
reuse of the DNA-sequence bricks. See `notes/resume_stat_dna_ms.md` for
a biology-first (not code-first) explanation of what each of the 13 DNA
stats and 11 MicroSat stats measures.


## DIYABC-replay pipeline for DNA sequences (2026-08-26) — cross-validated against a real reftable

*(Entrée migrée verbatim depuis CLAUDE.md le 23/09/2026 ; CLAUDE.md n'en garde qu'un verdict condensé. Rédigée en anglais à l'origine, conservée telle quelle.)*

Mirrors the SNP-side replay architecture (see item 12 above,
`run_reftable_simulation` vs. `replay_reftable_simulation`) exactly: a
`_dna`/`_from_values` sibling of each SNP function, never modifying the
SNP originals, so this can't regress the already-validated SNP path.
Six pieces, all in `bridge/`:

1. `reftable_loop.group_prior_column_names(header_text)` — real
   reftable column names for group priors (`µseq_2`, `k1seq_2`,
   `µmic_1`, `pmic_1`...). Verified scenario-INDEPENDENT (`nparamut` is
   a constant across scenarios, unlike `nparam` for historical params)
   — do NOT reuse `_kept_param_names_by_scenario` here, it expects
   `Prior` objects with `.bounds` (not strings) and filters by
   scenario, a concept group priors don't have.
2. `reftable_loop.parse_real_reftable_params_with_group_priors(path,
   priors, scenarios, group_priors_names)` — a NEW sibling of
   `parse_real_reftable_params`, returns triplets `(scenario_index,
   historical_values, group_priors_values)` with the two value dicts
   kept SEPARATE (they feed different downstream stages: demography
   vs. mutation model). Like the SNP original, handles the real
   reftable's per-row ragged column width (see `parse_real_
   reftable_params`'s own docstring for why a naive whitespace-split
   parser silently misaligns columns here).
3. `ancestry_simulation._group_prior_values_from_columns(group_priors_
   values, group_priors)` — reshapes the flat real-column dict into the
   nested `{group: {"MEANMU":.., "MEANK1":..}}` shape `draw_group_
   parameter_values` already produces, so `build_group_local_param_
   per_locus`'s existing body (model branching, per-locus `sampling_
   group_local_param` calls) is reused byte-for-byte in `build_group_
   local_param_per_locus_from_values`. Only the group-level (tier 1)
   draw is replaced with the real value; the per-locus (tier 2)
   dispersion around that mean is NEVER replaced — real DIYABC doesn't
   record it in the reftable, so there's nothing to replay, it keeps
   drawing from `seed`. Same principle propagates through `build_
   matrix_per_locus_from_values`/`build_rate_map_per_locus_from_values`/
   `dna_mutation_simulation_per_locus_from_values`.
4. `pipeline.compute_summary_statistics_dna`/`_from_values`,
   `reftable_loop._run_single_particle_dna`/`_from_values`,
   `reftable_loop.replay_reftable_simulation_dna` — each a direct
   mirror of its SNP sibling, no `num_loci`/`observed_reads_per_locus`
   params (no PoolSeq/loci-truncation concept for DNA sequences).
5. `write_reftable_txt` needed ZERO new code — already fully generic
   (`ParticleResult` + `priors`/`scenarios`), reused as-is for DNA
   results.
6. `scripts/replay_diyabc_priors_dna.py` (and its 50-loci-dataset copy
   `scripts/replay_diyabc_priors_dna_50loci.py`) — the runnable
   end-to-end script, mirrors `scripts/replay_diyabc_priors.py`. Run as
   `python3 -m scripts.replay_diyabc_priors_dna` from the repo root
   (see the `scripts/` section below for why). A 1000-particle real
   reftable replay runs in under 2 minutes.

**Validation result** (`toy_example2_ms_dna`, scenario 1, 1000
particles, 5+5 DNA loci): historical params match the real reftable
EXACTLY (`rdiff_mean = 0`, KS `p = 1.0` on `N1`/`t1`/`ta`/`ra`/`t2` —
confirms the replay plumbing itself is correct). Of the 42 DNA stat
columns, 11 show KS `p<0.05` — see the next section for the full
investigation of that gap.


## Note du 27/08/26 — écart de variance sur les stats ADN séquence du groupe G3 (<M>) : investigation complète, du dataset stress-test jusqu'au code source C++

Contexte : la validation appariée DIYABC/msprime sur `toy_example2_ms_dna`
(5 loci `<A>` + 5 loci `<M>`, 1000 particules réelles rejouées via
`scripts/replay_diyabc_priors_dna.py`) avait montré 11/42 colonnes de
stats ADN avec un écart KS significatif (p<0.05), concentrées presque
exclusivement sur `MNS`/`VNS`/`DTA`/`VPD` (les stats dérivées de la
variance des différences par paire), et nettement pires sur le groupe
G3 (`<M>`, mitochondrial/haploïde) que sur G2 (`<A>`, autosomal
diploïde). Cette note documente l'investigation complète menée pour
comprendre cet écart, en trois étapes.

### Étape 1 — tester l'hypothèse "pas assez de loci" (réfutée)

Précédent connu côté SNP (voir note du 17/07 ci-dessus) : un écart
"décevant" en KS s'était résorbé en passant de 10 à 650 loci par type.
Hypothèse testée ici : le même phénomène pourrait expliquer l'écart
ADN, vu qu'on n'a que 5 loci par groupe (contre 5000 loci SNP sur
human).

Construction d'un dataset étendu `reference/toy_example2_ms_dna_50loci/`
(jamais modifié l'original) : les 5 loci `<A>` et 5 loci `<M>` dupliqués
jusqu'à 50+50, sous de nouveaux noms continuant la numérotation globale
existante (`Locus_S_A_21_` à `_65_`, `Locus_S_M_66_` à `_110_` — un
premier essai avait redémarré la numérotation à 6, ce qui entrait en
collision avec les noms originaux `S_A_11..15`/`S_M_16..20`, détecté et
corrigé avant de lancer quoi que ce soit). Vrai run DIYABC relancé
dessus (1000 particules, `-R ALL -r 1000 -g 1000 -m -t 16`, après
réinitialisation du RNG via `-n "t:16;c:1;s:1;f:"` — l'option `-n 1`
seule ne suffit pas, il faut la chaîne complète), puis rejeu msprime via
une copie paramétrée du script de replay.

Résultat : **17/47 colonnes significatives, contre 11/42 à 5+5 loci —
la proportion n'a PAS diminué**, ce qui réfute l'hypothèse. Une première
comparaison avait donné un résultat alarmant (39/47, écarts de -96%)
mais c'était un artefact de parsing : les lignes du vrai reftable ont
une largeur variable selon le scénario de la ligne (colonnes de
paramètres/group-priors différentes), et un parseur `pandas.read_csv
(sep=r'\s+')` naïf décale silencieusement toutes les colonnes sur les
lignes plus courtes. Corrigé en réutilisant `_kept_param_names_by_scenario`/
`group_prior_column_names` (déjà dans `bridge/reftable_loop.py`) pour
aligner chaque ligne par son propre scénario.

Le résultat corrigé affine le diagnostic plutôt que de le confirmer
platement : G2 colle très bien à DIYABC (ratio écart-type sim/réel
0.94–1.04 sur les 8 stats, écarts de moyenne négligeables) ; G3
concentre presque tous les écarts significatifs, et c'est un **déficit
de variance**, pas un décalage de moyenne : ratio écart-type sim/réel
de 0.65 à 0.94 selon la stat, et **0.26 pour `DTA`**. Les `rdiff%`
énormes sur `DTA` (jusqu'à +139%) sont un leurre : sa vraie moyenne est
proche de 0 (0.001 à 0.09), donc un tout petit écart absolu explose en
pourcentage — le ratio d'écart-type est le vrai signal.

### Étape 2 — isoler ancestrie vs mutation (les deux étages sont mis hors de cause)

Deux diagnostics jetables, mesurant le coefficient de variation
(écart-type/moyenne, invariant d'échelle) entre les 50 loci d'un même
groupe, au sein de particules réellement rejouées :

1. **Ancestrie seule** (`msprime.sim_ancestry` sans mutation,
   `ts.first().total_branch_length` comme proxy) : ratio
   CV(G3)/CV(G2) = **1.05**.
2. **Pipeline mutation complet** (`dna_mutation_simulation_per_locus_
   from_values` avec les vraies moyennes de groupe rejouées,
   `ts.num_mutations` comme proxy) : ratio CV(G3)/CV(G2) = **1.02**.

Les deux ratios sont proches de 1 : dans NOTRE simulation, G2 et G3 ont
une variance relative quasi identique, à chaque étage. Le déficit n'est
donc PAS dans le mécanisme de dispersion par locus, ni dans le
rééchelonnage `coalescence_coefficient`/`ploidy`, ni dans le modèle de
mutation — tout ça est cohérent en interne. Le problème, c'est
spécifiquement que le G3 RÉEL de DIYABC porte PLUS de variance
(relativement à sa propre moyenne) que son G2, alors que notre
simulation garde un ratio ~1 entre les deux.

### Étape 3 — lecture directe du code source C++ (`~/Documents/Github/diyabc`)

Plutôt que de continuer à théoriser côté Python, lecture de
`particuleC.cpp` (`ParticleC::coal_pop`) pour vérifier la fidélité de
notre traduction du mécanisme de coalescence.

**Formule des temps de coalescence** (`particuleC.cpp:1329-1341`, mode
"approximation continue") :
```
start -= (coeffcoal * N / nLineages / (nLineages-1)) * log(ra)
```
En comparant à la formule standard du coalescent (temps d'attente moyen
= `2·Ne/(k(k-1))`), ceci implique `Ne_effectif = coeffcoal * N / 2` —
**exactement** notre `rescale_demography(factor=coeffcoal/2)`. La
formule des moyennes qu'on a portée est donc fidèle au bit près.

**Deux régimes de coalescence** (`ParticleC::evalcriterium`,
`particuleC.cpp:1251-1275`) : en plus de l'approximation continue
ci-dessus, DIYABC a un mode "génération par génération" (Wright-Fisher
discret : tirage d'un parent uniforme parmi `Ne` par lignée à chaque
génération, détection de collision) qu'on ne réplique pas du tout côté
msprime. Vérifié empiriquement en instrumentant temporairement
`coal_pop` avec une trace conditionnelle (`bool trace = (loc==10) or
(loc==15);`, recompilation via le `CMakeLists.txt` existant du repo,
puis reverti après coup — build propre, `cmake --build . --target
general`) : sur les N1 typiques de ce dataset (1000-10000), `ra =
nLineages/N` reste bien en dessous de tous les seuils d'`evalcriterium`,
pour `<A>` ET `<M>` — ce mode discret ne se déclenche jamais ici, écarté
comme cause.

**L'admixture par tirage de Bernoulli indépendant par lignée**
(`ParticleC::split_pop`, `particuleC.cpp:1513-1524`) :
```cpp
if (this->mw.random() < this->seqlist[iseq].admixrate)
    this->gt[loc].nodes[i].pop = this->seqlist[iseq].pop1;
else
    this->gt[loc].nodes[i].pop = this->seqlist[iseq].pop2;
```
Chaque lignée survivante au moment du split `ta` reçoit un tirage
indépendant. En traçant 4 particules réelles de scénario 1 (le seul
avec un événement `ta split`), le nombre de lignées entrant dans ce
split est très différent entre groupes :

| particule (Ne) | lignées `<A>` (pop3+pop4) | lignées `<M>` (pop3+pop4) |
|---|---|---|
| Ne=9977  | 1+12 = 13 | 0+4 = 4 |
| Ne=4442  | 9+3 = 12  | 6+0 = 6 |
| Ne=5445  | 1+6 = 7   | 0+1 = 1 |
| Ne=9138  | 2+3 = 5   | 1+0 = 1 |

Ratio moyen `<M>`/`<A>` ≈ 0.29-0.33 (cohérent avec un diagnostic Python
équivalent sur 30 particules : nb moyen de lignées à `ta` = 6.88 pour
G2, 2.28 pour G3). Plus parlant que le ratio : **`<M>` a un côté
(pop3 OU pop4) à ZÉRO lignée dans 3 cas sur 4** ci-dessus, alors que
`<A>` ne l'a jamais. Avec si peu de lignées survivantes, le partage de
l'admixture devient quasiment binaire (tout d'un côté par pur hasard),
un régime qualitativement différent de `<A>`, qui se répartit presque
toujours des deux côtés.

**Pourquoi le diagnostic "ancestrie seule" (étape 2) n'avait rien vu** :
`total_branch_length` est une quantité continue qui lisse cet effet
tout-ou-rien ; `DTA` et les stats de différences par paire sont
justement sensibles à CE type de structuration en sous-populations, pas
la longueur totale d'arbre.

**Vérification finale : notre propre msprime reproduit-il cet effet ?**
Script diagnostic utilisant `msprime.sim_ancestry(...,
record_migrations=True)` puis inspection de `ts.tables.migrations`
(population `dest` au temps `ta`) pour compter, par locus, combien de
lignées partent vers pop3 vs pop4 — l'équivalent exact côté msprime de
ce qu'on a tracé côté `split_pop`. Sur 30 particules réelles de
scénario 1 (1332 loci G2, 968 loci G3) :

| | % de loci avec un côté à 0 lignée | ratio moyen (côté minoritaire/total) |
|---|---|---|
| G2 (`<A>`) | 30.6% | 0.206 |
| G3 (`<M>`) | **55.6%** | 0.171 |

**Notre propre simulation reproduit bien l'effet quasi-binaire** : G3 a
un côté à 0 lignée près de deux fois plus souvent que G2, dans le même
sens que la trace réelle DIYABC. Ça réfute l'hypothèse "notre portage
msprime ignore/sous-produit cet effet" — `msprime.add_admixture` fait
le même tirage indépendant par lignée que `split_pop`.

### Conclusion (provisoire — RÉFUTÉE partiellement, voir mise à jour du 31/08 ci-dessous)

Chaîne complète vérifiée, étape par étape, source à l'appui :
1. Formule de moyenne du coalescent → identique entre C++ et notre
   `rescale_demography`.
2. Mode discret Wright-Fisher → jamais déclenché sur ce dataset, ni
   pour `<A>` ni pour `<M>`.
3. Effet d'admixture quasi-binaire sur peu de lignées → réel côté
   DIYABC (tracé) ET reproduit qualitativement par notre msprime
   (vérifié via les tables de migration).

**Aucun bug de portage trouvé** (ce point reste vrai). L'écart résiduel
de variance sur `DTA`/`VNS`/`VPD`/`MNS` pour `<M>` avait été attribué à
un mécanisme combinatoire réel (peu de lignées survivantes → partage
d'admixture quasi tout-ou-rien à l'événement `ta split`), présent et
correctement répliqué des deux côtés. **Cette attribution s'est avérée
incomplète — voir la mise à jour du 31/08/26** : l'admixture n'explique
pas, à elle seule, l'ampleur du déficit observé.

### Mise à jour du 31/08/26 — contre-test scénario sans admixture (réfute l'admixture comme cause PRINCIPALE)

Test de falsification direct de la conclusion ci-dessus : si le
mécanisme "peu de lignées → partage d'admixture quasi-binaire à `ta`"
est bien LA cause du déficit de variance sur G3, alors ce déficit
devrait disparaître (ou fortement diminuer) pour les particules qui
n'ont PAS tiré d'admixture. Or `toy_example2_ms_dna` a justement 2
scénarios candidats tirés à poids égal (`[0.5]`/`[0.5]`) :
- **scénario 1** : `pop1`+`pop2` fusionnent à `t1`, PUIS admixture
  (`ta split`) vers `pop3`/`pop4`, PUIS refusion à `t2` — celui étudié
  ci-dessus.
- **scénario 2** : `pop1`+`pop2` fusionnent à `t1`, point final. Aucun
  `split`, aucune admixture.

Pas besoin de relancer DIYABC : le reftable réel de 1000 particules
déjà rejoué (`scripts/replay_diyabc_priors_dna.py`,
`reference/toy_example2_ms_dna/{first_records_of_the_reference_table_0.txt,
reftable_msprime_replay.txt}`) mélange déjà les deux scénarios (tirage
pondéré par particule). Filtré les 1000 particules par
`scenario_index` (colonne déjà présente, alignement ligne à ligne
réel/simulé vérifié : 0 désaccord de scénario entre les deux fichiers),
puis recalculé le ratio d'écart-type sim/réel séparément pour G2 et G3,
séparément par scénario (488 particules scénario 1, 512 scénario 2) :

| stat | G2 scén.1 (admixture) | G3 scén.1 (admixture) | G2 scén.2 (SANS admixture) | G3 scén.2 (SANS admixture) |
|---|---|---|---|---|
| DTA | 1.027 | 0.609 | 0.975 | 0.627 |
| VNS | 0.996 | 0.830 | 1.014 | 0.778 |
| VPD | 1.246 | 0.909 | 1.250 | 0.714 |
| MNS | 0.984 | 0.791 | 0.985 | 0.825 |

(moyenne globale sur les 21 colonnes G2/G3 : écart moyen G3-G2 =
-0.177 en scénario 1, **-0.165 en scénario 2** — quasi identique)

**Le déficit persiste à une magnitude quasi identique SANS aucune
admixture**, et sur `VPD`/`VNS` il est même **plus marqué** en
l'absence d'admixture (0.714/0.778 vs 0.909/0.830 avec admixture).
Vérifié cohérent sur les 13 types de statistiques individuellement, pas
seulement en moyenne globale.

**Conclusion révisée** : le mécanisme d'admixture quasi-binaire
(étape 3 ci-dessus) est réel et correctement reproduit par notre port
— mais ce n'est PAS la cause principale (ni même une cause nécessaire)
du déficit de variance sur G3, puisque celui-ci survit intact dans un
scénario qui n'a aucun événement d'admixture. La vraie cause est donc
plus générale, probablement liée à `<M>` lui-même (Nₑ réduit → moins de
lignées survivantes à *tout* moment de son histoire, pas seulement à un
événement de split précis — potentiellement moins d'événements de
coalescence indépendants sur lesquels les statistiques peuvent
moyenner/lisser dans l'ensemble de l'arbre, pas seulement au niveau
d'un point de partition discret). **Pas encore investiguée** : cette
piste plus générale (ex: comparer directement le nombre d'événements de
coalescence, ou leur distribution temporelle, entre G2 et G3, à
n'importe quel point de l'arbre, pas seulement à `ta`).

**Statut de l'investigation : ROUVERTE** (n'est plus "close" comme
indiqué le 27/08) — le but du POC (prouver la faisabilité
`header.txt` → msprime) reste atteint indépendamment de cet écart
résiduel, mais l'explication documentée précédemment était incomplète
et ne doit plus être citée comme la cause établie.

**Bug réel trouvé et corrigé en cours de route** (indépendant de ce qui
précède) : `build_group_local_param_per_locus`/son jumeau `_from_values`
(`bridge/ancestry_simulation.py`) recréaient `random.Random(seed +
_KAPPA1_SEED_OFFSET)` (et `_KAPPA2_`/`_MUS_RATE_SEED_OFFSET`) à chaque
itération de la boucle `for group in nloc_per_group`, avec un offset
indépendant du groupe — donc G2 et G3 (tous deux modèle K2P, tous deux
utilisateurs de kappa1) rejouaient exactement la même séquence de
tirages, juste recentrée sur un `k_moy` différent. Invisible à 5+5 loci
(les deux groupes déclarent le même `GAMK1` shape=2, donc la dispersion
relative semblait cohérente par coïncidence) ; révélé seulement en
construisant un dataset multi-groupes de même modèle pour cette
investigation. Corrigé en construisant chaque `rng` UNE SEULE FOIS
avant la boucle sur les groupes (même motif que `build_rate_map_per_
locus`, déjà correct). 128/128 tests verts après régénération des 15
valeurs golden qui en dépendaient (toutes G3/pairwise, aucune G2-seule
touchée — signature exacte confirmant que le fix est bien scopé).

### Mise à jour du 02/09/26 — cause trouvée et corrigée : généalogie `<M>` non partagée entre loci (RÉSOLU, correctif écrit par l'utilisateur)

Cause identifiée par instrumentation temporaire de `cal_dta1pl`
(`~/Documents/Github/diyabc/src-JMC-C++/sumstat.cpp`, revertée après
coup) : dans le vrai DIYABC, les loci `<M>` d'une même particule sont
fortement corrélés entre eux (corrélation de `pi` par paire : 0.33-0.75)
alors que les loci `<A>` sont quasi indépendants (~0.15) — attendu,
l'ADN mitochondrial est non-recombinant, transmission uniparentale, un
seul arbre pour toute la molécule. Ce mécanisme existait déjà côté SNP
(`simulate_shared_ancestry_loci`, `particuleC.cpp:2422-2435`
`GeneTreeY`/`GeneTreeM`) mais n'avait jamais été porté côté séquences
ADN : `dna_mutation_simulation_per_locus`/`_from_values` tiraient une
généalogie indépendante par locus, y compris pour `<M>`, moyennant
artificiellement le bruit inter-locus sur `DTA_3`/`VNS_3`/`MNS_3`/
`VPD_3`.

Correctif (écrit par l'utilisateur, `bridge/ancestry_simulation.py`) :
nouvelle constante `_SHARED_M_ANCESTRY_SEED_OFFSET` ; un locus `<M>`
tire désormais son ancestrie avec une graine FIXE (`seed +
_SHARED_M_ANCESTRY_SEED_OFFSET`, sans `+i`), partagée par tous les loci
`<M>` du dataset — `<A>`/`<H>` inchangés. Deux itérations avant
d'arriver à cette version : un premier essai conditionnait sur
`heritage == "A"` (donc `<H>` serait tombé à tort dans la branche
partagée) ; un second réutilisait `_ANCESTRY_SEED_OFFSET` nu pour `<M>`
(collision possible avec un futur locus `<A>`/`<H>` d'indice global 0) —
corrigé avec une constante dédiée. 130/130 tests verts après
régénération des 15 valeurs golden (G3/pairwise uniquement, G2
inchangé — même signature de validation qu'au 27/08). Rejeu complet du
reftable réel (1000 particules) : KS passe de 11/42 à 2/42 colonnes
significatives, les 2 restantes (`MPD_2_2`, `VPD_2_2`) étant sur G2 avec
un écart dans le sens inverse (bruit d'échantillonnage, pas un déficit).

**Investigation CLOSE.** Voir aussi `CLAUDE.md`, section "RESOLVED
2026-09-02".

## 02/09/26 — Séquences ADN `<X>`/`<Y>` : le vrai DIYABC plante sur toute donnée réellement hémizygote (SUSPENDUE puis reprise et implémentée le 03/09, voir mise à jour ci-dessous)

Reprise du chantier séquences ADN pour lever la limitation documentée
dans `dna_ancestry_parameters_for_heritage` (`bridge/
ancestry_simulation.py`) : `<X>`/`<Y>` y lèvent `NotImplementedError`
avec pour justification "le format `.mss` ne porte pas de sexe par
individu". Cette investigation montre que c'est vrai à moitié, et
surtout que le vrai DIYABC compilé (`~/Documents/Github/diyabc`, build
statique fourni par l'utilisateur) **plante systématiquement**
(`SIGSEGV`) dès qu'on lui donne un jeu `<X>`/`<Y>` en séquences ADN où
des individus sont réellement hémizygotes — il n'y a donc pour l'instant
aucune sortie DIYABC réelle à répliquer pour ce cas.

**Étape 1 — le sexe EST inférable depuis le `.mss`, mais pas via une
colonne dédiée.** Lecture directe de `DataC::do_sequence` (`~/Documents/
Github/diyabc/src-JMC-C++/data.cpp:1494-1495`) : `indivsexe` part à 2
(femelle) par défaut pour tout le monde (`data.cpp:1320`) et n'est
jamais réinitialisé à 2 une fois passé à 1 — un individu devient "mâle"
si :
- un locus `<X>` présente un génotype **haploïde** (un seul groupe de
  crochets `<[seq]>`, pas `<[seq][seq]>` — hémizygotie) ;
- OU un locus `<Y>` présente un génotype non vide (`geno != "[]"`).

Exactement le même mécanisme que `DataC::do_microsat`
(`data.cpp:1406-1407`), qui lui fonctionne correctement (voir plus bas
pourquoi la version séquence ADN ne fonctionne pas).

**Étape 2 — construction d'un jeu de test réel.** L'utilisateur a créé
`reference/toy_example2_ms_dna_XY/` (copie de `toy_example2_ms_dna`,
avec le vrai binaire `diyabc`/`abcranger` dedans) et relabellisé G2
`<A>`→`<X>` dans `headerRF.txt`. Le `.mss` original étant resté
identique bit-à-bit (tous les tokens G2 diploïdes, aucun individu
hémizygote — vérifié par script), l'assistant a construit une version
synthétique avec un vrai mélange de sexes : individus `*-001`..`*-010`
de chaque pop désignés "mâles" (G2 rendu haploïde par troncature du
2e allèle ; G3 relabellisé `<M>`→`<Y>` et laissé haploïde-présent),
`*-011`..`*-020` désignés "femelles" (G2 inchangé diploïde ; G3 remplacé
par le token vide `<[]>`, choisi par analogie avec le format conteneur
`<[...]>` et avec la constante `SEQMISSING` = `""` trouvée dans
`particuleC.hpp:17`).

**Étape 3 — crash, isolé empiriquement en 3 runs réels** (`./diyabc -n
"t:8;c:1;s:1" -p ./` puis `./diyabc -p ./ -R ALL -r 1000 -g 1000 -m -t
8`, dans des copies temporaires sous `/tmp`) :
- **Test 1** (G2 hétérogène + G3 `<Y>` avec `<[]>` manquant côté
  femelles) → `SIGSEGV` dans `ParticleC::cal_numvar`
  (`sumstat.cpp:2157`), confirmé par `gdb -batch -ex run -ex bt`.
- **Test 2** (aucune modification des données observées, seul le header
  relabellisé `<A>`→`<X>`/`<M>`→`<Y>`, ploïdie uniforme pour tous) →
  **pas de crash**, `reftableRF.bin` généré normalement (1000
  particules, 20000 loci simulés).
- **Test 3** (G2 toujours hétérogène, mais G3 laissé en `<M>` — donc
  aucun token manquant nulle part) → crash quand même.

Conclusion de l'isolement : ni le relabellisage `<Y>` en soi, ni le
token `<[]>` choisi pour le manquant, ne sont en cause — c'est
spécifiquement le **mélange haploïde/diploïde au sein d'un même groupe
`<X>` séquence** qui fait planter DIYABC.

**Étape 4 — cause racine, trouvée en relisant `data.cpp`.**
`DataC::readfile` (`data.cpp:1363`) fait `locus[loc].type += 5` pour
tout locus dont un génotype contient un `[` — c'est-à-dire tous les
loci `[S]` (séquence ADN), pour les distinguer de leurs équivalents
MicroSat (type 0-4 → 5-9). Mais les deux lignes de `do_sequence` citées
à l'étape 1 comparent `this->locus[loc].type == 2` / `== 3`, **sans
`% 5`** — alors que `do_microsat` (qui s'exécute AVANT le bump, les
génotypes microsat ne contenant jamais `[`) compare bien sur les types
bruts 2/3, correctement. Résultat : pour une séquence ADN `<X>` (type
réel 7) ou `<Y>` (type réel 8), ces comparaisons ne sont **jamais**
vraies — le bloc d'inférence de sexe est du **code mort** pour les
séquences ADN, il ne fonctionne que pour le MicroSat. `indivsexe` reste
donc à 2 (femelle) pour tout le monde, quel que soit le contenu réel du
fichier `.mss`, dès qu'il s'agit de loci séquence.

**Étape 5 — pourquoi ce code mort fait planter, et pas juste produire un
résultat faux.** `DataC::calcule_ss` (`data.cpp:966-999`) calcule
`ssize[catégorie][pop]` (l'effectif retenu par catégorie de locus) à
partir de cet `indivsexe` toujours-femelle : pour `<X>`, la condition
`(locustype==2) and (indivsexe==2)` est vraie pour tout le monde →
`ssize[X][pop] = 2 × 20 = 40` (les 20 individus comptés diploïdes). Mais
`do_sequence` a, lui, correctement lu le fichier et n'a peuplé
`haplodna[pop]` que de 30 entrées réelles (10 mâles à 1 copie + 10
femelles à 2 copies — la lecture du fichier n'est pas buguée, seule
l'inférence de sexe qui en découle l'est). `cal_numvar`
(`sumstat.cpp:2201-2226`) boucle ensuite jusqu'à `ssize[X][pop]=40` pour
indexer `haplodna[pop][i]`, un `vector<string>` de taille 30 réelle →
accès hors bornes → `SIGSEGV`. Le mésalignement ssize/haplodna
n'apparaît PAS quand tout le monde a la même ploïdie (Test 2 : `ssize`
et taille réelle valent tous deux 40, coïncidence heureuse), d'où
l'absence de crash dans ce cas précis.

**Conclusion et implication pour ce projet** : avec le binaire `diyabc`
actuellement disponible, il n'existe **aucune sortie réelle exploitable**
comme vérité terrain pour un jeu `<X>`/`<Y>` en séquences ADN comportant
de vrais individus hémizygotes — DIYABC plante avant même d'écrire
`statobsRF.txt`. Deux voies possibles pour la suite (non tranchées) :
corriger le `%5` manquant dans `do_sequence` et recompiler pour obtenir
un vrai `reftableRF.bin` de référence (même philosophie que la
correction du bug `<M>` non partagé, RESOLVED ci-dessus), ou implémenter
côté Python en se basant sur l'intention (logique `do_microsat`,
correcte, généralisée aux séquences) sans réplique-terrain réelle,
comme au tout début du chantier MicroSat.

**Statut initial : SUSPENDU** à la demande de l'utilisateur — décision à
prendre avec son encadrant académique avant de choisir entre les deux
voies ci-dessus. `reference/toy_example2_ms_dna_XY/` est laissé en
l'état (header + `.mss` construits pour reproduire le crash) comme cas
de test pour une reprise future. Aucun changement de code dans
`bridge/` à ce stade — `dna_ancestry_parameters_for_heritage` continue
de lever `NotImplementedError` pour `<X>`/`<Y>`, sa justification
("`.mss` ne porte pas de sexe par individu") reste correcte dans les
faits même si la raison profonde côté DIYABC s'est révélée plus
subtile (code d'inférence présent mais mort, pas absent).

### Mise à jour du 03/09/26 — reprise, chantier implémenté côté Python (voie "intention du code", pas de recompilation)

Chantier repris en mode mentor (utilisateur au clavier, assistant en
review/debug). Décision (implicite, jamais formellement tranchée avec
l'encadrant, mais l'utilisateur a choisi d'avancer) : implémenter côté
Python **l'intention évidente du code C++** — la logique de
`do_microsat`, qui fonctionne réellement (elle n'est jamais atteinte par
le bug `%5`, ses génotypes ne contenant jamais de `[`) — plutôt que
recompiler `do_sequence` avec le `%5` corrigé. Pas de nouvelle sortie
DIYABC réelle générée ou utilisée : `reference/toy_example2_ms_dna_XY/`
reste le seul fixture, purement synthétique.

Résumé de ce qui a été fait (détail complet dans `CLAUDE.md`, section
"DNA sequence `<X>`/`<Y>` support") :
- `observed_data.individual_sexes_from_locus_genotype` : nouvelle
  fonction qui déduit le sexe par individu à partir de la ploïdie du
  génotype AU locus `<X>`/`<Y>` lui-même (haploïde/présent = mâle),
  reproduisant exactement `do_microsat`/l'intention de `do_sequence`.
- `ancestry_simulation.py` : `_sample_sets_from_sexes`/
  `_male_counts_from_sexes` factorisées hors de
  `build_sex_stratified_samples_argument`/`build_male_only_samples_
  argument` (`.snp`), réutilisées par deux nouveaux wrappers `_dna`
  (`.mss`). `dna_ancestry_parameters_for_heritage` : `"X"`/`"Y"`
  rejoignent la branche `"H"`/`"M"` (même rescale, `ploidy=1`).
  `dna_mutation_simulation_per_locus`/`_from_values` : `samples`
  dispatché PAR LOCUS (plus un seul calcul hoisté hors boucle) ;
  nouvelle constante `_SHARED_Y_ANCESTRY_SEED_OFFSET` pour que les loci
  `<Y>` partagent une seule généalogie entre eux, comme `<M>`
  (transmission sans recombinaison) — distincte de
  `_SHARED_M_ANCESTRY_SEED_OFFSET` pour ne pas faire partager le MÊME
  arbre à `<M>` et `<Y>`.
- Plusieurs bugs attrapés en cours de review (indices de population
  décalés, asymétrie manquant `<X>`/`<Y>` non respectée, regex `\S+` qui
  ne matchait pas le token manquant `<[]>` -- à la fois dans la nouvelle
  fonction ET dans `observed_sequences`, préexistante, jamais exercée sur
  données manquantes avant `te2_ms_dna_XY` --, vérification du sexe "9"
  perdue lors d'une factorisation, variable renommée à moitié dans le
  jumeau `_from_values`) : tous corrigés, détail dans `CLAUDE.md`.

**Validation** : uniquement sur `reference/toy_example2_ms_dna_XY/`
(synthétique) — cohérence interne vérifiée (nombre de lignées simulées
cohérent avec le sexage réel du fichier, généalogie partagée entre tous
les loci `<Y>`, indépendante entre loci `<X>`) mais **aucune comparaison
appariée à une vraie sortie DIYABC**, puisqu'aucune n'existe pour ce cas
(le binaire réel plante toujours dessus, cause racine inchangée — voir
ci-dessus). Tests ajoutés dans `test_observed_data.py`/
`test_ancestry_simulation.py`, suite complète verte (134/134).

**Statut final : IMPLÉMENTÉ** (voie "intention du code"). La question de
corriger et recompiler `do_sequence` pour obtenir une vraie référence
reste ouverte, toujours à trancher avec l'encadrant si une validation
face au vrai DIYABC devient nécessaire un jour.

## MicroSat GSM mutation model (2026-09-04 to 2026-09-08, mentor mode — user-driven, reviewed/debugged with the assistant)

*(Entrée migrée verbatim depuis CLAUDE.md le 23/09/2026 ; CLAUDE.md n'en garde qu'un verdict condensé. Rédigée en anglais à l'origine, conservée telle quelle.)*

Picked up as the natural continuation of "MicroSat / sequences-mut
header parsing" above (parsing was complete, simulation wasn't started
at all). Covers the full path from `header.txt` + `.mss` to a mutated
`tskit.TreeSequence` per MicroSat (`[M]`) locus, validated end-to-end
on `toy_example1_ms`/`toy_example2_ms_dna`/`toy_example2_ms_dna_XY`,
plus the `pipeline.py`/`reftable_loop.py` orchestration layer mirroring
the DNA-sequence path. The DIYABC model (confirmed by direct reading of
`particuleC.cpp::mute`/`setMutParamValue`/`cree_haplo`, and by the
user's own doc research): at each mutation event (Poisson per branch,
rate `mut_rate` — SNI is a separate, deferred channel, see below), a
GSM step of `d` repeat units is drawn via a geometric distribution
parameterized by `Pgeom` (`Pgeom=0` is the SMM special case), clamped
to `[kmin, kmax]`. Ancestral state = midpoint of `[kmin, kmax]`, not
drawn.

**Key discovery (proposed by the user, verified empirically)**:
`msprime.TPM` (Two-Phase Model) with `p→ε` (literal `p=0` raises
`ValueError`) reproduces the GSM channel alone exactly — verified by
inspecting `.transition_matrix` directly: the geometric ratio between
`P(d=k)` and `P(d=k+1)` equals `Pgeom` (so `m_msprime = 1 - Pgeom`,
same epsilon-clamp requirement, relevant because `Pgeom=0`/`Pgeom=1`
are both valid DIYABC inputs that map to msprime's forbidden `m=1`/`m=0`
literals), each row sums to 1, zero diagonal except at the clamped
edges (faithfully reproducing DIYABC's own "auto-mutation at the
boundary"). **Non-obvious fix caught before code was written**: the
`TPM` grid must be anchored on `root` (the ancestral state), NOT on
`kmin` — verified on real data (`toy_example1_ms`'s `Locus_M_A_1_`:
`root - kmin = 39`, ODD, while `motif_size = 2` is even) that the
ancestral state doesn't necessarily fall on a `motif_size`-multiple
offset from `kmin`, and GSM steps happen from the CURRENT state, not
from `kmin`. Accepted consequence (explicit choice, not a silent
approximation): `TPM`'s own bounds can differ from DIYABC's literal
`kmin`/`kmax` by up to `motif_size - 1` bp — negligible in practice
(`kmin`/`kmax` are a generous guard-rail, almost never reached by a
real genealogy).

- **`build_microsat_transition_matrix(kmin, kmax, motif_size, Pgeom,
  epsilon=1e-16)`** (`ancestry_simulation.py`) → `msprime.
  MatrixMutationModel`: computes `root`, `n_minus`/`n_plus`, builds
  `msprime.TPM(p=epsilon, m=clamp(1-Pgeom, epsilon, 1-epsilon), lo=0,
  hi=n_alleles-1).transition_matrix`, relabels alleles to real bp
  (`root + (i-n_minus)*motif_size`), one-hot `root_distribution` at
  `n_minus`. Tested (commit `740b9e6`): nominal case plus both `Pgeom`
  edges — `Pgeom=0` gives exactly `0.5`/`0.5` to the two immediate
  neighbors and zero elsewhere (pure SMM), `Pgeom=1` gives a uniform
  `1/(n_alleles-1)` off-diagonal (no distance preference at all).
  **Non-obvious**: at the `Pgeom` edges, `epsilon` must stay near its
  default (`1e-16`), NOT the nominal case's `epsilon=0.01` — at
  `epsilon=0.01` the `TPM`'s `p` clamp has a real, measurable (~1%)
  effect that breaks the exact `0.5` assertion, since `p` is the
  probability of a "long jump" (uniform anywhere), not just a numerical
  guard-rail.

- **`build_microsat_local_param_per_locus(header_text, seed)`** →
  `dict[locus_name, (mut_rate, Pgeom)]`: same two-tier hierarchy as the
  DNA-sequence `k1`/`k2`/`mus_rate` draw (`draw_group_parameter_values`
  then `sampling_group_local_param`, both generalize for free — no
  MicroSat-specific changes needed in `parameter_sampling.py`, verified
  empirically before writing the rest). **Naming pitfall, already
  documented and re-triggered here**: DIYABC uses `mut_rate` for
  MicroSat and a DIFFERENT variable, `mus_rate`, for DNA sequences —
  reusing `mus_rate` for MicroSat (copy-paste from the DNA-sequence
  code) was caught and corrected before commit. A `next(gp for gp in
  group_priors[group] if gp.name == "GAM")` bug (real name is `"GAMP"`,
  not `"GAM"` — `StopIteration` otherwise) was also caught before
  commit. Tested (`740b9e6`): MicroSat-only filter (the dict must
  contain ONLY `ms_or_seq=="M"` keys, never the `[S]` loci of the same
  mixed header), total count, bounds (`mut_rate>0`, `0<=Pgeom<=1`),
  inter-locus diversity, 2 golden values, reproducibility.

- **`build_matrix_microsat_per_locus(context, seed)`** (signature as of
  the ReplayContext refactor — `(header_text, mss_file_path, seed)` at
  the time of `740b9e6`) → `dict[locus_name, MatrixMutationModel]`: assembles
  `allele_bounds_per_locus` + `build_microsat_local_param_per_locus` +
  `build_microsat_transition_matrix`, mirroring `build_matrix_per_locus`
  (DNA). Tested (`740b9e6`): MicroSat-only filter (on the right dict —
  an early draft looped over `params_per_locus` instead of the
  function's own return value, testing the wrong thing), integration
  cross-check against the first test (`Locus_M_A_1_` → 39 alleles,
  confirming bounds+params+matrix wiring), reproducibility.
  **`MatrixMutationModel` does NOT implement `__eq__` usefully** (`m1
  == m2` is `False` even for two identically-constructed models,
  verified empirically) — reproducibility tests must compare
  `.alleles`/`.root_distribution`/`.transition_matrix` separately
  (`np.array_equal`/`np.allclose`), never `==` on the object or a dict
  containing one.

- **`microsat_mutation_simulation_per_locus(context, demography, seed)`**
  (`ancestry_simulation.py`, commit `c50e37c` — took `(header_text,
  mss_file_path, demography, seed)` before the ReplayContext refactor) →
  `dict[locus_name, tskit.TreeSequence]`: the full per-locus assembly,
  copied from `dna_mutation_simulation_per_locus`'s structure
  (ploidy/demography/sex dispatch via `dna_ancestry_parameters_for_
  heritage`/`build_sex_stratified_samples_argument_dna`/`build_male_
  only_samples_argument_dna` reused as-is — all already generic enough,
  verified before writing). Three bugs caught and fixed during review,
  none survived to the committed version:
  - `msprime.sim_mutations(..., seed=...)` instead of `random_seed=...`
    — confirmed via `inspect.signature`: the real keyword is
    `random_seed`; `seed` isn't a recognized parameter at all
    (`TypeError` at the very first call, caught by actually running the
    function rather than just reading the diff).
  - `mut_rate` was never retrieved at all — `build_matrix_microsat_
    per_locus` (called internally) discards it (`_, Pgeom = params_
    per_locus[...]`), so an early draft passed no `rate=` to
    `sim_mutations` at all. Fixed by calling `build_microsat_local_
    param_per_locus` a second time (deterministic given the same seed,
    so no correctness risk, just a redundant computation — a known,
    accepted minor inefficiency, not fixed) to recover `mut_rate`
    alongside the matrix.
  - `sequence_length=locus.motif_size * locus.motif_range` instead of
    `sequence_length=1` — a MicroSat locus is a SINGLE site with a
    large allele-space alphabet (like DNA sequence's 4-base alphabet,
    but ~39 states here), not multiple independent sites; with
    msprime's default `discrete_genome=True`, a length `>1` would have
    silently simulated several INDEPENDENT big-alphabet sites per
    locus instead of one repeat-length state — caught by comparing
    against the plan agreed the session before (session memory /
    `notes` had already flagged `sequence_length=1` as the right
    answer), not by running the code first.
  Validated by direct execution (not just `pytest`): 10/10 MicroSat
  loci on `toy_example2_ms_dna_XY`, `num_sites=1` everywhere, mutation
  counts scaling plausibly with each locus's own drawn `mut_rate`
  (cross-checked against `build_microsat_local_param_per_locus`'s own
  output), correct `<X>`/`<Y>` sample-count dispatch (`79`/`20` on this
  dataset's real heterogeneous sex ratio).
  Tests (same commit, later fixed in follow-up commits): reproducibility
  and cross-locus independence must compare `np.array_equal(...
  .genotype_matrix(), ...)`, NEVER `.genotype_matrix().all()` (the
  latter collapses the whole matrix to one boolean — two completely
  different matrices can coincidentally have the same `.all()`,
  verified empirically on this exact dataset, making such an assertion
  pass without proving anything). Ploidy-matches-heritage test needed a
  fixture edit (`toy_example2_ms_dna_XY`'s `Locus_M_A_2_` relabeled
  `<A>`→`<M>` in both `headerRF.txt` and the `.mss`, since the original
  fixture had no MicroSat `<M>` locus at all) — confirmed this didn't
  disturb any already-committed golden-value test elsewhere (the
  per-group RNG draw sequence depends only on locus order/count within
  the group, never on the `heritage` field). Also confirmed empirically
  that `<Y>` (`num_samples=20`) is NOT expected to equal `<M>`
  (`num_samples=40`) on this dataset — `<M>` includes every individual
  regardless of sex while `<Y>` filters to males only, and this
  dataset's real sex distribution happens to put ALL males in `pop1`
  (`{"pop1": 20, "pop2": 0}`, verified via `observed_count_population`/
  `build_male_only_samples_argument_dna`) — the right assertion compares
  `<Y>`'s sample count against the real male count, not against `<M>`.
  **Known gap, not a blocker**: no fixture currently has more than one
  MicroSat `<M>`/`<Y>` locus, so the shared-genealogy behavior for those
  heritage types (same mechanism as DNA sequences, `_SHARED_M_
  ANCESTRY_SEED_OFFSET`/`_SHARED_Y_ANCESTRY_SEED_OFFSET`) can't be
  tested end-to-end on MicroSat the way it is on DNA sequences.

- **`summary_statistics.compute_all_statistics_microsat`,
  `pipeline.compute_summary_statistics_microsat`, `reftable_loop.
  run_reftable_simulation_microsat`/`_run_single_particle_microsat`**
  (commits `fbada23`/`3066a16`/`35d3164`): the orchestration layer,
  each a direct structural mirror of its DNA-sequence sibling (same
  "two generations of architecture" duplication philosophy as SNP→DNA,
  see below — deliberately NOT factored into a single parameterized
  function even though `_run_single_particle_dna`/`_run_single_
  particle_microsat` are identical but for one function call; discussed
  explicitly with the user, who agreed to keep the duplication given
  MicroSat's stats aren't real yet and only 2 similar cases exist so
  far).
  `compute_all_statistics_microsat` is a deliberate skeleton:
  `_MICROSAT_STATS = {}` (empty catalog dict, mirroring `_DNA_
  PAIRWISE_STATS`'s structure) and an explicit `if not _MICROSAT_STATS:
  raise NotImplementedError(...)` guard before the (currently
  unreachable) aggregation loop — verified by direct execution (not
  just reading the diff) that it parses a real header's loci correctly
  and raises at the right point, past the parsing, not before it. Two
  test-writing bugs caught along the way, both about `pytest.raises`
  misuse (recurring pattern worth flagging in review): a second
  positional argument to `pytest.raises(ExceptionType, "some string")`
  is NOT a message-matching pattern (that's the `match=` keyword) —
  it's legacy API expecting a callable, so a bare string raises
  `TypeError: '...' object must be callable`; and calling the
  exception-raising function BEFORE entering the `with pytest.raises
  (...):` block means the exception fires outside the context manager
  and is never caught at all.

**RESOLVED 2026-09-11** — the actual MicroSat summary statistics
(`compute_all_statistics_microsat`'s body) are now fully implemented
and wired — see "MicroSat summary statistics" below for the full
account (formulas, architecture, bugs caught). The hypotheses below
(11 categories including `N2P`/`H2P`/`V2P`, `LIK` asymmetric) were both
confirmed correct against `statdefs.cpp`/`sumstat.cpp`.
SNI mutation channel remains deferred too (placeholder comment already
in place in `build_microsat_local_param_per_locus`, see above).

**Update 2026-09-08 — MicroSat `_from_values` replay chain done, mirroring
the DNA-sequence one.** Before tackling the stats catalog above, the
user chose to first build MicroSat's `_from_values` sibling chain (same
architecture as "DIYABC-replay pipeline for DNA sequences" below),
since it shares a lot of structure with the DNA-sequence one and stays
useful groundwork regardless of when the stats themselves get written.

- **Two `reftable_loop.py` functions needed ZERO changes** —
  `group_prior_column_names` and `parse_real_reftable_params_with_
  group_priors` already handle MicroSat groups generically (confirmed
  by re-reading them, not assumed): the former's `else` branch already
  emits `µmic_N`/`pmic_N`/`snimic_N`, the latter never inspects
  `ms_or_seq` at all, just splits columns positionally by count.
- **Five new sibling functions were needed**, each a direct structural
  mirror of its DNA-sequence counterpart (same "two generations of
  architecture" duplication choice as SNP→DNA→MicroSat elsewhere in
  this file — see [[project_dry_vs_duplication_reftable_loop]] project
  memory for the explicit discussion that reaffirmed this, this time
  specifically about whether `_group_prior_values_from_columns` should
  gain an `if ms_or_seq=="S" elif =="M"` branch instead of a sibling
  function — decided against it: unlike the identical `_run_single_
  particle_dna`/`_microsat` pair, this function's DNA and MicroSat
  branches have genuinely different shapes (conditional `k1`/`k2`
  model dispatch vs. flat `mut_rate`/`Pgeom`), and it's already part of
  the DNA replay chain validated against a real 1000-particle DIYABC
  reftable — modifying it in place, even for a low-risk addition,
  breaks the project's "never touch an already-validated original"
  rule for no strong enough reason):
  `ancestry_simulation._group_prior_values_microsat_from_columns`,
  `build_group_local_param_per_locus_microsat_from_values`,
  `build_matrix_microsat_per_locus_from_values`, `microsat_mutation_
  simulation_per_locus_from_values`, and `pipeline.compute_summary_
  statistics_microsat_from_values` + `reftable_loop._run_single_
  particle_microsat_from_values`/`replay_reftable_simulation_microsat`.
  **No MicroSat equivalent of `build_rate_map_per_locus_from_values`**
  — per-site rate heterogeneity (`RateMap`) is a DNA-sequence-only
  concept; a MicroSat locus has `sequence_length=1` and a single
  scalar `mut_rate`, so there's nothing to mirror there.
- **Renamed `build_sex_stratified_samples_argument_dna`/`build_male_
  only_samples_argument_dna` to `..._ms_dna`** (all call sites in
  `ancestry_simulation.py` and `tests/test_ancestry_simulation.py`
  updated, confirmed via `grep`, 142/142 tests green): both were
  already used by MicroSat's `.mss`-based sex dispatch too, so the
  `_dna` suffix was misleading — `_ms_dna` reflects "the `.mss`-file
  path" (MicroSat+DNA sequence), distinct from the SNP `.snp`-based
  originals (`build_sex_stratified_samples_argument`/`build_male_only_
  samples_argument`, no suffix, unchanged).
- **Several bugs caught by direct execution, not just reading the
  diff** (consistent with this whole MicroSat effort's review style):
  - `random.Random(seed + _MICROSAT_SNI_SEED_OFFSET)` referenced a
    constant that didn't exist in `configuration.py` at all —
    `ImportError` at module load, breaking every test in the file.
    Fixed by commenting the line out (matching the existing deferred-
    SNI placeholder convention in `build_microsat_local_param_per_
    locus`) rather than adding a real unused constant.
  - `f"µmiq_{group_number}"` typo (real column name is `µmic_`,
    confirmed against `group_prior_column_names`) — `KeyError` the
    first time a real column name was used.
  - `params_per_locus[locus.name] = (mut_rate, Pgeom)` in `build_
    group_local_param_per_locus_microsat_from_values` assigned the
    **whole per-group dicts** returned by `sampling_group_local_param`
    to every locus, instead of indexing them by `locus.name`
    (`mut_rate[locus.name]`, `Pgeom[locus.name]`) — every locus in a
    group would have ended up with the identical `(dict, dict)` pair
    instead of its own scalar values. Confirmed by inspecting
    `sampling_group_local_param`'s actual return type directly.
  - Return type hint said `tuple[float, float, float]` (copy-pasted
    from the DNA version's `k1`/`k2`/`mus_rate`), but the function
    returns 2-tuples (`mut_rate`, `Pgeom`).
  - **Duplicate function definitions, three separate times in this
    session** (`build_matrix_microsat_per_locus_from_values`, `dna_
    mutation_simulation_per_locus_from_values`, `microsat_mutation_
    simulation_per_locus_from_values`) — a leftover copy-paste block
    left underneath a freshly-written correct one, same name, so
    Python's module-level namespace silently kept whichever one was
    defined LAST. In the `microsat_mutation_simulation_per_locus_
    from_values` case this was actively dangerous: the correct version
    was first, the leftover broken copy-paste (calling `build_matrix_
    microsat_per_locus_from_values` with a missing argument) was
    second, so the BROKEN one was the one actually callable — caught
    only by executing the function directly (`TypeError: missing 1
    required positional argument: 'seed'`), not by reading the diff.
    `grep -n "^def name" file.py` before declaring a function "done"
    is now the standing suggestion to the user for catching this
    early.
  - **The most consequential bug**: `compute_summary_statistics_
    microsat_from_values` initially called `build_random_demography_
    for_scenario_index(header_text, scenario_index, seed)` — the
    RANDOM-draw variant — and reassigned its own `values` parameter
    with that function's freshly-drawn return value, silently
    discarding the real DIYABC values the caller had passed in. Since
    this whole `_from_values` chain exists specifically to compare
    DIYABC and msprime on IDENTICAL draws, this bug would have made
    every such comparison meaningless without raising any error.
    Caught by direct execution with deliberately recognizable
    placeholder values (`{"N1": 999999.0, "ta": 12345.0}`) and
    confirming the constructed demography used freshly-drawn values
    instead (`{"N1": 6398.0, "ta": 2758.0, ...}`) — the bug produced no
    exception, only silently wrong behavior, so this is the kind of
    thing that must be verified by executing with recognizable inputs,
    not just checked for absence of errors. Fixed in two more passes
    (first fixing the wrong function but with a wrong argument count/
    order — `build_demography_for_scenario_index` takes `(header_text,
    scenario_index, values)`, no `seed`; then fixing an incorrect
    2-tuple unpacking of its single-`Demography` return value) before
    landing on the correct one-liner, matching `compute_summary_
    statistics_dna_from_values`'s existing pattern exactly.
  - An unrelated accidental edit to `compute_summary_statistics_dna_
    from_values`'s docstring (the already-validated DNA sibling, edited
    by mistake while working on the MicroSat function right below it in
    the same file) — its indentation was shifted and a stray truncated
    line ("cette approche pourra ensuite être appliquée à des jeux de
    don") was inserted mid-docstring. Not a functional bug (docstrings
    tolerate arbitrary indentation), but a reminder that editing near
    an already-validated function carries a real risk of unintentional
    collateral changes — caught by reading the diff, not by any test.
- **Validated by direct execution up to the expected stopping point**:
  the full chain (`_run_single_particle_microsat_from_values` →
  `compute_summary_statistics_microsat_from_values` → real `values`-based
  demography → `microsat_mutation_simulation_per_locus_from_values` →
  `compute_all_statistics_microsat`) runs cleanly and raises
  `NotImplementedError` only at the final, expected point (the stats
  catalog itself, deliberately not yet implemented) — confirming
  everything upstream of the stats is correctly wired. **Not yet
  validated against an actual real MicroSat DIYABC reftable** (no such
  reference file has been used in this session — `replay_reftable_
  simulation_microsat` is wired but untested end-to-end against real
  data, unlike its DNA-sequence sibling which IS cross-validated
  against a real 1000-particle reftable).


## 2026-09-08 à 2026-09-11 — Statistiques résumées MicroSat (les 11 dernières pièces du chantier MicroSat)

Reprise du chantier MicroSat là où "MicroSat GSM mutation model" et le
rejeu `_from_values` l'avaient laissé : `compute_all_statistics_
microsat` existait comme squelette (`raise NotImplementedError`), les
11 catégories réelles (`NAL`/`HET`/`VAR`/`MGW`/`N2P`/`H2P`/`V2P`/`FST`/
`LIK`/`DAS`/`DM2`) avaient été identifiées via le header réel mais pas
encore vérifiées contre `statdefs.cpp`/`sumstat.cpp`. Session en mode
mentor (utilisateur au clavier sur `bridge/summary_statistics.py` et
`tests/test_summary_statistics.py`, assistant en lecture de source
C++/review/debug), une stat à la fois, dans l'ordre NAL → HET → VAR →
MGW → N2P → H2P → V2P → DAS → DM2 → FST → LIK, plus le câblage final.
Détail complet (formules, architecture, bugs) dans `CLAUDE.md`, section
"MicroSat summary statistics" — ce qui suit est le résumé narratif des
découvertes les plus notables.

**La représentation des données a dû évoluer deux fois.** Le premier
réflexe (`_length_by_population` : un dict `{pop: [(taille, compte),
...]}`, un pool plat de copies de gène par population, converti depuis
`variant.genotypes`/`variant.alleles` de tskit) a suffi pour 9 des 11
stats. `FST` et `LIK` ont chacune forcé une brique de regroupement par
INDIVIDU (via `tree_sequence.individuals()`, dont `.nodes` donne
directement la ploïdie — vérifié empiriquement sur un locus `<A>` ET un
locus haploïde avant d'écrire quoi que ce soit), mais avec deux formes
différentes : `_length_by_pop_and_individuals` duplique un individu
haploïde en paire `(taille, taille)` (légitime pour FST, dont la
formule ANOVA traite déjà un haploïde matché comme "doublé") ;
`_genotypes_by_pop_and_individuals` garde la vraie ploïdie (`(taille,)`
vs `(taille1, taille2)`), nécessaire pour LIK dont la formule diffère
réellement selon la ploïdie (pas unifiable par duplication).

**Le bug `cal_dmu2p` (DM2)** : `moy[]` (moyenne des tailles par
population) n'est recalculé que si les deux populations ont des
échantillons à ce locus, mais la ligne qui l'utilise est en dehors de
ce garde — donc sur le locus `<Y>` (pop2 absente) de
`toy_example2_ms_dna_XY`, DIYABC réutilise silencieusement le `moy[]`
du locus précédent, divisé par le `motif_size` du locus courant, sans
compter ce locus dans `nl`. Discuté explicitement avec l'utilisateur le
2026-09-11 : verdict commun que c'est un bug de portée de variable en
C++ (même famille que `mutsit`/`sitefix`), pas un choix statistique —
aucune autre fonction de `sumstat.cpp` ne sépare accumulation et
compteur de cette façon, et il n'y a pas de justification biologique à
réutiliser le delta-mu d'un autre locus. Décision : reproduire
fidèlement (comme `sample_site_rates`), pas corriger. Vérifié par
exécution directe sur le vrai dataset : le bug se déclenche exactement
une fois (locus 10 réutilise le `moy` du locus 9).

**FST** a demandé la décomposition la plus profonde (4 niveaux de
briques, chacune testée séparément) — Weir & Cockerham par allèle, puis
sommé sur tous les allèles d'un locus, puis sur tous les loci du
groupe, pondéré par un `nc` par locus. Simplification trouvée avant
d'écrire l'agrégateur final : `nc` ne dépend en réalité pas de
l'allèle testé (aucune donnée manquante chez nous), donc calculable une
seule fois par locus plutôt que recalculé à chaque allèle comme le fait
le C++ ; et une population absente fait naturellement tomber `nc` à 0,
ce qui exclut le locus des deux sommes sans compteur `valid_loci`
séparé — contrairement à toutes les stats "moyenne par locus"
précédentes.

**LIK** est la seule stat asymétrique du catalogue — confirmé dans le
vrai header (`LIK 1.2 2.1`, les deux sens déclarés explicitement). Deux
bugs sérieux attrapés avant validation : un brouillon calculait les
deux sens (`i->j` ET `j->i`) dans la même accumulation, ce qui aurait
rendu `LIK_1.2` et `LIK_2.1` numériquement identiques — détruisant
l'intérêt même de la stat ; et le facteur de normalisation `a`
utilisait `len(length_by_pop[pop_i])` (le nombre de tailles d'allèles
DISTINCTES, une trentaine, fixe) au lieu de `len(genotypes_by_pop
[pop_i])` (le vrai nombre d'individus, ~20) — deux ordres de grandeur
différents.

**Un bug de nommage de colonnes trouvé à la toute fin, avec une
implication rétroactive sur le code ADN déjà validé.** En câblant
`compute_all_statistics_microsat`, les colonnes produites ressemblaient
à `NAL_pop1`/`HET_pop2` au lieu de `NAL_1`/`HET_2` (repéré en exécutant
directement la fonction, pas en relisant le diff) — un oubli de la
traduction nom→indice déjà présente côté ADN
(`population_names.index(pop_name)+1`). En creusant `multi_group`
(la logique "faut-il mettre le numéro de groupe dans le nom de
colonne"), vérification contre le VRAI reftable de `toy_example2_
ms_dna` (`first_records_of_the_reference_table_0.txt`, déjà
cross-validé côté ADN) : les colonnes microsat sont bien `NAL_1_1`
(avec le numéro de groupe), alors que G1 est le SEUL groupe microsat de
ce header (les 2 autres, G2/G3, sont ADN) — donc la vraie règle DIYABC
est "plusieurs groupes dans TOUT le header, tous types confondus", pas
"plusieurs groupes de mon propre type". `compute_all_statistics_dna`
(déjà en prod, déjà validé) calculait `multi_group` avec cette même
règle fausse (filtrée à `ms_or_seq=="S"`) — invisible sur tous les
datasets testés jusqu'ici uniquement parce qu'ils ont chacun 2+ groupes
ADN de toute façon. Les deux corrigés ensemble ; suite complète
(173 tests) rejouée après coup, 0 régression.

**Statut final** : les 11 stats sont implémentées, testées (bricks
vérifiées à la main quand c'était faisable, sinon vérification
indépendante par l'assistant via un script séparé — voir `CLAUDE.md`
pour le détail par stat), et câblées. `AML` (3 populations) et le canal
SNI restent différés, aucun jeu de données ne les rendant testables
pour l'instant.

## 2026-09-14 — Première comparaison réelle des stats MicroSat contre un vrai reftable DIYABC

Suite directe de la section précédente : le test cassé
(`test_compute_summary_statistics_microsat`) corrigé, puis tentative de
comparaison réelle DIYABC/msprime sur les 11 stats. Comme
`toy_example2_ms_dna_XY` ne peut pas servir (le vrai binaire `diyabc`
plante dessus, voir plus haut), la comparaison a été faite sur
`toy_example2_ms_dna` (même groupe microsat G1, mais tout en `<A>`
diploïde, un vrai reftable 1000 particules déjà disponible) via
`scripts/replay_diyabc_priors_ms.py` (adapté du script ADN).

**Confusion à garder à l'esprit** : ce dataset a un vrai canal SNI actif
(`snimic_1` non négligeable dans le reftable réel), qu'on n'implémente
toujours pas — un écart résiduel n'est donc pas forcément un bug.

**Deux vrais bugs trouvés en creusant les écarts, avant de conclure "c'est
SNI"** :
1. `StopIteration` sur `next(tree_sequence.variants())` dans
   `_length_by_population` ET les briques FST/LIK — des vrais `mut_rate`
   DIYABC assez faibles pour qu'un locus n'ait aucune mutation du tout
   (`num_sites==0`), jamais rencontré sur les données de test synthétiques.
   Corrigé en traitant ce cas comme "tout le monde porte encore l'allèle
   ancestral" (valeur arbitraire mais partagée). Piège en cours de route :
   une première tentative sur `_length_by_pop_and_individuals` a copié le
   pattern de `_length_by_population` (`[(0, len(sample_ids))]`, UNE ligne)
   sans remarquer que cette fonction retourne UNE LIGNE PAR INDIVIDU — ça a
   fait planter `MSI` de FST (`sni-2.0` à 0 exactement) en écrasant le vrai
   effectif à 1 individu par population.
2. `compute_LIK` appelait `_length_by_pop_and_individuals` (la brique de
   FST, une ligne par individu) au lieu de `_length_by_population` (une
   ligne par allèle distinct) — même arité de tuple des deux côtés, donc
   aucune exception, juste un calcul de fréquences n'importe quoi. Trouvé
   UNIQUEMENT en comparant au vrai reftable : nos deux sens de LIK
   (`LIK_1_1.2`/`LIK_1_2.1`) sortaient presque identiques (~3.5 de moyenne
   chacun) alors que le vrai DIYABC les a très différents (7.33 vs 3.08,
   avec un écart-type de 11.44 dans un sens contre 1.92 dans l'autre) —
   or LIK est justement censée être asymétrique. Corrigé, réduit l'écart
   KS à ~0 sur les deux colonnes.

**Après les deux corrections** : 9/11 familles de stats collent bien.
Seul `FST_1_1.2` reste décalé (`KS≈0.245`, ~1.8× trop bas systématiquement
— pas une différence de forme comme LIK, un décalage constant). Recherché
un bug résiduel et rien trouvé : formule vérifiée à la main terme à terme
plus tôt, ce dataset n'a aucun locus haploïde (donc la logique de
duplication FST ne se déclenche jamais), et les loci monomorphes
(`num_sites==0`) ne touchent que 13/1000 loci sur un échantillon de 100
particules — bien trop rare pour expliquer un tel écart. Conclusion
provisoire (pas prouvée) : le canal SNI manquant explique l'écart de FST
— à confirmer une fois SNI implémenté et la comparaison relancée. Détail
complet dans `CLAUDE.md`, section "MicroSat stats cross-validated
against a real reftable".

## 2026-09-14 (suite) — hypothèse SNI invalidée pour FST, cause réelle non trouvée

L'hypothèse "c'est SNI" ci-dessus s'est révélée fausse. Deux tests de
falsification (même méthode que l'investigation du déficit de variance
G3 sur `<M>` côté ADN, 2026-08-27/31) l'ont réfutée :

1. **`reference/toy_example2_ms_dna_weak_sni/`** : nouveau reftable réel
   DIYABC généré avec `MEANSNI`/`GAMSNI` forcés très bas (`snimic_1` ≈1%
   de `µmic_1` au lieu d'un ordre de grandeur comparable). Si SNI était
   la cause, l'écart FST aurait dû se réduire nettement. Il n'a PAS
   bougé du tout (`0.1429`/`0.0809` réel/simulé, identique au dataset
   original `0.1440`/`0.0798`).
2. **Isolation du scénario 2** (sans admixture `ta split`, contrairement
   au scénario 1) sur le reftable déjà rejoué : FST diverge pareil.
   Admixture écartée aussi.

Poussé plus loin avec `scikit-allel` (implémentation indépendante de
Weir & Cockerham 1984) : sur les mêmes données simulées, `scikit-allel`
donne `FST≈0.0168`, nous `≈0.0077` — un facteur ~2×, du même ordre que
l'écart contre le vrai DIYABC. Confirme un vrai problème numérique,
indépendant de toute question DIYABC.

Vérifications supplémentaires, toutes concluantes mais sans trouver LE
bug :
- Formule (`cal_Fst2p`) relue une 4e fois contre la source, caractère
  pour caractère — toujours correcte.
- Données reconstruites indépendamment (paires `(taille1, taille2)` par
  individu, directement depuis `variant.genotypes`/`ts.individuals()`,
  sans passer par `_length_by_pop_and_individuals`) et diffées contre
  la sortie réelle de cette fonction sur les 40 individus d'un vrai
  locus — 0 écart.

**Piste non explorée, à creuser en priorité la prochaine fois** : FST
est la seule stat basée sur une décomposition de variance ANOVA
(`MSG`/`MSI`/`MSP`, sensible à l'INTERACTION hétérozygotie/structure de
population), alors que `HET` (diversité) et `DAS`/`DM2` (comparaison
directe des allèles entre populations) collent bien — le problème est
donc spécifique à cette décomposition, pas à la diversité ou à la
différenciation générale simulée (qui semblent correctes par ailleurs).
Chantier mis de côté volontairement le 2026-09-14 plutôt que de
continuer à deviner sans nouvelle piste — voir `CLAUDE.md` pour le
détail complet des tests.

## 2026-09-15 — SNI implémenté : le fossé FST confirmé indépendant de SNI, et un vrai coût de performance (~34x)

Chantier repris pour lever le doute une bonne fois : plutôt que de se
contenter de la falsification indirecte du 2026-09-14 (forcer SNI≈0
côté vrai DIYABC), on a implémenté le canal SNI réel dans notre propre
pipeline pour voir si l'écart FST se referme quand SNI existe vraiment
de notre côté.

Mécanisme (`particuleC.cpp::mute`) : un seul processus de Poisson
combiné à taux `mut_rate+sni_rate`, chaque événement classé par un
tirage de Bernoulli (`p_sni = sni_rate/(sni_rate+mut_rate)`) en pas GSM
(`±d×motif_size`) ou pas SNI (`±1`pb, indépendant de `motif_size`),
tous deux bornés à `[kmin,kmax]` avec repli en auto-mutation aux bords.
Contrairement à GSM seul (qui ne visite jamais que les états de la
classe de résidu de `root` modulo `motif_size`, d'où une seule grille
`msprime.TPM` espacée de `motif_size` suffisante), SNI peut faire
changer de classe de résidu — il faut donc une grille DENSE (tous les
entiers de `kmin` à `kmax`), construite à la main (`bridge/ancestry_
simulation.py`, nouvelles fonctions `_distribution_from_position`/
`_place_gsm_row_on_dense_grid`/`_sni_row_on_dense_grid`/`_mix_sni_gsm_
rows`/`build_microsat_transition_matrix_with_sni`).

Plusieurs bugs trouvés et corrigés en cours de route (détail complet,
formules et bricks dans `CLAUDE.md`, section "SNI mutation channel") :
un décalage d'arguments qui sautait purement et simplement l'appel à
`_distribution_from_position` (`ZeroDivisionError`, révélé aussi par un
`epsilon` non utilisé signalé par le linter), plusieurs confusions
entre l'indice LOCAL d'un état (échelle `motif_size`) et sa distance
brute à `kmin` (échelle 1pb) dans le placement sur la grille dense, et
un oubli du `- kmin` dans `_sni_row_on_dense_grid` (`IndexError`
immédiat dès que `kmin != 0`, donc sur tout jeu de données réel).
Méthode de validation notable : comparer la matrice dense (`sni_rate=
0`) à l'ancienne `build_microsat_transition_matrix` n'est PAS une
comparaison de même forme (grilles de tailles différentes par
construction) — il faut extraire, de la matrice dense, seulement les
lignes/colonnes des états que l'ancienne grille sait représenter (via
`old_model.alleles`, déjà calculé et testé), pas recalculer `root`/
`n_minus` en double dans le test.

**Coût de performance réel et significatif, diagnostiqué mais pas
encore corrigé** : le reftable complet de `toy_example2_ms_dna` passe
de ~15s (GSM seul) à ~512s (GSM+SNI) — un facteur ~34×. Cause : la
nouvelle fonction reconstruit un `msprime.TPM` complet PAR ÉTAT de la
grille dense (`kmax-kmin+1` appels), alors que l'ancienne n'en
construit qu'UN SEUL pour tout le locus — cohérent quantitativement
avec le facteur observé (`~4n` pour `motif_size=2`, soit ~30-40× pour
un `n≈40` typique). Compromis assumé au départ (réutiliser `msprime.
TPM` état par état plutôt que rederiver la formule géométrique à la
main, pour éviter un nouveau bug de formule) dont le coût réel s'avère
plus élevé que prévu — piste d'optimisation la plus directe : calculer
la décroissance géométrique + repli aux bords sous forme close, sans
repasser par `msprime.TPM` du tout sur ce chemin. Laissé pour une
session dédiée, ce n'est pas un problème de correction.

**Résultat sur `FST`** : une fois SNI branché dans le pipeline
(`build_matrix_microsat_per_locus`/son jumeau `_from_values`), le
rejeu complet contre le vrai reftable `toy_example2_ms_dna` donne
`FST_1_1.2` KS≈`0.2643` (`p≈0.0`) — quasiment identique au `KS≈0.245`
d'avant SNI. Ça confirme, cette fois directement (et pas seulement par
la falsification indirecte du 2026-09-14), que SNI n'est pas la cause
de l'écart FST — deux tests indépendants et complémentaires (retirer
SNI des données réelles, ajouter SNI à notre simulation) pointent
maintenant dans le même sens. `DM2` montre un léger bruit non
significatif (`KS≈0.0439`, `p≈0.4689`), rien d'inquiétant. Le chantier
FST reste ouvert exactement comme documenté le 2026-09-14 (piste ANOVA
`MSG`/`MSI`/`MSP` non explorée) — ce résultat retire SNI de la liste
des suspects avec beaucoup plus de confiance, sans faire avancer
l'investigation elle-même.

## 2026-09-16 — Optimisation du canal SNI : ~34x → ~1.5x

Le ralentissement diagnostiqué la veille (`_distribution_from_position`
reconstruit un `msprime.TPM` complet PAR ÉTAT de la grille dense) a été
corrigé, sans passer par la piste initialement envisagée (rederiver la
formule géométrique à la main) — une piste plus simple, trouvée en
repartant d'une identité déjà établie la veille pendant la vérification
de l'équivalence `sni_rate=0` : pour deux états `s` et `s+motif_size`
(même classe de résidu modulo `motif_size`), `n_minus`/`n_plus` varient
chacun d'exactement `±1`, donc `n_alleles = n_minus+n_plus+1` est
CONSTANT à l'intérieur d'une classe de résidu — mais diffère D'UNE
classe à l'autre (vérifié : `kmin=80,kmax=120,motif_size=2` donne
`n_alleles=21` pour tous les états pairs, `20` pour tous les impairs).
Conséquence directe : il ne faut que `motif_size` matrices `msprime.
TPM` distinctes pour tout le locus (une par classe de résidu, chacune
avec son propre `hi`), pas une par état de la grille dense.

Deux bugs trouvés en cours d'implémentation (par exécution directe) :
un dict de matrices d'abord construit avec le mauvais `hi` (taille de
la grille DENSE au lieu de la taille propre à chaque classe) et indexé
par l'indice DENSE au lieu du résidu — ne changeait donc rien au
problème ; puis, une fois le dict corrigé, la boucle principale
réutilisait par erreur la variable `i` de la boucle précédente
(construction du dict) au lieu de calculer `residue = (position-kmin) %
motif_size` — `KeyError` dès que l'indice dense dépassait `motif_size`.

Une faiblesse de test repérée au passage : `test_distribution_from_
position` construisait sa matrice de test avec un `hi` correspondant à
la MAUVAISE classe de résidu par rapport à la `position` testée — invisible
car les seules assertions (forme, somme=1) sont vraies pour n'importe
quelle ligne de n'importe quelle matrice stochastique, peu importe la
classe. Résolu en réalisant que `_distribution_from_position` n'a plus
aucune responsabilité sur la construction de la matrice (elle se contente
d'indexer `transition_matrix[n_minus]`) — son test n'a donc même plus
besoin d'un vrai `msprime.TPM`, une matrice factice avec des lignes
identifiables suffit à isoler proprement ce qu'elle fait réellement.

**Résultat mesuré** : le rejeu complet de `toy_example2_ms_dna` passe de
~512s à **~23s** (un facteur ~22x d'amélioration), soit ~1.5x le temps
d'avant SNI (~15s) — pas 1x pile, puisque construire 2 matrices au lieu
d'1 coûte un peu plus, mais la construction de matrice ne représente
qu'une fraction du coût total d'une particule. `FST`/`DM2` rejoués sur
cette version optimisée donnent des valeurs identiques à avant
(`FST_1_1.2` KS≈0.2643, `DM2` KS≈0.0439) — l'optimisation n'a rien
changé à la correction, seulement à la vitesse.

## 2026-09-16/18 — AML implémentée et validée ; piège de casse `cal_Aml3p`/`cal_aml3p`

Dataset adapté enfin disponible (`toy_example1_ms_modified`, 4
populations réelles issues d'un scénario split/merge — `toy_example1_ms`
non modifié n'a qu'une population échantillonnée à 4 temps, voir plus
bas). Avant tout code, lecture directe de `sumstat.cpp`/`statdefs.cpp`
pour localiser la bonne fonction — et trouvaille immédiate, le genre
d'écueil qui aurait fait perdre une session entière si on avait suivi
la convention de casse "naturelle" du reste du projet :

`statdefs.cpp` (`microsat_statns`/`dna_statns`) montre que la stat
MicroSat `"AML"` pointe vers `cal_Aml3p` (A **majuscule**,
sumstat.cpp:1290-1326), alors que `cal_aml3p` (a **minuscule**,
sumstat.cpp:2087-2154, qui appelle `cal_freq`/`cal_nss2pl`/
`libere_freq` — toute la mécanique de comparaison de séquences ADN) est
en réalité la fonction de la stat `"SML"` côté **DNA** (pas microsat du
tout). Suivre la casse minuscule "logique" (cohérente avec le style du
reste du fichier) aurait fait partir l'implémentation sur la mauvaise
fonction, avec une logique de comparaison de chaînes n'ayant aucun
rapport avec un calcul d'admixture par fréquences alléliques.

**Algorithme de `cal_Aml3p`** (avec `pente_lik`, sumstat.cpp:1217-1288) :
recherche par bissection du taux de mélange `a ∈ [0.001, 0.998]`
maximisant la vraisemblance des génotypes de la population "focale"
(`samp[0]`) sous l'hypothèse que ses fréquences alléliques sont
`a·freq[parent1] + (1-a)·freq[parent2]` (`samp[1]`, `samp[2]`) — 3
formules de vraisemblance selon la ploïdie (haploïde / diploïde
homozygote / hétérozygote), pas de pseudo-compte (contrairement à
`cal_lik2p`/LIK — un terme à fréquence nulle est simplement omis, pas
remplacé par un pseudo-compte `1/nal`). La bissection ne calcule jamais
`li(a)` pour toutes les valeurs de `a` : elle regarde le SIGNE de la
pente (différence finie `li(a+0.001)-li(a)`) aux deux bornes, avec 3 cas
limites — pente nulle partout → aucune information → tirage aléatoire
uniforme(0,1) ; pente toujours négative → `a=0.0` ; toujours positive →
`a=1.0`. Convention d'indices confirmée par `statdefs.cpp` (npop=3,
`sortArr::HALF`) + le header : pour un triplet `{i,j,k}` trié, on génère
`"i.j.k"`, `"j.i.k"`, `"k.i.j"` — le premier indice cycle (focal), les
deux autres restent toujours en ordre croissant (parents) — exactement
la même structure que `_half_arrangements` (déjà utilisée pour la
version SNP de AML, `compute_AML`), directement réutilisable pour
énumérer les triplets côté microsat sans réinventer la combinatoire.

**Optimisation, pas juste une implémentation directe** : la première
version recalculait `_length_by_population`/`_genotypes_by_pop_and_
individuals` (donc les fréquences alléliques) à CHAQUE évaluation de
`a` — or `cal_Aml3p` en fait ~20 par triplet (bissection sur ~998
valeurs possibles, `log2(998)≈10` étapes, 2 évaluations de `pente_lik`
par étape). Mesuré : 15.2s/particule avant optimisation. Hisser le
calcul de fréquences hors de la boucle de bissection
(`_prepare_loci_for_admixture`, calculé une fois par triplet plutôt
qu'une fois par évaluation de `a`) donne 0.77s/particule — un facteur
~20x, cohérent avec le nombre d'évaluations éliminées.

**Validation contre un vrai reftable DIYABC** : 100% des colonnes AML
concordent sur `toy_example1_ms_modified` (1000 particules) — seules
les colonnes FST divergent (voir section suivante). Confirme que
l'algorithme et son branchement (triplets, seed par triplet ET par
groupe pour éviter une corrélation entre deux groupes tombant tous les
deux dans le cas dégénéré — même classe de bug que documenté ailleurs
dans ce fichier pour les tirages de groupe) sont corrects.

## ReplayContext refactor — read header.txt/.snp/.mss once per run, not once per particle (2026-09-16/18, mentor mode — user-driven, reviewed/debugged with the assistant)

*(Entrée migrée verbatim depuis CLAUDE.md le 23/09/2026 ; CLAUDE.md n'en garde qu'un verdict condensé. Rédigée en anglais à l'origine, conservée telle quelle.)*

Triggered by a genuine performance investigation (a `toy_example1_ms_
modified` real-reftable replay was taking 20-40+ minutes, occasionally
hanging outright) that turned out to have TWO unrelated root causes —
see "Serial/temporal sampling" and the trailer-line bug below for the
real cause of the hang. This refactor itself was found, by direct
measurement, NOT to be the cause of that particular slowness (~7.6ms/
particle of avoidable disk I/O, negligible against a 20+ minute hang) —
but was pursued anyway as a real, independently-motivated cleanup, and
is now complete for all three data families (SNP, MicroSat, DNA
sequences).

**Reading this file: every signature written down in a section dated
BEFORE 2026-09-16 may be stale because of this refactor** — most
per-locus builders took `(header_text, mss_file_path, ...)` and now take
`(context, ...)` instead (e.g. `build_matrix_per_locus`,
`build_matrix_microsat_per_locus`, `microsat_mutation_simulation_per_
locus`, `dna_mutation_simulation_per_locus`). Not all of them moved:
`build_group_local_param_per_locus`, `build_microsat_local_param_per_
locus` and `build_rate_map_per_locus` still take `(header_text, seed)`,
since they read nothing off the disk. Check the real signature before
calling one from a notebook or a script (found stale on 2026-09-22 while
writing `notebook/visualise_dna_pipeline.py`).

Three new dataclasses in `bridge/header_dataclasses.py` —
`SnpReplayContext`, `MicrosatReplayContext`, `DnaReplayContext` — each
built ONCE per `run_reftable_simulation*`/`replay_reftable_simulation*`
call (not once per particle), holding every value previously obtained
by re-reading `header.txt`/`.snp`/`.mss` from disk
(`read_header_text`, `observed_microsatellites`/`observed_sequences`,
`observed_count_population`, `parse_sex_ratio`, `parse_maf_ratio`,
`parse_mrc_ratio`, `observed_reads`, `individual_sexes_per_population`,
`detect_snp_file_type`...), then passed through `ProcessPoolExecutor.
submit` to every particle instead of a raw `reference_directory`/
`mss_file_path`/`snp_file_path`. Covers both the "draw fresh values"
and `_from_values` (replay) path for all three families — 180 tests
green, `ruff` clean.

**Field selection principle, stated explicitly by the user querying
each candidate field**: include a value in the context if and only if
computing it involves an actual disk `read_text()` (directly or
transitively) — NOT merely "does this value vary by locus/particle".
`SnpReplayContext`'s `sexes_per_population` illustrates why the second
criterion is wrong: unlike DNA/MicroSat's `individual_sexes_from_
locus_genotype` (which must be recomputed per LOCUS, since sex is
inferred from that locus's own genotype ploidy — caching it once
dataset-wide would be meaningless), `.snp`'s `individual_sexes_per_
population` reads a real SEX column, a single dataset-wide value with
no locus dependence at all — so unlike the DNA/MicroSat `<X>`/`<Y>`
case (where the "keep it simple, just pass the path through" choice
was deliberately made because there was no cheap alternative), here
caching it AND updating `build_sex_stratified_samples_argument`/
`build_male_only_samples_argument` to consume it was both correct and
cheap, and the "keep it simple" precedent did not apply. Conversely,
`observed_reads`'s own internal `detect_snp_file_type`/`parse_mrc_
ratio` calls (redundant with fields already in the context) were left
alone after explicit discussion — real duplication, but happening once
per RUN inside context construction itself, not once per particle, so
below the threshold of what this refactor was for.

**Bugs found in series while wiring this through — well beyond the 5
already logged for MicroSat/DNA context work (see the [[feedback_
signature_refactor_mismatch]] persistent-memory checklist)**:
- `context.loci_desciption` (typo, missing the "r") in `pipeline.py::
  _simulate_genotypes_for_all_locus_types` — `AttributeError`.
- `context, context,` — a duplicated positional argument in
  `replay_reftable_simulation`'s `executor.submit(_run_single_particle_
  from_values, ...)` call, shifting every subsequent positional
  argument by one slot.
- `haploid_pool_sizes`/`pool_sizes` built from `context.count_per_samples`
  used AS-IS (real `.snp` population names as keys) instead of
  translated to msprime's `"pop1"/"pop2"` convention — what `build_
  samples_argument` used to do internally before this refactor.
  `msprime.Demography` only recognizes `"pop1"/"pop2"`, so this
  produces `KeyError: "Population with name '<real name>' not found"`
  downstream — the SAME error class as the serial-sampling limitation
  below, different root cause. Found and fixed independently at two
  call sites (`ancestry_simulation.py::simulate_poolseq_reads_with_mrc_
  filter` and `pipeline.py::compute_summary_statistics`), both needing
  the same `{f"pop{i}": count for i, count in enumerate(context.count_
  samples.values(), 1)}` translation.
- **A real bug in production code, invisible to the full test suite**:
  `run_reftable_simulation`'s context construction had `reads_observed
  = None` hardcoded — none of the 5 existing `run_reftable_simulation`
  calls in `tests/test_reftable_loop.py` exercise a PoolSeq dataset
  (all use `human`, IndSeq), so 180/180 tests stayed green while this
  path was fully broken. Only caught by directly executing `run_
  reftable_simulation` against `toy_example4` (a real PoolSeq
  reference dataset) — `TypeError: 'NoneType' object is not iterable`.
  Fixed in two passes: first by computing `reads_observed` unconditionally
  (broke `human`/IndSeq instead, since `observed_reads` explicitly
  rejects any non-POOLSEQ file); then by gating it on `snp_file_type ==
  "POOL"` but using the function's own `num_loci` parameter (can be a
  small testing value) instead of `loci_description.loci_counts_by_
  heritage["A"]` (the real declared count) — `RuntimeError: generator
  raised StopIteration` in `with_mrc_filter` from premature pool
  exhaustion. A reminder that "N tests pass" only proves what those N
  tests actually exercise, not the untested branches.
- A test that writes a modified `header.txt` to a `tmp_path` and
  expects the function under test to pick it up
  (`test_compute_summary_statistics_stats_filter_header`) broke for a
  structural reason, not a typo: before this refactor, `compute_
  summary_statistics` re-read `header.txt` from disk on every call, so
  "write a new file, then call the function on that directory" worked.
  Now that everything flows through `context.header_text` (read once,
  never re-read), that technique silently uses the ORIGINAL, unmodified
  header — the fix is to build a fresh `SnpReplayContext` with the
  modified `header_text` rather than reuse an existing context
  unchanged. Worth remembering for any other test in this codebase that
  mutates the observed environment on disk and expects a fresh read.
- Three `conftest.py` fixtures (`snp_context_human`/`_te4`/`_te5`)
  shared two copy-pasted bugs: `maf_ratio`/`mrc_ratio` hardcoded to
  `None` instead of calling `parse_maf_ratio`/`parse_mrc_ratio`; and
  `header_text=header_text` — referencing the WRONG name (each
  fixture's own parameter is `header_text_te4`/`header_text_te5`, not
  bare `header_text`, which happens to collide with an unrelated
  module-level fixture defined for `human`) — a pytest fixture
  referenced by its bare (undecorated) name resolves to the fixture
  FUNCTION OBJECT, not its value, producing `AttributeError:
  'FixtureFunctionDefinition' object has no attribute 'splitlines'`
  deep inside unrelated parsing code. `snp_context_human` itself
  initially had no `return` statement at all (computed every field,
  returned nothing) — a bare Python fixture without `return` resolves
  to `None`, caught via `AttributeError: 'NoneType' object has no
  attribute 'header_text'`.

**Two `headerRF.txt` trailer-line bugs found and fixed on `toy_example1_
ms_modified/`, same class as [[diyabc_header_trailer_line_bug]]**: the
file's last line (re-read as INPUT by the real DIYABC binary to derive
`nparamhist`, despite looking like pure output-column documentation)
still declared the 3 historical parameter names of the *original*,
unmodified `toy_example1_ms` (`Npast Npresent tbn`) instead of the 9
real ones (`N1 N2 N3 N4 t423 ra t32 t21 t421`) — corrupting the real
DIYABC binary's own `nparamhist` and producing nonsensical replayed
values (`ra=512.0` against a declared `[0.05,0.95]` prior). Fixed once,
then a SECOND time after `headerRF.txt` was edited again post-regeneration
without rerunning the real `diyabc` binary — caught both times by
comparing `stat -c '%y %n'` on `headerRF.txt` vs `first_records_of_the_
reference_table_0.txt` (the real reftable must always be NEWER than the
header it was generated from, never the reverse).


## 2026-09-18 — FST microsat : nouvelle résolution grâce à 4 populations, piste redirigée vers la généalogie `<M>`

Jusqu'ici, l'investigation FST (voir plus haut, entrées du 2026-09-14/15)
n'avait accès qu'à des datasets à 2 populations, où toutes les paires
FST sont écrasées en une seule valeur moyenne — impossible de savoir si
le déficit touchait `<A>` et `<M>` de façon uniforme. Avec
`toy_example1_ms_modified` (4 populations réelles, 12 colonnes FST : 6
`<A>` groupe G1, 6 `<M>` groupe G2), la réponse est nette : les 12
colonnes divergent TOUTES significativement, mais à deux amplitudes
très différentes et parfaitement séparées — KS≈0.37-0.46 pour les 6
`<A>` (cohérent avec l'ancien ~1.8-2x déjà documenté sur
`toy_example2_ms_dna`), KS≈0.71-0.77 pour les 6 `<M>` (quasiment le
double, aucun chevauchement entre les deux groupes de valeurs).

`describe()` sur `FST_2_1.2` (`<M>`) : médiane `msprime` **négative**
(-0.005, la moitié des 1000 particules sous zéro), moyenne 0.0096,
écart-type 0.050 — contre médiane 0.111, moyenne 0.149, écart-type 0.118
côté DIYABC réel. La distribution `msprime` entière est décalée vers
zéro, pas quelques particules aberrantes qui tirent la moyenne.

**Formule revérifiée une 5ᵉ fois**, cette fois avec un test synthétique
exécuté (pas seulement relu) plutôt qu'une relecture terme à terme
de plus : `_compute_ni_nA_AA_for_one_population`/`_compute_FST_
constants_for_two_populations_combined` appliqués à deux cas construits
à la main. Différenciation complète (pop A = 100%×allèle 10, pop B =
100%×allèle 12, 4 individus haploïdes chacune) → `FST=1.0` exact,
comme attendu. Différenciation partielle (pop A = 3×10+1×12, pop B =
2×10+2×12) → `FST=-0.16667` exact, qui correspond à une dérivation à la
main de `cal_Fst2p` terme à terme sur ce même cas — confirme qu'**un
FST négatif est un comportement légitime et attendu de l'estimateur de
Weir & Cockerham** à faible différenciation observée (pas un bug de
notre implémentation, ni de DIYABC).

**Conséquence pour l'investigation** : si la formule est vérifiée
correcte même dans ce cas limite (négatif), alors le déficit ne peut
plus être imputé au calcul de la statistique elle-même — il faut que
les populations `<M>` SIMULÉES par notre pipeline aient réellement
moins de différenciation entre elles que celles de DIYABC. Or HET/AML
(qui ne dépendent que des fréquences alléliques marginales par
population, jamais de la corrélation entre populations) collent bien
sur ce même groupe `<M>` — donc les fréquences alléliques globales sont
correctes en moyenne, mais quelque chose dans la STRUCTURE DE
POPULATION portée par la généalogie `<M>` partagée
(`_SHARED_M_ANCESTRY_SEED_OFFSET`, vérifiée présente et correctement
câblée dans le code) produit moins de signal between/within-population
que la vraie généalogie DIYABC. Nouvelle piste, pas encore vérifiée :
`ms_dna_ancestry_parameters_for_heritage`/`rescale_demography` pour
`<M>`, en particulier leur interaction avec les événements
split/admixture d'un scénario à 4 populations — jamais testée avant
avec un vrai `<M>` multi-populations (le seul autre dataset avec `<M>`,
`toy_example2_ms_dna`, n'a que 2 populations et son groupe FST-testé
est `<A>`-only).

## 2026-09-17/18 — Échantillonnage sériel : limitation d'architecture confirmée, pas encore résolue

`toy_example1_ms` (non modifié, avant d'être adapté en
`toy_example1_ms_modified` pour AML) échantillonne une SEULE population
biologique à 4 temps différents (`0 sample 1`, `50 sample 1`, `200
sample 1`, `500 sample 1` — le `1` est toujours le même indice de
population dans le header), mais le `.mss`/les statistiques traitent
ces 4 échantillons comme 4 "populations" `pop1`..`pop4` distinctes (4
blocs `POP` dans le fichier). Confirmé par exécution directe :
`demography_builder.py` ne construit qu'UNE population msprime
(`"pop1"`) à partir des événements du scénario, alors que
`observed_count_population` sur le `.mss` en trouve 4 — `msprime.sim_
ancestry` rejette alors le `samples=` à 4 entrées avec `KeyError:
"Population with name 'pop2' not found"` (`demography.py:970`, erreur
native msprime, pas la nôtre).

Ce n'est pas un bug ponctuel : DIYABC numérote chaque prélèvement
temporel comme une population distincte dans tout `header.txt` (priors,
stats), mais côté généalogie c'est une seule population, échantillonnée
à plusieurs `time=`. Pour le reproduire, `sim_ancestry` devrait recevoir
plusieurs `SampleSet` à des temps différents mais tous rattachés à LA
MÊME population msprime, puis les statistiques devraient traiter ces
échantillons temporels comme des "populations" virtuelles distinctes —
aucun morceau de ce mécanisme n'existe aujourd'hui dans le pipeline.
Contourné cette session en travaillant sur `toy_example1_ms_modified`
(vraies populations distinctes, mêmes stats) plutôt que résolu.

## RESOLVED 2026-09-21: FST microsat gap — a numpy bool-addition bug, not the genealogy, not the formula (investigated 2026-09-14/18, fixed by the user 2026-09-21, commits `30fa872` + `b8b0657`)

*(Entrée migrée verbatim depuis CLAUDE.md le 23/09/2026 ; CLAUDE.md n'en garde qu'un verdict condensé. Rédigée en anglais à l'origine, conservée telle quelle.)*

Closes the gap first documented in "MicroSat stats cross-validated
against a real reftable" above (`FST` ~1.8-2x too low on `<A>`, SNI
and admixture ruled out, formula reverified 6 times with no bug
found). On `toy_example1_ms_modified` (4 real populations) the gap had
two magnitudes: `KS≈0.37-0.46` on `<A>` (G1), `KS≈0.68-0.75` on `<M>`
(G2, msprime median **negative**, whole distribution shifted toward
zero). The 2026-09-18 hypothesis — the shared `<M>` genealogy's
interaction with split/admixture producing less population structure —
is **wrong**, see below.

**Step 1 — admixture falsified for FST, cleanly, for both locus
types.** The user rewrote scenario 1 of `toy_example1_ms_modified` to
remove its `split` event (`t41 merge 1 4` / `t32 merge 2 3` / `t21
merge 1 2`, no `ra`), keeping scenario 2's `t421 split 4 2 1 ra`,
regenerated the real reftable, replayed, and split the 1000 particles
by real `scenario_index` (same methodology as the 2026-08-31 DNA G3
falsification, never done for FST before): `rdiff_mean` on `FST_1_*`
was -52..-70% (no admixture) vs -55..-65% (admixture), on `FST_2_*`
-90..-121% vs -91..-113%, std ratio ~2.2x in all four cells. **No
difference.** Admixture is not a factor, for `<A>` or `<M>`.

**Step 2 — the decisive observation was already in the data.** On the
same replay, `DAS` (shared alleles between populations — a *direct*
identity-based differentiation measure), `DM2` (δμ², divergence),
`HET`, `H2P` all matched DIYABC within ~1-3% (`KS≈0.03`) on both G1
and G2. If the simulated data really carried 2x less differentiation,
`DAS` would be visibly higher and `DM2` lower. They weren't. So the
simulated data was right and the deficit had to be in the FST
*computation* — which is the only stat consuming `_length_by_pop_and_
individuals` (individual-level `(taille1, taille2)` pairs → `AA`,
`nA`); every other stat goes through `_length_by_population`'s
`(taille, compte)` frequency table.

**Step 3 — the one unexploited clue.** The 2026-09-14 entry above
records that `scikit-allel`'s own `weir_cockerham_fst` gave ~2x our
value on *identical* simulated data, and filed it as "confirms a real
numerical discrepancy exists". That framing was the mistake: two
correct implementations of the same estimator cannot disagree 2x on
the same input, so one of them was being misapplied — and this was
the cheapest, DIYABC-free test available all along. Redone
brick-by-brick: (a) `_compute_FST_constants_on_all_alleles_for_two_
populations` on hand-built pairs of Python `int` → identical to allel
to 15 decimals (so `cal_Fst2p` IS standard WC84 — this time re-derived
algebraically against the textbook MSG/MSI/MSP definitions, not just
"matches the C++" — and our transcription is exact); (b) the same
function on pairs coming out of `_length_by_pop_and_individuals` on
real `TreeSequence`s → 0.034 vs allel 0.134 on the same locus; (c) the
pairs themselves verified identical to `ts.individuals()` — so the
only difference left was the **dtype**: the pipeline's pairs are
`np.int64` (from `np.array(...)[variant.genotypes]`).

**Root cause**: `_compute_ni_nA_AA_for_one_population` computed
`nA = sum((p[0] == al) + (p[1] == al) for p in pairs)`. With numpy
operands, `p[0] == al` is an `np.bool_`, and `np.bool_ + np.bool_` is
a **logical OR**, not an integer sum — `np.True_ + np.True_ == np.True_`
(=1), whereas Python's `True + True == 2`. Every homozygote for `al`
was counted `nA += 1` instead of `+= 2`, biasing `s2A`/`MSP`/`MSI` and
deflating θ. It explains the whole picture with nothing left over:
`<A>` moderately (only homozygotes undercounted), `<M>` catastrophically
(the haploid duplication `(taille, taille)` makes EVERY individual a
"homozygote", so `nA` is halved everywhere → negative FST), and every
synthetic/golden test passing (all fed Python `int` literals, where
the same line is correct). Confirmed as the *entire* cause by
monkeypatching `int()` into the diagnostic: our `compute_FST` then
equals allel to 6 decimals on 3 real replayed particles
(0.046339/0.045166/0.116091 both sides).

**Fix (`30fa872`, written by the user)**: `_length_by_pop_and_
individuals` now builds its tuples with `int(tailles[...])`, so the
`np.int64` never leaks past the tskit layer — every consumer of these
pairs (and `al`, derived from them) gets Python ints. Golden values
`FST_1_1.2` regenerated in `tests/test_summary_statistics.py`/
`test_pipeline.py` (0.00537 → 0.03084). **Validation**: full replay +
per-scenario notebook on `toy_example1_ms_modified` — scenario 1 (no
admixture): 0/152 stats with KS `p<0.05`; scenario 2 (admixture): 2/152
(`V2P_2_1.3` p=0.036, `MGW_2_4` p=0.043) — with 304 tests at α=0.05
~15 false positives are *expected*, so this is below noise, no
residual on `<A>` or `<M>`. The 11 MicroSat stats are now all
validated against real DIYABC output.

**Hardened and tested (`b8b0657`, written by the user)**: belt and
braces — `_compute_ni_nA_AA_for_one_population` itself now does
`int(p[0] == al) + int(p[1] == al)`, so the brick is correct whatever
its caller feeds it, independently of the `int()` conversion in
`_length_by_pop_and_individuals`. Two tests guard the two layers:
`test_compute_ni_nA_AA_for_one_population` feeds `np.int64` pairs
(3 homozygotes + 1 heterozygote → `nA == 7`; the buggy line gave 4),
and `test_compute_FST_vs_scikit_allel` (`allel = pytest.importorskip
("allel")` INSIDE the function, not at module level — at module level
it would skip the whole file) runs `compute_FST` on the real
`toy_example1_ms_modified` G1 loci (new `microsat_context_te1_
modified` fixture in `conftest.py`) and asserts equality with
`allel.weir_cockerham_fst` accumulated as `A.sum()/(A+B+C).sum()`
over loci and alleles (a ratio of sums, never a mean of per-locus
ratios), individuals paired via `ts.individuals()`, loci with
`num_sites == 0` skipped on the allel side (they contribute zero on
both). Verified to discriminate: with BOTH `int()` conversions
removed it fails, with either one present it passes (the two
protections are redundant by design, so removing only one does not
break it — that is expected, not a weak test). `scikit-allel` is not
declared in `pyproject.toml`; the `importorskip` keeps the suite green
on environments without it.

**Still not audited**: `_genotypes_by_pop_and_individuals` (LIK) builds
its tuples from the same numpy `tailles` and may leak `np.int64` the
same way — harmless today (LIK's formula does no boolean addition and
matches DIYABC), but the next consumer of those tuples inherits the
trap. Throwaway diagnostics in `tmp/fst_diag/` (`diag.py`/`diag2.py`/
`diag3.py`).

**Two review lessons, recorded in memory (`feedback_numpy_bool_
addition`)**: (1) a cross-check that disagrees with our code on
identical input is a software bug on one side, never "a real
discrepancy" — investigate it before any simulator/biology
hypothesis; (2) test stat bricks with the real dtype the pipeline
produces (`np.int64` from tskit), not only Python literals.

**Separate latent bug found the same morning — fixed the same day
(`2f8363a`, written by the user with the assistant reviewing)**: the
three readers of a real DIYABC *text* reftable
(`parse_real_reftable_params`, `parse_real_reftable_params_with_group_
priors`, `rewrite_real_reftable_txt` in `reftable_loop.py`) ordered a
scenario's parameter columns by iterating `priors` in the order of the
`historical parameters priors` *declaration* section. The real rule,
read in `reftable.cpp::bintotxt` (lines 474-542): the text export walks
the header's **trailer line** (`entetehist`, copied verbatim by
`header.cpp::readHeaderAllStat`) token by token, looks each name up
*by name* in the row's own scenario, prints the value if found and 14
spaces otherwise — so the text file's column order IS the trailer
order, and a whitespace split loses the blanks. (The `.bin` is
different: `nparamvar` floats in the scenario's *own* `histparam`
order from `sethistparamname`, constants excluded — untouched here,
`write_reftable_bin` was validated on `human` where all orders
coincided.) Verified on raw tokens: a scenario-1 row's three T values
are laid out `t32, t21, t41` (trailer order) and satisfy `t41>t21>t32`,
while declaration order (`t41, t32, t21`) would violate it. Every
earlier dataset had the two orders identical by coincidence; the first
hand-edited header that inserted `t41` at a different position in the
two sections mislabeled every scenario-1 parameter (`t32`'s value read
as `t41`, etc.) and produced a spurious `FST_1_1.4` `KS=0.80`. Only
scenario 2 survived, because its dropped column (`t41`) was the LAST
trailer token, so removing it shifted nothing.

Fix: new `_historical_columns_order(header_line, priors, scenarios)`
next to `_kept_param_names_by_scenario` — the two are complementary
(the latter gives the SET of names a scenario has, constants excluded;
the former gives their ORDER, read from the first line of the reftable
file being parsed, stopping at the first token that is not a declared
prior). A `ValueError` guard compares the count of names read against
the union of non-constant names used by any scenario and prints the
symmetric difference — a trailer typo (`t14` for `t41`) now fails
loudly with `différence ['t41']` instead of silently shifting every
value after it. The three readers keep `_kept_param_names_by_scenario`
as the set and filter the file order by it, per row, AFTER reading the
row's scenario index (the filter depends on it, so the order of
operations is forced). `_kept_param_names_by_scenario` itself and the
two writers are unchanged. Tests: `test_historical_columns_order`
(order follows the line, not the declaration; typo raises) and
`test_parse_real_reftable_params_follows_file_header_order` (a
3-line `tmp_path` reftable whose header order differs from the
`toy_example1_ms_modified` declaration order — the only test that
discriminates, verified to fail with the old `param_names` line and
pass with the new one; a plain `git stash` cannot be used for this
check because the test file imports the new helper). Two review
mishaps during this fix worth remembering: a `break` inside a list
comprehension (SyntaxError, never executed before being shown), and
`len(dict)` (number of scenarios) used where the union of its values
(number of names) was meant — both caught by running the code, not by
reading it. The same commit also moved `tests/conftest.py`'s
`REFERENCE_DIR` from `reference/human` to `reference/` (8 call sites
updated with explicit `/ "human"`), unrelated cleanup bundled in.


## CLOSED 2026-09-21: no "simplified substitution model" exists in the C++ (flagged 2026-09-18, falsified by direct source reading)

*(Entrée migrée verbatim depuis CLAUDE.md le 23/09/2026 ; CLAUDE.md n'en garde qu'un verdict condensé. Rédigée en anglais à l'origine, conservée telle quelle.)*

Flagged by the user at the close of the 2026-09-18 session: DIYABC
reportedly switches to a simplified substitution model below some
threshold of variable sites or individuals. **Checked exhaustively in
`~/Documents/Github/diyabc/src-JMC-C++` on 2026-09-21 for all three
data families — nothing of the kind exists. Chantier closed, nothing
to implement.** Evidence, so this isn't reopened on the same rumor:

- **DNA sequences**: `mutmod` (`JK`/`K2P`/`HKY`/`TN`, `history.hpp:151`)
  is written ONLY when the header token is read (`header.cpp:671-678`
  and its twin `1784-1791`) plus two copy-constructors (`history.cpp:
  257/303`) — no conditional reassignment anywhere. `comp_matQ`
  (`particuleC.cpp:1121-1170`) branches on `mutmod` alone, never on
  `dnavar`/`nloc`/`ngenes`/sample size. `mute`/`draw_nuc`/`put_
  mutations` (`1535-1790`) are a pure cumulative walk over `matQ`/`pi`.
  `do_sequence`'s base-frequency computation (`data.cpp:1532-1568`) has
  a single `if (nn > 0.0)` guard against division by zero on a fully-
  missing locus — no `0.25` fallback, no "too few sequences" branch.
  `grep -i "simplif|too few|trop peu"` finds nothing relevant; the only
  non-stats uses of `dnavar` are in `sumstat.cpp` (observed variable
  sites for the statistics, unrelated to the mutation model).
- **MicroSat**: `mute` (`particuleC.cpp:1683-1708`) has one branch,
  `if (Pgeom > 0.001) d = 1 + log(ra)/log(Pgeom); else d = 1;` — the SMM
  special case, a numerical guard against `log(0)`, not a data-driven
  fallback (already covered by `build_microsat_transition_matrix`'s
  `epsilon` clamp, tested at `Pgeom=0`). `setMutParamValue`
  (`803-825`) falls back to the group mean when `sdshape <= 0.001` or
  `nloc <= 1` — the per-locus dispersion tier, already ported via
  `check_nloc`, not a model switch. `kmin`/`kmax` (`particleset.cpp:
  80-82`: `kmoy = (maxi+mini)/2` integer division, `kmin = kmoy -
  (motif_range/2 - 1)*motif_size`, `kmax = kmin + (motif_range-1)*
  motif_size`) are deterministic from the observed alleles and the
  header's `motif_range`, no threshold.
- **SNP**: there is no model to simplify — `mute` sets `state = 1`
  (`1765`); `put_one_mutation` (`1644-1680`) is plain Hudson (one branch
  drawn proportionally to length), its only branch being `if (weight ==
  0.0) return` (zero-length tree → locus rejected and redrawn via
  `loc--`). `cherche_branchesOK` (`1549-1553`) sets every branch `OK`/
  `OKOK` to `true` — the reference-population filtering (`refnindtot`/
  `popref`) is entirely commented out, so `weight` is always 1 in the
  compiled binary and `simulate_snp_genotypes`'s "draw over all edges"
  is exact. `mafreached` (`2194-2211`) has no sample-size-dependent
  mode.

The only genuine "second mode" anywhere in `particuleC.cpp` remains the
discrete generation-by-generation coalescent selected by
`evalcriterium` (`1251-1275`) for very small `N` — a coalescent-side
switch, not a mutation-model one, already documented above as
un-replicated and never triggered on any of this project's datasets.
The original claim most likely came from documentation or memory of a
different tool; if a precise DIYABC source (doc page, paper) turns up,
cross-check it against the line numbers above before reopening.

## 2026-09-23/24 — Échantillonnage sériel : implémenté et validé, et un bug de port sur `LIK` révélé au passage

Dernier gros chantier du POC. Mené en mode mentor : conception et revue avec
l'assistant, code écrit par l'utilisateur.

### Le cadrage, qui n'était pas celui annoncé

La limitation notée le 17/09 disait « échantillonnage sériel non supporté ».
La lecture du C++ montre que le vrai manque est plus général : **le pipeline
n'avait aucune notion d'échantillon distincte de population**, et le sériel est
simplement le premier jeu où les deux divergent.

- `history.cpp::read_events` compte `nsamp` **séparément** de `npop` (`nn0`) et
  attribue `event[i].sample = ++nsamp` dans l'ordre du fichier. Rien ne
  contraint `nsamp == nn0`.
- `data.cpp` ne parle **que** d'échantillons : `nsample`, `samplesize[ech]`,
  `haplosnp[ech]`, `ssize[locustype][sa]`. Les indices des statistiques sont
  des indices d'échantillon, jamais de population.
- `particuleC.cpp:1185/1213/1528` : la taille d'un échantillon est lue dans les
  données observées, chaque nœud est étiqueté `gt.nodes[i].sample = sa + 1`, et
  un événement SAMPLE active exactement les nœuds portant son indice. Le
  mapping bloc de données `sa` ↔ `sa+1`-ième ligne `sample` est donc
  **positionnel**, sans référence croisée nominale.
- `buildSuperScen` (`header.cpp:1057-1108`) ne fait que des maxima : DIYABC ne
  garantit **rien** sur la cohérence de cet ordre entre scénarios.

Côté nous, la confusion était encodée dans `observed_count_population` /
`build_samples_argument`, qui nomment les blocs `pop1..popN` par ordre
d'apparition — c'est-à-dire par indice d'échantillon — et passent ce nom tel
quel à msprime comme nom de **population**. D'où le symptôme :
`KeyError "Population with name 'pop2' not found"`.

### Quatre faits mesurés avant d'écrire une ligne

1. Le temps d'un `sample` peut être un **nom de paramètre**
   (`particuleC.cpp:599-605`), donc la construction des samples vient après le
   tirage des priors. Accessoirement, `demography_builder.py:102` évalue déjà
   ces expressions puis les jette (le `continue` sur `SampleEvent` est ligne
   107) : preuve empirique gratuite que `values` suffit, dans les deux chemins.
2. msprime alloue les IDs de nœuds échantillons **contigus, dans l'ordre de la
   liste de `SampleSet`** ; les individus suivent le même ordre.
3. Cela reste vrai à **ploïdie hétérogène** (3 femelles diploïdes + 2 mâles
   haploïdes → individus 0-2 à 2 nœuds, 3-4 à 1 nœud).
4. `samples={"pop1":20,"pop2":20}` et la liste de `SampleSet` équivalente
   produisent des tables `edges`/`nodes`/`individuals` **byte-identiques** à
   graine égale. C'est ce qui autorise à basculer le chemin existant au lieu
   d'en dupliquer un frère — l'équivalence est mesurable, pas postulée.

### Trois routes, une fausse piste assumée

- **A** — propager le layout jusqu'aux helpers. Explicite, ~38 éditions sur du
  code validé contre la sortie réelle de DIYABC.
- **F** — dériver le découpage de la `ts` elle-même, en groupant les nœuds
  échantillons par `(population, temps)`. 9 éditions. Implémentée, testée,
  fonctionnelle — y compris sur `<X>`, dont les deux `SampleSet` fusionnent
  naturellement puisqu'ils partagent la même paire.
- **C** — envelopper la `ts` dans un objet portant son layout, `__getattr__`
  délégant le reste. 4 éditions. Vérifié sans obstacle : aucun `isinstance` sur
  `TreeSequence` dans le dépôt, la couche stats n'utilise que 4 attributs, et
  les `TreeSequence` ne traversent jamais la frontière de processus.

**F a été abandonnée après implémentation**, pour une raison découverte en la
testant : un échantillon d'effectif **nul** ne laisse aucun nœud dans la `ts`,
donc il est invisible à la dérivation, et tous les échantillons suivants
glissent d'un rang. `compute_population_layout` y était immunisée (elle tire
ses noms des métadonnées). Le déclenchement demande trois conditions cumulées
(un locus `<Y>`, une population sans mâle, et qu'elle ne soit pas la dernière)
et aucun jeu du dépôt ne les réunit — mais documenter une régression n'est pas
la corriger. Retour à A, choisie par l'utilisateur pour son caractère explicite.

### Les deux briques

`build_sample_sets_from_scenario(scenario, values, counts_by_samples)` et
`compute_sample_layout(ts, counts_by_samples)` — voir CLAUDE.md, section
« Serial/temporal sampling », pour leur contrat et l'invariant positionnel.

Bugs attrapés en revue, tous par exécution et non par lecture du diff :

- **Indexation par nom de population** dans la première brique
  (`counts_by_samples.get(f"pop{event.pop}")`). Sur `toy_example1_ms` les
  quatre `sample` pointent tous `pop=1`, donc le même effectif était lu quatre
  fois — **juste par coïncidence**, les quatre blocs ayant 20 individus. Le
  test initial ne discriminait pas : la version buguée passait toutes ses
  assertions. Verrouillé par un cas à effectifs volontairement inégaux
  (20/15/30/10), vérifié échouer sur l'ancienne version.
- **`assert [np.array_equal(...), ...]`** — une liste non vide est toujours
  vraie, donc toutes les comparaisons de tableaux étaient inertes. Même famille
  que le bug `.genotype_matrix().all()` déjà consigné. `assert all(...)`.
- **`if layout is None: population_layout = ...`** dans deux helpers dont la
  variable locale ne s'appelait pas `layout` : `UnboundLocalError` dès qu'un
  layout était fourni. Bug **latent** — la suite restait verte tant que
  personne ne passait l'argument.
- **`from matplotlib.style import context`**, auto-import de l'IDE déclenché
  par le nom `context`, dans `bridge/pipeline.py`. matplotlib n'est pas une
  dépendance déclarée : sur un environnement propre, tout le pipeline aurait
  échoué à l'import. Invisible ici car chaque fonction a un paramètre `context`
  qui masque l'import — d'où 9 `F811` de `ruff`. Cinquième occurrence du motif
  `feedback_name_shadowing_pattern`.
- **Paramètre sans valeur par défaut** (`layouts_by_locus: ... | None` sans
  `= None`) dans `compute_all_statistics_dna` : tous les appelants cassaient.
  Le réflexe initial a été d'ajuster le test qui le signalait ; c'est le test
  qui avait raison.
- **Deux normalisations manquantes** (`compute_MGW`, `compute_DM2`) sur 27
  éditions quasi identiques — précisément les deux où le geste différait
  (allonger un `zip` existant à trois termes au lieu d'en créer un).
  `strict=True` n'aide pas ici : il valide des longueurs, pas la nullité.

### Le vrai bug de port, révélé par le jeu sériel

Premier rejeu apparié contre la reftable réelle de `toy_example1_ms` : 152
colonnes, historiques exactes, et un bloc d'écarts KS **entièrement concentré
sur `LIK_2_*`** — jamais G1, toujours G2. En scénario 1, exactement les 6
paires ordonnées impliquant l'échantillon 4 ; en scénario 2 (sans goulot), les
12 paires, plus faiblement.

Cause, trouvée en lisant `cal_lik2p` :

```c
nal = 0;
for (k = 0; k < locuslist[loc].nal; k++) {
    frt = 0.0;
    for (pop = 0; pop < this->nsample; pop++) frt += freq[pop][k];
    if (frt > 0.000001) nal++;        // seulement si l'allèle est OBSERVÉ
}
b = 1.0 / nal;
```

`_compute_LIK_for_one_locus` calculait `nb_allele` à partir des clés de
`length_by_pop`, c'est-à-dire de `variant.alleles` — **tous** les états
apparaissant dans la table de mutations, y compris ceux qu'aucun échantillon ne
porte plus (écrasés par une mutation ultérieure sur la même lignée). Le
pseudo-compte `b = 1/nal` était donc jusqu'à **deux fois trop petit**.

Mesuré sur un locus réel : `nal` = 13/6/14/12/18 chez nous contre 7/3/11/10/9
dans le C++.

Deux choses expliquent le profil des écarts. **Pourquoi G2 et pas G1** : le
header donne à G2 `MEANMU UN[5e-4,5e-3]` contre `UN[1e-4,1e-3]` pour G1 — cinq
fois plus de mutations, donc beaucoup plus d'états créés puis perdus (G2 cumule
en plus haploïdie et `Ne` rescalé). **Pourquoi l'échantillon 4 en scénario 1** :
`b` ne pèse que lorsque l'allèle testé est absent de l'échantillon de
référence ; l'échantillon 4 (t=500) traverse le goulot `tbn ∈ [10,1000]` et est
donc le plus divergent.

La docstring de la fonction affirmait que le comportement était « exactement le
`nal` du C++ puisque ce projet n'a que 2 populations ». Elle était fausse deux
fois : le vrai écart n'est pas le périmètre du pooling mais le filtre sur les
allèles non observés — et l'union `count_i ∪ count_j` qu'elle décrivait est un
**no-op**, `_length_by_population` donnant la même liste de clés à toutes les
populations. Une docstring qui déclare une approximation « équivalente dans
notre cas » est une dette qui expire sans prévenir ; celle-ci a tenu deux mois.

Correction : sommer les comptes sur toutes les populations de `length_by_pop`
et ne garder que les non nuls. Vérifiée contre l'oracle (7/3/11/10/9 exactement)
avant rejeu. Après correction, les 12 colonnes `LIK_2_*` rentrent dans le bruit
sur les deux scénarios.

### Reste

- **`AML` résiduel : bruit, confirmé par falsification.** Trois rejeux
  indépendants comparés colonne à colonne, jamais les mêmes colonnes
  signalées : 4 significatifs sur 153 dans le
  premier (`AML_2_4.2.3`, `AML_1_2.1.3`, `DM2_1_1.4`, `DM2_1_2.4`), 3 dans le
  second (`AML_2_3.2.4`, `DM2_2_2.4`, `AML_2_3.1.2`) — **recouvrement nul**.
  Les p s'effondrent d'un run à l'autre (`DM2_1_1.4` 0,039 → 0,953 ;
  `DM2_1_2.4` 0,046 → 0,877), quand un effet réel garderait son ordre de
  grandeur. Les comptes sont sous l'attendu (~7,7 à α=0,05) et la
  distribution des p penche vers le HAUT (médianes 0,578 et 0,661, histogrammes
  lourds dans les derniers déciles) — l'inverse de la signature d'un effet.
  Le troisième rejeu signale encore 3 colonnes, encore différentes.

  Fausse alerte levée puis close au passage : un `Npast` non nul
  (`diff_mean = 1297`) dans le deuxième fichier laissait croire que le rejeu
  avait cessé d'être apparié. C'était un artefact de notebook —
  `replay_reftable_simulation_microsat` restaure l'ordre du fichier via
  `results_by_index[i] for i in range(len(rows))`, jamais par ordre d'arrivée
  d'`as_completed`, donc l'appariement ne peut pas s'y perdre. Confirmé au
  troisième rejeu (`diff_mean = 0` à nouveau). Contrôle à remettre en tête de
  tout notebook de comparaison : `(reel["scenario"].values !=
  notre["scenario"].values).sum()` doit valoir 0.

  Corollaire méthodologique réutilisable : sur un rejeu **apparié**, les
  particules partagent leurs priors, les statistiques sont donc corrélées et le
  test de KS est **conservateur** — il sous-estime l'écart. Un « 0 significatif »
  n'y prouve pas beaucoup plus qu'un « 3 ou 4 sans recouvrement ».
- `<X>`/`<Y>` sériels non câblés, **sans garde** : la dispatch par locus
  écrase silencieusement les `SampleSet` sériels. Aucun jeu ne le déclenche.
- SNP sériel non traité : `build_samples_argument` rend toujours un dict.
- Fausse alerte levée en cours de route : le `mumic_1` ASCII de ce header face
  au `µmic_1` codé en dur dans `group_prior_column_names` est **sans effet** —
  `parse_real_reftable_params_with_group_priors` lit les valeurs
  positionnellement et n'utilise ces noms que comme clés de son dict de sortie.

## 2026-09-25 — Échantillonnage sériel côté SNP : implémenté et validé sur `human_seriel`

Suite directe du chantier microsat du 23-24/09. Mode mentor, code écrit par
l'utilisateur.

### Le jeu de référence

`reference/human_seriel/` : le `.snp` de `human` (4 blocs de 30 individus,
ASW/YRI/CHB/GBR) réinterprété comme **4 échantillons d'une seule population**,
avec le squelette de scénario de `toy_example1_ms` (`0/50/200/500 sample 1`,
`tbn VarNe 1 Npast` en scénario 1, rien en scénario 2). 1000 particules,
513/487 sur les deux scénarios.

**Le vrai binaire refusait de tourner**, et pour une raison qui mérite d'être
retenue : la section `historical parameters priors (3,0)` déclare **zéro**
contrainte d'ordre, mais le header avait gardé la ligne `DRAW UNTIL` copiée de
`human`. Or `readHeaderHistParam` (`header.cpp:274`) consomme cette ligne
**à l'intérieur** de `if (this->nconditions > 0)`. Avec `C = 0`, le `getline`
n'est jamais exécuté, la ligne reste dans le flux et **tous les `getline`
suivants glissent d'un cran** — `readHeadersimLoci` lit alors `DRAW UNTIL` là
où il attend `loci description (N)`. Même famille que la ligne trailer : une
ligne d'apparence décorative qui est en réalité un jeton de position. Consigné
dans les règles dures de CLAUDE.md.

### Un chantier beaucoup plus court que le microsat, pour une raison structurelle

Les 130 statistiques SNP reçoivent `genotypes_per_locus`, une liste de dicts
`{nom: [génotype]}`. Le layout est donc consommé **une seule fois**, dans
`simulate_snp_genotypes`, pour fabriquer ces dicts — il n'y a **rien à propager
à travers les fonctions de stats**, contrairement aux 27 fonctions et 7 boucles
de dispatch du côté microsat/ADN. Tout tient dans `ancestry_simulation.py`.

Deuxième facilité : `samples` était **déjà** typé
`dict[str, int] | list[msprime.SampleSet]` aux cinq niveaux de la chaîne
(`simulate_independent_loci`, `simulate_shared_ancestry_loci`, les deux boucles
MAF, le chemin MRC), et `simulate_snp_genotypes` acceptait déjà un
`population_layout` optionnel. Il n'y avait donc que deux portes à ouvrir.

### Le virage de conception, en cours de route

La première version faisait descendre un **layout déjà calculé** depuis le
pipeline. Deux objections l'ont fait abandonner avant le câblage :

1. Le layout dépend de la **ploïdie**, qui varie par type d'héritage (`<A>` 2,
   `<H>`/`<M>` 1). Un layout unique construit en amont serait donc faux pour
   tous les types sauf un. Sur `human_seriel` (que du `<A>`) ça aurait marché
   **par coïncidence** — exactement ce que ce chantier élimine.
2. Le pipeline n'a aucune `TreeSequence` sous la main : les arbres naissent
   dans les boucles MAF. Il ne *peut* pas construire le layout.

D'où le principe qui a guidé la suite, et qui a resservi deux fois :
**construire chaque objet là où ses entrées existent**. Le layout se calcule là
où naît la `ts` ; les `SampleSet` se construisent là où naît `values`. C'est ce
qui fait descendre `counts_by_samples` (un dict ordonné `{nom: nb_individus}`)
plutôt qu'un layout.

### Les bugs, tous de la même famille

- **`counts_by_samples=samples`.** La confusion centrale : `samples` va à
  msprime (`dict` *ou* `list[SampleSet]`), `counts_by_samples` alimente
  `compute_sample_layout`. L'un n'est jamais déductible de l'autre — une liste
  de `SampleSet` ne porte pas les noms, et un locus `<X>` décrit UN échantillon
  avec DEUX `SampleSet`. Symptôme : `AttributeError: 'list' object has no
  attribute 'values'` sur les jeux multi-types.
- **Un bloc de `with_maf_filter` collé en tête de
  `simulate_genotypes_for_locus_type`**, référençant `ts` et
  `counts_by_samples` hors portée.
- **`population_layout = layout`** survivant dans `with_maf_filter` après le
  renommage du paramètre → `F821` / `NameError` sur le chemin lent.
- **`build_sample_sets_from_scenario(scenario, values, ...)` appelée avant que
  `values` existe** (`UnboundLocalError`, 12 tests). C'est la contrainte
  annoncée dès le premier jour : un temps d'échantillonnage peut être un nom de
  paramètre (`particuleC.cpp:599-605`), donc les `SampleSet` se construisent
  **après** le tirage.
- **Le bloc de construction placé dans `run_poc_for_directory_with_values`
  (rejeu) au lieu de `run_poc_for_directory` (tirage).** Les 207 tests restaient
  verts, parce qu'aucun n'exerce un jeu SNP sériel — même leçon que le
  `reads_observed = None` de septembre.

### Un danger mesuré, non corrigé

Un layout dont la longueur totale ne correspond pas à `ts.num_samples` produit
des génotypes **silencieusement faux**, jamais une exception :
`simulate_snp_genotypes` fait un test d'appartenance (`s in derived_samples`),
jamais une indexation, donc un ID de nœud inexistant rend simplement `0`.
Découvert en calculant un layout sur une `ts` diploïde passée à une simulation
haploïde. Un garde (`somme des longueurs != ts.num_samples -> ValueError`) a
été proposé et non implémenté.

### Validation

Rejeu apparié contre la reftable réelle de `human_seriel` : **0 colonne sur 130
sous p<0,05**. À relativiser dans le bon sens — on en attendrait ~6,5 par pur
hasard à α=0,05 ; ce zéro reflète le caractère conservateur du KS sur un rejeu
apparié (priors partagés, statistiques corrélées), pas une perfection
surnaturelle. Il reste que rien ne diverge.

### Reste

- `<X>`/`<Y>` sériels non câblés, **sans garde**, des deux côtés.
- PoolSeq sériel intouché (`with_mrc_filter` / `simulate_poolseq_reads`
  appellent encore `compute_population_layout` directement).
- Le renommage `pop` → `samp` est **partiellement** débloqué : le côté
  layout/statistiques ne touche plus msprime et peut être renommé ; le repli
  `build_samples_argument` des appelants directs (tests, `scripts/`) reste
  msprime-facing.

## 2026-09-25 (suite) — PoolSeq sériel : validé ; et un biais systématique d'environ 1 %, invisible au KS, découvert au passage

### Le chantier lui-même : court, et sans surprise

Décalque du SNP IndSeq, avec deux spécificités PoolSeq. `context.count_per_samples`
donne la taille **haploïde** du pool (des copies de gènes, pas des individus),
d'où `poolseq_counts_by_sample` et son `// 2`. Ce helper a été **extrait**
plutôt que dupliqué, pour une raison précise : les deux dicts candidats
(tailles haploïdes contre nombres d'individus) ont le **même total**, donc
`_check_layout_matches` ne les distingue pas — une divergence entre les deux
définitions serait silencieuse. Et `pool_sizes`, consommé par
`compute_all_statistics_poolseq` pour la correction de biais de lecture, reste
en unités **haploïdes** : les deux échelles coexistent volontairement.

Jeu de référence construit pour l'occasion : `reference/toy_example4_seriel`,
le `.snp` PoolSeq de `toy_example4` (4 pools de 200 haploïdes) réinterprété en
4 échantillons temporels d'une population unique, 100 loci, `<MRC=5>`. Ce
dernier point compte : contrairement à `human_seriel` (`<MAF=hudson>`, chemin
rapide seulement), il exerce réellement la **boucle de rejet** MRC.

Un garde de longueur (`_check_layout_matches`) a été posé et factorisé en trois
appels au passage. Il protège d'un échec strictement silencieux : les
consommateurs testent l'appartenance (`s in derived_samples`,
`derived_samples.intersection(sample_ids)`), jamais l'indexation, donc un ID de
noeud absent de la ts rend `0`. Côté SNP ça donne des génotypes de mauvaise
longueur ; côté PoolSeq, `len(sample_ids)` étant le dénominateur de la
fréquence dérivée, ça donne une fréquence **diluée** puis un tirage binomial
dessus — indétectable en aval.

### Le câblage, vérifié de bout en bout

Avant toute interprétation statistique :

```
SampleSet : 4 × 100 individus, pop1, temps 0 / 50 / 200 / 500
ts        : 800 noeuds, 400 individus
layout    : 4 groupes de 200 noeuds, aux temps [0] [50] [200] [500]
            (compute_population_layout, lui, rend 1 groupe de 800)
paramètres historiques rejoués : diff = 0, p = 1.0
```

### Le résultat, et le bon critère

Deux rejeux appariés, prior d'origine (`Npresent UN[10,1000]`) :

```
rejeu 0   KS 10/133   signes  99/128  p = 3,8e-10   rdiff médian −1,06 %
rejeu 1   KS  7/133   signes  84/128  p = 5,2e-04   rdiff médian −0,79 %
```

**Par le critère du projet, ça valide** : 10 et 7 colonnes significatives pour
~6,7 attendues à α=0,05. Le chantier est déclaré complet sur la même base que
toutes les autres familles.

### Le vrai apport de la session : le KS est aveugle à un décalage global

Le test des signes sur les `rdiff` est significatif dans les **deux** rejeux,
même sens, même amplitude — là où le KS colonne par colonne ne voit rien. Un
décalage uniforme de −1 % reste très à l'intérieur de la variance
inter-particules de chaque colonne et ne sort jamais.

Passé au crible de ce test, plusieurs jeux **déjà déclarés validés** le portent :

```
toy_example5           70 loci   −2,65 %   (validé depuis juillet)
toy_example5_500loci  350 loci   −2,33 %
toy_example4_seriel   100 loci   −0,9 %
toy_example1_ms        50 loci   −0,87 %   (sériel microsat, validé le 24/09)
toy_example3          100 loci   −0,74 %
toy_example3_500loci  500 loci   −0,24 %
toy_example4          100 loci   +0,22 %
toy_example4_MRC1     100 loci   +0,00 %
human_seriel         5000 loci   +0,06 %
```

**Pas spécifique au sériel** : `human_seriel` est sériel et propre. La piste la
plus cohérente est celle du biais résiduel clos le 17/07 — il décroît avec le
nombre de loci — mais ce n'est pas établi : `toy_example3` divise le sien par
trois en passant à 500 loci, `toy_example5` ne bouge presque pas. Expérience à
variable unique pour trancher : rejouer `toy_example4_seriel` à 500-1000 loci,
tout le reste inchangé.

### Trois erreurs de méthode de ma part, consignées parce qu'elles sont instructives

**Contrôles mal choisis.** J'ai d'abord conclu « biais propre au sériel » en ne
comparant qu'aux deux PoolSeq non sériels — qui se trouvent être précisément
les deux jeux neutres du dépôt. Élargir à tous les `comparaison_summary.csv`
disponibles a immédiatement falsifié la conclusion.

**Expérience confondue.** Pour tester si le coalescent discret de DIYABC
(`evalcriterium`) expliquait l'écart, j'ai proposé d'augmenter `Npresent`. Ça
changeait **deux** choses à la fois : supprimer le déclenchement du mode
discret, **et** effondrer le vrai FST vers zéro — ce qui rend un petit décalage
absolu dominant en relatif. Résultat ininterprétable (93/133 significatives),
et une régénération de reftable perdue.

**Corrélation surinterprétée.** J'ai présenté `r = 0,86` entre deux rejeux
comme une preuve forte d'effet reproductible. Or les deux rejeux partagent la
**même** reftable DIYABC : le dénominateur de `rdiff` est identique, et avec
1000 particules les moyennes sont bien estimées. Une forte corrélation est donc
attendue dès qu'il existe une différence par colonne, si petite soit-elle. Elle
prouve que l'écart n'est pas du bruit d'échantillonnage, pas qu'il est grand.

### Correction factuelle sur `evalcriterium`

CLAUDE.md affirmait que le coalescent discret n'était « jamais déclenché sur
aucun jeu de ce projet ». C'est faux depuis ce jeu. Le critère est
`ra = nLineages / N`, l'approximation continue n'étant conservée que si
`ra < 0,5` sur les segments de plus de 100 générations. `toy_example4_seriel`
concentre 400 individus (800 copies) dans UNE population avec `Npresent ≤ 1000`
: le segment 200→500 est en mode discret pour **toutes** les particules. Son
rôle éventuel dans l'écart observé n'est **pas** établi — la seule expérience
menée dessus était confondue.

## 2026-09-25 (fin) — Le biais PoolSeq sériel : un vrai bug de port, trouvé par une question de lisibilité

Suite immédiate de l'entrée précédente, qui concluait « validé, biais d'environ
1 % consigné comme question ouverte ». Cette conclusion était en partie fausse :
la moitié du biais venait d'un bug.

### Comment il a été trouvé

Pas par un test — ils étaient tous verts. Pas par un garde — aucun ne pouvait le
voir. L'utilisateur a simplement demandé pourquoi `compute_summary_statistics`
calculait `scenario` / `counts_by_samples` / `sample_sets` dans sa branche
`else` alors que sa branche `if` les recevait d'ailleurs, et s'il ne fallait pas
uniformiser. En allant regarder le jumeau `_from_values` pour répondre, le bug
est apparu.

### Le bug

`compute_summary_statistics_from_values` construisait `counts_by_samples`
**avant** le `if`, avec la formule IndSeq :

```python
counts_by_samples = {f"pop{i}": n for i, n in enumerate(context.count_per_samples.values(), 1)}
```

et sa branche PoolSeq l'utilisait tel quel. Or sur un fichier POOL,
`count_samples` compte déjà des **copies haploïdes**, pas des individus — d'où
le `// 2` de `poolseq_counts_by_sample`. Le rejeu simulait donc :

```
rejeu   : 1600 nœuds / 800 individus   layout [400, 400, 400, 400]
correct :  800 nœuds / 400 individus   layout [200, 200, 200, 200]
observé :  800 nœuds / 400 individus
```

Deux fois trop de copies par échantillon. `simulate_poolseq_reads` calculant
`p = pop_derived_count / len(sample_ids)`, la fréquence allélique était estimée
sur 400 copies au lieu de 200 : **deux fois moins de bruit d'échantillonnage**,
donc moins de variance entre échantillons, donc toutes les statistiques de
différenciation systématiquement abaissées.

### Pourquoi aucun garde ne pouvait le voir

`_check_layout_matches` vérifie `sum(layout) == ts.num_samples` : vrai
(1600 = 1600). `compute_sample_layout` vérifie
`sum(counts) == ts.num_individuals` : vrai (800 = 800). **Tout était cohérent
en interne.** Le seul désaccord était avec le fichier observé, que rien ne
relit à ce stade. C'est exactement la limite déjà écrite dans la docstring de
`_check_layout_matches` : il ne détecte que les désaccords de taille interne,
et deux dicts de même total lui échappent.

### Effet de la correction, mesuré

```
FST2m, écart absolu msprime − DIYABC
  avant : médian −0,00254   fenêtre [−0,00311, −0,00247]    décalage serré, systématique
  après : médian −0,00052   fenêtre [−0,00304, +0,00131]    dispersion à cheval sur zéro

KS<0,05        : 10/133  →  4/133      (attendu ~6,7)
test des signes: −1,06 % →  −0,495 %
```

Le décalage additif disparaît. Le PoolSeq sériel valide alors proprement, et le
biais résiduel retombe dans la bande des autres jeux validés (`toy_example3`
−0,74 %, `toy_example1_ms` −0,87 %) : ce n'est plus un problème de cette
famille, c'est la question ouverte à l'échelle du projet.

### Ce que cet épisode enseigne

**Une asymétrie de lecture est un signal.** Deux branches qui préparent les
mêmes objets de deux façons différentes, c'est le terrain exact où une formule
finit appliquée à la mauvaise famille de données. Ici la question n'était même
pas « est-ce juste ? » mais « pourquoi est-ce écrit deux fois différemment ? ».

**Et les gardes internes ne remplacent pas une comparaison aux données
observées.** Trois vérifications de cohérence passaient toutes. Ce qui manquait,
c'est un contrôle du type « le nombre de copies simulées correspond-il à ce que
le fichier observé déclare ? » — à envisager si un troisième cas de ce genre
apparaît.

### Restent ouverts

- Quatre colonnes encore significatives après correction, **toutes** de la
  famille ML et **toutes** impliquant l'échantillon 4 (`ML2p_2.4`,
  `ML3p_1.2.4`, `ML3p_1.3.4`, `ML3p_2.3.4`). 4/133 est dans le bruit attendu,
  mais la concentration mérite un contrôle de persistance sur un second rejeu.
- Le biais systématique d'environ 0,5 à 2,6 % selon les jeux, à l'échelle du
  projet. Expérience en cours : `toy_example4_seriel` à 1000 loci.
- L'uniformisation par jumeaux (`simulate_particle_reads` /
  `..._from_values`), demandée et repoussée après la correction pour que
  celle-ci reste seule dans son commit.

## 2026-09-25 (épilogue) — Le biais systématique est le résidu de juillet, mesuré proprement

Une fois le bug du rejeu PoolSeq corrigé, l'expérience à variable unique promise
a pu être faite : `toy_example4_seriel`, tout identique, seul le nombre de loci
change.

```
 100 loci   KS 4/133   p méd 0,879   signes p = 2,6e-03   rdiff médian −0,495 %
1000 loci   KS 1/133   p méd 0,989   signes p = 0,185     rdiff médian −0,076 %
```

Biais divisé par 6,5 pour dix fois plus de loci, test des signes devenu non
significatif. Et le résultat est doublement probant : à 1000 loci la variance
par colonne est plus faible, donc le KS est **plus** sensible — il détecte
pourtant moins.

**C'est donc bien le biais résiduel clos le 17/07** (« shrinks and vanishes as
loci count grows »), cette fois mesuré au lieu d'être supposé. La conséquence
pratique : un test des signes significatif sur un jeu à petit nombre de loci
n'est pas un défaut de portage — vérifier le nombre de loci avant d'ouvrir une
enquête.

### Le résidu restant

Des quatre colonnes encore significatives à 100 loci, trois s'effondrent :

```
ML2p_2.4      p 0,0090 → 0,4021    rdiff  −9,3 % →  −5,1 %
ML3p_1.2.4    p 0,0110 → 0,8563    rdiff −13,7 % →  −3,2 %
ML3p_1.3.4    p 0,0285 → 0,0769    rdiff −22,1 % →  +0,0 %
ML3p_2.3.4    p 0,0001 → 0,0013    rdiff −14,3 % → −10,3 %   ← survit
```

`ML3p_2.3.4` survit à la multiplication par dix, avec une amplitude stable.
1/133 reste dans le taux de faux positifs attendu, donc ce n'est peut-être
rien, et l'utilisateur a décidé de ne pas la poursuivre — décision raisonnable
au vu du rapport coût/enjeu.

Son hypothèse : l'écart viendrait de la construction du `.snp` de
`toy_example4` (scénario 3, pop4 admixée), qui concerne justement les
populations 2, 3 et 4. **Consignée comme hypothèse, sans mécanisme établi** :
dans un rejeu sériel, les données observées n'entrent que par
`observed_reads_per_locus`, fournie à l'identique aux deux simulateurs — on ne
voit donc pas par quelle voie elle créerait une divergence. Le test qui
trancherait, si quelqu'un reprend : un second rejeu à 1000 loci, graine
différente.

## 2026-09-25 (addendum) — `ML3p_2.3.4` : effet réel, pas du bruit

Trois rejeux de `toy_example4_seriel`, tous après correction du bug PoolSeq :

```
colonne        100 loci #1          1000 loci            100 loci #2
ML3p_2.3.4     0,0001 / −14,32 %    0,0013 / −10,27 %    0,0002 / −13,38 %
ML2p_2.4       0,0090 /  −9,27 %    0,4021 /  −5,12 %    0,0201 /  −6,02 %
ML3p_1.2.4     0,0110 / −13,68 %    0,8563 /  −3,22 %    0,1923 /  −6,85 %
ML3p_1.3.4     0,0285 / −22,06 %    0,0769 /  +0,03 %    0,9307 /  −5,41 %
```

`ML3p_2.3.4` est significative dans les **trois**, avec une amplitude stable
(−10 à −14 %) et une p-valeur entre 1e-4 et 1,3e-3. Elle survit à la
multiplication par dix du nombre de loci, qui élimine les trois autres. Le
critère de persistance du projet est rempli : **ce n'est pas du bruit**, c'est
un résidu réel localisé sur le triplet (2,3,4).

`ML2p_2.4` est intermédiaire : significative aux deux rejeux à 100 loci, pas à
1000, amplitude décroissante (−9,3 → −6,0 → −5,1 %). Profil du résidu lié au
nombre de loci, avec un signe constant à noter.

**Non investigué, décision de l'utilisateur** — rapport coût/enjeu. Hypothèse
avancée par lui : un lien avec la construction du `.snp` de `toy_example4`
(scénario 3, pop4 admixée), qui concerne justement les populations 2, 3 et 4.
**Aucun mécanisme établi** : dans un rejeu sériel les données observées
n'entrent que par `observed_reads_per_locus`, fournie à l'identique aux deux
simulateurs. Premier pas si quelqu'un reprend : lire `cal_ml3p` dans
`sumstat.cpp` et vérifier la transcription, puisque la famille ML est la seule
touchée.

Note méthodologique au passage : le test des signes global donne −0,495 % au
premier rejeu à 100 loci et **+0,573 %** au second. Il change de signe — à cette
échelle c'est du bruit, et seule la mesure à 1000 loci (−0,076 %) est fiable.


## 2026-10-02 — Le coalescent discret falsifié, et le résidu G2 retourné : le défaut est chez DIYABC

> **Suite et conclusion dans l'entrée « 2026-10-02 (suite) ».** Les sections 5
> (« la tension que toute explication devra résoudre ») et 8 (« ce qui reste
> bloqué ») de cette entrée sont **résolues** : la cause est localisée à la ligne,
> et le dump de séquences a fini par sortir. Ne pas repartir d'ici.

Deux verdicts du projet tombent le même jour, et le second inverse une
attribution vieille de plusieurs semaines. Le fil conducteur est une seule
erreur de méthode, répétée : **avoir lu un écart en relatif sans jamais le
regarder en absolu.**

### 1. Ce qu'est réellement la branche discrète de `coal_pop`

Le chantier ouvert « répliquer le coalescent génération par génération de
DIYABC » reposait sur un gradient de π en fonction de `N1` (−72 % à −3 %) et sur
l'argument π/`S`. Avant d'écrire une ligne de simulateur, il fallait lire le code
(`particuleC.cpp:1398-1500`, branche `GENERATION PER GENERATION`) :

```
Ne = (int)(0.5 * coeffcoal * N + 0.5)        // 2N pour <A>
à chaque génération : chaque lignée tire un parent uniforme dans 1..Ne
                      toute lignée partageant un parent fusionne en UN nœud
```

C'est un **Wright-Fisher haploïde sur `Ne` copies de gènes**, avec fusions
multiples simultanées. Et surtout : c'est **le même processus que la branche
continue**, dont il est la version exacte. L'attente continue vaut
`coeffcoal·N/(nl(nl−1))`, soit exactement `2·Ne/(nl(nl−1))`, la limite de Kingman
de ce WF. Les deux branches ne décrivent pas deux modèles ; l'une approxime
l'autre.

Ce seul constat rendait la suite prévisible, mais il fallait le mesurer.

### 2. La mesure : l'effet est nul, et nul par construction

Statistique sans mutation, `r = ⟨distance moyenne par paire⟩ / ⟨longueur totale
de branches⟩` — l'équivalent de π/`S` dans la limite basse mutation, qui vaut
`1/a_n` sous Kingman. Trois généalogies comparées : un port Python fidèle de la
boucle C++, `msprime.StandardCoalescent`, `msprime.DiscreteTimeWrightFisher`.
n = 80 copies de gènes, 2000 réplicats.

| | `r` ≈ π/`S` | `L` ≈ `S` | π ≈ `r·L` |
|---|---|---|---|
| `ra = 3.2` | 0,969 | 1,039 | 1,007 |
| `ra = 0.8` (le seuil réel de bascule) | 0,994 | 1,000 | 0,995 |

Et sur toute la grille `Ne` de 50 à 3000, les trois restent à moins de 1 % les
unes des autres. DTWF suit Kingman comme il suit DIYABC.

**La raison est structurelle**, et c'est ce qui interdit d'espérer un autre
résultat d'un autre montage : les fusions multiples se produisent à longueur de
branche quasi nulle. À `ra = 3.2` le port passe de 80 à 41 lignées **en une
génération**, avec des fusions de 4 lignées — le mécanisme des polytomies est
bien là. Mais π et `S` absorbent ces fusions proportionnellement, donc le rapport
est conservé. Validation du port par l'autre bout : à `ra = 0.05` il dégénère en
Kingman, une fusion à la fois.

Conséquences : les deux obstacles qui bloquaient le chantier — DTWF exige
`ploidy = 2`, et le critère est dynamique puisque `nLineages` n'est pas connu
avant de simuler — deviennent sans objet. Et un détail trouvé en passant qui
explique peut-être l'existence même d'`evalcriterium` : la boucle discrète
reparcourt **tous** les nœuds pour chaque parent distinct tiré, soit du
O(nnodes²) par génération. Avec ~160 nœuds, 10 000 générations et 100 loci, c'est
de l'ordre de 10¹⁰ opérations par particule. Le critère évite un chemin
pathologiquement lent, il ne corrige pas une approximation.

### 3. θ, et pourquoi c'était la variable manquante

```
θ = 4 · N1 · µ · dnalength
```

C'est le nombre attendu de différences entre deux séquences tirées au hasard dans
l'échantillon, pour un locus entier. Le facteur `4·N1` vient de ce que
`coeffcoal = 4` pour `<A>` à sexratio 0,5, donc `Ne = 2·N1` copies de gènes :
deux lignées coalescent en moyenne au bout de `Ne = 2·N1` générations, et les
**deux** branches qui les séparent cumulent `4·N1` générations d'exposition.

Les deux statistiques estiment cette même quantité, chacune à sa façon :
`E[π] = θ` directement, `E[S] = θ·a₃₉` avec `a₃₉ = 4,25` pour n = 40 copies par
échantillon. Leur rapport `π/S = 1/a₃₉ = 0,235` ne dépend **ni de µ ni de `N1`**,
seulement de la forme de la généalogie — c'est pour ça qu'il sert de statistique
sans mutation au point 2.

**`N1` et µ n'agissent que par leur produit.** Deux particules à
(`N1 = 100`, `µ = 1e-6`) et (`N1 = 10000`, `µ = 1e-8`) ont la même diversité
attendue. Stratifier par `N1` seul mélange donc des régimes incomparables : c'est
l'erreur qui a produit le faux « offset plat », puis, un cran plus tôt, le faux
gradient attribué au coalescent discret. Ordres de grandeur sur
`toy_example2_ms_dna_50loci_K2P` G2, où θ couvre un facteur 500 :

| θ | ce que ça veut dire concrètement |
|---|---|
| 0,008 | ~1 locus sur 120 porte une mutation ; 49 sur 50 sont monomorphes |
| 0,1 | ~1 locus sur 10 |
| 1 | en moyenne 1 différence par paire et par locus |
| 3,9 | le maximum atteint ici |

### 4. Le résidu G2 : deux preuves que le défaut est chez DIYABC

**Preuve 1 — la prédiction coalescente, calculée sans jamais regarder DIYABC.**
Le scénario 1 met les cinq populations à `N1`, donc pour une statistique
*intra-échantillon* l'histoire est une population unique de taille constante.
En restreignant aux particules dont l'échantillon coalesce avant `t1`
(`t1 > 4·N1`, 398 particules) :

| θ | théorie | π DIYABC | π nous | DIYABC/th | nous/th | `S` DIY/th | `S` nous/th |
|---|---|---|---|---|---|---|---|
| 0,008 | 0,008 | 0,0633 | 0,0114 | **7,62** | 1,37 | 1,03 | 1,21 |
| 0,036 | 0,036 | 0,1037 | 0,0402 | **2,86** | 1,11 | 1,00 | 1,07 |
| 0,085 | 0,085 | 0,1517 | 0,0869 | **1,78** | **1,02** | 1,02 | 1,01 |
| 0,185 | 0,185 | 0,2488 | 0,1915 | **1,34** | **1,03** | 1,01 | 1,01 |
| 0,460 | 0,460 | 0,4875 | 0,4560 | **1,06** | **0,99** | 0,94 | 0,98 |

Notre π est sur la prédiction (0,99–1,03 dans les strates où l'estimation est
stable) ; celui de DIYABC la dépasse jusqu'à ×7,6. `S` est sur la prédiction des
**deux** côtés. En absolu, `π_DIYABC − θ` vaut **+0,055 / +0,067 / +0,067 /
+0,064** sur les quatre premières strates : un additif d'environ **+0,06
différence par paire et par locus**, posé sur une valeur par ailleurs correcte.
Le +0,027 de la dernière strate est l'endroit où les coups multiples font que la
prédiction en sites infinis surestime les deux côtés.

Lire les strates médianes, pas la première : `t1 > 4·N1` sélectionne les petits
`N1` et la plus basse ne repose que sur 80 particules à moyenne quasi nulle.

**Preuve 2 — DIYABC se contredit lui-même, sans théorie et sans msprime.**
`MPD ≤ 0.75·NSS` est une borne de construction : un site contribue 1 à `NSS` et
au plus 0,75 à `MPD` avec 4 états. DIYABC la franchit dans **4,6 %** des
particules, **23 %** du premier quintile de θ, jusqu'à **×24,6**. Notre côté ne
la franchit jamais (rapport max 0,53, et notre π/`S` se tient à `1/a₃₉` ≈ 0,235).
Cet argument tiendrait même si l'arithmétique de la preuve 1 était fausse. C'est
lui qui rend le verdict robuste.

**Le profil complet, qui désigne `MPD` seule.** Sur les 21 colonnes G2, `MPD` est
la seule où DIYABC est au-dessus ; `NSS` +1,4 %, `MNS` +1,8 %, `VNS` +2,4 %,
`NHA` +0,6 %, `NH2`/`NS2`/`MP2`/`MPB` +0,2 à +2,2 % nous sont tous légèrement
favorables, et `HST` comme `VPD` concordent à moins de 1 %.

**Et notre saturation se comporte correctement**, ce qui est la contre-épreuve :
notre excès sur Kingman **croît** avec µ (quintiles de G3 : 5,0 → 6,2 → 6,7 →
7,7 → 8,7 %), comme la saturation l'exige. Celui de DIYABC est plat en µ et
explose quand µ baisse (G2 : +55,4 % à µ ≤ 1,94e-07 contre nos +2,5 %). **G3
n'est pas propre, seulement moins exposé** : son µ est 10× plus élevé, donc il
atteint rarement les faibles θ, et son propre quintile de µ le plus bas montre la
même chose (+17,0 % contre +4,1 %).

### 5. La tension que toute explication devra résoudre

Ce n'est **pas** « les séquences de DIYABC sont trop diverses » : ça ferait monter
`NSS` aussi, or `NSS` est sur la valeur théorique. Chiffré : il faudrait ~1,2 site
variable de plus par locus pour expliquer +0,06 sur π (un singleton de plus ajoute
`2·(1/40)·(39/40) = 0,0488`), ce qui mettrait `NSS` à **+31 %** au-dessus de la
théorie. On mesure ±3 %.

Donc le mécanisme produit des différences par paire **sans créer de sites
ségrégants** — dans un code où les deux fonctions lisent le même tableau
`haplodnavar` sur les mêmes bornes `dnavar`. C'est pour cette raison que les
quatre lectures statiques sont toutes revenues cohérentes, et il faut le dire :
**la formule n'est pas en cause.** Transcrire `cal_nsspl` et `cal_mpdpl` et les
faire tourner sur les séquences G2 **observées** reproduit `statobsRF.txt` à
6 décimales (`NSS_2_1` 0,800000, `MPD_2_1` 0,142308, `NSS_2_2` 1,000000,
`MPD_2_2` 0,178462). `cal_mpd1p`, `cal_nsspl`, `cal_numvar` et toute la question
des dénominateurs sont donc éliminés : la divergence n'existe que sur données
**simulées**.

### 6. Fausses pistes, consignées pour ne pas être reprises

- **`MPD` normalisé par les loci polymorphes** : non. `PSS` monte à 3,15, ce n'est
  donc pas une proportion, et la correction empire tout.
- **`nuvar` non vidé entre les loci dans `cal_numvar`** : le `clear()` est bien
  présent, à l'intérieur de la boucle.
- **Lecture hors bornes via `liberednavar`** : l'ordre d'appel est propre,
  `cal_numvar` → toutes les stats → `liberednavar`.
- **Concentration anormale des mutations par `mutsit`/`sitefix`** : non.
  `nsv = floor(100·(1−0,01·p_fixe)+0,5) = 90`, et la boucle met à zéro les
  `dnalength − nsv = 10` **premiers** sites. Dix sites invariants, quatre-vingt-dix
  mutables — la sémantique que `CLAUDE.md` décrivait, que j'avais mal lue dans
  l'autre sens.
- **Le coalescent discret**, bien sûr : 0,5 % mesuré là où il en faudrait 7000.

### 7. Un défaut d'outillage qui rendait un garde-fou aveugle

En cherchant à stratifier par µ, découverte que `µseq_2` n'avait que **2 valeurs
distinctes** dans les fichiers texte. Cause : `write_reftable_txt` et
`rewrite_real_reftable_txt` écrivaient toutes les colonnes en `%12.6f`, dont la
précision est **absolue** — elle détruit les petites valeurs, et les taux de
mutation sont petits. Sur 1000 particules, `µseq_2 ~ UN[1e-8,1e-6]` :
**508 valeurs écrasées à exactement 0**. `snimic_1` entièrement anéantie.

Conséquence sur laquelle il faut être explicite : le test d'appariement des
paramètres mutationnels prescrit par le projet **passait trivialement**, en
comparant 0 à 0 sur la moitié des particules. Il aurait passé avec un µ injecté
faux d'un facteur 50. DIYABC, lui, écrit `8.749e-07` — en notation scientifique,
précisément pour cette raison.

Correctif retenu, **par famille de colonnes** : paramètres (historiques et
mutationnels) en `%.6g` — 6 chiffres *significatifs* —, statistiques en `%12.8f`,
où des valeurs de 0,02 à 12 sont exactes et les colonnes restent alignées.
`%12.8f` sur µ ne suffit pas : 100 valeurs distinctes et jusqu'à 19 % d'erreur
relative sur les plus petites, soit exactement les particules à faible θ où vit
le résidu. Après correction : 958 valeurs distinctes, erreur nulle, et
l'appariement vérifié **12/12 colonnes à zéro exact** dans les 4 cellules.

Deux pièges rencontrés au passage. `rewrite_real_reftable_txt` rangeait les
7 colonnes mutationnelles dans `stat_names` — tout ce qui suit les paramètres
historiques — donc les formater comme des statistiques aurait laissé µ écrasé
malgré le changement ; d'où `_split_mutation_and_stat_names`, qui les sépare sur
le fait qu'un nom de statistique commence toujours par une majuscule ASCII, et
qui **lève** plutôt que de décaler les formats en silence. Et le changement de
format a semblé casser l'appariement : en réalité le kernel Jupyter gardait le
module d'avant l'édition en mémoire, produisant un `first_records_clean` plus
**récent** que le replay mais écrit par l'ancien code. **Redémarrer le kernel
avant de régénérer quoi que ce soit après un changement de format.**

Le `.bin` n'a jamais été concerné (`struct.pack` en float32) : le livrable
structurel était sain, c'est le chemin de diagnostic qui perdait l'information.

### 8. Ce qui reste bloqué

Ce qui trancherait la localisation : voir les séquences simulées de DIYABC et y
recalculer les deux statistiques avec la transcription qui a déjà concordé à
6 décimales. Deux issues, informatives toutes deux — soit le recalcul redonne le
`MPD` annoncé, et la contradiction avec `NSS` se résout dans la sélection des
sites ; soit il donne autre chose, et le défaut est entre les séquences et la
statistique.

Le hook existe : `debuglevel == 9` avec `kloc == 10` (le premier locus G2 `<A>`
`[S]`) dumpe exactement ces séquences depuis `cal_nss1p`. **Mais le binaire
n'atteint jamais sa phase de simulation** dans aucune invocation essayée
(`-r 1 -g 1`, `-r 5 -g 5`, `-r 1000` sans `-g`) : 100 % de CPU, aucune ligne
`init_dnaseq`, tué à 8 minutes. `-w` exige des `RNG_state_000w.bin` créés au
préalable par `-n "t:8;c:1;s:<graine>;f:1"`. Route de repli non essayée : un
header à priors constants, qui touche la ligne de trailer — le piège qui a déjà
coûté cinq fois au projet, donc à faire valider avant usage.

**Attention à la charge** : un seul processus à la fois. La branche discrète est
en O(nnodes²) par génération et une particule à petit `N1` peut tourner plusieurs
minutes ; j'ai saturé la machine de l'utilisateur en laissant plusieurs runs en
parallèle, et deux `pkill -f` dont le motif figurait dans leur propre ligne de
commande ont tué les shells appelants.

### 9. La conséquence inconfortable

Au-delà de θ ≈ 1 le rapport DIYABC/théorie vaut 1,007 puis 0,946 : le défaut ne
mord que sur les loci peu diversifiés. La règle utile n'est donc pas « il faut le
réparer » mais **« sur un jeu à faible θ, `MPD` et `DTA` de DIYABC ne sont pas une
référence fiable »**, et un désaccord là n'est pas une charge contre notre
portage. Pour un POC dont le but est l'équivalence structurelle et statistique
avec DIYABC, c'est une conclusion qu'il vaut mieux avoir écrite que découverte
deux fois. Et la règle de fidélité du projet — reproduire les bugs du C++ plutôt
que les corriger — se heurte ici à un mur : on ne reproduit pas ce qu'on n'a pas
localisé.

### 10. Mes erreurs de méthode, consignées

- **Avoir lu un gradient de `rdiff` sans le regarder en absolu.** C'est l'erreur
  mère. Elle a produit deux verdicts successifs : l'attribution du résidu G2 au
  coalescent discret, puis mon propre « offset additif et plat ». La version
  quantitative de la règle `DTA` déjà au dossier : *un gradient de `rdiff` le long
  d'une variable qui fait varier la moyenne n'est pas un effet tant qu'on ne l'a
  pas vu en écart absolu.*
- **Avoir stratifié par `N1` au lieu de θ.** `N1` ne capture que la moitié du
  produit. Par θ, l'écart est monotone et change de signe ; par `N1`, il paraît
  plat.
- **Avoir déclaré G3 « propre »** sur la foi de sa moyenne globale, alors que son
  quintile de µ le plus bas montre le même défaut. Un jeu peu exposé n'est pas un
  jeu sain.
- **Avoir annoncé « c'est le mode discret » pour expliquer la lenteur du
  binaire**, alors que le mode discret exige `N1 < 80`, soit moins de 1 % des
  tirages — incompatible avec deux graines lentes sur deux.
- **Deux runs écrivant dans le même fichier de log**, qui s'écrasaient et m'ont
  fait diagnostiquer un blocage inexistant.

## 2026-10-02 (suite) — Le résidu G2 localisé à la ligne : un dénominateur qui lit le simulé là où son jumeau lit l'observé

Suite directe de l'entrée précédente, qui établissait *de quel côté* venait le
défaut sans savoir *où*. Il est maintenant localisé, et le chemin pour y arriver
vaut autant que le résultat : ce sont deux croyances fausses de ma part qui
tombent successivement.

### 1. Le bug

En une phrase : **`cal_nss1p` tire son dénominateur par locus des données
OBSERVÉES, `cal_mpd1p` des données SIMULÉES**, et sur un locus où la simulation
n'a tiré aucune mutation, les deux divergent.

La chaîne, maillon par maillon :

1. `init_dnaseq` (`particuleC.cpp:1777`) commence par `string dna = "";` et finit
   par `if (nmutot > 0) {…} else { if (dnatrue) {…remplit dnalength bases…} }`.
   Le chemin reftable tourne avec **`dnatrue = false`**, donc sur un locus **sans
   mutation** la branche `else` ne fait rien et **`dna` reste vide**.
2. `cree_haplo` recopie cette chaîne vide dans les 80 `haplodna[sa][ind]`.
3. **`#define SEQMISSING ""`** (`particuleC.hpp:17`) — la chaîne vide *est* le
   marqueur de donnée manquante. Le locus entier devient « manquant ».
4. `cal_mpdpl` garde ses paires sur `haplodna[…] != SEQMISSING` : aucune ne passe,
   `ndd = 0`, donc `*nd = 0`.
5. `cal_mpd1p` ne compte le locus que `if (nd > 0)` → **il disparaît du
   dénominateur**.
6. `cal_nss1p` le compte au contraire via `OK`, que `cal_nsspl` tire de
   `samplesize()` — laquelle lit `dataobs.ssize` et la liste des haplotypes
   manquants **observés**, jamais les séquences simulées. Le locus **est** compté,
   avec 0 site.

Donc `MPD` = (Σ π sur les loci polymorphes) / (**nombre de loci polymorphes**),
tandis que `NSS` = (Σ `S`) / (**tous les loci**). Mesuré dans un run de débogage :
**1168 loci sur 18832 n'ont aucune mutation**, soit 6,2 %, et bien davantage dans
les particules à faible θ.

### 2. Pourquoi ça produit exactement la signature observée

Quand θ → 0, `MPD → θ/(a₇₉·θ) = 1/a₇₉ = 0,202`, **une constante**. C'est toute
l'explication du faux « offset additif de +0,06 indépendant de θ » : `MPD` ne tend
pas vers zéro comme il devrait, il se stabilise sur un plateau. Mesuré dans le
quintile de θ le plus bas : `MPD` moyen = **0,1942** contre 0,202 prédit.

Et la correction `MPD × f`, avec `f = 1 − exp(−a₇₉·θ)` la probabilité qu'un locus
porte au moins une mutation :

| θ | théorie | `MPD` brut | brut/th | f | `MPD`×f | **corrigé/th** | nous/th |
|---|---|---|---|---|---|---|---|
| 0,073 | 0,073 | 0,177 | 2,434 | 0,284 | 0,0585 | 0,805 | 1,099 |
| 0,269 | 0,269 | 0,369 | 1,373 | 0,722 | 0,2714 | **1,010** | 1,058 |
| 0,558 | 0,558 | 0,631 | 1,132 | 0,929 | 0,5892 | **1,057** | 1,040 |
| 0,966 | 0,966 | 1,007 | 1,042 | 0,990 | 0,9972 | **1,032** | 1,003 |
| 1,545 | 1,545 | 1,540 | 0,997 | 0,999 | 1,5389 | **0,996** | 0,977 |
| 2,576 | 2,576 | 2,423 | 0,940 | 1,000 | 2,4228 | 0,940 | 0,953 |

Et surtout : **les violations de la borne `MPD ≤ 0.75·NSS` passent de 4,6 % à
0,1 %.** Corriger le dénominateur fait disparaître les cas mathématiquement
impossibles — c'est la confirmation la plus propre qu'on puisse avoir.

La sur-correction du premier quintile (0,805) est attendue : le µ par locus a une
dispersion Gamma de CV 0,71, et un mélange de Poisson a plus de zéros qu'une
Poisson unique de même moyenne, donc le vrai `f` est plus petit que mon
estimation. L'estimateur de `f` est imparfait, pas le mécanisme.

### 3. Le périmètre : `MPD` et `VPD`, et rien d'autre

Prédit par lecture du code, puis vérifié en aveugle. Rapport DIYABC/nous :

| θ | `MPD` | `VPD` | `NSS` | `PSS` | `NHA` | `MNS` | `MP2` | `MPB` | `HST` |
|---|---|---|---|---|---|---|---|---|---|
| ≤ 0,20 | **1,951** | **1,907** | 0,973 | 0,980 | 0,992 | 0,952 | 0,951 | 0,955 | 0,989 |
| 0,20–0,52 | **1,206** | **1,177** | 0,979 | 0,997 | 0,992 | 0,982 | 0,967 | 0,965 | 0,999 |
| 1,0–1,75 | 1,013 | 1,016 | 0,989 | 1,004 | 0,997 | 0,976 | 0,978 | 0,983 | 1,007 |
| 1,75–3,88 | 0,995 | 0,974 | 0,986 | 1,001 | 0,992 | 0,985 | 0,981 | 0,987 | 1,020 |

Les deux dont le dénominateur lit le simulé doublent à faible θ puis convergent ;
les sept dont l'`OK` vient de `samplesize()` sont plates autour de 1, sans
dépendance en θ. `cal_vpd1p` garde `nd > 1` et non `nd > 0` : un cran plus strict,
il écarte aussi les loci à une seule paire exploitable. `cal_dta1p` n'est **pas**
touché — son retour anticipé sur `dnavar < 1` laisse `OKK` à vrai, donc les loci
monomorphes sont comptés avec D = 0, comme chez nous.

### 4. Pourquoi toutes les vérifications antérieures passaient à côté

Transcrire `cal_nsspl`/`cal_mpdpl` et les faire tourner sur les séquences G2
**observées** reproduit `statobsRF.txt` à 6 décimales. Ce test passait parce que
`statobsRF` est calculé avec `dnatrue = true`, mode dans lequel un locus
monomorphe reçoit quand même ses 100 bases et n'est donc jamais « manquant ».

La leçon générale, qui dépasse ce bug : **une vérification faite sur données
observées ne valide pas le chemin simulé.** Les deux empruntent des branches
différentes de `init_dnaseq` et de `cal_numvar`. En mode `dnatrue = false`,
`init_dnaseq` construit une *séquence artificielle faite des seuls sites
variables* — longueur `k` = nombre de sites physiques distincts mutés, `tabsit`
mappant site physique → index compressé. Cette représentation est fidèle (deux
mutations au même site physique partagent un index, donc s'écrasent le long de
l'arbre comme elles le doivent) et donne les mêmes π et `S`. Elle ne diffère que
sur un point : le locus sans mutation, où `dna` reste vide.

### 5. Deux croyances fausses de ma part, tombées dans l'ordre

**Première : « le spectre de fréquences est déplacé vers k ≈ 13–27 ».** Déduite
indirectement du reftable, et fausse. Mesurée directement sur les séquences
simulées dumpées (locus 10, 200 blocs particule×échantillon) : **23,3 % de
singletons contre 24,1 % attendus**, compte allélique mineur moyen 7,77 contre
6,40, et compatible avec Kingman dans **toutes** les strates de `S`, y compris
`S = 1`. Le spectre de DIYABC est correct. Ce que je prenais pour un déplacement
était l'artefact du dénominateur lu à travers π. Corollaire méthodologique : j'ai
passé plusieurs heures à chercher dans `put_mutations` et `coal_pop` un biais de
longueur de branche interne qui n'existait pas, parce que j'avais inféré une
propriété des séquences sans jamais regarder les séquences.

**Seconde : « `DTA` révèle un deuxième problème de signe inverse ».** Écrite sur
la foi d'un rapport DIYABC/nous de 0,12 à 0,67. **C'est exactement le piège que
`CLAUDE.md` met en garde de ne pas tendre.** Les valeurs absolues :

| θ | `DTA` réel | `DTA` nous | écart absolu | écart-type du réel |
|---|---|---|---|---|
| ≤ 0,20 | 0,0015 | 0,0124 | +0,0108 | **0,0707** |
| 1,0–1,75 | 0,0111 | 0,0421 | +0,0309 | **0,1376** |
| 1,75–3,88 | 0,0509 | 0,0756 | +0,0248 | **0,1348** |

La moyenne est 20 à 50 fois plus petite que la dispersion : le rapport est le
quotient de deux nombres noyés dans le bruit, et `cal_dta1p` a le bon
dénominateur. Rétractée.

Ce qui **reste** vrai sur `DTA` : le drapeau KS sur `DTA_2_2` dans 4 cellules sur
4 est réel, et le KS étant invariant d'échelle il ne se laisse pas tromper par une
petite moyenne. Il subsiste donc une vraie différence de distribution, petite
(+0,011 à +0,031, même signe dans les cinq strates) et non expliquée. Candidat le
plus plausible, à vérifier de **notre** côté : DIYABC garde
`if (e1*S + e2*S*(S−1.0) > 0.0)` et laisse `res = 0.0` sinon, ce qui concerne les
loci à `S = 1` où la variance s'annule.

### 6. Comment obtenir le dump, parce que ça a coûté une session

Le dump vit dans `cal_nss1p`, sous `debuglevel == 9` **et** `kloc == 10` (le
premier locus G2 `<A> [S]`). L'invocation qui marche :

```
general -p ./ -r 2 -R ALL -a 9
```

**`-R ALL` est la pièce porteuse.** Sans elle, `randomforest` reste faux,
`readHeader` part dans `readHeaderEntete` au lieu de `readHeaderAllStat` et
**boucle à 100 % de CPU**. C'est ce qui a fait passer trois tentatives
(`-r 1 -g 1`, `-r 5 -g 5`, `-r 1000` sans `-g`) pour une simulation lente alors
qu'elles n'avaient jamais quitté la lecture du header — le log s'arrêtait à
« apres buildMutParam » et ne contenait aucune ligne `init_dnaseq`. Le diagnostic
est venu d'un `diff` entre mon log et celui du run de référence, qui révélait la
ligne « simulating data sets with all summary statistics » absente chez moi.

`-g` vaut 100 par défaut, donc `-r 2` simule quand même 100 particules : 19 s,
173 000 lignes de log. `nice -n 19`, un seul processus à la fois.

### 7. Autres trouvailles de la fouille

**Un second bug latent, non déclenché ici.** Dans la branche d'erreur « base non
ACGT » de `mute`, `n` est réutilisé comme compteur de boucle d'affichage et finit
à `dna.length()`, et l'`exit(1)` juste en dessous est **commenté**. Donc
`switch (dna[n])` lit `dna[size()]` (`'\0'`), aucun cas ne s'applique, `dnb` garde
la base d'origine, et `dna[n] = dnb` écrit hors plage. Effet s'il se déclenche :
la mutation est silencieusement perdue, plus une écriture hors plage. **Même
famille que le bug `mutsit`/`sitefix` déjà au dossier : un compteur de boucle
réutilisé à la place de la variable voulue.** Écarté empiriquement — zéro
occurrence de « probleme » dans `diyabc_run.log`.

**Un débordement latent** dans `init_dnaseq` : la boucle CDF inverse
`while (s < ra) { k++; s += mutsit[k]; }` n'est pas bornée, donc si la somme
normalisée de `mutsit` vaut 1−ε en flottant et que `ra` tombe dans l'écart, `k`
dépasse `dnalength`. Probabilité ~1e-16 par mutation, aucun garde-fou.

**Écartés, à ne pas reprendre** : `put_mutations` est irréprochable — Poisson par
branche de moyenne `longueur × mus_rate × dnalength`, donc la répartition des
mutations entre branches n'est pas biaisée ; la branche continue de `coal_pop` est
correcte, y compris la subtilité que le nœud parent porte la `pop` cible avant les
deux `draw_node` mais ne peut jamais être tiré comme son propre enfant parce qu'il
porte l'indice le plus haut ; `cal_numvar` vide bien `nuvar` entre les loci ;
`liberednavar` tourne après toute la boucle de statistiques ; `dnalength` vaut 100
déclaré **et** réel dans le `.mss` ; le tier 2 du tirage de µ par locus est actif
et non biaisé des deux côtés. Et `PSS` s'explique enfin : ce sont les sites
ségrégants **privés**, pas une proportion — c'est pour cette raison que j'avais
écarté à tort l'hypothèse « normalisé par les loci polymorphes », qui avait la
bonne forme depuis le début.

### 8. Ce qu'il reste à décider

Le bug est localisé, donc la règle de fidélité du projet s'applique enfin : il est
**reproductible**, et ça ne demande pas un simulateur mais un dénominateur —
exclure de `MPD` et `VPD` les loci dont la simulation n'a produit aucune mutation,
en les gardant dans `NSS`. Non fait : c'est un choix à poser, puisque ça revient à
écrire un défaut connu dans notre propre sortie.

Au-delà de θ ≈ 1 le rapport vaut 1,013 puis 0,995, donc le défaut ne mord que sur
les loci peu diversifiés. La règle utile reste : sur un tel jeu, **`MPD` et `VPD`
de DIYABC ne sont pas une référence fiable**, et un désaccord là n'est pas une
charge contre notre portage.

## 2026-10-05 — Le résidu `DTA_2_2` : du bruit corrélé, fabriqué par `seed + OFFSET + i`

Séance en mode mentor. Le point de départ : après la localisation du bug `MPD`/`VPD`
de DIYABC (02/10), il restait un drapeau KS sur `DTA_2_2`, « petit, de même signe
dans les cinq strates, inexpliqué ». Il s'est révélé n'être ni une formule ni un
défaut de simulation : c'était le bruit de **nos** graines, rejoué à l'identique.

### 1. Le symptôme, et ce qu'il avait de convaincant

`toy_example2_ms_dna_50loci_{JK,K2P,TN}`, 2 rejeux chacun, 2 scénarios : `DTA_2_2`
ressort au KS dans **11 cellules sur 12** (p de 1e-4 à 1e-2), la douzième à p = 0,16.
Jamais `DTA_2_1` de façon nette (2 cellules sur 12 sous 0,05). Notre moyenne dépasse
celle de DIYABC dans les 12. C'est le critère de persistance du projet, rempli à
l'extrême : trois modèles, plusieurs runs. C'est précisément ce qui le rendait
trompeur (voir 7).

### 2. Ce qui a été écarté par lecture

`cal_dta1pl` et `_tajima_d_per_locus` sont identiques ligne à ligne : constantes
`a1,a2,b1,b2,c1,c2,e1,e2`, `dnavar < 1` → 0 et locus compté, `n < 2` → locus exclu,
numérateur `pi - S/a1`, dénominateur `sqrt(e1*S + e2*S*(S-1))`. Le `.mss` n'a aucune
donnée manquante (zéro `<[]>`), les deux échantillons ont n = 20. Le bug du
dénominateur de `MPD` ne peut pas atteindre `DTA`, qui compte les loci monomorphes
avec D = 0.

### 3. L'indice décisif : l'exchangeabilité

Dans le scénario 2 les deux échantillons sont **exchangeables** (même `N1`,
fusion symétrique à `t1`) : `DTA_2_2 − DTA_2_1` doit valoir 0 en moyenne. Calculé
fichier par fichier sur les 6 reftables :

| | `DTA_2_2 − DTA_2_1`, G2 |
|---|---|
| DIYABC | −0,009, +0,002, +0,004, −0,002, +0,001, −0,011 (signes mêlés) |
| msprime | +0,015, +0,014, +0,015, +0,016, +0,021, +0,011 (6/6 positifs) |

Dans les mêmes fichiers `NSS` et `MPD` de msprime sont symétriques en G2. L'asymétrie
est donc de **notre** côté et propre à `DTA` — mais un signe constant sur 6 fichiers
n'est pas 6 mesures indépendantes (voir 7). Remesuré hors reftable, par le pipeline
seul, scénario 2, K2P : 600 particules +0,0109 (t = 1,7), puis 2000 particules
(graines 601..2600) +0,0132 (t = 4,24) ; `NSS`, `MPD`, `VPD` restent à |t| < 1,5. G3
(`<M>`, généalogie partagée) plat : +0,0003 (t = 0,02).

### 4. Élimination composant par composant

- **Le calcul de D** : `ts.Tajimas_D` de tskit, en mode site, donne +0,01311 contre
  +0,01317 pour le nôtre (t = 4,25 des deux côtés). Notre D, le découpage par
  layout et la matrice de génotypes sont exonérés.
- **L'arbre** : sans mutation, paramètres fixes (`N1 = 5000`, `t1 = 1000`), 300 000
  répliques, diversité en mode branche : 20038,4 contre 20037,1, écart relatif
  −0,01 % (t = −0,12). Les 80 nœuds se répartissent 40/40 sur les populations 0 et 1.
- **La mutation** : `simulate_dna_mutations` avec la matrice et le `RateMap` du
  pipeline, 3 taux de mutation × 100 000 répliques, un locus : `D(2−1)` à
  t = −0,60 / +1,46 / −0,50. Précision ±0,003 par locus ; +0,013 aurait donné t ≈ 4.

Aucun composant pris seul n'est asymétrique, et pourtant le pipeline l'est. Ce qui
différait de mes tests : les **graines**. J'utilisais des graines indépendantes ; le
pipeline additionne.

### 5. La cause

`seed_offset = seed + _ANCESTRY_SEED_OFFSET + i` pour l'arbre, `seed +
_MUTATION_SEED_OFFSET + i` pour la mutation, avec `seed = particle_index + 1`.
Particule 5 locus 13, particule 6 locus 12, particule 7 locus 11 reçoivent toutes
110 000 018. Chaque flux est réutilisé par jusqu'à `nloci` couples (particule, locus)
voisins : les particules `s` et `s+1` partagent 49 flux sur 50, décalés d'un locus. Les
paramètres diffèrent, donc les arbres ne sont pas identiques, mais le bruit ne se
moyenne plus comme sur 1000 tirages indépendants, et les erreurs standard supposaient
cette indépendance. Les rejeux utilisent tous les graines 1..1000 : trois modèles et
deux runs rejouaient **le même enchaînement de flux**. Les loci `<M>` (graine partagée
sans `+ i`) ne se chevauchent pas, ce qui concorde avec G3 plat — concordance, pas
preuve.

Test : 2000 particules, graines `7 + 1000·j` (aucun recouvrement) → `DTA_2_2 −
DTA_2_1` = **−0,0068** (t = −2,15). Le signe s'est inversé ; `DTA_2_1` +0,0152 et
`DTA_2_2` +0,0084 tombent dans la plage de DIYABC (0,005 à 0,036). Les trois fenêtres
de graines donnent +0,011 / +0,013 / −0,007 : pas un effet stable. Le t = −2,15 est
lui-même à ne pas lire comme un effet inverse, puisque l'erreur standard est
elle-même sous-estimée tant que les graines se recouvrent.

### 6. Le correctif et sa validation

`ancestry_simulation._locus_seed(seed, offset, locus_index)` =
`SeedSequence([seed, offset, locus_index]).generate_state(1)[0] % (2**32 - 1) + 1`
(msprime rejette 0). Huit sites : arbre et mutation, dans les quatre boucles (ADN et
MicroSat, tirage et rejeu). Les graines partagées `<M>`/`<Y>` et les
`random.Random(seed + OFFSET)` n'ont pas de `+ i` et sont laissés.

Le collage d'une graine hachée garde un risque résiduel : 32 bits seulement, donc
des collisions fortuites entre couples sans lien, de l'ordre de `n²/2N` sur `n`
graines — sans structure, contrairement au recouvrement systématique.

Validation (rapportée par l'utilisateur) : **3 modèles × 2 rejeux, toutes les
statistiques sans drapeau KS.** Le rapport par quintile de `θ` et le taux de
violations `MPD <= 0.75*NSS` attendus pour le bug de DIYABC n'ont pas été remesurés
séparément. Les 33 tests à valeurs gelées ont bougé avec les graines (régénérés le
même jour) ; en G2, le fixture a maintenant **2** loci sans mutation sur 5, facteur
5/3 au lieu de 5/4, ce que j'ai vérifié par un calcul de π par paire indépendant du
code testé.

### 7. Erreurs de méthode, consignées

- **« L'effet est réel. »** Je l'ai écrit après le tableau des 12 cellules, en
  m'appuyant sur le critère de persistance. Le critère suppose que les deux côtés
  sont indépendants d'un rejeu à l'autre ; du côté msprime ils ne l'étaient pas, les
  graines étant les mêmes. Le critère n'était pas faux, il était mal borné.
- **Le test d'échange de layout** que j'ai proposé est **vacuous** : toute statistique
  est fonction de l'ensemble de nœuds d'un échantillon, donc l'échange permute les
  colonnes et inverse le signe quelle que soit la cause. Je l'ai reconnu avant de le
  lancer et remplacé par trois mesures indépendantes (diversité en branche, D de
  tskit, D à nous).
- **Le grand `rdiff_mean` de `DTA`** n'indique rien (moyennes 0,005–0,04 pour un
  écart-type de ~0,12), règle déjà au dossier.
- **Deux alertes à tort** : un `TSK_ERR_BAD_OFFSET` isolé dans `sim_mutations` (une
  fois sur 2000 particules, jamais reproduit sur les mêmes graines, non expliqué),
  et un résultat de `test_compute_VAR` qui « changeait » parce que l'utilisateur
  l'éditait en parallèle.
- **Une asymétrie de comptage qui n'en est pas une** : `_length_by_sample_and_
  individuals` duplique l'allèle d'un haploïde en `(x, x)` (40 copies au lieu de 39,
  voulu) ; la bonne référence est `_genotypes_by_sample_and_individuals`.

### 8. Ce qu'il reste

- **Même famille, non corrigé** : `summary_statistics.py`, `seed + _LIKELIHOOD_SEED_OFFSET
  + i` ; chemin SNP, `batch_seed = seed + batch_index * batch_size` et `seed +
  attempt + _MAF/_MRC_REJECTION_SEED_OFFSET`. Ces chemins sont validés (0/130 sur
  `human`), ce qui ne dit pas qu'ils sont indemnes — seulement que le biais n'y a pas
  été vu.
- **Le résidu `ML3p_2.3.4` de `toy_example4_seriel`**, déclaré persistant sur trois
  rejeux, est un chemin SNP aux graines additives : à remesurer avant de le tenir pour
  réel. Sa structure (7 colonnes sur 7 portant l'échantillon le plus ancien,
  stratification nette par `tbn`) est plus spécifique que celle de `DTA_2_2`, ce qui
  plaide pour un vrai effet ; c'est un argument, pas une mesure.
- **Toute comparaison stockée avant le 05/10** (ADN, MicroSat) a été produite avec
  les anciennes graines et n'est plus comparable à un rejeu frais.

## 2026-10-05 (suite) — `ML3p_2.3.4` : le même mécanisme sur le chemin PoolSeq, et un faux départ

Suite directe de la section précédente (« Ce qu'il reste », second point) : le
résidu `ML3p_2.3.4` de `toy_example4_seriel`, déclaré persistant sur trois rejeux, a
été remesuré avec des graines décorrélées.

### 1. Le même défaut, sous deux formes

`with_mrc_filter` dérivait ses graines par addition, sur le chemin PoolSeq :

- lots d'arbres : `batch_seed = seed + batch_index * 20`. La particule `s` utilise les
  graines `s`, `s+20`, `s+40`…, donc son lot n° 1 est le lot n° 0 de la particule
  `s+20` ;
- lectures : `seed + attempt + _MRC_REJECTION_SEED_OFFSET`, avec un compteur `attempt`
  remis à zéro à chaque particule. C'est exactement le `s + i` du cas `DTA` : la
  tentative `a` de la particule `s` partage sa graine avec la tentative `a-1` de la
  particule `s+1`.

La docstring de la fonction affirme que le compteur global « élimine par
construction » la corrélation. C'est vrai à l'intérieur d'une particule (c'était le
bug du 22/07 qu'elle corrigeait), pas entre particules.

Correctif : `_locus_seed(seed, _MRC_BATCH_SEED_OFFSET, batch_index)` et
`_locus_seed(seed, _MRC_REJECTION_SEED_OFFSET, attempt)`, avec un offset
`_MRC_BATCH_SEED_OFFSET = 180_000_000` dédié (le précédent, 170 M, est pris par
`LIK`). `simulate_poolseq_reads` crée ses deux générateurs une seule fois à partir de
la graine reçue ; lui passer une graine déjà dérivée suffit. Les 231 tests passent
sans modification, aucun n'étant gelé sur ce chemin.

### 2. Le faux départ

Le premier rejeu à 1000 loci après le correctif est sorti catastrophique : 49 colonnes
flaggées sur 130 au scénario 1, **120 sur 120** au scénario 2, KS médian 0,25 contre
~0,04 à 100 loci. J'ai d'abord soupçonné mon propre changement, puis une confusion de
fichiers. La cause réelle : `headerRF.txt` de `toy_example4_seriel` déclarait
`100 <A> G1`. DIYABC réécrit ce fichier à chaque run, dans le même dossier : le run à
100 loci (15h37) avait écrasé celui du run à 1000 loci (15h35), et le script de rejeu
lit `headerRF.txt`. Notre « rejeu à 1000 loci » avait donc simulé **100 loci** face à un
DIYABC à 1000.

`check_real_reftable_matches_header` ne l'a pas vu : elle compare les **noms de
colonnes**, identiques à 100 et à 1000 loci.

Ce qui l'a trahi : la granularité de `ML1p_1`, qui vaut `1 / nombre de loci`. Pas de
0,01 et 28 valeurs distinctes de notre côté, pas de 0,001 et 99 valeurs distinctes du
côté de DIYABC. À l'inverse, le rapport des écarts-types msprime/DIYABC (1,02 à 1,11)
**ne détectait rien** : sur un rejeu apparié la variance entre particules est dominée
par les priors tirés, pas par le bruit de loci. Mon premier test, fondé là-dessus,
avait « réfuté » la bonne hypothèse ; il n'était pas discriminant.

Une seconde erreur de lecture, de moindre conséquence : j'ai pris les `NaN` de
`Npresent` et `tbn` dans le fichier du scénario 2 pour des priors désappariés. Ces
paramètres n'existent pas dans ce scénario ; seul `Npast` y est, et il était à
`p = 1`.

### 3. Après correction du header : deux runs DIYABC indépendants à 1000 loci

Contrôles : priors à `p = 1`, `headerRF.txt` à `1000 <A>`, pas de `ML1p_1` à 0,001 des
deux côtés.

| | run `1_1000` | run `0_1000` |
|---|---|---|
| scénario 1 : colonnes flaggées | 0 / 120 | 0 / 120 |
| scénario 2 : colonnes flaggées | 6 / 120 | 2 / 120 |
| scénario 2 : lesquelles | `FST2m_1.2`, `FST2v_1.2`, `NEIv_1.2`, `F3v_1.2.3`, `F3v_3.1.4`, `ML2p_1.3` | `HWv_2`, `F3v_3.1.2` |

Les six du premier run sont des p de 0,030 à 0,037 et cinq d'entre eux décrivent la
même différenciation entre les populations 1 et 2 (effectif réel de 2 à 3 tests). Les
deux ensembles n'ont **aucune colonne en commun**, et le second est sous les 6
attendus par hasard.

`ML3p_2.3.4` : p = 0,996 au scénario 1 du premier run (il était à 1e-4 avant), 0,30
au scénario 2, et absent des flags du second run. Aucune colonne portant l'échantillon
le plus ancien n'est flaggée dans les quatre cellules. Le résidu ne survit pas à des
graines décorrélées sur deux runs indépendants.

### 4. Un point de vigilance, consigné tel quel

Le test des signes du scénario 2 est négatif dans les deux runs, et neutre au
scénario 1 :

| | scénario 1 | scénario 2 |
|---|---|---|
| run `1_1000` | 56/120, p = 0,52, médiane +0,02 % | 69/120, p = 0,12, médiane −0,07 % |
| run `0_1000` | 63/120, p = 0,65, médiane −0,02 % | 89/120, p < 1e-4, médiane −0,17 % |

L'amplitude (0,07 à 0,17 %) est de l'ordre du résidu « nombre de loci » déjà au
dossier pour ce jeu (−0,076 % à 1000 loci). Le p très faible du second run est
anti-conservatif : les colonnes ne sont pas indépendantes (familles `HW`, `ML`,
`FST`/`NEI`). Les deux scénarios d'un même run partagent un reftable DIYABC, donc ne
sont pas des réplicats : l'unité est le run, et il y en a deux. Rien n'est conclu ; à
remesurer sur un troisième run avant d'en tirer quoi que ce soit.

### 5. Ce qu'il reste

- Même famille, non corrigé : `summary_statistics.py`, `seed + _LIKELIHOOD_SEED_OFFSET
  + i`, et le chemin IndSeq (`with_maf_filter` : `batch_seed = seed + batch_index *
  batch_size`, `seed + attempt + _MAF_REJECTION_SEED_OFFSET`), qui porte `human`.
- Une garde plus forte que `check_real_reftable_matches_header` pour le nombre de
  loci (la granularité de `ML1p` en est un indicateur gratuit, ou une copie du header
  conservée avec chaque reftable DIYABC) : c'est la troisième fois qu'un `headerRF.txt`
  périmé fausse un run. Non fait, c'est une modification de code à décider.

## 2026-10-05 (fin) — Tous les sites de graines passés par `_locus_seed`

À la demande de l'utilisateur (« il ne faut pas de corrélation possible entre
graines »), la dérivation a été étendue à **toutes** les graines dérivées de
`bridge/`, pas seulement aux sites où un recouvrement était démontré.

### 1. Ce qui a été converti

- **Recouvrement réel (un indice qui varie)** : `LIK` (`seed + OFFSET + i`) ; `AML`
  (`seed + group_number * 1000`, qui se recouvrait dès que le run dépassait 1000
  particules) ; le chemin IndSeq (`with_maf_filter` : `seed + batch_index * batch_size`
  et `seed + attempt + OFFSET`, la seconde étant en plus additionnée à une graine de
  lot déjà dérivée, d'où l'indice global `batch_index * batch_size + attempt_in_batch`).
- **Offset unique, sans indice** : `random.Random(seed + OFFSET)` pour µ, k1, k2,
  taux de sites et paramètres MicroSat ; graines `<M>`/`<Y>` partagées ; tirage de
  scénario ; priors de groupe ; lectures binomiales ; `seed_for_type`. Ils ne se
  recouvraient pas (offsets espacés de 1 à 10 millions, donc rien sous un million de
  particules) ; convertis par uniformité, pour qu'un futur site ne puisse pas
  réintroduire le motif.
- **Laissé brut** : la graine de particule elle-même (`random.Random(seed)` pour les
  priors historiques, `random_seed=seed` pour les arbres SNP) : unique par particule,
  non dérivée.

Le helper est déplacé de `ancestry_simulation.py` vers `configuration.py`, feuille
sans dépendance, pour que `summary_statistics`, `parameter_sampling`, `pipeline` et
`reftable_loop` l'importent sans cycle. Deux constantes ajoutées :
`_MAF_BATCH_SEED_OFFSET` (190 M) et `_GROUP_STAT_SEED_OFFSET` (200 M).

### 2. Tests

38 échecs d'abord (valeurs gelées de toute la suite statistique), 232 passent à la fin.
Quatre nouveaux échecs hors `test_summary_statistics` : les séquences de tirage de
scénarios `[3,3,5,3,1,3]` → `[6,4,6,1,5,6]` (human) et `[1,1,2,1,1,1]` →
`[2,2,2,1,2,2]` (te2), qui restent multi-scénarios, et trois valeurs de µ/Pgeom/SNI
MicroSat. Les attendus écrits comme formules (comptes d'allèles, `HET`, `VAR`,
`NAL` = 94/10 et 87/9) ont été recalculés d'après les nouveaux comptes et recoupés
(`_genotypes_by_sample_and_individuals` contre `_length_by_sample`), pas recollés.

**Une perte de couverture, rattrapée.** Avec les graines finales, G2 et G3 ont chacun
leurs 5 loci polymorphes. Le fixture `te2` n'exerce donc plus le garde
`num_sites == 0` de `compute_MPD`/`compute_VPD`, alors que le commentaire du test
présentait l'asymétrie G2/G3 (facteur 5/4, puis 5/3) comme sa preuve. Remplacé par
`test_mean_pairwise_differences_excludes_loci_without_mutation`, indépendant des
graines : la même généalogie, mutée puis non mutée ; `MPD` et `VPD` n'y changent pas
quand on ajoute le locus sans mutation, `NSS` est divisé par deux. Vérifié en retirant
le garde (le test échoue, `MPD` change) puis en le restaurant.

### 3. Ce qui n'est pas fait

`human` (IndSeq, chemin MAF, 5000 loci) a été rejoué après la conversion complète :
aucun problème, d'après l'utilisateur. Les autres datasets validés avant ce jour
(`toy_example1/2/3/4/5`) n'ont pas été rejoués depuis. Elle ne change aucune loi, seulement les
réalisations ; on s'attend donc à retrouver les mêmes accords, mais ce n'est pas
mesuré. Restent à rejouer au minimum : un jeu IndSeq sériel (`human_seriel`), un jeu
MicroSat avec `AML` et `LIK` (`toy_example1_ms`).


## 2026-10-06 — Le rejeu IndSeq sériel cassé depuis le 25/09

En relançant `human_seriel` après la conversion des graines : `KeyError: Population
with name 'pop2' not found`.

**Cause.** `simulate_particle_genotypes_from_values` n'appliquait plus le bloc de son
jumeau de tirage qui construit `counts_per_sample` et la liste de `SampleSet` depuis le
scénario. Sans lui, `sample_sets=None`, donc msprime reçoit les noms `pop1..pop4` des
quatre blocs `POP` du `.snp` ; la démographie de `human_seriel` n'a qu'une population
(1 échantillonnée à 0, 50, 200, 500) et `pop2` n'existe pas. Un jeu non sériel passe
par le même repli sur les noms et fonctionne, d'où le silence.

**Histoire.** `git show 851ba78` (25/09 16:43) : la branche IND de
`compute_summary_statistics_from_values` construit `scenario`, `counts_by_samples`,
`sample_sets` et les passe. `392d193` (25/09 17:25, « symétrisation INDSEQ POOLSEQ »)
les retire de la fonction de statistiques sans les ajouter à la fonction de simulation,
alors que la branche PoolSeq les avait, elle, dans `simulate_particle_reads_from_values`.
Bisect par `git show` sur chaque commit de `bridge/pipeline.py`, du plus récent au
plus ancien : 3 occurrences de `sample_sets` dans la fonction à `851ba78`, 0 ensuite.
(Un premier balayage avait donné 0 partout, parce que mon `awk` cherchait le nom
actuel de la fonction, qui n'existait pas encore dans les commits anciens.)

**Correctif.** Même bloc que `simulate_particle_genotypes` (règle des jumeaux : copier,
pas factoriser). Les 6 stats de `compute_summary_statistics_snp_from_values` ne changent
pas ; seul le rejeu sériel IndSeq est concerné.

**Test.** Contexte synthétique (1 population, 4 dates, counts 6/4/5/3), pas le `.snp` de
`human_seriel` : 12 Mo, non suivi par git, un test qui en dépendrait serait inutilisable
ailleurs. Deux valeurs de MAF pour les deux chemins. Vérifié en neutralisant le
correctif : 2 échecs ; restauré : 234 passent.

**Conséquence.** La ligne « SNP IndSeq sériel : complet, `human_seriel`, 0/130 » du
tableau de `CLAUDE.md` décrit un chemin validé avant le 25/09 17:25 puis cassé pendant dix
jours. À revalider par un rejeu (en cours côté utilisateur au moment de l'écriture).

## 2026-10-06 (suite) — Revalidation de tous les jeux avec le code final

Après la conversion complète des graines et la restauration du rejeu IndSeq sériel,
chaque jeu validé a été rejoué. Les contrôles communs : priors et colonnes de
mutation à zéro d'écart, scénarios tirés identiques ligne à ligne, pas de `ML1p_1`
égal à `1/nloci` des deux côtés, et KS recalculé après arrondi de nos colonnes à 6
décimales (voir 1).

### 1. L'artefact de précision d'écriture

Le texte du reftable de DIYABC (`bintotxt`) écrit 6 décimales. Pour une statistique de
l'ordre de 1e-5, cela donne quelques dizaines de valeurs distinctes : `F3v_1.2.3` en
a 37 sur 487 particules du côté DIYABC, contre 395 du nôtre (8 décimales). Un KS
entre un échantillon quantifié et un échantillon quasi continu mesure alors la masse
d'un palier (0,05 à 0,13), pas un écart de distribution.

Mesures : `human_seriel` scénario 2, 9 flags (`F3v` ×7, `F4v` ×2, KS 0,09 à 0,13) → 0
après arrondi. `toy_example4_seriel` 1000 loci, scénario 2 : 7 → 2 et 3 → 1. Mes KS
« bruts » reproduisent exactement les listes de flags des notebooks, ce qui valide la
comparaison. À appliquer dans les notebooks : `ours = ours.round(6)` sur les colonnes
de statistiques avant le KS. Le test des signes lit des moyennes, il n'est pas touché.

### 2. Résultats par jeu

| jeu | cellules | flags | remarques |
|---|---|---|---|
| `human_seriel` (5000 loci) | 2 | 0 / 0 (9 sans arrondi) | médianes de signe +0,054 % / −0,050 % |
| `toy_example1_ms_seriel` | 4 | 0, 4, 1, 1 | un seul cas revient dans les deux runs, `AML_2_3.1.2` (p 0,0046 et 0,033), non significatif après correction ; `AML` pas décalé globalement (32/72) |
| `toy_example1_ms_modified` | 2 | 1, 0 | `MGW_2_3` (p 0,016), scénario 1 seul |
| `toy_example2_ms_dna_50loci_{JK,K2P,TN}` | 12 | 0 | `TN` est le header mixte (10 MicroSat, 50 `<A>`, 50 `<M>`, 73 colonnes) ; `MPD`/`VPD`/`DTA_2_x` : p de 0,2 à 1,0 |
| `toy_example3` 100 loci | 6 | 1, 1, 5, 0, 2, 0 | aucune colonne dans deux scénarios ; les 5 du scénario 3 sont la famille `HB`/`HW` |
| `toy_example3` 500 loci | 6 | 0 | médianes de signe ≤ 0,4 % (jusqu'à 1,6 % à 100 loci) |
| `toy_example4` classique | 6 | 0, 0, 0, 2, 0, 0 | `HWv_3`/`HWv_4`, KS identique, un seul calcul |
| `toy_example4_seriel` 1000 loci | 4 | 0, 1, 0, 2 | aucune colonne commune ; `ML3p_2.3.4` à p 1,0 / 0,997 / 0,76 / 0,12 |

Le sériel IndSeq : le rejeu de `human_seriel` a tourné de bout en bout sur le vrai
jeu, ce que seul le test synthétique prouvait jusque-là.

### 3. Le faux départ de `toy_example4_seriel`, et deux erreurs de lecture

- Le dossier contenait un `headerRF.txt` à 100 loci (écrasé par un run DIYABC à 100
  loci) pendant qu'on rejouait un reftable à 1000 : le rejeu avait simulé 100 loci. La
  garde `check_real_reftable_matches_header` compare des noms de colonnes, identiques à
  100 et à 1000 loci. Le pas de `ML1p_1` (1/nloci) a trahi le nombre de loci réel ; le
  rapport des écarts-types, lui, ne détecte rien (variance dominée par les priors).
- J'ai lu à tort `NaN` comme un désappariement de priors sur le scénario 2, où ces
  paramètres n'existent pas.
- `human_seriel` : tes notebooks arrondissent maintenant à 6 décimales ; mon KS « brut »
  retrouve les 9 flags d'avant, qui disparaissent ensuite.

### 4. Ce qui reste de côté

- Le test des signes est anti-conservatif et propre à chaque run. Sur `toy_example5` à
  500 loci, trois runs DIYABC ont donné des médianes de −2,1 %, +0,6 % et +0,7 % : le
  signe change d'un run à l'autre, et seul le plus ancien reftable (24/07) a des flags
  (5, dans une famille de différenciation). Les deux runs récents sont propres.
  Le « −2,65 % à 70 loci » noté pour ce jeu est donc très probablement une propriété
  du reftable de juillet, pas un résidu de simulation (hypothèse la plus économique,
  non démontrée : pas de rejeu à 70 loci avec un reftable récent).
- Le scénario 2 de `toy_example4_seriel` reste négatif dans les deux runs (−0,16 % et
  −0,13 %), dans l'ordre de grandeur du résidu « nombre de loci » (−0,076 % documenté).
  Rien n'est conclu.
- Non rejoués avec le code final : `toy_example2_ms_dna_{JK,K2P}` à 5 loci par groupe
  (leurs versions à 50 loci le sont) et `toy_example2_ms_dna_TN` à 5 loci (remplacé par
  le `TN` à 50 loci, qui couvre le même chemin).


## 2026-10-12 — Optimisation MicroSat : le rejeu de `ms_modified` passe de 228,7 s à 41,0 s

Séance du 08 au 12/10. Le chiffre qui compte est celui du rejeu des 1000 particules réelles
de DIYABC (`replay_reftable_simulation_microsat`, 16 workers) ; une seule mesure par étape,
la variance n'est pas mesurée. Les verdicts sont dans `CLAUDE.md` (section Performance) ;
ce qui suit est le récit, y compris les erreurs.

### 1. Le point de départ

Profil d'une particule en un seul processus, sans profileur (seed 1, 50 loci, 4 échantillons,
chemin de tirage) : 1,364 s. Sous `cProfile` (qui gonfle ×1,6 à ×2 ce code fait de petits
appels, donc seules les parts comptent) : AML ≈ 49 %, matrices SNI ≈ 34 %, `sim_ancestry`
≈ 8 %. Pour AML, la préparation (`_length_by_sample` + `_genotypes_by_sample_and_individuals`
de chaque locus) pesait 78 % et la vraisemblance 22 %, alors que la préparation ne dépend
pas du triplet.

### 2. Les étapes, dans l'ordre, avec ce que chacune a donné

| étape | particule seed 1 (1 proc.) | rejeu 1000 particules |
|---|---|---|
| départ | 1,364 s | 228,7 s |
| cache AML (`_extract_mutual_data`, une fois par groupe) | AML 49 % → 22 % de la particule | 139 s |
| `_log_likelihood_admixture` vectorisée | 0,466 s | 113 s |
| lectures partagées (`length_by_sample_per_locus`, `genotypes_by_sample_per_locus`) | 0,321 s | 98,5 s |
| lecture par `ts.individuals_nodes` (3 fonctions) | 0,255 s | 90 s |
| matrice numpy branchée sur le **rejeu** | (déjà comptée) | **41,0 s** |

Détails des étapes :

- **Cache AML.** `_prepare_loci_for_admixture` recalculait, pour chacun des 12 triplets,
  les deux lectures de chaque locus : 600 extractions pour 50 loci distincts. Scindée en
  `_extract_mutual_data` (une fois par groupe) et `_prepare_triplet_for_admixture` (filtre
  par triplet). Le « 139 s » a d'abord été attribué à la matrice numpy ; on a compris
  ensuite que le rejeu ne l'utilisait pas encore (§4), donc ce gain est celui du cache.
- **Vraisemblance.** La boucle sur loci × individus × `dict.get` devient des tableaux par
  classe de génotype (haploïde, homozygote, hétérozygote), préparés une fois par triplet
  (`_vectorize_triplet`). Piège de fidélité : un hétérozygote dont **un seul** allèle a une
  fréquence nulle contribue 0 en entier, pas un `log` partiel. Le masque est donc par
  génotype.
- **Matrice SNI.** `msprime.TPM(p=ε, m, lo=0, hi)` appelle `general_microsat_rate_matrix`,
  une double boucle Python : 152 100 appels de `gamma_microsat` par particule (39² × 100).
  `_gsm_matrix_numpy` calcule la même matrice par diffusion (`np.arange(hi + 1)` en ligne
  et en colonne, `np.where` pour le sens montée/descente). Validée contre msprime sur 161
  couples `(hi, m)` dont `m` = 1e-16 et 1 − 1e-16 : écart maximal 1,1e-15. Une mémoïsation
  par paramètres aurait été inutile : `Pgeom` est tiré par locus (50 valeurs distinctes sur
  50 loci).
- **Lectures partagées.** `_length_by_sample` était lue 11 fois par locus (une par
  statistique plus le cache d'AML), `_genotypes_by_sample_and_individuals` 2 fois. Elles
  sont calculées une fois dans `compute_all_statistics_microsat` et transmises. Les
  statistiques d'un dictionnaire de dispatch qui ne s'en servent pas (`FST`…) acceptent le
  paramètre et l'ignorent, ce que leur docstring dit.
- **Lecture par tableaux.** `ts.individual(k)` était appelé 16 150 fois par particule (2
  fonctions × 50 loci × ~160 individus). `_individuals_by_sample` s'appuie sur
  `ts.individuals_nodes` (tskit 1.0.3 : `(n_individus, ploïdie_max)`, complété par −1). La
  valeur lue pour un haploïde via `tailles[-1]` ne lève rien, d'où un `np.where` explicite.

### 3. Ce que le contrôle d'identité garantit, et ce qu'il ne garantit pas

`scripts/compare_particles_microsat.py` enregistre les 152 statistiques de 30 particules à
seed égal, puis compare l'état suivant en égalité stricte : 0 différence sur 4 560 valeurs
à chaque étape. Il ne couvre que le **chemin de tirage**. Pour les fonctions vectorisées,
l'ancienne boucle est conservée comme oracle dans `tests/test_summary_statistics.py`
(`_reference_*`) : 1 600 cas identiques sur 200 seeds, avec locus monomorphes, ploïdies
mélangées, layout sériel, et vérification de l'ordre des tuples. Pour vérifier que les
tests protègent, on a cassé le code de cinq façons (plus de `where` sur le −1, génotypes
toujours en paires, garde-fou des individus orphelins retiré, ordre inversé, monomorphe
haploïde en 1-tuple) : les cinq sont détectées. Les axes « layout sériel » et « trois
échantillons » des 48 cas paramétrés n'ont, eux, été démontrés nécessaires par aucune de
ces mutations.

Deux comportements historiques sont conservés : un locus monomorphe donne `(0, 0)` à
**tous** les individus dans `_genotypes_by_sample_and_individuals`, haploïdes compris
(alors qu'un haploïde polymorphe donne un tuple à un élément) ; et les éléments sont
désormais des `int` Python, plus des `np.int64`.

### 4. La découverte : le rejeu n'utilisait pas la matrice numpy

Le rejeu gagnait environ moitié moins que la particule isolée à chaque étape (×2,5 contre
×5,3 au total), et deux fois de suite. L'hypothèse « la seed 1 n'est pas représentative »
était plausible, mais n'était pas la cause principale (elle n'est ni confirmée ni infirmée
par la suite, voir §6). Cause, trouvée en lisant l'appelant de la ligne 3292 de
`ancestry_simulation.py` : `build_matrix_microsat_per_locus` (tirage) appelait la version
numpy, `build_matrix_microsat_per_locus_from_values` (rejeu) appelait encore la version
msprime. Tous les profils et toutes les comparaisons d'identité avaient été faits sur le
chemin de tirage ; le rejeu n'avait jamais vu le gain.

Mesure sur le chemin de rejeu avant correction (`time_stages_microsat`, 3 particules,
surcoût des wrappers 1,8 %) : particule 0,623 s, dont matrices 61 %, `sim_ancestry` 19 %,
`sim_mutations` 4 %, toutes les statistiques ensemble 13 %. Après changement d'une ligne :
**41,0 s**, KS inchangé contre le reftable réel. C'est exactement la leçon déjà consignée
pour la paire tirage/rejeu (IndSeq sériel, 06/10) : un refactor sur une moitié se vérifie
sur l'autre.

### 5. Erreurs de méthode, consignées

- **Extrapoler le gain d'une particule au rejeu.** La seed 1 en un processus sert à
  classer les postes, pas à prédire le temps du rejeu. L'écart entre les deux était un
  signal, pas du bruit.
- **Un test « qui passe » dans un état autre que le fichier.** Deux fois, un « ça passe »
  portait sur une version non enregistrée ou définie dans une session (la fonction du
  fichier gardait `np.arange(hi)` et `np.max(0, …)`). Tester en important la fonction
  depuis le module, dans un processus neuf.
- **Un `max` qui avale les NaN.** Mon balayage comparait `max(worst, np.abs(a - b).max())` :
  `max(x, nan)` renvoie `x`. Remplacé par `assert np.allclose(a, b, rtol=0, atol=1e-12)`,
  qui échoue sur un NaN.
- **Un oracle tronqué.** L'ancienne fonction extraite de `git show HEAD:` par expression
  régulière s'arrêtait au premier `return genotype_by_sample` (celui de la branche
  monomorphe) : l'oracle renvoyait `None` et la comparaison échouait pour la mauvaise
  raison. Le script vérifie désormais que l'oracle contient ses deux boucles.
- **Un calcul inutile invisible aux tests.** Un paramètre « accepté et ignoré » de `N2P`
  recalculait quand même les génotypes (50 lectures, ≈ 9 % d'une particule sous `cProfile`, donc
  surestimé) avec des sorties identiques. Seul le décompte des appelants (`pstats.print_callers`) l'a montré.
  Après un partage, chaque lecture doit apparaître 50 fois, pas plus.
- **Un dossier recopié.** `bridge/` du dépôt principal a été déplacé vers la copie de
  travail le 09/10 (le principal n'avait plus de `bridge/`, git le voyait supprimé), et
  l'instrumentation `timings` de la copie a été écrasée. Récupérée via l'historique local
  de VS Code (versions du 07/10 de `pipeline.py` et `reftable_loop.py`, qui ne
  différaient de l'état courant que par l'instrumentation), puis le principal restauré
  depuis `HEAD` plus le seul `summary_statistics.py` non commité de la copie. Remplacé par
  un `git worktree` sur la branche `bench/timings` (`reference` y est un lien symbolique
  vers celui du principal ; les 21 fichiers suivis de `reference/` marqués
  `skip-worktree`). Cette branche ne se fusionne jamais dans `main` : l'instrumentation
  fait renvoyer un tuple de 5 éléments aux fonctions de rejeu, ce qui casse
  `replay_diyabc_priors_*.py` (`AttributeError: 'list' object has no attribute
  'group_priors_values'`, rencontré en lançant le rejeu depuis le worktree).
- **Un hook qui réécrit puis refuse.** Les hooks `pre-commit` (ruff, ruff format)
  reformatent les fichiers et font échouer le commit ; il faut réindexer et recommencer.

### 6. Ce qu'il reste

- **Le test des signes sur `rdiff_mean`** n'a pas été fait sur cette série (le KS est
  aveugle à un décalage global). À faire sur le rejeu à 41 s, en excluant les colonnes de
  paramètres.
- **Comparaison fine avec l'ancien rejeu** (fichier à 90 s) colonne par colonne : pas faite
  à ma connaissance ; c'est la preuve la plus directe pour le chemin de rejeu avec la
  matrice numpy.
- **Remesurer la répartition par postes sur le chemin de rejeu** après correction : le
  87 % / 13 % simulation / statistiques date d'avant. Ce qui reste est surtout
  `sim_ancestry` / `sim_mutations`, du code de bibliothèque appelé 50 fois par particule.
- Le coût CPU du rejeu (41 s × 16 workers / 1000 ≈ 0,66 s par particule) reste supérieur
  à celui d'une particule isolée (0,255 s) : hyperthreading, priors réels plus lourds, ou
  les deux ; non mesuré.
- Non remesurés : `toy_example1_ms_seriel` (256,7 s avant) et les cas DNA, qui n'ont ni
  AML ni la même matrice mais ont peut-être les mêmes redondances de lecture.
- L'écart AML entre `ms_modified` et `ms_seriel` (0,67 s contre 0,93 s à appels
  identiques), noté le 07/10, n'a pas été revu ; AML ne pesant plus que ~3 % d'une
  particule, il perd son intérêt.


## 2026-10-14 — Optimisation DNA : une particule de 426 à 90 ms, et tout ce que le profileur a laissé croire

Séance du 12 au 14/10 (menée en mode mentor : le code des optimisations a été écrit par
l'utilisateur, l'assistant mesurait, relisait et écrivait les tests). Le chiffre de départ
est le benchmark du 07/10 : DNA 104,1 s pour 1000 particules, 60× DIYABC, 74 % simulation /
26 % statistiques. Les verdicts sont dans `CLAUDE.md` (section Performance) ; ce qui suit
est le récit, y compris les erreurs.

### 1. Le point de départ

Profil d'une particule en un seul processus (`scripts/profile_particle_dna.py`, seed 1,
scénario 1, `toy_example2_ms_dna_50loci_TN`, 110 loci dont 100 ADN) : **0,426 s** sans
profileur, 0,690 s sous `cProfile` (×1,62), 1 126 404 appels de fonction. Parts sous
`cProfile` : simulation (`dna_mutation_simulation_per_locus`) 64 %, statistiques 32 %.
Les postes qui sortaient : `sim_ancestry` (100 appels, 38 %) dont `Simulator.__init__`
(0,107 s propres), `copy.deepcopy` (53 000 appels, dont 50 copies de
`rescale_demography`), la sérialisation JSON de la provenance, `np.unique` (4 704
appels), `genotype_matrix` (1 290 appels : 13 statistiques × 100 loci), `individual()`
(4 000 appels), `random.gammavariate` (10 744 appels).

### 2. Les étapes, dans l'ordre

| étape | particule (1 processus) | appels de fonction | remarque |
|---|---|---|---|
| départ | 0,426 s | 1 126 404 | |
| provenance désactivée (`record_provenance=False`, 8 sites) | 0,410 / 0,382 s | 982 404 | le même code a donné deux temps à 7 % d'écart : c'est le bruit |
| matrice de génotypes lue une fois par locus ; compte d'allèle minoritaire vectorisé | 0,321 s | 809 564 | stats sous `cProfile` 0,224 → 0,133 s |
| `_triu_indices` en cache ; `compute_sample_layout` par tableau | 0,305 s | | 111 → 3 µs par appel de layout |
| `rescale_demography` : une copie par type d'hérédité | 0,294 s | 472 693 | **6 ms réels** (56 ms sous `cProfile`) |
| arbre `<M>` partagé | 0,199 s | 347 204 | `sim_ancestry` 100 → 51 appels |
| helper des généalogies + réplicats `<A>` | **0,123 s** | | `sim_ancestry` 51 → 2 appels |
| haplotypes en base K | 108 ms | | 54 → 9 µs par appel |
| distances de Hamming : produit matriciel | 106 ms | | −2 à −4 ms |
| distances de Hamming : partagées (926 → 200 appels) | **95 ms** | | −11 ms |
| remesure par étapes (12 particules) | 90 ms | | voir §8 |

Le benchmark complet (1000 particules, 16 workers) : 16,4 s au matin du 14/10 (code avec
lot et arbre partagé, avant les statistiques), **13,41 s** après les statistiques sur
`50loci_TN` seul. Plancher : 1000 × 90 ms / 8 cœurs physiques = 11,3 s ; mesuré ×1,19. Le
benchmark suit les cœurs physiques, pas les 16 fils.

### 3. Ce que le profileur a laissé croire

Le fil rouge de la séance. `cProfile` ajoute un coût fixe à chaque petit appel numpy et
gonfle ce code de 2 à 5×. Trois prévisions faites sur le classement par `cumtime`, puis
mesurées :

- **Provenance** : prévue ~10 % (0,069 s de JSON), gain réel 3 à 4 % (0,426 → 0,410 s).
- **`rescale_demography`** : prévue 12 % (0,056 s), gain réel **6 ms**, 2 % (0,12 ms par
  copie, mesuré sur la vraie démographie à 5 populations).
- **`_pairwise_hamming_distances`** : 0,053 s sous `cProfile`, 20 ms réels par particule.

Deux erreurs de mesure de l'assistant, notées parce qu'elles auraient pu tromper : un
micro-benchmark synthétique (11 sites × 20 colonnes, 9 µs) sous-estimait le coût réel
(22 µs sur les vraies matrices, qui comptent des fusions de 40 et 80 gènes) ; et un
« 67 µs par appel » venait d'une division par le mauvais nombre d'appels. Règle retenue :
capturer les arguments réels par un espion, chronométrer sur eux, compter les appels avec
`print_callers`. Autre piège rencontré : l'espion remplaçait la fonction que le script
relisait ensuite comme « originale » ; les mesures agrandissaient la liste qu'elles
parcouraient (boucle infinie, mémoire saturée, code 137). Garder l'original dans une
variable avant de patcher.

### 4. Les généalogies : l'arbre `<M>` partagé (exact) et les lots `<A>` (statistique)

**Le plancher de msprime** (vraie démographie, 20 + 20 individus, minimum de 15 tours) :
1,25 ms par appel `sim_ancestry` séparé, 0,15 ms par locus quand les 50 réplicats sont
demandés en un appel (×8 à ×10). La longueur de séquence (1 contre 100) et le nombre de
populations (3 contre 5) n'y changent presque rien : c'est un surcoût fixe par appel
(analyse des arguments, validation de la démographie, allocation du simulateur). Le
premier tour de mesure donnait 2,2 ms : machine froide, d'où le minimum de plusieurs
tours. Le chemin SNP utilisait déjà cette technique (`simulate_independent_loci`).

**Levier 1, exact.** Tous les loci `<M>` reçoivent la graine
`_locus_seed(seed, _SHARED_M_ANCESTRY_SEED_OFFSET, 0)` : avec les mêmes `samples`, la
même démographie et la même longueur, `sim_ancestry` produit 50 fois la même
`TreeSequence`. Un appel par `(hérédité, longueur)` suffit, sortie identique au bit près
(`compare_particles_dna` et `_microsat`). Pour MicroSat la longueur est toujours 1 (un
locus est un site à alphabet d'allèles ; les nombres `2 40` du header décrivent la
mutation, pas la généalogie ; `dnalength` y vaut `None`).

**Levier 2, statistique.** Un `sim_ancestry(num_replicates=len(lot))` par lot de loci `<A>`
de même longueur. Les valeurs changent à graine égale. Le travail a été fait en deux temps
pour que le risque soit séparable : (A) un refactor pur, `_simulate_ancestries_for_loci`
appelé par les quatre boucles de mutation, un appel par locus avec `i` = position dans le
`list_loci` complet — sortie **identique** ; puis (B) le lot.

**Le piège de la graine du lot.** La première version utilisait l'indice 0 pour tous les
lots et une seule constante pour les deux familles. Vérifié à la main sur le jeu TN
(graine 7) : l'arbre 0 des `<A>` ADN est égal à l'arbre 0 des `<A>` MicroSat, de même pour
l'arbre 1, alors que l'arbre 0 diffère de l'arbre 1 au sein de l'ADN. Les dix loci `<A>`
MicroSat réutilisaient les dix premiers arbres de l'ADN. Chaque colonne gardait la bonne
loi marginale : **un KS par colonne ne peut pas voir une corrélation entre familles**. Le
correctif : `_FAMILY_SEED_OFFSET = {"M": 5_000_000, "S": 6_000_000}` plus un compteur de
lots, `_locus_seed(seed, _SHARED_A_ANCESTRY_SEED_OFFSET, _FAMILY_SEED_OFFSET[family] +
batch_A_counter)`, gardé par `test_independent_family_trees` (vérifié rouge avant, vert
après). Le nom `_SHARED_A_...` est trompeur : seuls `<M>` et `<Y>` partagent un arbre.

Erreurs de relecture attrapées sur le helper, dans l'ordre où elles sont apparues (toutes
visibles par un test ou par `compare_particles_*`) : un regroupement par groupe du header
qui ignorait la longueur (un lot de longueurs mélangées aurait pris celle du premier
locus) ; le filtre de famille perdu en route (les loci `[M]` entraient dans le regroupement
`"S"`) ; `key` indenté sous le `if group not in` (seul le premier locus de chaque groupe
était gardé, puis une clé périmée dans un groupe mixte) ; `UnboundLocalError` d'une
variable calculée dans un `if` ; l'indice `i` d'un `enumerate` de lots utilisé comme
graine (tous les loci d'un lot recevaient la même graine) ; `samples_by_locus` utilisé pour
`<A>` ; `family="S"` copié dans les deux fonctions MicroSat (`KeyError: 'Locus_M_A_1_'`) ;
le dictionnaire entier passé à `simulate_dna_mutations` dans le rejeu DNA ; `if not
block_treated.size == 0: continue` (condition inversée, 68 tests rouges) ; le masque
`flatten_block != 1` au lieu de `!= -1` dans la version par tableau de
`compute_sample_layout`.

### 5. Les valeurs dorées : 28 tests, 44 valeurs

Après le lot `<A>`, 28 tests échouaient, tous par écart de valeurs (jamais d'exception).
Un script jetable (dans le dossier temporaire de la séance, pas dans le dépôt) relançait
chaque test, lisait la valeur réelle dans l'assertion en échec et réécrivait le littéral
attendu ; pour les valeurs dérivées à la main, il conservait la forme et recalculait le
numérateur (`94 / 10` → `85 / 10`). Rapport de plausibilité : écart relatif médian 12 %,
90e centile 78 %, maximum 730 % (`DM2`, un seul résultat très variable) ; D de Tajima de
`pop2` qui change de signe sur 5 loci ; aucune valeur passée à 0. Ce sont des échantillons
de 5 à 10 loci. Réflexion retenue : ces tests épinglent la simulation tirée avec la graine
42, pas la formule. Ils sont restés verts pendant toutes les étapes à sortie identique et
ont échoué à la seule étape statistique — c'est leur valeur. Les régénérer ne prouve rien
de la justesse. Une fixture de formule devrait être une `TreeSequence` construite à la
main, dont les valeurs se calculent sur le papier. Non fait.

### 6. La validation par rejeu

- **DNA** `toy_example2_ms_dna_50loci_{JK,K2P,TN}` : deux rejeux chacun, aucune colonne
  flaguée au KS (rapporté par l'utilisateur). Un rejeu mixte TN avant la correction de la
  graine du lot : 20,82 s et 21,15 s.
- **MicroSat non sériel** : aucune divergence (rapporté).
- **`toy_example1_ms_seriel`** : `AML_2_3.1.2` flaguée dans les deux rejeux. Les rejeux du
  06/10 (ancien code) et de la veille (nouveau code) donnent, pour G2 (les 5 loci `<M>`),
  des colonnes **bit-identiques** : 86 colonnes sur 162 sont égales (scénario, 9
  paramètres, 76 statistiques de G2) ; seules les 76 de G1 (45 loci `<A>`) ont changé. Le
  drapeau ne vient donc pas du lot.

  Run DIYABC 0, scénario 2 : `AML_2_3.1.2` p = 0,005 (graines de base) → 0,787 (avec
  `seed_offset` 100 000) ; `MGW_2_3` 0,019 → 0,028 ; `MGW_2_4` 0,213 → 0,047. Run 1 :

  | version | scénario 1 | scénario 2 |
  |---|---|---|
  | ancien code, graines de base | `AML_2_1.3.4` (0,001), `AML_1_4.1.2` (0,017), `AML_2_2.3.4` (0,030) | `AML_2_3.1.2` (0,033) |
  | nouveau code, graines de base | `AML_2_1.3.4` (0,001), `AML_2_2.3.4` (0,030) | `AML_2_3.1.2` (0,033) |
  | nouveau code, graines +200 000 | aucune à 5 % | `FST_1_1.2` (0,007), `DM2_2_3.4` (0,039) |

  À 5 % on attend ~7,6 colonnes flaguées sur 152 ; on en observe 0 à 4. Les priors sont
  appariés (`max|diff| = 0`). Test des signes (priors et paramètres de mutation exclus) :
  G1 de −0,4 % à −1,2 %, stable à ±0,5 point entre ancien et nouveau code, donc pas un
  effet du lot ; G2 de +0,1 % à −1,3 %, de l'ordre du bruit de graines. Verdict : bruit
  corrélé de graines identiques entre rejeux, comme `DTA_2_2` et `ML3p_2.3.4`.

  **`seed_offset`.** Les graines de particule sont `particle_index + 1` dans tous les
  rejeux, donc deux rejeux des mêmes priors réutilisent les mêmes flux. Ajout de
  `seed_offset: int = 0` à `replay_reftable_simulation_microsat` et
  `_run_single_particle_microsat_from_values` (`seed = particle_index + 1 + seed_offset`),
  exposé comme `SEED_OFFSET` dans `scripts/replay_diyabc_priors_ms.py` (et `_mixed.py`).
  La règle « jamais de graine par addition » vise les graines *dérivées* ; la graine de
  particule reste brute, et toutes les dérivées passent ensuite par `_locus_seed`. Le
  défaut 0 reproduit l'ancien comportement.

### 7. Les statistiques DNA (14/10)

Mesure au chronomètre de chacune des 13 statistiques (dispatch enveloppé, 10 particules),
à 117 ms par particule dont 61 ms (52 %) de statistiques : `NHA` 10,0 ms, `DTA` 7,3, `HST`
7,1, `NH2` 6,6, `VPD` 5,9, `MPD` 5,1, `MP2` 4,8, `PSS` 2,9, `MPB` 2,4, `NSS` 1,5. Deux
familles de calcul dominaient : le comptage d'haplotypes distincts (~14 ms) et les
distances de Hamming (~20 ms, **926 appels pour 200 matrices distinctes**, soit 100 loci ×
2 échantillons, chacune recalculée 4,6 fois).

- **Haplotypes.** `np.unique(matrix, axis=1)` (47 µs par appel) remplacé par un codage en
  base K : chaque colonne devient un entier, puis un `np.unique` à une dimension. Trois
  versions fausses avant la bonne, chacune attrapée par la comparaison à l'ancienne sur des
  matrices aléatoires : la base prise égale au **nombre de sites** (collision :
  `[[2, 0], [0, 1]]` donnait 1 haplotype au lieu de 2 ; 36 résultats faux et 1 694
  exceptions sur 3 000 matrices) ; l'exposant `range(K)` au lieu de `range(n_sites)`
  (3 835 exceptions sur 4 000) ; `K` entier numpy (`matrix.max() + 1`) : la garde de
  dépassement `K ** n_sites > 2**62` déborde en silence en numpy. Version finale : décalage
  par le minimum en `int64`, `K` entier Python, repli sur `np.unique(axis=1)`. 8 002
  matrices (0 à 120 sites, trois types d'entiers, états négatifs, bornes `int8`) :
  identiques. 54 → 9,2 µs par appel ; `NHA` 10,0 → 2,9 ms.
- **Hamming.** Trois variantes mesurées sur 2 780 matrices réelles : diffusion d'origine
  20,2 ms par particule, `scipy.spatial.distance.pdist` 14,6 ms, produit matriciel par état
  12,7 ms (choisi, K ≤ 8, repli sur la diffusion au-delà). Erreurs de l'écriture : un nom
  de variable à deux orthographes (2 545 exceptions sur 3 000), la comparaison faite sur
  `matrix` au lieu de la matrice décalée (1 623 résultats faux dès que les états ne
  commencent pas à 0), un résultat flottant au lieu d'`int64` (3 673 types différents).
  Gain réel de la fonction seule : 2 à 4 ms par particule, très inférieur aux 7,5 ms du
  micro-benchmark. Le partage, lui, vaut 11 ms : `_pairwise_distances_per_locus`, calculé
  une fois par groupe et par locus dans `compute_all_statistics_dna`, passé en
  `pairwise_distances_per_locus` aux 13 statistiques ; consommé par `MPD`, `VPD`, `DTA`
  (via `_tajima_d_per_locus`), `MP2` et la partie « à l'intérieur » de `HST` (la partie
  « entre » de `HST` et `MPB` utilisent `_pairwise_hamming_distances_between`, une autre
  fonction non partageable). Compteur après : 200 appels par particule.
- **`MNS`/`VNS`** : le compte d'allèle minoritaire est calculé deux fois ; le partager
  (`minor_counts_per_locus`) a été fait, mais il ne rapporte que ~6 ms sous `cProfile`
  (~1 % en réel) pour un paramètre de plus sur toutes les statistiques. Fait pour
  l'exercice et pour la méthode ; ne pas refaire ce calcul de rentabilité.
- **Une piste MicroSat non appliquée**, mesurée parce que `FST` est le premier poste des
  statistiques MicroSat (23,7 ms, 35 %) : la vectorisation simple sur les allèles donne le
  même résultat au bit près sur 900 appels réels pour ×1,7 (18,7 → 11,3 ms) ; en
  précalculant les comptes d'allèles par échantillon et par locus et en gardant l'ordre
  d'itération du `set` d'origine pour les sommes flottantes, bit-identique sur les appels
  capturés, 28,8 → 10,8 ms par particule (×2,7). Mesurée hors de la session DNA : à
  reprendre dans la session MicroSat.

### 8. Le bilan, et ce qu'il reste

Répartition d'une particule de 90 ms (12 particules, une moyenne de chronomètres) :

| étape | temps | part |
|---|---|---|
| mutations (`simulate_dna_mutations`, 100 appels) | 32,4 ms | 36 % |
| statistiques | 30,4 ms | 34 % |
| taux de mutation par locus (tirages gamma par site) | 11,3 ms | 12,6 % |
| généalogies | 10,8 ms | 12 % |
| matrices de substitution | 1,6 ms | 1,8 % |
| layouts, démographie, divers | 3,3 ms | 3,7 % |

Benchmark du 14/10 au matin (`benchmark_results.csv`, une exécution) : IndSeq Hudson 238,4 s
(1,8×), MAF > 0 39,7 s (6,7×), IndSeq sériel 228,7 s (1,6×), PoolSeq MRC 41,0 s (0,44×),
PoolSeq sériel 228,8 s (0,40×), DNA 16,4 s, MS 20,4 s (8,9×), MS sériel 23,6 s (9,8×) ;
PoolSeq Hudson et DNA sériel n'ont pas été rejoués. Le mieux des SNP (291,6 → 238,4 s sur
`human`) n'est pas isolé.

Pourquoi on s'arrête là sur DNA : `sim_mutations` coûte 0,3 ms par appel (183 µs avec un taux
constant, +115 µs pour la `RateMap` à 100 intervalles, 2 µs pour construire le modèle) et
ne peut pas être groupé, chaque locus ayant sa matrice, sa carte de taux et sa graine ;
réécrire la pose des mutations en numpy changerait le flux et demanderait une
revalidation complète pour au plus 20 %. Les tirages gamma (~9 ms) idem. Les statistiques
n'ont plus de poste au-dessus de ~3 ms. L'écart restant avec DIYABC (~7 à 8×) tient au
modèle « un appel de bibliothèque par locus ».

### 9. Choses pratiques

- **Le worktree `bench/timings`** était en retard de 4 puis 5 commits sur `main` quand le
  benchmark a été lancé : mesurer sans fusionner mesure l'ancien code. La fusion s'était
  arrêtée avant le commit de fusion (conflits résolus, `git commit --no-edit` manquant) ;
  vérification : seuls `bridge/pipeline.py` et `bridge/reftable_loop.py` diffèrent de
  `main`, ce que doit faire cette branche (chronomètres, retour en 5-tuple).
- **Une édition faite dans le mauvais dépôt** (le cache de `rescale_demography` écrit dans
  le worktree `timings`) : le profil ne bougeait pas du tout — mêmes 694 467 appels que
  la veille. Comparer les *compteurs* avant de chercher ailleurs : un changement réel
  déplace toujours au moins un compteur.
- **`ruff format` pendant une édition en parallèle** : le formateur a réécrit
  `summary_statistics.py` pendant que l'utilisateur modifiait le même fichier ; le fichier
  d'origine d'un `Edit` est périmé dès qu'il est modifié entre deux lectures.
- **Scripts de la séance** : `scripts/compare_particles_dna.py` et
  `scripts/profile_particle_dna.py` (jumeaux des scripts MicroSat) ; les chronomètres par
  statistique, par étape et les prototypes `FST` étaient jetables.
- **Références d'identité** : prises sur `HEAD` dans un `git worktree` propre (lien
  symbolique `reference`), jamais avec `git stash`. `ref_stats_dna.json` est périmé depuis
  le lot `<A>`.

## 2026-10-15 — Optimisation MicroSat : `FST`, précalcul des comptes d'allèles

Séance en mode mentor : l'utilisateur a écrit le code, relu pas à pas. Périmètre : les
statistiques MicroSat (56-62 % d'une particule), en commençant par `FST`, la plus
grosse (23,7 ms le 12/10).

### 1. Le constat

Dans `compute_FST`, pour chaque paire d'échantillons `(i, j)` et chaque allèle de leur
union, `_compute_ni_nA_AA_for_one_sample` recomptait `ni`, `nA`, `AA` de chacun des deux
échantillons, alors que ces trois nombres ne dépendent que de **(échantillon, allèle)**,
pas de la paire. Un échantillon figure dans k-1 paires : ses comptes étaient refaits k-1
fois, chacun par deux parcours de ses individus.

### 2. Ce qui a été fait

- `_allele_counts_by_sample(length_by_sample)` → `(ni_by_sample, nA_AA_by_sample)`, un
  seul passage par échantillon et par locus ; construit **dans `compute_FST`**, pas dans
  le dispatch : `FST` est le seul appelant de `_length_by_sample_and_individuals`, il n'y
  avait rien à partager entre statistiques, et le passer par `compute_all_statistics_microsat`
  aurait ajouté un mot-clé aux 11 statistiques pour rien.
- Deux structures séparées : `ni` ne dépend pas de l'allèle, et un allèle absent d'un
  échantillon n'a pas de clé (un `.get(al, (0, 0))` lirait un `ni` faux sinon).
- `_compute_FST_constants_for_two_samples_combined` prend six nombres (option B) : de
  l'arithmétique pure, formules inchangées caractère pour caractère. La lecture se fait
  dans `_compute_FST_constants_on_all_alleles_for_two_samples`, hors de la boucle pour ce
  qui ne dépend pas de l'allèle (`ni`, tables par échantillon).
- `_compute_ni_nA_AA_for_one_sample` supprimée ; son corps vit dans les tests comme
  `reference_compute_ni_nA_AA_for_one_sample`, l'oracle d'un test de propriété sur
  entrées aléatoires (graine fixe, 2 à 5 allèles, trois échantillons de tailles
  différentes, un allèle présent nulle part).

### 3. Le piège de l'ordre du `set`

La boucle sur les allèles accumule `s1l`, `s2l`, `s3l` en flottants dans l'ordre
d'itération de `unique_alleles`. Un `set` d'entiers n'est pas trié : sa disposition dépend
de l'ordre d'insertion dès qu'il y a collision (`{1, 9}` et `{9, 1}`), et les longueurs
d'allèles microsat (90-130) collisionnent. La version finale construit le `set` à partir
des clés des dicts par échantillon, qui sont dans l'ordre de première apparition : la
suite d'insertions *distinctes* est celle de l'ancien code (une réinsertion ne change pas
la table), donc l'ordre des sommes aussi. **C'est un couplage implicite**, vérifié par
`compare_particles_microsat` (30 particules x 152 valeurs, 0 différence) mais invisible
aux tests unitaires.

### 4. Erreurs de méthode, consignées

- **Double comptage dans le premier helper** : `for al in p` visite deux fois un
  homozygote `(x, x)`, et le corps comptait déjà les deux éléments en une passe : `nA = 4`,
  `AA = 2` au lieu de 2 et 1. Trouvé par l'exemple `[(100, 102), (100, 100)]` calculé à la
  main. Corrigé en `for x, y in pairs` avec un incrément par élément. Le test de propriété
  devient rouge avec l'ancienne boucle (vérifié en la remettant).
- **Conversion `defaultdict` → `.get` incomplète** : `AA[al]` laissé en indexation dans la
  compréhension, `KeyError` pour tout allèle jamais homozygote.
- **Tests redirigés vers des copies** : les trois tests unitaires d'origine avaient été
  pointés vers des copies `reference_*` figées, donc verts quoi que fasse `bridge/`.
  Un oracle compare le nouveau code à l'ancien ; il ne remplace pas le test de l'ancien.
- **Test de l'oracle mal indexé** : l'oracle renvoie `(ni, nA, AA)`, le helper `(nA, AA)` ;
  l'assertion comparait `AA` à `nA`. Comparer des tuples entiers plutôt que des champs.
- **Docstring du helper tronquée** par un copier-coller (accents lus en latin-1, phrases
  coupées), relevée à trois relectures de suite.

### 5. Mesurer : ce que le premier script faisait croire

`scripts/time_fst_microsat.py` (dérivé de `time_aml_microsat`) donnait `FST hors
préparation = -0,010 s`. Deux causes : un seul label pour des fonctions imbriquées (double
comptage) et ~3 551 appels enveloppés par particule (surcoût du wrapper). Après correction
des labels, séparés en lecture et comptage :

| Poste (médiane, 10 particules) | ms | part de `FST` |
|---|---|---|
| lecture de l'arbre (`_length_by_sample_and_individuals`) | 7 | 66 % |
| comptage (`_allele_counts_by_sample`) | 1 | 7 % |
| boucles paires x allèles | 3 | 27 % |
| `FST` | 10 | 100 % |

**Baseline sur `HEAD`** (worktree propre, un script ne chronométrant que `compute_FST`,
20 particules, `HEAD` et modifié alternés, deux passes, sous `nice`) :

| | `HEAD` | modifié | gain |
|---|---|---|---|
| `FST`, minimum | 19,5 / 19,2 ms | 9,5 / 9,3 ms | x2,0 |
| `FST`, médiane | 26,2 / 26,6 ms | 10,7 / 10,4 ms | x2,5 |
| statistiques, médiane | 74,3 / 74,5 ms | 61,1 / 59,8 ms | -13 ms |
| particule, médiane | 133,2 / 133,2 ms | 123,2 / 121,3 ms | -8 % |

Les deux passes concordent à ~1 ms. Le 10,8 ms prédit le 12/10 était juste.
Piège de worktree : `reference/` y est un dossier suivi par git, donc `ln -s` a créé le
lien *dans* ce dossier (`FileNotFoundError` sur `headerRF.txt`) ; retirer le dossier extrait
d'abord, dans le worktree seulement.

### 6. Ce qu'il reste

- `FST` : 7 ms de seconde lecture de l'arbre. Piste : dériver les paires `(x, x)` de
  `genotypes_by_sample_per_locus` (déjà partagé, ignoré par `FST`). Plafond ~6 % d'une
  particule, réaliste 4-6 ms ; à prouver équivalent sur un locus monomorphe et sur
  `<M>` haploïde avant d'y toucher.
- **Re-classer d'abord** : un label par statistique, une exécution, pour savoir où sont les
  ~46 ms de statistiques qui ne sont pas `FST` (`AML`, `LIK`, lectures partagées : chiffres
  du 12/10, non re-mesurés).
- La séance n'a pas lancé de rejeu : l'optimisation est neutre à graine égale, vérifiée par
  l'identité exacte, comme les précédentes.

## 2026-10-16 — Optimisation MicroSat, suite : lectures, `AML`, `H2P`, `FST` (statistiques 74 → 33 ms)

Suite de la section du 15/10 (elle remplace son §6, « Ce qu'il reste »). Même séance en
mode mentor : l'utilisateur écrit le code, la relecture et les mesures sont faites en
alternance avec `HEAD`. Tous les changements sont **identiques à graine égale**
(`compare_particles_microsat`, 30 particules x 152 valeurs, 0 différence), donc aucun
rejeu contre DIYABC n'était nécessaire.

### 1. Bilan (médianes, `toy_example1_ms_modified`, une particule en processus unique)

| | début de séance | fin |
|---|---|---|
| `FST` | 19-26 ms | **3,3 ms** |
| `AML` | 16,4 ms | **~9 ms** |
| `H2P` | 2,7 ms | 1,4 ms |
| lectures partagées | 17 ms | ~7 ms |
| toutes les statistiques | 74 ms | **~33 ms** |
| particule entière | 133 ms | **~93-96 ms** |

Les statistiques ne sont plus qu'un tiers de la particule : la simulation (~60 ms) est
maintenant la plus grosse moitié.

### 2. Les étapes, avec ce que chacune a donné

- **`_length_by_sample`, `list(tableau_numpy)` dans la boucle des allèles.** Chaque allèle
  (14 en médiane, 43 au maximum) reconvertissait tout l'échantillon en liste de scalaires
  numpy, puis comptait en Python. Sortir `tailles[sample_ids]` de la boucle ne rapportait
  que 2 ms ; `.tolist()` une fois par échantillon : lectures **17,5 → 9,7 ms**, particule
  -7 à -9 ms. Ma prédiction (2-3 ms) était trois fois trop basse.
- **Répartition des lectures** (espion sur les arguments réels, `perf_counter`, minimum de
  30 répétitions) : `_length_by_sample` 2,7 ms, `_genotypes_by_sample_and_individuals`
  6,4, `_length_by_sample_and_individuals` 6,5, `_individuals_by_sample` 6,3 (100 appels,
  4 `np.isin` chacun), décodage du variant 1,2 ms par passe x 3.
- **`_individuals_by_sample`** : table nœud → échantillon remplie une fois, contrôle « aucun
  ou plusieurs échantillons » **à l'écriture** (`any(table[nodes] != -1)`) puis sur
  `table[first_nodes]` (`min == -1`). Plus strict que l'ancien décompte, qu'un individu en
  double compensé par un individu manquant laissait passer. Statistiques -3 à -5 ms,
  invisible sur la particule. Trois erreurs en chemin : condition inversée (`-1 in` lève sur
  une entrée valide), puis `-1 not in` (ne lève que si **toutes** les cases sont prises),
  puis `enumerate(layout)` qui donne `(nom, nœuds)` et non le nom (`unhashable ndarray`).
  L'utilisateur avait remplacé l'oracle indépendant (boucle individu par individu) par
  l'ancien code `np.isin` : restauré.
- **`AML`**, 15,3 ms au départ : préparation 2,0, vectorisation 3,05, **vraisemblance
  10,3** (574 évaluations de 18 µs, du surcoût d'appel numpy sur ~100 éléments).
  - Blocs vides sautés dans `_log_likelihood_admixture` (une somme vide vaut `0.0`,
    `lik += 0.0` ne change aucun bit) : **16,4 → 12,5 ms**. 40 tests contre l'ancienne
    version (8 combinaisons de blocs vides x 5 valeurs de `a`, `==`) et 8 tests qui fixent
    qu'un bloc **incohérent** (un tableau vide, son jumeau non) lève la même `ValueError`
    de broadcast. Règle uniforme `any(taille != 0)` sur les trois blocs, après qu'une
    version testait `f1_x` seul pour les hétérozygotes.
  - **Refactor de `_prepare_triplet_for_admixture`** : l'`append` est sorti de la boucle,
    donc seul le dernier locus est gardé. **709 valeurs différentes sur 30 particules**
    (`AML_2_1.2.4` 0,941 → 0,0) alors que **359 tests passaient** (le test de la
    préparation n'avait qu'un locus). C'est le `compare` qui l'a vu.
  - **Cache par parent** (`frequency_cache`, créé dans `compute_AML_microsat`) : 12,2 →
    10,4 ms. Trois versions fausses : écriture dans `None` (`TypeError`), fonction sans
    `return` sur le chemin « pas de cache » (`None` itéré), et **calcul avant lecture du
    cache** : résultats justes, aucun gain, invisible à tout test de valeur.
  - **Cache par couple (focal, parent)** de quatre tableaux : le découpage en
    `_vectorize_parent_for_focal` seul **recule de 0,5 ms** (le classement des génotypes est
    refait 24 fois au lieu de 12), le cache le rattrape. Micro-banc sur les vraies données :
    ancienne voie 4,5 ms, nouvelle sans cache 5,1, avec cache 2,6, classement par focal
    (non fait) 2,0. Gain réel **-1 à -2 ms**. Deux versions fausses : clé `str(données)`
    (coût d'impression, fragile) puis vectorisation calculée **deux fois** à chaque échec
    (24 appels au lieu de 12, vu par l'espion). Les deux fonctions de l'ancienne voie ne
    sont plus dans `bridge/`.
  - **Non fait, à ne pas tenter sans revalidation** : évaluer `a` et `a + 0,001` ensemble.
    L'ordre des sommes flottantes changerait, et la dichotomie bascule sur le signe d'une
    différence de deux grandeurs proches.
- **`H2P`** : `_pool_allele_counts_for_two_samples` pesait 2,66 ms sur 3,0 (un `next(...)`
  parcourait `pop_2` pour chaque allèle de `pop_1`, 300 appels). Dictionnaire de `pop_2`
  construit une fois, boucle sur `pop_1` conservée (l'ordre fixe la somme flottante, et un
  allèle propre à `pop_2` reste ignoré) : **2,7 → 1,4 ms**. Seule différence : une longueur
  dupliquée dans `pop_2` (`dict` garde la dernière, `next` la première), jamais produite
  par `_length_by_sample`. Seul le test de propriété (300 tirages + 5 cas) voit la
  mutation « parcourir l'union ».
- **`bincount` dans `_length_by_sample`** : condition d'équivalence (tailles d'un locus
  distinctes) vérifiée, **0 doublon sur 1 499 loci**, 0 génotype négatif, 0 allèle `None`.
  `minlength=len(sample_ids)` au lieu du nombre d'allèles : `IndexError` pour un grand
  échantillon, **allèle de compte 0 perdu sans erreur** pour un petit. Gain **-0,5 ms** sur
  les lectures (ma prédiction : 1 ms).
- **`FST` sans seconde lecture de l'arbre** : `_pairs_from_genotypes` dérive les paires de
  `genotypes_by_sample_per_locus`, déjà calculé et ignoré. Équivalence prouvée d'abord
  (trois axes : ploïdie, monomorphe/polymorphe, layout) : un haploïde `(x,)` donne `(x, x)`,
  et le locus monomorphe est `(0, 0)` pour tous dans les deux représentations. **`FST`
  8,4 → 3,3 ms**, particule -12 ms (-11 %). Le test d'équivalence redéfinissait
  `_pairs_from_genotypes` dans le fichier de tests : il vérifiait sa propre copie.
  `pairs.pop(0)` en parallèle d'un `zip` remplacé par une liste construite avant la boucle.
  **À faire** : la docstring de `compute_FST` dit encore « non utilisé pour l'instant ».

### 3. Erreurs de méthode, consignées

- **Quatre erreurs que seul `compare_particles_microsat` a vues** : l'`append` hors de la
  boucle (709 valeurs), les caches qui ne cachent rien (résultats justes, donc invisibles
  aux deux), et une garde `AML` incohérente entre blocs. Un test de valeurs ne prouve pas
  qu'une optimisation optimise : l'espion de comptage d'appels (`monkeypatch` sur l'attribut
  du module, qui n'est lu qu'au moment de l'appel) est le test qui manquait chaque fois.
- **Tests sur un seul locus** (préparation, vectorisation, assemblage) : un bug d'ordre ou
  de boucle y est invisible. Deux loci **différents** au minimum, avec un génotype haploïde.
- **`approx` à la place de `==`** dans des tests censés prouver l'égalité exacte, et une
  valeur attendue (`-inf` pour une fréquence négative) écrite sans la dériver : le masque
  `freq > 0` l'écarte, le résultat est fini.
- **L'oracle remplacé ou recopié au lieu d'être conservé** (deux fois), et un test qui
  vérifie une copie locale au lieu de la fonction de `bridge/`.
- **Mes prédictions** : trois fois trop basses ou trop hautes (`_length_by_sample` 2-3 ms
  pour 8 réels, `bincount` 1 ms pour 0,5, vectorisation « la moitié de 5 ms » alors que le
  classement n'est pas divisé). Les mesures, pas les estimations, ont décidé.
- **`cProfile`** : `H2P` 13 ms contre 2,8 réels, `LIK` 32 contre 7,7. Il aurait envoyé la
  séance sur `H2P`, qui ne pesait que 2,7 ms.

### 4. Choses pratiques

- **Mesure** : `scripts/bench_time_stats.py` (un label par statistique, un wrapper par
  appel, 20 particules). Pour comparer, un worktree `HEAD` propre (`git worktree add
  --detach`, **retirer le `reference/` extrait avant de le lier**, sinon `ln -s` crée le lien
  dedans), `HEAD` et modifié **alternés, deux passes** : la machine dérive de ~1 ms d'une
  passe à l'autre.
- **Identité** : `ref_stats_ms.json` à la racine (non suivi), pris sur `HEAD` d'avant la
  séance. Il reste valable : aucun changement n'a touché le flux aléatoire.
- **Encodage** : le docstring de `scripts/bench_time_stats.py` et deux messages de commit
  (`8746a6d`, `optimisation de H2P`) contiennent des accents corrompus (`Ã©`) : copier-coller
  depuis le terminal.

### 5. Ce qu'il reste

- Statistiques ~33 ms : `AML` ~9 (la vraisemblance, 6,7 ms, ne baisse plus sans changer
  l'arithmétique), `LIK` ~8 (**à mesurer d'abord**, sommes flottantes par individu), lectures
  ~7 (`variant` décodé 3 fois par locus, ~3,5 ms ; un décodage passé en argument optionnel
  avec repli `None` serait exact), `FST` ~3, `H2P` ~1,4.
- **La simulation, ~60 ms, est maintenant la plus grosse moitié** : matrices de substitution
  (`_place_gsm_row_on_dense_grid`, 3 950 appels par particule), `sim_mutations`, généalogies.
  Hors du périmètre de cette séance (statistiques) ; à reprofiler d'abord au `perf_counter`.
- Le rejeu de 1 000 particules n'a pas été relancé : le tableau de performance de
  `CLAUDE.md` date du 12-14/10.

## 2026-10-19 — Optimisation MicroSat, suite : matrices par blocs, `LIK`, décodage unique, et le bilan des surcoûts

Suite des sections du 15/10 et du 16/10 (elle remplace leurs « Ce qu'il reste »). Même
séance en mode mentor : l'utilisateur écrit le code, je mesure et je relis. Toutes les
étapes sont **identiques à graine égale** (`compare_particles_microsat`, 30 particules x
152 valeurs, 0 différence), donc pas de rejeu contre DIYABC. **Le travail de timing est mis
en pause** à la fin de cette section.

### 1. Bilan (médianes, `toy_example1_ms_modified`, une particule en processus unique)

| | 16/10 | fin |
|---|---|---|
| particule entière | ~93-96 ms | **~66 ms** (133 ms au début de la série) |
| statistiques | ~33 ms | ~30 ms |
| simulation | ~60 ms | ~36 ms |
| matrices | 33,5 ms | 7,5 ms |
| `LIK` | 8,2 ms | 5,9 ms |
| lectures partagées (+ décodage) | 6,5 ms | 3,8 + 1,7 ms |

### 2. Les étapes

- **Les matrices étaient le plus gros poste** (31,8 ms, autant que toutes les statistiques) et
  personne ne les regardait : `cProfile` les montrait mais gonflées, et la séance portait sur
  les statistiques. Répartition au `perf_counter` de `build_transition_matrix_microsat_with_sni_numpy`
  (50 matrices de 79 x 79, motif 2) : boucle sur les 79 lignes **24,3 ms**, `_gsm_matrix_numpy`
  5,0, `MatrixMutationModel` 0,5. La boucle ne calculait rien d'irréductible :
  `_distribution_from_position` ne fait que `transition_matrix[n_minus]` ; la partie GSM est
  donc un **bloc à pas régulier par résidu** (`dense[r::motif, r::motif] = matrices[r]`), la partie
  SNI une matrice tridiagonale (0,5 de part et d'autre de la diagonale, plus les deux coins
  `[0, 0]` et `[-1, -1]` pour la masse repliée aux bords), et le mélange `gsm*(1-p) + sni*p`
  est élément par élément, donc identique sur la matrice entière. **33,5 → 8,1 ms, particule
  96 → 71 ms (-26 %)**. L'ancienne fonction a un domaine de validité étroit que j'ai vérifié
  avant d'écrire la grille de test : elle **lève** pour `n_alleles < 2 x motif` (un résidu à
  un seul état donne une matrice 1x1 et une division par zéro), donc le test couvre
  `n_alleles >= 2 x motif`. Trois tentatives de grille fausses : la mauvaise fonction appelée
  (la version `TPM` au lieu de `_numpy`), deux paramètres déclarés mais jamais lus (4 950
  tests, 2 min 29 s), puis deux appels qui ne recevaient pas les mêmes `kmin`/`kmax`
  (`kmax=5` en dur d'un côté). Une matrice SNI écrite sans maîtriser l'indexation numpy :
  exercice dans un terminal avec `sni[i, i+1] = 0.5` et la vérification contre
  `_sni_row_on_dense_grid` ligne à ligne.
- **`LIK`** : 8,9 ms, dont 3,0 de préparations par appel (`count_j`, `total_counts`, `b`, `a`)
  refaites pour chacune des 12 paires ordonnées. `nal` (`_count_alleles`) calculé une fois par
  locus, `count_j`/`total_count_j` (`_compute_counts_for_one_sample`) une fois par échantillon
  et par locus, passés en arguments optionnels. **8,2 → 5,9 ms**. Trois défauts : le repli à
  `None` manquant (la fonction seule levait `TypeError`, invisible au `compare` car
  `compute_LIK` fournit tout), l'oracle des tests nommé **comme la fonction testée** (il
  masquait la vraie fonction pour tout le fichier), et une valeur attendue fausse
  (`test_count_alleles` attendait 4 : l'allèle 197, de compte total nul, ne doit pas être
  compté — c'est exactement le bug du 24/09).
- **La vectorisation de `LIK` n'a pas été faite, mais mesurée** (36 000 valeurs réelles de
  `num/den`) : `np.log10` d'un scalaire et d'un tableau sont **identiques bit pour bit** ;
  `math.log10` ne l'est pas ; `np.sum` du tableau des logs diffère de la soustraction
  séquentielle du code dans **51 %** de 1 800 segments de 20 ; `np.cumsum(...)[-1]` dans 0 %.
  Le danger est donc la somme, pas le logarithme, et `np.cumsum` le contourne. Mais le plancher
  d'une version par couple (4 appels numpy sur 20 éléments x 600) est 1,9 ms contre ~4,5 ms
  de boucle actuelle avec la formule complète : sur 20 éléments, c'est le coût d'appel qui
  domine. Mémoïser par génotype ne rapporte rien (17 génotypes distincts sur 20). Un schéma
  par locus et pour les 12 paires à la fois pourrait gagner ~3 ms (prototype d'abord, arrêt
  si < 2 ms).
- **`_gsm_matrix_numpy`** (45,8 µs, 100 appels) : la puissance `(1-m)**(d-1)` était évaluée sur
  les N² cases pour 40 exposants distincts. Un vecteur de puissances lu avec la matrice des
  distances (`vecteur[d]`) coûte 3,6 µs au lieu de 10,4. **Piège** : le vecteur construit par une
  compréhension de liste Python (`(1-m)**(a-1)`) **n'arrondit pas comme numpy** — 15 des 45
  couples `(hi, m)` essayés diffèrent (écart relatif ~2,7e-16) ; il faut le construire par numpy
  (`(1-m) ** np.arange(...)`). Le test de propriété avec `m = 0,1` seul aurait laissé passer la
  mauvaise version. Gain **0,5 ms** (j'avais prédit 1).
- **Décodage unique du variant** : `_length_by_sample` et `_genotypes_by_sample_and_individuals`
  faisaient chacune `next(ts.variants())` et reconstruisaient la liste des tailles.
  `_decode_locus` renvoie `(tailles par allèle, indice d'allèle par nœud)` une fois par locus ;
  les deux lectures ont un argument optionnel `decoded=None`. **Statistiques -2,1 ms** (la
  ligne « lectures partagées » affiche -3 ms mais le décodage sort de son chronomètre : lire la
  ligne totale). Trois erreurs : `decoded[1]` contenait les **tailles par nœud** au lieu des
  indices (double indexation), une liste Python indexée par un tableau (`TypeError`), et une
  fonction qu'on n'avait pas à toucher (`_length_by_sample_and_individuals`) dont le
  `next(...)` avait été retiré (`'generator' object has no attribute 'alleles'`). Les autres
  statistiques n'ont **pas** besoin de l'argument : elles reçoivent les deux listes déjà
  calculées ; la règle « un intrant partagé est un mot-clé sur toutes les statistiques »
  ne vaut que quand elles le lisent. `variant.genotypes` est un tableau en lecture seule qui ne
  possède pas ses données : vérifié stable après d'autres décodages et un `gc.collect()`.

### 3. Où est passé le temps restant : les surcoûts

Planchers mesurés en micro-banc :

| Opération | Coût |
|---|---|
| `msprime.sim_mutations`, modèle à 2 allèles | 129 µs |
| idem, modèle à 79 allèles | 130 µs (la taille du modèle ne coûte rien) |
| `msprime.sim_ancestry`, création du générateur | 1 450 µs |
| idem, coût marginal par arbre (20 haploïdes, 1 population) | 65 µs |
| appel numpy sur 20 éléments | 0,4 à 0,9 µs |
| pré-valider la démographie avant `sim_ancestry` | aucun effet (1,84 contre 1,83 ms) |

Les 66 ms se répartissent ainsi :

| Catégorie | Temps | Part |
|---|---|---|
| coût fixe des appels `msprime` (50 x 130 µs + 2 x 1 450 µs) | ≈ 9,4 ms | 14 % |
| calcul réel de `msprime` (déduit par soustraction, pas chronométré) | ≈ 17 ms | 26 % |
| matrices | 7,5 ms | 11 % |
| statistiques | 30,2 ms | 46 % |
| démographie, tirages, divers | 0,3 ms | < 1 % |

**Environ 38 ms (57 %) sont du surcoût de notre propre code** (petites opérations numpy et
boucles Python), pas du calcul : par exemple les 574 évaluations de la vraisemblance d'`AML`
valent ~6,9 ms de coût d'appel. Les 17 ms de calcul réel de `msprime` sont une soustraction, et
mon micro-banc de `sim_ancestry` (20 haploïdes, une population) sous-estime le pipeline (4
populations, changements de taille). Seul le **regroupement** des petites opérations
peut les supprimer, pour 10 à 15 ms au mieux, chacun avec un risque d'ordre des flottants :
les 24 triplets d'`AML` avancés ensemble dans la dichotomie, `LIK` par locus avec `np.cumsum`,
les matrices de plusieurs loci dans un tableau 3-D, les boucles des petites statistiques.

### 4. Erreurs de méthode, consignées

- **Une grille de test à 4 950 cas dont deux axes ne servaient à rien**, appelant la mauvaise
  fonction : avant de paramétrer, vérifier que chaque paramètre est *lu*, et que le test appelle
  bien la fonction qu'il prétend tester.
- **Le test à une seule valeur d'un paramètre qui compte** (`m = 0,1`) : il aurait laissé passer
  la version fausse. Une grille doit croiser les paramètres dont dépend l'arrondi.
- **L'oracle nommé comme la fonction testée** (deux fois dans la séance) masque la fonction
  réelle pour tout le fichier de tests ; toujours `_reference_...`.
- **Une valeur attendue écrite sans la dériver** (`4` pour `nal`, `-inf` pour une fréquence
  négative) : c'est le test qui avait tort, la fonction avait raison.
- **Mes prédictions** : matrices 18-22 ms attendus pour 25 réels (trop bas), `LIK` 2-2,5 pour
  2-3, `_gsm_matrix_numpy` 1 ms pour 0,5 (trop haut), décodage 1,2 ms pour 2,1 (trop bas).
- **Un chronomètre qui déplace le coût** : le décodage unique fait baisser la ligne « lectures
  partagées » de 3 ms alors que le total des statistiques ne baisse que de 2,1 ms.

### 5. Choses pratiques

- `scripts/bench_time_stats.py` (un label par statistique). Le chronomètre de la **simulation**
  (patch des fonctions extérieures `build_matrix_microsat_per_locus`,
  `_simulate_ancestries_for_loci`, `msprime.sim_mutations`, `microsat_mutation_simulation_per_locus`,
  `build_random_demography_for_scenario_index`) n'a **pas** été conservé : à refaire en 20 lignes.
  Attention : `sim_ancestry` renvoie un générateur paresseux, son chronomètre ne compte que la
  création.
- 582 tests, `ref_stats_ms.json` toujours valable (aucun changement n'a touché le flux
  aléatoire).
- Charge machine : une passe de mesure à 158 ms (tous les postes doublés) était une perturbation
  extérieure (charge 5,4) ; la refaire plutôt que de la commenter.

### 6. Ce qu'il reste

- **Le rejeu de 1 000 particules n'a pas été relancé.** Le tableau de performance de `CLAUDE.md`
  (MicroSat 20,4 s, 8,9x) date du 12-14/10. Estimation non mesurée : 1 000 x 66 ms / 8 cœurs
  ≈ 8 à 10 s, environ 4x DIYABC. `scripts/benchmark_1000.py`, seul sur la machine.
- Les pistes de regroupement de la section 3 (10 à 15 ms au mieux, risque d'ordre des
  flottants), et ~1 ms chacune pour les 8 petites statistiques et les tuples par individu des
  lectures partagées.

### 2026-10-20 — Piste abandonnée : `LIK` par tableaux

Prototype puis implémentation de `_compute_LIK_all_pairs_for_one_locus` : tous les couples
(testé i, référence j) d'un locus en une quinzaine d'opérations numpy sur des tableaux
`(j, i, n)`, au lieu de 12 boucles Python sur les individus. **Exact** (0 différence sur
300 loci aléatoires comparés couple par couple, et sur les 30 particules), grâce à trois
précautions mesurées : le même ordre d'évaluation de `1 + b + c` (une parenthèse décalée fait
échouer un test), `np.cumsum` au lieu de `np.sum` (qui diffère de la soustraction séquentielle
dans 51 % des segments de 20), des cases de remplissage à `1.0` (`log10(1.0) = 0.0`).
Gardes avec repli sur la boucle : échantillon absent, allèles différents d'un échantillon à
l'autre, tailles dupliquées, allèle de génotype inconnu.

**Gain en situation : `LIK` 5,8 → 5,0 ms (−0,8 ms), soit ~1,2 % d'une particule**, contre
−2,0 ms mesuré sur le prototype, qui ne payait ni les gardes ni l'encodage : l'encodage des
génotypes en indices coûte 1,2 ms de passes Python (dont 0,27 pour la garde « allèle inconnu »)
et la partie numpy 2,5 ms (≈ 50 µs par locus de petits appels). **Abandonnée** : trois fonctions,
une branche de repli et une douzaine de tests pour ce gain ne valent pas la maintenance. Critère
retenu pour la suite : sous ~1 ms par particule, ne pas ajouter de fonction. Le travail
a été conservé hors dépôt (`git diff` de 619 lignes) et n'est pas versionné ; ce paragraphe
suffit à refaire l'essai.

À retenir de cette piste, au-delà de `LIK` : un prototype mesuré hors dépôt sous-estime le coût
des gardes et de la conversion des structures Python (listes de tuples) en tableaux ; pour
regrouper des calculs en numpy il faut que les données arrivent déjà sous forme de tableaux.
Ce qui est resté : `_reference_compute_LIK` et `test_compute_LIK_vs_reference`, qui vérifient
que la `compute_LIK` commitée (avec `nal` et `count_j` hissés) égale l'algorithme d'origine sur
des données réelles, et la réutilisation du `MatrixMutationModel` (−0,55 ms).


## 2026-10-21 — Optimisation IndSeq (MAF > 0 et sans filtre) : réplicats légers, flux unique, et une référence DIYABC sans filtre

Session menée en mode mentor (l'utilisateur écrit le code, Claude guide, mesure et relit). Partie de
`toy_example3_500loci` à 6,7x DIYABC (benchmark du 19/10), elle a fini par deux chantiers qui ne sont pas
de la vitesse : une référence DIYABC fausse (le filtre MAF n'avait pas été appliqué) et un défaut de
fond sur les loci `<M>` et `<Y>`, resté ouvert.

### 1. Bilan (une particule en processus unique, médianes, 30 particules)

| `toy_example3_500loci` (500 `<A>`, MAF 0,05) | Particule | Par tentative |
|---|---|---|
| Départ de session (`78b33ea`) | ~265-280 ms | ~233 µs |
| + tirage de l'arête sans `ts.tables` | ~220 ms (−16 %) | |
| + réplicats légers (pas de `TreeSequence`) | ~156 ms | |
| + `_derived_count` pour les feuilles | ~152 ms | |
| + appel direct de `Simulator.run` | ~140 ms | ~140 µs |
| + flux unique (un seul `Simulator`) | ~136 ms (profil) | |

Boucle `with_maf_filter` seule, 8 particules réelles : 144 → 141 → 130 ms (raccourci feuille, puis `run`
direct), sortie identique (même hachage).

| `human` (5000 `<A>`, sans filtre) | Avant | Après |
|---|---|---|
| Par locus | 292 µs | 230 µs |
| Une particule (processus unique) | 1,52 s | 1,27 s |
| Benchmark 1000 particules (16 workers, une exécution) | 238,4 s contre 129,7 s (1,8x) | **171 s contre 127 s (1,35x)** |

`toy_example5_with_maf` (500 loci avec `<X>/<M>/<Y>`, filtre actif des deux côtés) : DIYABC 7,0 s, nous
23,0 et 23,7 s, soit 3,3x. Par cœur : DIYABC ~48 ms de CPU par particule (48 s de CPU utilisateur pour 1000
particules à `-t 4`), nous ~166-182 ms (~3,5x).

### 2. Les étapes, avec ce que chacune a donné

1. **Le tirage de l'arête relisait `ts.tables`** (`_draw_single_mutation_edge_child`). Premier accès sur
   un `TreeSequence` neuf : un `TableCollection` complet est construit (le profil montrait
   `tables.py:__init__` 8 fois par tentative). Lecture directe de `ts.edges_child`, `ts.edges_parent`,
   `ts.nodes_time` : 35 → 13 µs, même nœud tiré sur 300 arbres. −16 % d'une particule. Mon premier
   chronométrage par étape donnait 11,8 µs : il mesurait des arbres déjà « chauffés », voir section 3.
2. **Ne construire les génotypes que des loci acceptés** (helper `draw_mutation_and_derived_count`,
   `tree.num_samples`) : −3 % seulement, car la part rejetée de `simulate_snp_genotypes` était moins grande
   que ce que le bloc de 29 % laissait croire.
3. **Réplicats légers** : le cycle d'un réplicat dans msprime est `run` (C) → `finalise_tables` → `asdict` →
   `fromdict` → `tree_sequence()` → `reset`. Seul `run` est du coalescent (~40 µs sur 114). En pilotant le
   `Simulator` à la main (`ancestry._parse_sim_ancestry`, puis lecture de `sim.tables.asdict()`), les
   arbres sont **identiques bit à bit** (arêtes, temps, drapeaux, 500 réplicats) pour ~70 µs au lieu de
   ~125. Gain net par tentative, avec un comptage des copies dérivées en Python pur : 182 → ~112 µs.
   Le nombre de copies sous un nœud se calcule en une boucle sur les arêtes triées par temps de parent
   croissant (`count[parent] += count[enfant]`) ; le masque des descendants, en ordre inverse. Validé contre
   tskit sur **tous les nœuds** de 5 arbres.
4. **`_derived_count` pour une feuille** : 45 % des tirages tombent sur un nœud échantillon (branche
   externe), son compte vaut 1. 6,7 → 3,7 µs en moyenne. Le test doit venir **avant** la conversion
   `is_sample.astype(int).tolist()`, sinon on paie la conversion pour rien.
5. **Appel direct de `_msprime.Simulator.run`** : le `run()` de msprime refait à chaque réplicat
   `model._as_lowlevel()` (`dataclasses.asdict` + `deepcopy`), de la journalisation et une boucle sur les
   modèles. 64 → 57 µs par arbre, arbres identiques. **Piège** : un appel renvoie 1 (`MAX_EVENTS`) quand
   la simulation dépasse `max_events` ; il faut rappeler tant que le code vaut `ExitReason.MAX_EVENTS`,
   puis seulement `finalise_tables`. Mesuré : avec `max_events=20`, un seul appel renvoie 1 et
   `finalise_tables` écrit un arbre de 99 arêtes sur 158, sans erreur. Avec `max_events=20`, la suite des codes
   renvoyés est 1, 1, 1, 1, 0 (cinq appels) ; le test force `_LIGHT_EVENT_CHUNK` à 20 et à 1.
6. **Flux unique d'arbres au lieu de lots** (`simulate_light_replicates(num_loci=None)` avec
   `itertools.count()`). Un `Simulator` coûte ~1,8 ms à créer, dont ~1,4 ms d'initialisation en C (blocs
   de 64 k). Avec ~1400 tentatives et des lots de 125, c'est 12 créations : 104 → 83,5 ms pour 1400 arbres.
   La graine de mutation de la tentative `k` (`batch_index * batch_size + attempt_in_batch`) n'est autre
   que le numéro global `k` : seule la graine du flux change. **Le flux obtenu est identique à celui d'un
   seul gros `sim_ancestry` de l'API publique** (300 arbres comparés), ce qui permet un oracle exact dans
   les tests. Les particules qui tiennent dans le premier lot restent identiques à l'ancien code ; les
   autres changent de flux, statistiquement neutre (section 4).
7. **Branche sans filtre** (`maf == 0.0`) : même générateur, une fonction sœur
   (`simulate_snp_genotypes_from_light_replicates`) avec un seul `random.Random(seed)` pour tout le flux,
   comme l'ancienne. Sortie **identique** (contrôle exact) : `human` 30 particules / 3900 valeurs,
   `human_seriel` 10 / 1300, `toy_example5` 30 / 1530. Écriture des génotypes : la compréhension
   `[1 if masque[s] else 0 for s in ids]` coûtait 18,5 µs par locus, `masque[ids].astype(int).tolist()`
   5,6 µs, mêmes entiers Python.
8. **Layout** : un `LightReplicate` ne porte pas les individus, donc pas de layout. Un `TreeSequence` d'un
   réplicat par l'API publique (`next(simulate_independent_loci(num_loci=1, ...))`), construit une fois par
   particule (1,4 ms), suffit : le layout ne dépend ni de la graine ni de l'arbre (identique pour trois
   graines sur `human`, 4 × 60 nœuds), et son total égale `rep.is_sample.sum()` (240).

### 3. Erreurs de méthode, consignées

- **Micro-benchmark sur des objets déjà touchés.** `ts.tables` est mis en cache par `TreeSequence` : mes
  répétitions prenaient le minimum sur des arbres déjà accédés (0,1 µs), la boucle réelle voit des arbres
  neufs (18 µs). Le profil de la vraie boucle (8 constructions de tables par tentative) a contredit mon
  chronométrage par étape.
- **Lecture générique d'un reftable DIYABC (déjà une règle, retombée dedans).** `pandas.read_csv(sep=r"\s+")`
  sur `first_records_of_the_reference_table_0.txt` : 57 ou 58 champs par ligne, colonnes décalées, d'où des
  KS à `p ~ 1e-200` et un `HWv_3` de 0,28 (une variance d'une quantité bornée à [0,1] ne dépasse pas
  0,25 : le signe qu'il fallait chercher une erreur de lecture). Corrigé par `rewrite_real_reftable_txt`.
- **Trois jeux de graines msprime contre UN reftable DIYABC pris pour trois répliques.** J'avais conclu à un
  « −3,5 % persistant » (39/50 négatifs, 9 colonnes flaggées dans les 3 jeux). Un second reftable DIYABC
  du jeu complet (fait par l'utilisateur) ne montre aucune colonne divergente. Retiré.
- **Notebook de comparaison à `scenario = 1`** : 314 lignes sur 1000, `FST3m_1.2.3` avec `ks_stat = 0,1188`
  affichait `p = 0,022` (cohérent avec ~320 par côté) au lieu de ~1e-6. Le compte « 3 colonnes » de
  l'utilisateur venait de là, le même rejeu en donne 15 sur les trois scénarios.
- **Références périmées.** `ref_p3_avant_te5.json` (enregistrée avec 100 loci) comparée au dossier régénéré
  à 500 loci : 1496 différences sur 1530. `ref_p3_avant_te3.json` réécrite par une relance par erreur :
  ce n'était plus un « avant ». Le critère a joué : la référence de `human` datait de 14:59, avant le
  commit de la piste 3 (15:01) et la modification suivante (15:21).
- **Réensemencer un `Simulator`** (`random_generator.seed = s; reset()`) : l'attribut est modifiable et
  coûte 5 µs au lieu de 1,8 ms, mais les arbres ne sont pas ceux d'un `Simulator` neuf (~10 % des
  réplicats diffèrent, même sur un simulateur jamais utilisé ; avec deux `reset()` le premier lot est
  identique, avec un seul non). L'état d'allocation interne décide quels lignages sont tirés. Le flux
  unique (étape 6) obtient le même gain sans cela.
- **Erreurs de signature à répétition dans le code relu** (utile pour la revue) : `batch_index += 1` absent
  d'une branche (le lot 0 se rejoue, graine 456 : 31 tentatives pour un lot de 20) ; un `next(...)` oublié
  autour de `simulate_independent_loci(num_loci=1)` (renvoie toujours un générateur) ; `attempt_in_batch`
  resté dans une branche qui n'a plus de lots ; test qui passe à vide parce qu'un `islice` est épuisé par
  un `len(list(...))` avant le `zip` ; `all(t is trees[0] ...)` vrai si tous les `tree` valent `None`
  (il faut `trees[0] is not None`) ; une signature de fonction partagée changée sans mettre à jour deux
  appelants (39 tests rouges).

### 4. La référence DIYABC sans filtre, et ce qu'elle a coûté

`reference/toy_example5_with_maf` donnait 50 colonnes sur 57 avec `p < 0,05`, une médiane de +1145 % et
`HWm_1` à 0,088 (DIYABC) contre 0,154 (nous). Les trois époques du code (début de session, `HEAD`, arbre
actuel) donnaient le même écart : pas un effet de nos optimisations. Désactiver le filtre chez nous
ramenait `HWm_1` à 0,0886 : c'est **DIYABC qui n'avait pas appliqué le filtre**.

Cause amont (donnée par l'utilisateur) : le `.snp.bin` et le `.snpbin.txt` d'une exécution précédente
étaient restés dans le dossier ; DIYABC ne reconvertit pas le `.snp` quand le binaire existe, donc n'écrit
pas `maf.txt`. Le `.snp.bin` conservé était d'ailleurs identique octet pour octet à celui que DIYABC
régénère : c'est sa présence qui bloquait, pas son contenu.

Mécanisme dans le C++ : le MAF n'est **pas** dans le `.snp.bin`. `DataC::ecribin` (`data.cpp:1083`)
l'écrit dans `maf.txt` au moment de la conversion, `DataC::libin` (`data.cpp:1137`) le relit quand un
`.snp.bin` existe, et fixe `maf = 0.0` s'il est absent, sans message. Le `.snpbin.txt` portait bien
`<MAF=0.05>`, trompeur : DIYABC ne le lit pas. Vérifié sur trois exécutions de 1000 particules :

| Entrées | `THIS->MAF` | Durée (`-t 16`) | `HWm_1` / `FST1v_1` |
|---|---|---|---|
| `.snp.bin` et `.snpbin.txt` restés, `maf.txt` absent (le dossier d'origine) | 0 | 3 s | 0,088 / 0,763 |
| `.snp.bin` présent, `maf.txt` créé (`0.05`) | 0,05 | 7 s | 0,149 / 0,327 |
| pas de `.snp.bin` (régénéré) | 0,05 | 7 s | 0,142 / 0,306 |

Même `.snp.bin` octet pour octet dans les deux dernières lignes, même header : seul `maf.txt` changeait.

**Validation de la piste 3 contre le reftable propre** (1000 particules, 50 statistiques, lecture
rectangulaire, arrondi à 6 décimales avant le KS) : arbre actuel 11 colonnes à `p < 0,05` (aucune à
`p < 0,001`, tête de liste `FST1m_2`, `FST2m_1.2`, `FST3m_1.2.3`), signes 41/50 négatifs, médiane −3,6 % ; code d'avant la piste 3 12 colonnes (même famille `FST`), 39/50,
−3,5 %. Indiscernables. Le décalage de −3,5 % est le même sans filtre (DIYABC sans filtre contre nous
sans filtre : −3,3 %), puis disparaît sur un second reftable : il n'était pas établi (section 3).

**Dissociation par type de locus** (une variante de header par type, DIYABC relancé à chaque fois, filtre
actif, même rejeu) :

| Loci | Colonnes `p < 0,05` | Signes négatifs | Médiane de l'écart | `FST*m` |
|---|---|---|---|---|
| `<A>` (350) | 0/50 | 28/50 | −0,02 % | −0,03 % |
| `<X>` (50) | 1/50 | 11/50 | +1,3 % | +1,8 % |
| `<M>` (50) | 45/50 | 38/50 | −7,7 % | −8,9 % |
| `<Y>` (50) | 42/50 | 13/50 | +8,5 % | +10,6 % |
| `<X>+<M>+<Y>` | 11/50 | 10/50 | +1,5 % | +0,9 % |

Le jeu observé n'a que 100 loci de chaque type haploïde : DIYABC refuse `150 <X>` (« Not enough loci of
type <X> found in the datafile »).

**Réplication indépendante** (trois reftables DIYABC de plus par type, initialisation du générateur
`./diyabc -p ./ -n "t:16;s:11;f:"` puis run séparé, car `-n` s'arrête après avoir écrit
`RNG_state_0000.bin` ; `N1` moyen 14 682 / 15 260 / 14 586, donc des priors réellement différents) :
`<M>` −7,2 / −7,8 / −7,0 %, `<Y>` +10,3 / +10,0 / +9,6 % (39 à 43 colonnes sur 50 flaggées). Le signe
et l'ordre de grandeur ne bougent pas : **réel**.
Avec le code de début de session (`78b33ea`), mêmes chiffres au centième près : pas une régression.
Sans filtre : `<M>` −10,2 %, `<Y>` +14,4 % : pas le MAF. `coalescence_coefficient` reproduit
`DataC::cal_coeffcoal` (`A`: `16 s (1−s)`, `X`: `18 s (1−s)/(1+s)`, `Y`: `2 s`, `M`: `2 (1−s)`) et notre
`parse_sex_ratio` donne 0,299999 contre `sexratio=0.3` dans le journal de DIYABC : écartés. Dans le jeu
mixte les deux écarts se compensent presque, d'où l'absence de colonne divergente sur le second reftable.

**Chronométrage et passage à l'échelle.** Le « 7,2x » de l'utilisateur comparait 22 s (filtre actif) à
3,04 s (DIYABC sans filtre, sans `maf.txt`). À conditions égales : 23 s contre 7 s, 3,3x. DIYABC à
`-t 4 / 8 / 16` : 12,6 / 7,6 / 7,0 s ; nous à 8 et 16 workers : 26,8 et 23 s. Les deux gagnent 8 à 17 %
au-delà des 8 cœurs physiques (hypothèse d'un passage à l'échelle parfait de DIYABC, que j'avais avancée
sur la foi du 3,04 s, falsifiée par cette mesure).

### 5. Choses pratiques

- Worktree propre pour une référence « avant » : `git worktree add --detach <tmp> <commit>`, retirer le
  dossier `reference` extrait avant de refaire le lien `ln -s`, copier `compare_particles_snp.py` (non
  suivi par git), sauver depuis le worktree, comparer depuis l'arbre principal. Vérifier dans le worktree
  que le code ancien est bien celui attendu (par exemple que la branche modifiée n'y est pas câblée).
- Un `git commit --amend` d'un commit déjà poussé crée un commit divergent (`devant 1, derrière 1`) ; la
  sortie propre est `git reset --soft origin/main` puis un commit normal.
- `git add -p` pour séparer deux pistes d'un même fichier : vérifier `git diff --cached` avant le commit ;
  un commit qui oublie `configuration.py` ne s'importe pas seul (`ImportError`), à tester dans un
  worktree.
- Contrôle de mutation sur une **copie du dépôt** (`cp -r bridge tests`), jamais sur l'arbre de travail ;
  un motif de remplacement qui ne s'applique pas laisse passer le test vert : l'`assert` sur
  `s.count(ancien) == 1` est indispensable (un motif avec une ligne blanche à espaces avait échoué sans bruit).
- Espion sur une fonction C : on ne patche pas la méthode d'une classe d'extension, on remplace le **nom**
  `_msprime` dans le module testé (la fonction le cherche dans ses globales à chaque appel).
- `printf "%6.2f"` avec une locale française refuse `12.588` (virgule décimale) et tronque : lire les
  sorties brutes.

### 6. Ce qu'il reste

- **`<M>` et `<Y>`** (voir Open work dans `CLAUDE.md`) : le banc d'essai est prêt (une variante de header par
  type, 7 s de DIYABC, un rejeu). Pistes : échantillons de `<Y>` (mâles seuls), de `<M>`, mutation sur
  l'arbre partagé.
- **Fait le 22/10 : `_derived_mask` limité aux arêtes dont le parent n'est pas plus jeune que le nœud muté**
  (un préfixe du tableau, car les arêtes sont triées par temps de parent ; `side="right"` est indispensable,
  les arêtes des enfants du nœud ont son propre temps), **et masque d'un seul nœud pour une feuille** (48 %
  des tirages). 30,7 → 23,6 µs avec le préfixe seul, → **16,5 µs** avec le cas feuille (800 loci réels de
  `human`, masques identiques). Particule de `human`, mesure alternée contre `HEAD` : 1,23 / 1,22 / 1,18 s →
  1,12 / 1,12 / 1,11 s (−5 à −9 %). Rien de mesurable sur la boucle MAF (127 contre 128 ms) : le masque n'y
  tourne que pour les ~500 loci acceptés. Identité : `human`, `human_seriel`, `toy_example5`,
  `toy_example3_500loci`. Contrôles de mutation : `side="left"` rend le test contre tskit rouge ; le cas
  feuille n'est qu'une affaire de vitesse (aucun test ne peut rougir), à vérifier par la mesure. Étape de
  méthode : le préfixe seul ne donnait que la moitié du gain, les conversions fixes (liste de 480 éléments,
  retour en tableau) étaient le reste.
- **Mesuré et écarté : le même préfixe dans `_derived_count`.** Sur 80 gènes il est plus lent (3,7 → 4,1 µs,
  le coût fixe du `searchsorted` annule l'économie d'une boucle déjà courte). Croisement mesuré sur une
  population constante : −82 % à 20 gènes, −39 % à 40, −17 % à 80, 0 % à 160 (318 arêtes), +1 % à 240, +3 %
  à 320 ; sur la démographie à 4 populations de `human` : +17 % à 240 gènes (12,1 → 10,1 µs), mais la
  fonction n'y est pas appelée (elle ne sert que dans la boucle MAF). Au mieux ~2 ms par particule, avec un
  seuil qui dépend de la démographie : sous la limite de 1 ms par fonction ajoutée, laissé à la version
  simple (cas feuille seul). Un deuxième branchement (seuil sur le nombre d'arêtes) a été envisagé et non fait.
  Piège de la mesure : un contrôle de mutation sur `_derived_count` qui inclut les tests de boucle MAF
  peut tourner sans fin (un compte faux empêche un locus d'atteindre le seuil et `with_maf_filter` retire
  des mutations à l'infini) : toujours un `timeout`, et le seul test contre tskit.
- Réutiliser un `Simulator` entre lots : −10 %, change le flux, exige un rejeu (voir étape 6 et section 3).
- `seed_offset` pour le rejeu SNP (seule la chaîne MicroSat l'a).
- Le benchmark à 1000 particules de `toy_example3_500loci` et de `human_seriel` n'a pas été relancé après
  l'appel direct de `run` et le flux unique ; les chiffres du tableau de `CLAUDE.md` pour ces deux lignes
  sont marqués comme tels.
- Ménage : une ligne `counts_per_sample:` tronquée dans l'`Args:` de `simulate_snp_genotypes`. (Corrigé le 22/10 :
  `draw_mutation_and_derived_count` et `genotypes_from_mutated_node` NE sont PAS du code mort : elles servent au repli
  de `with_maf_filter` et, sans garde de version, au chemin principal de `with_maf_filter_shared_ancestry` (`<M>`/`<Y>`).)

## 2026-10-22 — Le « défaut » `<M>`/`<Y>` est le mode de DIYABC (sex-ratio forcé à 0,5), et `<A>` ignore le sex-ratio

Suite du 21/10 : les écarts par type (`<M>` −7 %, `<Y>` +9 %) ont une cause trouvée en lisant
`DataC::loadfromfile` (`data.cpp:1636-1664`) et vérifiée par six rejeux et deux reftables frais.

### 1. Ce que fait DIYABC

- **Un `.snp.bin` existe** : `libin`, puis `cout << "sexratio=" << ...` (la valeur lue, 0,3), puis
  **`this->sexratio = 0.5;`** puis `cal_coeffcoal`. Le `<NM=...>` du `.snp` est ignoré. Le journal affiche
  `sexratio=0.3`, ce qui masque l'écrasement.
- **Pas de `.snp.bin`** : lecture du `.snp` en texte, `cal_coeffcoal` avec le vrai sex-ratio, écriture du
  binaire, **relecture** (`libin` rend 0,3), `cal_coeffcoal` à nouveau : vrai sex-ratio.
- Le comportement dépend donc de l'existence du binaire : premier run vrai ratio, runs suivants 0,5.
  Coefficients à 0,3 (`cal_coeffcoal`, `data.cpp:1589-1605`) : premier run `A` 16 s (1−s) = 3,36,
  `X` 2,91, `Y` 0,6, `M` 1,4 ; runs suivants `A` 4, `X` 3, `Y` 1, `M` 1.

### 2. Notre code

`coalescence_coefficient` reproduit `cal_coeffcoal` et `X`/`Y`/`M` reçoivent
`rescale_demography(coefficient / 2)` en ploïdie 1 avec le vrai sex-ratio. **`<A>` n'est pas remis à
l'échelle** : il garde la démographie telle quelle, équivalente au coefficient 4 (sex-ratio 0,5).

### 3. Les mesures (`toy_example5_with_maf`, sex-ratio 0,3, une variante de header par type, MAF actif)

| Mode de DIYABC | `<A>` | `<X>` | `<M>` | `<Y>` |
|---|---|---|---|---|
| `.snp.bin` présent (0,5), nous à **0,3** | −0,02 % | +1,3 % | −7,0 à −7,8 % (3 reftables) | +8,5 à +10,3 % (3 reftables) |
| `.snp.bin` présent (0,5), nous à **0,5** (`<NM=1NF>` dans une copie du `.snp`) | identique | −0,8 % | +0,8 / +0,2 / −0,2 % | −0,3 / +0,9 / −0,1 % |
| conversion fraîche (0,3), nous à 0,3 | **−6,7 %, 37/50 colonnes, `FST*m` −6,9 %** | −0,02 % | +1,5 % (2/50) | −0,2 % (0/50) |

Avec 0,5 de notre côté, les six reftables `<M>`/`<Y>` passent à 0 ou 1 colonne flaggée sur 50. Le défaut
est `<A>` en mode premier run : le taux de coalescence par paire de DIYABC est `2 / (16 s (1−s) N)`
(3,36 → 0,595/N) contre `1/(2N)` chez nous (0,5/N). Correction : `rescale_demography(coeff_A / 4)` en ploïdie 2,
neutre à 0,5 (`human` et tous les `NM=1` restent identiques au bit).

### 4. Pourquoi tout cela restait invisible

- `human` et les jeux `NM=1` ont un sex-ratio de 0,5 : les deux modes coïncident.
- Le jeu mixte masque tout : `<A>` (350 loci) domine et colle au mode 0,5, `<M>`/`<Y>` se compensent.
- Les reftables de référence de la famille `toy_example5` ont été générés avec un `.snp.bin` résiduel ou non,
  sans trace dans le dossier : le mode est inconnu. Le −2,65 % de `toy_example5` attribué au nombre de loci
  est peut-être un effet du mode.
- Mes premiers rejeux (avec `.snp.bin`) comparaient donc un DIYABC à 0,5 à un msprime à 0,3.

### 5. Erreurs de méthode

- J'ai présenté `<M>`/`<Y>` comme un « défaut de justesse » alors que c'était une comparaison de deux
  modes. Le signal à lire plus tôt : l'écart de `<A>` à zéro, de `<X>` à +1 % (coefficient 3,0 contre 2,91),
  de `<Y>` et `<M>` de signes opposés, comme `1,0 contre 0,6` et `1,0 contre 1,4`.
- Les affirmations « les coefficients et le sex-ratio sont identiques à DIYABC » portaient sur notre
  lecture du fichier, pas sur ce que DIYABC utilise réellement : à vérifier dans la valeur effective
  appliquée (`cal_coeffcoal` après `loadfromfile`), pas dans l'affichage `sexratio=`.

### 6. Décision à prendre

Quel mode suivre ? (a) Le vrai sex-ratio (intention documentée, premier run sur un jeu converti à neuf) :
corriger `<A>`. (b) Le mode binaire (sex-ratio 0,5) : ne plus tenir compte du `<NM=...>` pour les
coefficients. (c) Les deux, par un paramètre explicite. Quel que soit le choix, regénérer la référence de
`toy_example5` dans un mode connu (supprimer `*.snp.bin` et `*.snpbin.txt` avant, ou les laisser, mais le
consigner).

### 7. Décision et correction (22/10, suite)

**Décision** : suivre le vrai sex-ratio du `.snp` (ce que fait DIYABC sur le run qui convertit le fichier).
**Correction** : `<A>` est remis à l'échelle par `coalescence_coefficient("A", s) / 4` (ploïdie 2) dans la branche
`"A"` de `simulate_genotypes_for_locus_type` (IndSeq) et dans `simulate_poolseq_reads_with_mrc_filter`
(PoolSeq, qui reçoit déjà `context.sex_ratio`), avec une garde `sex_ratio == 0.5` qui évite de toucher aux tailles.

**Vérifications d'identité (jeux à `NM=1`)** : IndSeq `human` (3900 valeurs), `human_seriel` (1300),
`toy_example3_500loci` (3900) ; PoolSeq `toy_example4`, `toy_example4_hudson` (20 particules chacun),
`toy_example4_seriel` (6), avec l'outil `scripts/compare_particles_snp_pool.py` (équivalent PoolSeq de
`compare_particles_snp.py`) : tous identiques valeur par valeur. `toy_example5` (`NM=0,43`) change : 1482 valeurs
sur 1530, c'est le but. Deux tests pytest protègent le facteur `16 s (1−s) / 4 = 0,84` à 0,3 (ajoutés le 22/10) :
`test_simulate_genotypes_for_locus_type_rescales_autosomal_demography_by_sex_ratio` (espion sur `with_maf_filter`)
et `test_simulate_poolseq_reads_with_mrc_filter_rescales_autosomal_demography_by_sex_ratio` (espion sur
`with_mrc_filter`), qui lisent les tailles de la démographie reçue sans rien simuler. Contrôle de mutation croisé
fait : `/ 4` → `/ 2` dans la branche IndSeq ne fait rougir que le premier, dans le chemin PoolSeq que le second.
Le cas sex-ratio 0,5 (tailles inchangées, objet identique) n'est pas couvert par ces deux tests.

**Validation contre DIYABC en conversion fraîche** (sex-ratio 0,3, 1000 particules, MAF actif, rejeu avec le
code corrigé) :

| Loci | Avant la correction | Après |
|---|---|---|
| `<A>` seuls (350) | −6,72 %, 37/50 colonnes, `FST*m` −6,93 % | **−0,03 %, 0/50**, `FST*m` +0,04 % |
| `<X>` seuls (50) | −0,02 %, 0/50 | −0,02 %, 0/50 |
| `<M>` seuls (50), trois reftables | +1,53 % (2/50) | +1,53 % (2/50), +0,52 % (0/50), +0,12 % (0/50) |
| `<Y>` seuls (50) | −0,21 %, 0/50 | −0,21 %, 0/50 |
| jeu mixte (350 `<A>` + 50 chacun) | | **−0,10 %, 0/50**, signes 34/50 (p = 0,015) |

`<M>` à +1,5 % sur le premier reftable était du bruit (deux reftables indépendants de plus : +0,5 % et +0,1 %).

**Pièges de cette étape** : le répertoire de travail de la session (`CLAUDE_JOB_DIR`) a changé en cours de route
et les reftables DIYABC frais étaient restés dans l'ancien ; l'outil de comparaison PoolSeq avait trois champs du
contexte qui divergeaient de la construction réelle (`sexes_per_sample` appelé sur un fichier sans colonne `SEX`,
`observed_reads` sans le nombre de loci, `maf_ratio` à `None`) : recopier le bloc du vrai code plutôt que le
réinventer champ par champ.

**Fait ensuite (22/10, 16:01-16:09)** : références de `toy_example5` et `toy_example5_with_maf` régénérées par
l'utilisateur sans `.snp.bin` (les fichiers `.snp.bin`, `.snpbin.txt`, `maf.txt` et `reftableRF.bin` portent la même
minute). Rejeu de 1000 particules, 50 statistiques, priors appariés, arrondi à 6 décimales : `toy_example5` 0 colonne
KS < 0,05, signes 21/50 (p = 0,32), médiane +0,09 % ; `toy_example5_with_maf` 0 colonne, signes 32/50 (p = 0,065),
médiane −0,18 %. L'utilisateur a rapporté 28/50, p = 0,48, médiane −0,196 %, 0 colonne : même ordre de grandeur, le
fichier ou le rejeu d'où viennent ses chiffres n'est pas celui des dossiers (non élucidé). Le −2,65 % de `toy_example5`
n'est pas reproduit sur la référence régénérée (hypothèse, non prouvée : l'ancien reftable était en mode premier run
et notre `<A>` n'était pas remis à l'échelle). **Boucle MAF finale validée sur `toy_example3_500loci` (22/10, 16:12-16:15)** : référence régénérée par l'utilisateur
(`maf.txt`, `.snp.bin` et `reftableRF.bin` à la même minute, `maf = 0,05`, `NM=1`), 1000 particules, six scénarios,
priors appariés. Mon calcul : 0 colonne KS < 0,05 sur 130 (plus petite p 0,20), signes 63/130 (p = 0,79), médiane
+0,01 %. Le calcul de l'utilisateur : 0 colonne, signes 55/127 (p = 0,155), médiane +0,070 % ; les 3 colonnes de
différence ne sont pas identifiées (probablement des moyennes nulles écartées). Même conclusion, un seul reftable,
pas de réplique avec `seed_offset`.

**`human_seriel` validé avec le code final (22/10, 16:22-16:30)** : référence régénérée (`.snp.bin`, `maf.txt` et
`reftableRF.bin` à la même minute, `MAF=hudson`, `NM=1`), 5000 `<A>` échantillonnés à quatre dates, deux scénarios
(481 et 519 lignes), priors appariés. Mon calcul : 0 colonne KS < 0,05 sur 130 (plus petite p 0,078), signes
50/130 négatifs (p = 0,011), médiane +0,037 %, |écart| médian 0,075 %, 90e centile 1,36 %. L'utilisateur : 41/130
(p = 3,1e-5), médiane +0,075 %. Le test des signes est significatif, mais l'amplitude est inférieure à 0,1 %, du
même ordre que le +0,05 % du 06/10 : le résidu lié au nombre de loci (CLAUDE.md, « Systematic negative bias »), de
signe positif ici, sans colonne divergente. Le maximum de |écart| (216 %) tombe sur une colonne à moyenne proche
de zéro (non identifiée), lecture en absolu à faire si on s'y intéresse. **Reste** : plusieurs reftables indépendants par jeu pour une
réplique au sens du projet ; le PoolSeq à un sex-ratio différent de 0,5 n'a pas de jeu de référence dans le dépôt (les trois
jeux PoolSeq ont `NM=1`) : il a été vérifié à la main par l'utilisateur le 22/10 sur `toy_example4` dont le
`<NM=...>` avait été modifié, contre DIYABC sans `.snp.bin` (conversion fraîche) : « valeurs identiques ».
Le sex-ratio retenu, le nombre de particules et le nombre de colonnes flaggées ne sont pas consignés ; à
refaire proprement (outil `compare_particles_snp_pool.py` pour l'identité, rejeu appairé pour DIYABC) si on veut
un chiffre citable.

### 8. Benchmark complet du 22/10 et clôture des gains de vitesse

Benchmark à 1000 particules, 16 workers, DIYABC relancé juste avant (`benchmark_results.csv` et
`benchmark_diyabc_results.csv`, worktree `bench/timings`, 07:25-07:54), une exécution par ligne, avec le code qui
contient tous les gains de la série (le rescale de `<A>` du 22/10 ajoute un `rescale_demography` par particule, sans
effet mesurable) :

| Cas | DIYABC | msprime | Ratio | Avant |
|---|---|---|---|---|
| IndSeq Hudson (`human`) | 116,5 s | 157,2 s | 1,35x | 1,8x |
| IndSeq MAF > 0 (`toy_example3_500loci`) | 5,3 s | 19,7 s | 3,72x | 6,7x |
| IndSeq sériel (`human_seriel`) | 146,2 s | 150,0 s | 1,03x | 1,6x |
| PoolSeq Hudson / MRC > 0 / sériel | 26,2 / 86,7 / 524,9 s | 19,2 / 40,3 / 219,8 s | 0,73 / 0,47 / 0,42x | 0,79 / 0,44 / 0,40x |
| DNA | 1,6 s | 12,3 s | 7,57x | 7,9x |
| DNA sériel | 15,4 s (1,6 s le 07/10) | 30,8 s | 1,99x | 64x |
| MicroSat / sériel | 2,1 / 2,2 s | 9,7 / 10,3 s | 4,59x / 4,66x | 8,9x / 9,8x |

Le MicroSat (4,6x) valide l'estimation « ~4x » de la série du 15-19/10. **DNA sériel : le temps de DIYABC est dix fois
supérieur à celui du 07/10 (15,4 s contre 1,6 s)** sans explication ; le ratio de 1,99x n'est pas interprétable
avant de l'avoir comprise (réservé à une autre session). Les parts simulation / statistiques viennent de la somme
des temps de workers : IndSeq et PoolSeq à plus de 98 % en simulation, MicroSat 50 / 50, DNA 64 / 36, DNA sériel 35 / 65.

**Clôture IndSeq (22/10)** : plus de gain de vitesse disponible à sortie constante. Le reste est le coalescent de
msprime (43 % de `human`) et la conversion de tables de son API publique (~23 %). Seule piste ouverte : réutiliser
un `Simulator` entre lots (−10 %, change le flux, exigerait un rejeu), écartée.


## 2026-10-23 → 2026-11-02 — Le « x2 » du DNA sériel, `SML`, et ce que cachait `-R ALL`

Session « Optimisation statistiques DNA », en mode mentor (l'utilisateur écrit, l'assistant explique ; les passages
« écris-le pour moi » sont signalés). Point de départ : pourquoi le DNA sériel est à 2x de DIYABC alors que le DNA
non sériel est à 7,6x (benchmark du 22/10 : 15,4 s / 30,8 s contre 1,6 s / 12,3 s).

### 1. Verdict

**Ce n'était pas un défaut du chemin sériel.** Trois faits mis bout à bout :

1. **`-R ALL` ignore le bloc `group summary statistics` du header** et régénère lui-même la liste complète des
   statistiques du type de données (`header.cpp:1353-1372` : `readHeaderAllStat` à la place de `readHeaderGroupStat` ;
   `general.cpp:485`, « simulating data sets with all summary statistics »). Avec 2 échantillons « ALL » fait 58
   statistiques (aucun triplet possible) ; avec 4 échantillons il en fait **224**, dont 12 `AML` (G1) et **24 `SML`**
   (12 triplets × G2 et G3). Éditer le header pour retirer des statistiques ne sert donc à rien : DIYABC réécrit
   `headerRF.txt` à chaque lancement (au démarrage, pas à la fin — la réécriture date de la seconde du début du run).
2. **Nous n'avions pas `SML`.** `stats_filter="ALL"` veut dire « toutes les statistiques *implémentées* » : le replay
   sériel produisait 200 colonnes contre 224, sans erreur (213 mots sur la première ligne = 1 + 3 + 9 + 200). Le
   benchmark comparait donc 224 statistiques côté DIYABC à 200 côté msprime. Un `stats_filter="HEADER"` aurait levé.
3. **Le coût de DIYABC grimpe bien plus vite que le nôtre avec le nombre d'échantillons.** À charge égale (224
   statistiques des deux côtés) : DIYABC 20,5 s, msprime 50,7 s, **2,5x** ; après optimisation de `SML` (§7) msprime
   44,3 s, **≈ 2,2x**. DIYABC passe de 1,6 s à 20,5 s entre le non sériel (2 échantillons, 58 stats) et le sériel (×13) ;
   nous de 12,3 s à 50,7 s (×4). Notre coût est dominé par un plancher indépendant (≈ 100 appels `sim_mutations` par
   particule, simulation des arbres), qui fait le 7,6x quand DIYABC n'a presque rien à calculer.

La variance de DIYABC sur ce jeu est de ±12 % (16, 18,1, 18,6, 20,5 s sur la même machine) : le ratio réel est entre
2,4x et 3,1x avant optimisation, une mesure de chaque côté. La variance de msprime n'est pas mesurée.

### 2. Hypothèses falsifiées (ne pas rouvrir)

- **Mesure parasite** : le x2 se reproduit à chaque lancement.
- **Le coalescent discret de DIYABC (`evalcriterium`) explique ses 15 s** : `Npresent ~ UN[5000,10000]` (segments
  récents très au-dessus de 2×lignées, donc continus) donne DIYABC 20,0 s contre 16 s, msprime 44,9 s contre ~41 s. Les
  deux montent ensemble avec θ ; rien ne s'effondre. À noter que ce test et le précédent ont tourné avec les 224
  statistiques de `-R ALL` (cf. 1.1).
- **« Retirer `SML` du header » comme test** : sans effet (1.1). Le premier « DIYABC sans `SML` = 16 s » n'a pas eu
  lieu ; la conclusion « `SML` falsifié » écrite à ce moment-là a été retirée le jour même.
- **`perf`** : bloqué (`kernel.perf_event_paranoid = 4`, pas de root). **Échantillonnage `gdb` en Python** : un
  `threading.Timer` ne tire pas pendant `gdb.execute("continue")` (le GIL est tenu), l'inférieur va jusqu'au bout.

### 3. Mesure du coût de `SML` chez DIYABC (binaire fourni, `gdb` batch, 1 thread, 20 particules)

`SML` (ADN) appelle `ParticleC::cal_aml3p` ; `AML` (MicroSat) appelle `cal_Aml3p` (A majuscule), deux fonctions
distinctes (`statdefs.cpp:110` et `:127`) qui partagent `pente_lik`. Mesure par **court-circuit** : un point d'arrêt
sur la fonction fait `return (long double)0.5` immédiatement ; la comparaison avec un point d'arrêt qui ne fait que
compter annule le coût d'arrêt de `gdb`.

| | 20 particules |
|---|---|
| référence sans `gdb` | 2,00 s (≈ 100 ms par particule, démarrage compris) |
| `gdb`, `cal_aml3p` comptée (504 appels) | 2,12 s, 2,12 s |
| `gdb`, `cal_aml3p` court-circuitée | **1,52 s, 1,53 s** |
| `gdb`, `cal_Aml3p` court-circuitée (252 appels) | 2,06 s contre 2,06 s : écart nul |

`SML` ≈ **28 %** du temps de DIYABC (≈ 30 ms par particule), `AML` négligeable. Le chrono par appel avec
`FinishBreakpoint` donne 2,5 ms par `SML` mais contient environ la moitié du surcoût de `gdb` : ne pas le citer.

### 4. Le trailer à 261 mots (sixième occurrence du piège « ligne de queue »)

Le reftable que DIYABC produit avec `-R ALL` avait une première ligne de **261** mots au lieu de 237 : les 24 premiers
noms de statistiques (`NAL_1_1` … `H2P_1_1.3`) y figuraient deux fois (positions 13-36 et 37-60), alors que les 1000
lignes de données étaient correctes (235 ou 237 valeurs). `rewrite_real_reftable_txt` plante alors sur
`zip(stat_names, rest[n_mut:], strict=True)` (« zip() argument 2 is shorter »), et laisse un `first_records_clean`
tronqué de 3,6 Ko.

Mécanisme : `readHeaderAllStat` calcule `nparamhist = mots du trailer − 1 − nstat − nparamut`
(`header.cpp:797`). Avec un trailer de 261 mots, `nstat = 224` et `nparamut = 9`, cela donne 27 au lieu de 3 : DIYABC
prend 24 noms de statistiques pour des paramètres historiques, les recopie dans le trailer qu'il réécrit — **le
défaut s'auto-entretient à chaque lancement** (le premier lancement avec le fichier fautif en entrée ressort fautif).
Origine : un header édité à la main (statistiques retirées/réécrites) dont le trailer et la ligne 2 (`N parameters and
M summary statistics`) ne disaient plus la même chose. Réparation : retirer les 24 noms en trop (237 mots), vérifier
`wc -w` du trailer **avant** de lancer, et après. Deux autres lancements « qui ne marchent pas » du même jour : un
`-R` sans `ALL` (le run se bloque, voir CLAUDE.md) et un `-R ALL` **sans `-r`** : `nrecneeded = 0`, `reftable.log` ne
contient que `END` (pas de nombre) et `reftableRF.bin` fait 28 octets, sans message d'erreur. Et `-r 5` sans `-g`
simule 100 particules (`OK|100`).

Le notebook `compare_reftables_te2.ipynb` du dossier sériel avait aussi `suffix = "1"` (copié d'ailleurs) alors que le
dossier n'avait que des fichiers de suffixe 0.

### 5. `_log_likelihood_admixture` n'était pas fidèle (hétérozygote à fréquence nulle)

`pente_lik` (`sumstat.cpp:1252-1260`), partagée par `cal_Aml3p` et `cal_aml3p`, traite chaque hétérozygote `(x, y)`
de fréquences mélangées `fx`, `fy` :

| cas | contribution |
|---|---|
| `fx·fy > 0` | `log(2·fx·fy)` |
| seulement `fx > 0` | `log(fx)` |
| seulement `fy > 0` | `log(fy)` |
| les deux nuls | 0 |

L'ancienne version vectorisée (masque `fx·fy > 0` seul) donnait 0 aux trois dernières lignes ; les notes du 15-16/10
(« un hétérozygote dont un seul allèle a une fréquence nulle contribue 0 en entier, pas un log partiel ») le
présentaient comme une fidélité à la boucle d'origine, ce que le C++ contredit. Corrigé (deux masques `only_x`,
`only_y`, sans boucle : le `if/else` du C++ s'évalue génotype par génotype, donc par masques, pas par un `if` sur le
lot — une première version avec `if mask.any(): … else:` choisissait un cas pour tout le lot).

Effet mesuré avec `compare_particles_microsat` (référence sur `HEAD` en worktree propre, 30 particules de
`toy_example1_ms_modified`) : **344 des 720 valeurs `AML` changent**, aucune autre statistique (3 840 identiques) ;
écart médian 0,004, maximum 0,041 (`AML_1_4.2.3`, graine 23, 0,174 → 0,133) ; 182 négatifs, 162 positifs. Aucun test
doré ne bouge (leurs fréquences sont toutes > 0).

Rejeux sur `toy_example1_ms_seriel` (deux reftables DIYABC, 1000 particules, 2 scénarios, KS à 6 décimales) :

- avant (fichiers `_before` du 13/10) les flags étaient surtout des `AML` (`AML_2_2.1.3`, `AML_2_3.1.2`,
  `AML_2_1.3.4`, `AML_2_2.3.4`, p entre 0,001 et 0,033) ; après, **aucune colonne `AML` flaguée** avec les graines du
  script (plus petite p de la famille 0,056 dans les deux reftables) ;
- les flags restants (`FST_1_1.2`, `DM2_2_3.4`, `DM2_2_2.3`, `NAL_2_1`) se déplacent d'un `seed_offset` à l'autre
  (100 000, 200 000, 300 000) : bruit ; 3 flags sur 307 colonnes à 100 000, 2 sur ~307 à 200 000, 4 sur ~307 à 300 000 ;
- **`AML_2_3.1.2` reste la seule colonne à signe stable** : scénario 2 sur le reftable 1, p = 0,033 / 0,162 / 0,028
  (offsets 100k / 200k / 300k), écart +3,8 % / +2,3 % / +2,8 % (0,463 pour DIYABC, 0,481 pour nous). Sur le reftable 0
  elle est passée de p = 0,005 (+2,9 %) à 0,274 (+0,6 %). Un défaut de notre côté se verrait sur les deux reftables ;
  c'est probablement une réalisation du reftable 1. **Non tranché** : il faudrait un troisième reftable DIYABC.
- test des signes inchangé (médianes −0,3 à −0,75 %, résidu du nombre de loci, 50 loci).

Erreur de lecture corrigée en cours de route : le script `replay_diyabc_priors_ms.py` du dépôt a `SEED_OFFSET =
200_000` par défaut ; les deux premiers rejeux étaient donc *déjà* à 200 000, et le « rejeu à 200 000 » n'était que
leur reproduction exacte (mêmes p, mêmes rdiff). Le vrai troisième jeu de graines est 300 000.

### 6. `SML` : implémentation (`bridge/summary_statistics.py`)

`cal_aml3p` est `AML` avec **un haplotype pour allèle** : `cal_freq` (`sumstat.cpp:2003`) numérote les séquences
distinctes des trois échantillons (le `N` est un joker), `pente_lik` fait le reste. On réutilise donc
`_compute_AML_one_triplet` sans la modifier, nourrie d'ids d'haplotype. Pièces :

- `_haplotype_ids_per_node(ts)` : un id par nœud échantillon, **numérotation commune à tout le locus** (sinon les
  fréquences d'un même haplotype ne se rapprochent pas d'un échantillon à l'autre) ; garde : les nœuds échantillons
  doivent être `0..n−1` (colonne k de `genotype_matrix()` = nœud k). Locus sans mutation : un seul haplotype (id 0).
- `_haplotype_ids_by_sample`, `_haplotype_counts_by_sample` (`{échantillon: [(id, compte)]}`, entiers Python),
  `_haplotype_ids_by_sample_and_individuals` (tuples d'ids par individu, vraie ploïdie, même squelette que
  `_genotypes_by_sample_and_individuals`).
- `_parents_are_polymorphic` : **garde de `cal_aml3p` (lignes 2100-2106)**, absente de `cal_Aml3p` : si, sur aucun
  locus, les deux *parents réunis* ne montrent un site non constant (`cal_nss2pl(parent1, parent2)`), la statistique
  vaut **0,5** sans tirage. En ids : au moins 2 ids distincts chez les deux parents réunis, sur au moins un locus. Le
  focal n'intervient pas. (Un premier brouillon exigeait que *chaque* parent soit polymorphe ; deux parents
  monomorphes mais différents comptent pour le C++.)
- `compute_SML` (calque de `compute_AML_microsat`) et `_DNA_TRIPLET_STATS = {"SML": compute_SML}` branché dans
  `compute_all_statistics_dna` avec la graine de groupe `_locus_seed(seed, _GROUP_STAT_SEED_OFFSET, int(group))` (pas de
  collision avec `AML` : numéros de groupe distincts).
- **`pipeline.py` ne passait pas `seed` à `compute_all_statistics_dna`** (deux appels directs ; le chemin mixte le
  passait) : sans cela le tirage du cas plat de `SML` aurait été identique à chaque particule. Corrigé.
- Avec 2 échantillons `_half_arrangements(2, 3)` est vide : `SML` n'ajoute aucune colonne aux jeux déjà validés.
- Une ébauche vide de `compute_SML` plus haut dans le fichier faisait un doublon de `def` (Python garde la
  dernière sans prévenir) : supprimée.
- Bug rencontré : `individual_nodes` au lieu de `individuals_nodes` ; indexer `individuals_nodes` avec des ids
  d'haplotype au lieu des indices d'individus de `_individuals_by_sample` ; `ts.haplotypes()` est un générateur de
  chaînes (non indexable), `genotype_matrix()` + numérotation des colonnes est la bonne lecture.

Tests (hors oracle de la numérotation, jamais en dur : la numérotation n'a pas de sens, seule compte l'égalité) :
`same_column_same_id`, `numbering_shared_between_samples` (le test qui distingue la bonne version de la mauvaise,
numérotation par échantillon), `..._and_individuals_keeps_true_ploidy` (relu avec `ts.individuals()` et non avec
`individuals_nodes` qu'utilise la fonction ; rouge si on retire le masque haploïde), `parents_are_polymorphic_follows_
cal_aml3p_guard`, `compute_SML_bounds_and_guard` (focal = parent 1 ⇒ 1,0 ; focal = parent 2 ⇒ 0,0 ; parents
identiques ⇒ 0,5 pour deux graines ; rouge sans la garde), et pour `_log_likelihood_admixture`
`..._heterozygous_with_one_zero_frequency` (attendu écrit à la main). L'assistant de test
`_ts_from_genotype_matrix` fabrique un arbre en étoile avec un individu haploïde par nœud.

### 7. Validation de `SML` et optimisation

Deux reftables DIYABC **indépendants** de `toy_example2_ms_dna_50loci_TN_seriel` (graines RNG `20261023` et
`20261024`, `-R ALL -r 1000 -g 1000 -m -t 16`, 18 s chacun), replay mixte (MicroSat + ADN), priors appariés (p min =
1,00, écart de moyenne 0 dans les quatre cellules), KS à 6 décimales :

| | run 0 sc 1 | run 0 sc 2 | run 1 sc 1 | run 1 sc 2 |
|---|---|---|---|---|
| flags (toutes stats) | 1 / 226 | 1 / 225 | 2 / 226 | 8 / 225 |
| signes | 112/226, +0,00 % | 176/225 nég., −0,79 % | 138/226 nég., −0,52 % | 112/225, +0,00 % |
| **SML** : flags / p min | 0 / 0,088 | 0 / 0,210 | 1 / 0,047 | 0 / 0,073 |
| `AML` (G1) | 0 / 0,103 | 0 / 0,088 | 0 / 0,250 | 0 / 0,073 |

Le seul flag `SML` (`SML_3_2.3.4`, run 1 sc 1, p = 0,047, +4,7 %) est à p = 0,85, 0,73, 0,83 dans les trois autres
cellules ; aucune colonne `SML` n'est sous p = 0,10 deux fois ; rdiff médians ±0,3 %, sans signe constant. Les
−0,79 % / −0,52 % sont le résidu du nombre de loci. Ce replay a été fait avant que la chaîne mixte n'ait
un `seed_offset` (graines `particle_index + 1`, décalage 0) ; le paramètre existe depuis (voir §9).

**Profil d'une particule ADN du sériel** (`profile_particle_dna`, graine 1) : 276 ms sans profileur, 376 ms sous
`cProfile`. Statistiques 69 %, mutations 31 % (dont `sim_mutations` 9 %, taux de sites 6 %). `compute_SML` : 95 ms sur
376 (25 %), dont **la numérotation des haplotypes : 49 ms pour 200 appels** (deux lectures par locus, chacune
refaisant `genotype_matrix()` et `np.unique(axis=1)`, ≈ 245 µs l'appel), la bissection 33 ms (24 triplets).

**Optimisation** (sortie identique, `compare_particles_dna` : 0 différence sur 4 440 valeurs du sériel dont les 24
`SML`, et sur 1 260 du non sériel) :

1. `_haplotype_ids_from_matrix` : numérotation en **base K par blocs de sites**. Chaque colonne devient un nombre en
   base K (un chiffre par site) ; le bloc a au plus *m* sites avec *m* le plus grand tel que `K ** m ≤ 2**62`
   (calculé en entiers Python) ; les ids des blocs sont combinés par `ids * (max + 1) + block_ids` puis renumérotés.
   Exact pour un nombre de sites quelconque, **sans repli lent** (contrairement à `_count_distinct_haplotypes`, qui
   retombe sur `np.unique(axis=1)` au-delà de `K ** n_sites > 2**62` : au θ du sériel, `Npast` jusqu'à 50 000, ce
   repli serait fréquent). Aucun dépassement possible : un bloc est borné par `2**62`, la combinaison par le carré du
   nombre de nœuds.
2. Une numérotation par locus, passée aux trois lectures (`ids=`, `None` : calcul local, donc les appels isolés et les
   tests existants ne changent pas). Test à espion : 2 loci ⇒ 2 numérotations.

Particule ADN du sériel, 30 particules, avant/après alternés deux fois : **médiane 335 / 329 ms → 254 / 249 ms
(−24 %)**, minimum 212 / 232 → 184 / 182 ms (−15 %) ; la machine dérive d'une série à l'autre (283 ms à la première
mesure), d'où l'alternance. Replay mixte de 1000 particules : **50,69 s → 44,29 s** (−12,6 %), soit ≈ 2,2x DIYABC
(20,5 s). `SML` coûte à DIYABC ≈ 30 ms par particule, à nous ≈ 70 ms réels avant optimisation (≈ 2,5x par cœur, le
même facteur que l'ensemble du jeu : pas un point faible propre à `SML`). Hors `SML` plus rien ne domine (`HST` 24 ms,
`NH2` 21, `MPB` 21, `_pairwise_hamming_distances_between` 34 ms cumulés sur 1200 appels, sous `cProfile`).
Tests : `..._multi_block_matches_unique` (1, 7, 31, 32 et 100 sites ; rouge au cas 32 quand on casse la combinaison des
blocs, le cas 100 ne la détecte pas : le dernier bloc seul y suffit à tout distinguer) et le test à espion.

### 8. Ce qui reste ouvert

- **Le témoin « 4 populations non sériel » n'a pas été construit.** `reference/toy_example2_ms_dna_50loci_K2P_4pop`
  contient un `.mss` corrompu (des `POP` collés au milieu d'une ligne, 7 blocs de tailles incohérentes) et un header
  hérité d'un autre jeu (varNe/goulots, `N ~ UN[1000,100000]`, statistiques encore sur les échantillons 1 et 2), qui ne
  sert pas de témoin. La conclusion du §1 repose sur l'écart de coût entre 2 et 4 échantillons, pas sur ce témoin.
- Un troisième reftable DIYABC de `toy_example1_ms_seriel` pour trancher `AML_2_3.1.2` (§5).
- Les échantillons 3 et 4 de `TN_seriel` sont des copies de 1 et 2 (fait par l'utilisateur) : les parents identiques y
  sont fréquents, la garde 0,5 s'y exerce, mais jamais atteinte sur les 10 particules regardées.
- Incident : `bridge/summary_statistics.py` a été mis à la corbeille à 16:19:57 le 23/10 pendant la session (cause non
  établie) ; restauré depuis `~/.local/share/Trash/files/`. `CLAUDE.md` avait aussi été à la corbeille le 22/10 ; il est
  de nouveau dans le dépôt et suivi par git sans modification. Penser à committer.

### 9. `seed_offset` sur les quatre chaînes, et un troisième reftable (02/11)

Les quatre chaînes de replay (`snp`, `dna`, `microsat`, `mixed`) ont maintenant un `seed_offset`, exposé par chaque
`scripts/replay_diyabc_priors_*.py` sous le nom `SEED_OFFSET` ; **la valeur par défaut des scripts est 200 000, pas 0**
(les replays mixtes du 23/10 étaient à 0, la chaîne MicroSat à 200 000 depuis octobre). L'utilisateur a aussi
relancé DIYABC le 02/11 à 10:04 dans `toy_example2_ms_dna_50loci_TN_seriel` : un **troisième reftable** a pris le nom du
« run 0 » (`first_records_of_the_reference_table_0.txt` écrasé, `first_records_clean_0.txt` resté celui du 23/10 : un
premier calcul comparait l'ancien fichier propre au replay du nouveau, priors non appariés, p min = 0,07 : à jeter).
Le tableau du §7 « run 0 » décrit donc un reftable dont les fichiers bruts n'existent plus.

Après regénération propre du fichier nettoyé (priors p min = 1,00 dans toutes les cellules) :

| reftable DIYABC | graines msprime | flags `SML` sur 2 × 24 colonnes | `SML` p min |
|---|---|---|---|
| 3 (02/11) | offset 100 000 | 0 | 0,087 |
| 3 | offset 200 000 | 1 (`SML_2_3.1.4`, p = 0,046, −0,9 %) | 0,046 |
| 3 | offset 300 000 | 0 | 0,076 |
| 3 | replay de l'utilisateur (offset inconnu, différent de 100k/200k/300k) | 1 (`SML_3_2.1.3`, p = 0,018, +4,8 %) | 0,018 |
| 2 (23/10) | offset 0 | 1 (`SML_3_2.3.4`, p = 0,047) | 0,047 |
| 2 | offset 200 000 | 1 (`SML_2_3.2.4`, p = 0,037, +1,2 %) | 0,037 |

**12 cellules, 288 colonnes `SML` : 4 flags (1,4 % contre 5 % attendus), aucune colonne `SML` flaguée deux fois**,
rdiff médians entre −0,4 % et +0,5 %, sans signe constant. `SML` est confirmée sur trois reftables indépendants et
plusieurs jeux de graines. `AML` : 0 flag, sauf un par cellule sur deux cellules du reftable 3 (p ≈ 0,04).

**À noter, hors `SML`** : dans le scénario 2, des colonnes MicroSat de G1 (10 loci) reviennent d'un jeu de graines à
l'autre **sur les deux reftables** : `LIK_1_4.3` (flaguée aux deux reftables), `MGW_1_2` (idem), `LIK_1_4.1`,
`MGW_1_1`/`_3`/`_4`, `LIK_1_1.4`, `N2P_1_1.3`, `N2P_1_2.3` ; p entre 0,005 et 0,044, écarts de −1 à −3 %. Ce n'est pas
`SML`, ni un défaut de bruit msprime (la colonne persiste avec les graines) ; elles sont fortement corrélées (les
4 `MGW` partagent les mêmes données), donc peu d'unités indépendantes, et le groupe n'a que 10 loci : c'est le régime
où le résidu lié au nombre de loci est le plus fort (CLAUDE.md, « Systematic negative bias »). **Non tranché** ; si
on y revient, regarder d'abord le test des signes restreint à G1 et un jeu MicroSat sériel à plus de loci.

### 10. Factorisation DNA / MicroSat dans `pipeline.py` (02/11)

L'utilisateur a factorisé `pipeline.py` : `_draw_common_data` et `_simulate_and_compute_statistics` (tirage), leurs
variantes `_from_values` (rejeu), dispatchées sur `type_of_data` par trois dictionnaires (`_MUTATION_BY_TYPE`,
`_MUTATION_FROM_VALUES_BY_TYPE`, `_STATS_BY_TYPE`). Les fonctions publiques `compute_summary_statistics_*` (dna,
microsat, mixed, et leurs `_from_values`) ne sont plus que des appelants. La règle « sibling duplication » de
CLAUDE.md a été amendée en conséquence (l'exception est limitée à `pipeline.py` pour l'ADN et le MicroSat ; tirage et
rejeu ne partagent jamais un helper).

Contrôles faits sur le code du `HEAD` (worktree propre) contre l'arbre de travail, avant puis après les retouches de
forme (code mort retiré, validation de `type_of_data` contre les dictionnaires, annotation `dict[str, float] |
dict[str, dict[str, float]]`) : tirage ADN sériel et non sériel et MicroSat `ms_modified` / `ms_seriel` identiques
valeur par valeur (20 particules chacun) ; rejeux MicroSat (offset 100 000), ADN (200 000) et mixte (200 000), 1000
particules, **identiques octet par octet**. Le diff ne touchait ni les SNP ni le PoolSeq. Restent dans `pipeline.py`
trois blocs commentés qui existaient déjà dans le `HEAD` (lignes 59-72, 540-544, 605-613).

### 11. DNA non sériel : `SML` tournait pour rien, répartition des 85 ms, statistiques au plancher (02/11)

Demande de départ : le DNA non sériel reste à ×7-8 de DIYABC (benchmark du 22/10 : 12,3 s contre 1,6 s), voir ce qui
peut s'améliorer.

**Défaut corrigé (de nous).** `compute_SML` (§6) construisait les ids d'haplotype de chacun des 100 loci même quand
`_half_arrangements(n, 3)` est vide, c'est-à-dire avec moins de 3 échantillons. Sur ce jeu (2 échantillons) c'était
≈ 16 ms sur 178 sous `cProfile` (≈ 9 %) pour aucun résultat. Corrigé par un retour anticipé
(`if len(sample_names) < 3: return {}`) : particule ADN non sérielle **93 → 85 ms** en médiane (40 particules, avant et
après alternés deux fois), sortie **identique** (`compare_particles_dna` sur `TN` et `TN_seriel`, 20 particules).
Conséquence : le benchmark non sériel du 22/10 (12,3 s) précédait `SML` ; entre l'ajout de `SML` et ce correctif il a
été environ 10 % plus lent sans que personne le voie. **À refaire** pour obtenir le chiffre courant du cas non sériel.

**Répartition d'une particule ADN non sérielle** (`TN`, moyenne de 40 particules, chronométrage de grandes étapes par
`perf_counter`, pas `cProfile`) : 86,7 ms.

| poste | temps | part |
|---|---|---|
| `msprime.sim_mutations`, 100 appels (un par locus) | 30,6 ms | 35 % |
| statistiques (`compute_all_statistics_dna`) | 30,2 ms | 35 % |
| taux de sites + rate maps (`build_rate_map_per_locus`) | 10,8 ms | 12 % |
| arbres (`_simulate_ancestries_for_loci`) | 10,5 ms | 12 % |
| reste (démographie, layouts) | 4,6 ms | 5 % |

**Anatomie d'un appel à `msprime.sim_mutations`** (500 appels réels, composants rejoués sur des `TreeSequence` neuves,
car `ts.tables` est mis en cache) : 325 µs au total ; la partie C `_msprime.sim_mutations` fait 183 µs (56 %) ; le reste
est de la conversion de tables : `ts.tables` 21, `asdict` 24, `LightweightTableCollection.fromdict` 16, `asdict` du
retour 11, `TableCollection.fromdict` 25, `tree_sequence()` 19 µs. `MatrixMutationModel(...)` : 2 µs l'appel ;
`msprime.RateMap(...)` : 39 µs l'appel (3,9 ms par particule). Les ~0,115 ms que CLAUDE.md attribuait à la `RateMap` de 100 intervalles
à l'intérieur de `sim_mutations` sont en réalité les conversions de tables (116 µs mesurés) ; la conversion de la
`RateMap` en dict ne coûte que 0,6 µs.

**Statistiques : au plancher du coût d'appel numpy.** 28 ms par particule sur 20 particules réelles, répartis à plat :
`_pairwise_distances_per_locus` 3,1 ms, `_minor_counts_per_locus` 3,3, `PSS` 2,65, `HST` 2,6, `DTA` 2,6, `NHA` 2,5, `MPB`
2,45, `NH2` 1,7, matrices de génotypes 1,5, `VPD` 1,4, `NSS` 1,35, `NS2` 0,9, `VNS` 0,8, `MPD` 0,6, `MNS` 0,35, `MP2` 0,24 ;
aucune statistique au-dessus de 3 ms. Chacune coûte 5 à 13 µs par couple (locus, échantillon), soit 5 à 10 appels numpy
sur des matrices d'environ 20 × 40.

Deux essais sans gain, **retirés** (sortie identique, mais sous le seuil de détection) :

1. `_minor_allele_counts_at_segregating_sites` avec un seul `np.bincount` sur (site, état) au lieu d'une boucle sur les
   états : 14,8 contre 17,7 µs puis 16,5 contre 16,8 µs par matrice (2 000 matrices réelles, deux séries), soit moins de
   0,6 ms par particule. Il aurait fallu en plus une branche de repli pour les données manquantes (états négatifs), que `bincount` refuse.
2. `PSS` : masques des sites ségrégeants calculés une fois par locus et par échantillon (au lieu de deux par échantillon
   cible, 900 appels de `_segregating_sites_mask` par particule). Non sériel 85,7 → 82,7 et 84,0 ms ; sériel 253 → 262 et
   244 → 246 ms : dans le bruit (±5 % entre séries de 40 particules).

Règle réaffirmée : sous ~1 ms par particule on n'ajoute rien, et un gain de moins de ~5 % n'est pas détectable sur une
série de 40 particules. Pour mémoire, les doublons de calcul qui restent (non traités) : le masque des sites ségrégeants
est recalculé par `NSS` (200), `DTA` (200), `PSS` (400) et `NS2` (100) ; les distances entre échantillons de `MPB` et de
`HST` ne sont pas partagées ; les matrices poolées `np.hstack` de `NH2`, `NS2` et `MP2` sont refaites trois fois par paire.
Chacun vaut au plus 1 à 3 ms.

**Le seul levier sérieux sur les statistiques est architectural** : traiter les 100 loci d'un coup (matrices empilées,
sommes par segment avec `reduceat`, produits matriciels par lot avec remplissage), au lieu de 100 itérations Python par
statistique. Estimation grossière : 28 → 10-15 ms, mais cela réécrit les 13 statistiques et leurs préparations, avec un
risque sur l'ordre des sommes en virgule flottante (que le projet a toujours refusé).

**Plancher et pistes restantes** (par particule, 85 ms) : les parties C de msprime font ≈ 28 ms (mutations 18, arbres
10) ; une particule complète de DIYABC (58 statistiques, MicroSat compris) coûte ≈ 25 ms de CPU. Pistes chiffrées, non
faites : mutations par l'API de bas niveau `_msprime.sim_mutations` sur des tables légères (≈ −6 ms, API privée, garde de
version et tests comme les réplicats légers des SNP) ; taux de sites avec numpy (≈ −6 ms, change le flux aléatoire, rejeu
complet contre DIYABC) ; `RateMap` moins coûteuse (≈ −2 à −3 ms). En cumulant tout, ≈ 60 ms par particule, soit ×5,5 au
lieu de ×7,6.

Méthode, à garder : (1) l'identité (`compare_particles_dna`) est prise **avant** de modifier, sur `HEAD` ou sur l'arbre
de travail ; (2) l'avant/après se mesure **alterné** et deux fois, car la machine dérive de 5 à 10 % d'une série à
l'autre (la médiane de la même particule est passée de 283 à 335 ms entre deux séries sans changement de code) ;
(3) un micro-benchmark se fait sur des **arguments réels capturés** par un espion, pas sur une matrice synthétique.

### 12. Le ratio du DNA non sériel, à charge égale (02/11)

Replay « juste DNA » (script `replay_diyabc_priors_dna.py`, 100 loci ADN, 42 statistiques) : DIYABC 2,05 s,
msprime 13,86 s, 6,8x. **Ce n'est pas la même charge** : le header de DIYABC compte 58 statistiques (73 mots au
trailer : 1 + 5 + 9 + 58), dont 16 MicroSat (G1, 10 loci), et simule 110 loci. Replay **mixte** du même jeu
(`replay_diyabc_priors_mixed.py` pointé sur `toy_example2_ms_dna_50loci_TN`, offset 200 000, 1000 particules, machine
sans autre charge) : **18,3 s**, soit **≈ 8,9x**. Le MicroSat ajoute 4,4 s.

Le benchmark du 22/10 (« DNA » : 1,6 s contre 12,3 s, 7,57x) comparait déjà DIYABC complet à un replay ADN seul : son
rapport était trop flatteur, le point de départ à charge égale est ≈ 8,9x. DIYABC (1,6 → 2,05 s, +28 %) et msprime
(12,3 → 13,86 s, +13 %) sont tous deux plus lents qu'en octobre : la machine dérive d'un jour à l'autre ; normalisé par
DIYABC, le replay ADN seul est à 6,8x contre 7,6x, soit −11 %, cohérent avec les −9 % mesurés sur la particule (§11).
Une mesure de chaque côté, variance de DIYABC ±12 % : lire le ratio à ±1.

**Règle de comparaison** (déjà apprise pour le sériel, §1) : avant de citer un ratio à DIYABC, compter les colonnes
des deux côtés **et** les loci simulés. Un replay ADN seul n'est comparable à DIYABC que sur un header sans MicroSat.

### 13. Mutations par tables légères pour les loci `<A>` (02/11)

**Idée.** `msprime.sim_ancestry(num_replicates=n)` fabrique chaque `TreeSequence` par
`tables.asdict()` → `TableCollection.fromdict` → `tree_sequence()` (`Simulator.run_replicates`), puis
`msprime.sim_mutations` fait le chemin inverse (`ts.tables` → `asdict` → `LightweightTableCollection.fromdict`) avant
l'appel C, et le chemin retour (`asdict` → `fromdict` → `tree_sequence()`). Le simulateur détient déjà ses tables en
objet léger (`sim.tables`). Ne garder que `sim.tables.asdict()` à l'aller et reconstruire **un seul** `TreeSequence`,
après les mutations, supprime quatre conversions (`fromdict` 25 µs, `tree_sequence()` 19, `ts.tables` 21, `asdict` 24).

**Prototype (100 loci réels, arguments de `sim_mutations` capturés).** Les 100 `TreeSequence` mutées ont des tables
**égales** (`tables.equals`) ; arbres + mutations : **535 → ≈ 390 µs par locus** (−27 %), plus que les 89 µs
estimés sur papier (les conversions coûtent plus que la somme de leurs mesures isolées).

**Implémentation** (`bridge/ancestry_simulation.py`) :
- `LightTables(NamedTuple)` : instantané de `sim.tables.asdict()` (le simulateur réutilise ses tables, à copier avant
  `reset()`) ; `_light_a_trees(...)` simule `n` arbres avec les mêmes appels que `run_replicates`
  (`msprime.ancestry._parse_sim_ancestry`, `sim.run()`, `sim.tables.asdict()`, `sim.reset()`), donc **le même flux
  aléatoire** que `sim_ancestry(num_replicates=n, record_provenance=False)` ; lève si le simulateur a des intervalles
  manquants (la suppression que ferait `sim_ancestry` n'est pas reproduite) ;
- `_mutate_tree(tree, *, rate, model, random_seed)` : pour une `TreeSequence`, exactement `msprime.sim_mutations(...,
  record_provenance=False)` ; pour des `LightTables`, la même suite d'appels que `sim_mutations`
  (`_msprime.LightweightTableCollection.fromdict`, `_msprime.sim_mutations` avec `RandomGenerator`, `rate_map.asdict()`,
  `mutation_model_factory`) puis un seul `TableCollection.fromdict(...).tree_sequence()`. Taux scalaire (MicroSat) :
  `RateMap.uniform(sequence_length, rate)` comme `sim_mutations` ;
- `_simulate_ancestries_for_loci(..., light_a_replicates=False)` : seul le lot `<A>` rend des `LightTables`, et
  seulement si `msprime.__version__ == _VERSION_MS_PRIME_LIGHT_REPLICATES` (sinon repli sur le chemin public).
  `<M>`, `<X>`, `<Y>` et `<H>` restent des `TreeSequence` (arbre partagé entre loci pour `<M>`/`<Y>` : il faudrait
  copier les tables par locus) ;
- les **quatre** boucles de mutation (ADN et MicroSat, tirage et `_from_values`) passent `light_a_replicates=True` et
  appellent `_mutate_tree` ; `simulate_dna_mutations` passe aussi par `_mutate_tree`.

**Vérifications.** Tirage : `compare_particles_dna` (`TN`, `TN_seriel`) et `compare_particles_microsat` (`ms_modified`,
`ms_seriel`), 20 particules chacun, **0 différence** ; rejeux MicroSat, ADN, mixte (1000 particules, `HEAD` contre arbre de
travail) **identiques octet par octet** ; sortie du replay mixte non sériel identique avant/après. Tests ajoutés :
`test_mutate_light_tables_equal_public_path` (arbres non mutés **et** mutés égaux au chemin public sur les loci de
`te2`, taux scalaire et `RateMap`, `<A>` légers et `<M>` normaux) et
`test_light_a_replicates_falls_back_on_other_msprime_version`. Sabotages vérifiés rouges : graine décalée dans
`_light_a_trees`, `sim.reset()` oublié, garde de version retirée.

**Gains.** Particule ADN non sérielle (40 particules, avant/après alternés deux fois) : 93,9 → 82,6 et 88,2 → 77,0 ms
(−12 %). Sériel : médiane inchangée dans le bruit (264 → 270, 249 → 254 ms), minimum 191 → 163 et 168 → 162 ms
(les statistiques et le plus grand θ dominent). Replay mixte non sériel, 1000 particules : **18,3 → 14,5 s**
(14,54 et 14,51 s), soit **≈ 7,1x** DIYABC (2,05 s) au lieu de 8,9x.

API privée de msprime désormais utilisée : `msprime.ancestry._parse_sim_ancestry`, `Simulator.run/reset/tables/
missing_intervals`, `_msprime.LightweightTableCollection`, `_msprime.RandomGenerator`, `_msprime.sim_mutations`,
`msprime.mutations.mutation_model_factory`. Les validations de `sim_mutations` que le chemin léger saute :
`time_units` non calibré, `start_time`/`end_time` (non utilisés ici).

### 14. Taux de sites en numpy : le flux change, la loi non (02/11)

**Mesure de départ** (`build_rate_map_per_locus`, 12,2 ms par particule ADN, 40 particules) : `sample_site_rates` 5,82 ms
(100 appels, dont 33,5 µs pour 100 `gammavariate` contre 4,2 µs pour un `Generator.gamma(size=100)`), `build_rate_map`
4,97 ms (dont ≈ 3,9 ms de construction des `msprime.RateMap`), tirages de groupe 1,77 ms. Le `rng` des taux de sites est
dédié (`_SITE_RATE_SEED_OFFSET`) : changer son flux ne déplace que ces tirages.

**Changement.** `sample_site_rates` prend un `np.random.Generator`, tire `gamma(shape=gams, scale=1/gams, size=n)` (la loi
est celle de `MwcGen::ggamma3` et de l'ancien `gammavariate(gams, 1/gams)`), met à zéro les `nb_sites_fixes` premiers
sites (bug `sitefix` conservé) et renvoie un tableau normalisé à somme 1 (`ZeroDivisionError` explicite si tous les sites
sont invariants). `build_rate_map` accepte ce tableau et calcule `mus_rate * dnalength * mutsit` en numpy (même ordre de
multiplication que la compréhension de liste). Les deux constructeurs de rate maps créent un
`np.random.default_rng(_locus_seed(seed, _SITE_RATE_SEED_OFFSET, 0))` par particule. **Effet : les taux de sites d'une graine
donnée ont changé, donc toute statistique ADN à graine fixe a bougé** : 15 tests dorés régénérés (§ ci-dessous), les
reftables et comparaisons ADN antérieurs au 02/11 ne sont plus comparables à l'octet près.

**Validation par rejeu** (script `replay_diyabc_priors_mixed`, offset 200 000, 1000 particules, `HEAD` contre arbre de travail,
priors appariés p min = 1,00) sur 4 jeux : `TN` non sériel et `TN_seriel`, reftables DIYABC 0 et 1 chacun, 2 scénarios, soit 8
cellules. Contre DIYABC, flags KS (p < 0,05) ancien → nouveau : 0→0, 0→1, 0→0, 0→0 (non sériel) et 3→2, 6→8, 0→0, 20→20
(sériel ; les 20 sont les colonnes MicroSat G1, inchangées). Médianes de signe quasi identiques d'une version à l'autre.
Nouveau contre ancien, colonnes ADN seules (G2, G3), écart relatif des moyennes : médiane par cellule de −0,10 % à +0,14 %,
**moyenne sur les 8 cellules +0,016 %** (écart-type 0,077 %, t = 0,6), toutes familles à moins de 0,12 % en moyenne sauf
`DTA` (+3,7 % ± 6,7 %, statistique à moyenne proche de zéro). Pas de biais cohérent entre cellules. (Le test des signes
global « nouveau contre ancien » est à ignorer tel quel : la moitié des colonnes, le MicroSat, est strictement identique.)

**Tests.** `test_sample_site_rates` passe au `Generator` ; `test_sample_site_rates_follows_gamma_of_mean_one` (20 000
sites : sites fixes en tête, somme 1, moyenne 1, variance `1/gams`, `kstest` contre `gamma(gams, scale=1/gams)`).
**Régénération des 15 dorés** (`test_summary_statistics.py` et `test_pipeline.py`) : valeurs réécrites depuis la sortie, après
vérification **indépendante** par tskit (`ts.variants()` pour compter les sites à ≥ 2 états, `ts.diversity`,
`ts.divergence`, `ts.haplotypes()`, formule de Tajima recalculée) de NSS, NHA, MPD, DTA, PSS, NS2, NH2 et MPB, G2 et G3.
Piège rencontré : `ts.segregating_sites(mode="site")` de tskit compte chaque allèle dérivé d'un site multi-allélique (8 là
où `cal_nss` compte 7 sites) ; ne pas l'utiliser pour contrôler `NSS`/`NS2`/`DTA`. VPD, MNS, VNS, MP2 et HST n'ont pas de
contrôle indépendant (formules inchangées sur les mêmes matrices).

**Gain.** `sample_site_rates` 5,82 → 0,79 ms, `build_rate_map` 4,97 → 3,78 ms : `build_rate_map_per_locus` 12,2 → 6,0 ms.
Particule ADN non sérielle, avant/après alternés deux fois : médiane 86,6 → 82,3 et 88,8 → 84,1 ms (−5 %), minimum −9 à
−11 %. Replay mixte non sériel, alterné trois fois : 16,3 / 16,2 / 17,8 s contre 15,0 / 16,3 / 16,4 s (≈ −5 %, bruit du même
ordre : la machine dérive de ±10 % d'une série à l'autre, le même replay est passé de 14,5 à 15,1 puis 16 s dans l'heure).

### 15. Bilan du DNA non sériel après les trois changements du 02/11 (03/11)

Rejeu mesuré par l'utilisateur après le retour anticipé de `SML` (§11), les mutations légères des loci `<A>` (§13) et les
taux de sites en numpy (§14) : DIYABC **2,1 s** ; msprime **11,81 s** en ADN seul (100 loci, 42 statistiques ; 5,6x, pas la
même charge que DIYABC) et **13,14 s en mixte** (110 loci, 58 statistiques, MicroSat compris), soit **≈ 6,3x à charge
égale**. Trajectoire du ratio à charge égale : 8,9x (18,3 s, 02/11 avant les changements) → 7,1x après les seules
mutations légères (14,5 s) → 6,3x. Gain cumulé sur le temps msprime du mixte : 18,3 → 13,14 s (−28 %), à comparer aux
−24 % attendus de 0,91 × 0,88 × 0,95 mesurés particule par particule : cohérent à la dérive de la machine près.

Réserve : la part du MicroSat est incertaine d'une mesure à l'autre (13,14 − 11,81 = 1,3 s ici ; 4,4 s dans les mesures
du 02/11, faites sur une machine plus lente et sans enchaînement strict) ; seul un avant/après alterné sur la même
session départagerait. Les statistiques (KS, signes) sont validées par le rejeu de l'utilisateur comme par §14.
Pistes restantes, rendement décroissant : statistiques par lots (≈ −15 ms par particule, réécriture des 13), `RateMap`
moins coûteuse (≈ −2 ms).

### 16. `LightRateMap` : essayé, mesuré, retiré (03/11)

**Idée.** `msprime.RateMap(position=..., rate=...)` coûte 31,4 µs (les deux tableaux numpy 0,8 µs) et la voie légère
(`_mutate_tree` sur `LightTables`) n'utilise que `rate_map.asdict()` (0,14 µs) : ne pas construire l'objet pour les loci
`<A>` devait économiser ≈ 3 ms par particule (100 loci). Implémentation essayée : `LightRateMap(NamedTuple position,
rate)` avec `asdict()` et `to_rate_map()`, option `light=False` de `build_rate_map` et `build_rate_map_per_locus*`,
`light=True` dans les deux fonctions de mutation ADN, `_mutate_tree` acceptant les trois formes de taux.

**Ce que la mesure a dit.**
- Étape isolée (40 particules) : `build_rate_map` 3,78 → 0,23 ms, `build_rate_map_per_locus` 5,97 → 1,94 ms.
- Sorties : identiques au `HEAD` (tirage ADN 0 différence sur 2 jeux ; rejeux ADN et mixte de 1000 particules identiques octet
  par octet) ; tests d'équivalence sur `LightTables` et sur `TreeSequence` ; un sabotage vu rouge.
- Particule entière, 8 alternances de 40 particules : 75,7 → 74,2 ms, écart apparié −1,5 ms (écart-type 3,5 ms) : non résolu.
- **Rejeu complet, 5 alternances `HEAD` / arbre de travail, 1000 particules** : mixte 15,84 s → 16,36 s (**+0,52 s**, écart-type
  0,75 s, plus lent 4 fois sur 5) ; ADN seul 14,34 s → 14,56 s (+0,22 s, écart-type 0,97 s, 3 fois sur 5). L'utilisateur avait
  observé le même sens sur ses propres rejeux. Gain attendu : −0,4 s ; gain observé : nul, au mieux, et plutôt le contraire.

**Verdict : retiré** (correctif sauvegardé hors dépôt, 271 lignes). Une optimisation dont le gain par étape ne se retrouve pas
sur le rejeu réel ne justifie ni une classe ni un drapeau de plus ; la cause de l'absence de gain n'est pas établie
(hypothèses non testées : le coût déplacé vers `asdict()` côté C, des tableaux plus gros à copier à chaque appel, la
dérive de la machine). **Leçon, à garder** : l'étape isolée et la particule en processus unique ne suffisent pas ; le seul
juge est le rejeu complet à 16 travailleurs, alterné avec la version de référence, au moins 5 fois.

### 17. Sites invariants tirés au hasard avec `rng.choice` (03/11)

**Demande.** Activer la version « voulue » du tirage des sites invariants de `header.cpp` (sous-ensemble aléatoire de
sites distincts) au lieu du comportement réel de DIYABC (les `nb_sites_fixes` premiers sites, bug du compteur de boucle).

**Incident du brouillon d'activation** (version de l'utilisateur, sauvegardée dans le dossier temporaire de la session) :
(1) la boucle bloquait à l'infini : un fragment de texte collé dans un commentaire avait avalé la ligne `nouveau = True`
(`while not nouveau` ne sortait jamais, dès `i = 1`) ; (2) le bloc, indenté de 8 espaces, tombait dans la branche
`else:` du tirage gamma : plus de sites invariants quand `gams` est nul ; (3) décalage d'un indice : le C++ tire
`sitefix[i] = mwc.rand0(dnalength)` (de 0 à `dnalength − 1`, `randomgenerator.cpp:50`) et le commentaire de réserve
Python d'origine, que j'avais recopié, disait `rng.randint(1, dnalength)` (ne tire jamais le site 0 et sort du tableau
quand il tire `dnalength`). Mon propre tort : j'avais supprimé ce commentaire de réserve lors du passage à numpy, contre
la consigne de `CLAUDE.md`, puis recopié sa transcription erronée en le remettant.

**Implémentation.** `mutsit[rng.choice(dnalength, size=nb_sites_fixes, replace=False)] = 0.0` (même loi que la boucle de
rejet, sans boucle donc sans risque de blocage) ; la ligne fidèle `mutsit[:nb_sites_fixes] = 0.0` reste en commentaire
avec la description du bug, et la docstring signale l'écart assumé. Comparaison des deux variantes en isolé (2000 tirages,
`dnalength = 100`, `p_fixe = 10`) : boucle fidèle 24,6 µs, `choice` 18,4 µs ; chaque site est invariant avec
fréquence 0,083 à 0,113 (attendu 0,100), site 0 à 0,102 / 0,107.

**Tests.** `test_sample_site_rates` et `test_sample_site_rates_follows_gamma_of_mean_one` ne supposent plus que les invariants
sont en tête (comptage des zéros) ; `test_sample_site_rates_invariant_sites_are_a_uniform_subset` (4000 tirages, 20 sites,
5 invariants : chaque site invariant avec fréquence 0,25 ± 0,04 ; la version « premiers sites » donnerait 1,0 pour cinq
sites et 0,0 pour les autres, vu rouge par sabotage). **15 tests dorés régénérés** après vérification indépendante par tskit
des mêmes familles que le 02/11 (NSS, NHA, MPD, DTA, PSS, NS2, NH2, MPB, G2 et G3).

**Validation par rejeu** (`replay_diyabc_priors_mixed`, offset 200 000, 1000 particules, `HEAD` en « n premiers sites »
contre arbre de travail en `choice`, 4 jeux × 2 scénarios, priors p min = 1,00) : flags KS contre DIYABC ancien → nouveau 0→1,
0→0, 0→0, 0→0, 2→2, 8→7, 0→0, 20→20 ; écart moyen nouveau − ancien sur les colonnes ADN **+0,017 %** (écart-type 0,072 %
entre cellules, t = 0,67), toutes familles à moins de 0,1 % en moyenne sauf `DTA` (+1,2 % ± 7,3 %, moyenne proche de zéro) et
`HST` (−0,4 % ± 1,8 %). Pas de biais. Neutre statistiquement : la position d'un site ne compte pour aucune statistique.

### 18. Jeu à 4 populations non sérielles : `.mss` refusé, trailer incohérent, temps (03/11)

Dossier `reference/toy_example2_ms_dna_50loci_K2P_4pop` (110 loci : 10 MicroSat `<A>`, 50 ADN `<A>`, 50 ADN `<M>`) : 4
populations de 20 individus échantillonnées à 0, avec admixture (scénario 2) et goulots (`varNe`), tailles `N` jusqu'à
100 000 : header hérité d'un autre jeu, donc **pas un témoin à charge égale avec le sériel**.

**1. `.mss` refusé (`Unreckognized file format`).** Avant même de lire le header : `DataC::testfile` compte comme locus
toute ligne entre le titre et le premier `POP` (la ligne vide aussi), puis refuse toute ligne d'individu dont le nombre de
champs après la virgule diffère. Ici une ligne vide avant `POP` (111 « loci » au lieu de 110, 80 lignes refusées) et 8 lignes
`1-001`…`1-008` en double au début du bloc 1 (28 individus au lieu de 20). Corrigé avec `sed -i -e '114,121d' -e '112d'`
(sauvegarde de l'état avant correction dans le dossier temporaire de la session).

**2. Trailer incohérent après `-R ALL`.** Le header d'origine déclarait 21 priors dont `t11 t22 t33 t44`, copiés d'un autre
jeu et utilisés par aucun scénario. À son premier lancement DIYABC a réécrit la section en `(17,2)` (priors et contraintes
retirés) mais **gardé les quatre noms dans le trailer** (21 noms historiques, 253 mots) alors que les lignes ne portent que 16
ou 17 valeurs historiques (248 ou 249 mots). `rewrite_real_reftable_txt` prenait `t11`…`t44` pour des paramètres de mutation
(nom sans majuscule) puis plantait sur `zip(..., strict=True)` : message sans rapport avec la cause. Garde ajoutée dans
`_split_mutation_and_stat_names` : un nom avant les statistiques qui n'a pas la forme `<nom>_<groupe>` lève une `ValueError`
qui nomme les colonnes et explique la cause ; deux tests (direct et de bout en bout) rouges quand la garde est retirée.
Header corrigé (testé sur une copie, DIYABC `END|20|`, trailer 249 mots sans doublon, `rewrite_real_reftable_txt` passe) :
retirer les quatre noms du trailer et mettre la ligne 2 à `24 parameters and 224 summary statistics`.

**3. Temps (mesurés par l'utilisateur, 1000 particules).** DIYABC 25 s (26 s dans le log), msprime 46 s : **≈ 1,8x**. Même
ordre que le sériel (20,5 s / 44,3 s, 2,2x) et très loin des 2,1 s / 13,1 s du jeu à 2 populations : le temps de DIYABC
suit le **nombre d'échantillons** (6 paires, 24 triplets, 224 statistiques), pas le caractère sériel. Réserve : charges
différentes (tailles et nombre de `varNe`), donc confirmation de la tendance, pas mesure contrôlée.

**4. Comparaison des statistiques et de `SML`, header corrigé** (reftable DIYABC `END|1000|`, trailer 249 mots sans doublon,
rejeu msprime mixte ; priors appariés p min = 1,00 dans les deux scénarios ; un seul reftable, un seul jeu de graines) :

| | scénario 1 (526 particules) | scénario 2 (474 particules) |
|---|---|---|
| statistiques comparées / flags KS | 233 / **0** | 233 / **0** |
| test des signes | 98/233 négatifs (p = 0,018), médiane +0,05 % | 145/233 négatifs (p < 0,001), médiane −0,27 % |
| **SML** (24 colonnes) : flags / p min / médiane rdiff | 0 / 0,285 / +0,14 % | 0 / 0,068 / +0,48 % |
| `AML` (12 colonnes) : flags / p min / médiane rdiff | 0 / 0,446 / −0,14 % | 0 / 0,474 / −0,30 % |

`SML` et `AML` sont donc validées en **admixture réelle à 4 populations non sérielles** (parents réellement différents du
focal, contrairement au jeu sériel où les échantillons 3 et 4 sont des copies de 1 et 2), 0 flag sur 233 statistiques dans
chaque scénario. Le test des signes est significatif au scénario 2 mais l'amplitude est faible (médiane −0,27 %, |rdiff|
médian de `SML` 0,76 %) : le résidu lié au nombre de loci (50 loci par groupe), de même signe et même ordre que celui des autres
jeux. **Non fait** : une réplique indépendante (second reftable DIYABC, autre graine), qui est ce qui départagerait un
effet de réalisation du reftable.


## 2026-11-03 — DIYABC et deux groupes de loci sur des données SNP : core dump, limite de DIYABC

Test voulu : `reference/human_2group` (`human`, 4 populations) avec `loci description (2)` = `500 <A> G1 from 1` /
`500 <A> G2 from 501` et les 130 statistiques de chaque groupe. **Abandonné** : DIYABC plante, il n'y a rien à
implémenter de notre côté ni de référence possible.

- **Premier crash, le trailer.** `readHeaderAllStat` calcule `nparamhist = mots − 1 − nstat − nparamut` en `size_t`.
  Avec un trailer de 152 mots (1 + 21 + 130) et `nstat = 260` (deux groupes), le résultat est un énorme nombre négatif et
  le `std::next` sort du vecteur. Un trailer à 282 mots (1 + 21 + 260) le fait disparaître (testé sur une copie). DIYABC
  réécrit lui-même cette ligne, avec les mêmes noms de statistiques pour G1 et G2 (`ML1p_1` deux fois).
- **Second crash, les loci : cause de fond.** Dans la branche « fichier SNP » de `readHeadersimLoci`
  (`header.cpp:500-516`), la « recopie des locus » ne garde que `groupe[1]` (ses loci recopiés en tête, le reste
  supprimé par `pop_back`) : `nloc retenus=500` au lieu de 1000. `groupe[2].loc` pointe encore vers les positions
  500 à 999 du fichier d'origine, qui n'existent plus, et `calstatobs` lit hors du tableau. Le code des groupes SNP est
  écrit pour un seul groupe.
- **`from N`** est l'indice de départ de la recherche (`prem = N − 1`, `header.cpp:437`), sans test d'appartenance à un
  autre groupe : `G1 from 1` et `G2 from 2` se recouvrent sur 499 loci, il faut des plages disjointes (`from 501`).
  Ce n'est pas la cause du core dump (qui persiste avec `from 501`).

Verdict : pas de validation multi-groupes SNP contre DIYABC. Reproduit sur une copie, `reference/` non modifié.


## 2026-11-03 — Archive : deux entrées « résolues » retirées de « Open work » du CLAUDE.md

Le CLAUDE.md ne garde que les verdicts ; le texte complet des deux entrées ci-dessous (tableaux de localisation,
stratifications, chaîne de causes) est conservé ici **tel quel**, en anglais, tel qu'il figurait dans le CLAUDE.md.
Les récits datés correspondants sont plus haut : 25/09 (addendum) et 05/10 (suite) pour `ML3p_2.3.4`, 02/10 et
02/10 (suite) pour `MPD`/`VPD`.

### `ML3p_2.3.4` sur `toy_example4_seriel` (entrée d'origine, RÉSOLUE le 05/10)

- **`ML3p_2.3.4` on `toy_example4_seriel`: RESOLVED 05/10 — an artefact of
  overlapping seeds, not a real residual (verdict at the end of this entry).**
  Significant in **three** replays (p = 0.0001 / 0.0013 / 0.0002) with a stable
  −10 to −14% rdiff, and it survives a 10x increase in loci count that wipes out
  every other flagged column. The persistence criterion was met at the time (the
  05/10 verdict below shows why that was not enough). `ML2p_2.4` is intermediate: significant in
  both 100-loci replays, not at 1000, amplitude decaying — the loci-count
  residual, with a consistently negative sign worth noting. Left unexplored by
  the user's call (cost vs. stakes) until 05/10.
  **Localised 30/09: it is the oldest SAMPLE, not a population, and not
  admixture.** Splitting the whole ML family by index on run 0 scenario 1 gives a
  perfect separation — every column carrying index **4** diverges, no other one
  does:

  | clean | rdiff | KS p | | affected | rdiff | KS p |
  |---|---|---|---|---|---|---|
  | `ML1p_1` | −0.30% | 1.00 | | `ML1p_4` | −3.58% | 0.107 |
  | `ML1p_2` | +0.19% | 0.97 | | `ML2p_1.4` | −10.48% | 0.067 |
  | `ML1p_3` | +0.49% | 1.00 | | `ML2p_2.4` | −9.27% | 0.009 |
  | `ML2p_1.2` | +0.08% | 1.00 | | `ML2p_3.4` | −3.28% | 0.246 |
  | `ML2p_1.3` | +0.09% | 1.00 | | `ML3p_1.2.4` | −13.68% | 0.011 |
  | `ML2p_2.3` | +0.20% | 0.98 | | `ML3p_1.3.4` | −22.06% | 0.029 |
  | `ML3p_1.2.3` | +0.28% | 1.00 | | `ML3p_2.3.4` | −14.32% | 0.0001 |

  7/7 affected, all negative, against 0.96–1.00 KS p for the other five. **This
  is not a small-mean artifact**: the KS is scale-invariant, so the separation
  cannot come from the index-4 columns having smaller means (0.008–0.083 vs
  0.24–0.44). The earlier hypothesis — a link to `toy_example4`'s observed data
  being built under scenario 3 with pop4 admixed — **is falsified**: this header
  declares **one** population sampled at four dates (`0/50/200/500 sample 1`), so
  there is no population 4. Index 4 is the **oldest sample**, at t = 500.
  The number of populations in the statistic is irrelevant: `ML3p_1.2.3` is clean
  at +0.28% while `ML1p_4` is not. So this is a **serial-sampling** lead, not an
  admixture or ML-combinatorics one, and the discrete coalescent is already
  falsified for it (see the `Npresent` stratification below).
  **The discrete coalescent is NOT the cause — falsified 30/09.** Stratifying the
  paired replay by the drawn `Npresent` (3 runs, including the 1000-loci one)
  gives the *opposite* gradient to the one that signature produces. `ML3p_2.3.4`
  relative error:

  | `Npresent` | <150 | 150–350 | 350–600 | 600–1000 |
  |---|---|---|---|---|
  | run 0 | **+8.1%** | −45.8% | −30.0% | −32.3% |
  | run 1 | **−1.7%** | −31.8% | −31.3% | −59.4% |
  | run 0, 1000 loci | **−3.6%** | −21.8% | −20.7% | −16.3% |

  Every particle here is already in discrete mode (800 gene copies with
  `Npresent <= 1000`, so `ra >= 0.8`), and within that regime a smaller `N`
  widens the discrete/continuous gap — yet **that is exactly where the two
  simulators agree best**. On `toy_example2_ms_dna_50loci_K2P` the `N1`
  gradient runs the other way (π error −72% at `N1 < 160` down to −3% above 4000)
  — and that one turned out not to be a coalescent effect at all, see the G2 entry
  under Open work. `FST2m_2.4` stays within ±4% in every stratum, so the pairing
  and the stratification are sound.
  Read the `<150` column as saturation, not accuracy: tiny `N` collapses
  diversity and drives a likelihood statistic to a boundary value on both sides.
  The falsification was later confirmed by a second route: `Npresent` is the
  wrong variable, since sample 4 (t = 500) lives in the **`Npast`** regime
  whenever `tbn < 500`. Stratifying by `Npast` *conditional* on `tbn < 500`, the
  residual is **worst where `Npast` is largest** (`ML3p_2.3.4` −70.0% / −56.8% /
  −32.6% above 20000, against +8.0% / −61.3% / −12.3% in 1600–6000) — whereas
  discrete mode needs `ra = 800/N >= 0.5`, i.e. `Npast < 1600`, a stratum holding
  only 6 particles. The residual lives where **both** simulators are continuous.

  **The failing configuration, specified** (3 runs, scenario 1). Splitting by
  `tbn`, the residual collapses once the size change is older than the oldest
  sample — `ML3p_2.3.4`:

  | `tbn` | run 0 | run 1 | run 0, 1000 loci |
  |---|---|---|---|
  | <200 | −47.1% | −51.9% | −20.0% |
  | 200–500 | −41.8% | −57.5% | −24.6% |
  | **>500** | **−2.2%** | **−8.9%** | **−7.3%** |

  So it takes all three of: **(a)** `tbn < 500`, i.e. the oldest sample drawn
  beyond the `VarNe`, inside `Npast`; **(b)** `Npast` large — with
  `Npresent <= 1000` and `Npast ~ UN[10,50000]` that is a 20–50x expansion into
  the past, i.e. a forward-time bottleneck; **(c)** the ML family, since
  `FST2m_2.4` stays within ±4% in every stratum, so sample 4's allele frequencies
  are not globally wrong. `ML1p_1` (the present-day sample) is clean in every
  stratum of every split, at |rdiff| < 1.7% and KS p > 0.85.
  In one sentence: **a sample taken from an ancestral population much larger than
  the recent one.** First steps if anyone picks this up: re-read `cal_ml3p` in
  `sumstat.cpp`, and compare a single particle at fixed `tbn ≈ 100`,
  `Npast ≈ 40000`, `Npresent ≈ 500` — the allele-frequency spectrum of sample 4
  is where the two sides must be made to disagree visibly.
  **Verdict 05/10: the residual does not survive decorrelated seeds.** The three
  replays that made it "persistent" all used seeds 1..N on the PoolSeq path, whose
  `with_mrc_filter` seeds were additive (`seed + batch_index * 20` for the tree
  batches, `seed + attempt + _MRC_REJECTION_SEED_OFFSET` for the reads): the same
  mechanism as `DTA_2_2`, see Closed investigations. Both sites now go through
  `_locus_seed` (`_MRC_BATCH_SEED_OFFSET` added to `configuration.py`). Replayed on
  **two independent DIYABC runs at 1000 loci**, two scenarios each: `ML3p_2.3.4`
  KS p = **0.996** (run 1, scenario 1) and 0.30 (scenario 2), no ML column among the
  flags of run 0, and no column carrying the oldest sample flagged in any of the four
  cells. Flag counts 0 / 6 / 0 / 2 of 120 (about 6 expected by chance), with **no
  column in common** between the two runs. Read the localisation and the `tbn` /
  `Npast` / `Npresent` stratifications above as the record of what overlapping
  seeds produced; they are **not** evidence of a coalescent or `cal_ml3p` defect, and
  the "first steps if anyone picks this up" are void.

### Résidu G2 `MPD`/`VPD` (entrée d'origine, cause trouvée le 02/10, validée par rejeu le 05/10)

- **G2 `MPD`/`VPD` residual — CAUSE FOUND, LOCATED TO THE LINE, AND REPRODUCED
  IN `compute_MPD`/`compute_VPD` (02/10). Replay validation done 05/10.**
  In one sentence: **`cal_nss1p`'s per-locus denominator is derived from the
  OBSERVED data, `cal_mpd1p`'s from the SIMULATED data**, and on a locus where
  the simulation drew no mutation the two disagree.

  **The chain, link by link.**
  1. `init_dnaseq` (`particuleC.cpp:1777`) starts with `string dna = "";` and
     ends `if (nmutot > 0) {…} else { if (dnatrue) {…fills dnalength bases…} }`.
     The reftable path runs with **`dnatrue = false`** (see the `dnatrue` entry
     under Domain knowledge), so on a locus with **no mutation** the `else`
     branch does nothing and `dna` stays **empty**.
  2. `cree_haplo` copies that empty string into all of `haplodna[sa][ind]`.
  3. **`#define SEQMISSING ""`** (`particuleC.hpp:17`) — the empty string *is*
     the missing-data marker. The whole locus becomes "missing".
  4. `cal_mpdpl` gates its pairs on `haplodna[…] != SEQMISSING`, so no pair
     passes and `ndd = 0`, hence `*nd = 0`.
  5. `cal_mpd1p` counts the locus only `if (nd > 0)` → **the locus vanishes from
     the denominator.**
  6. `cal_nss1p` instead counts it through `OK`, which `cal_nsspl` sets from
     `samplesize()` — and `samplesize()` reads `dataobs.ssize` plus the
     **observed** missing-haplotype list, never the simulated sequences. The
     locus **is** counted, contributing 0 sites.

  So `MPD` = (Σ π over polymorphic loci) / (**number of polymorphic loci**) while
  `NSS` = (Σ `S`) / (**all loci**). Measured in a debug run: **1168 of 18832
  simulated loci carry no mutation** (6.2%, and far more inside low-`θ`
  particles).

  **Why that produces exactly the observed signature.** As `θ → 0`,
  `MPD → θ/(a_79·θ) = 1/a_79 = 0.202`, a **constant** — which is why the gap
  looked like a fixed additive +0.06 independent of `θ`: `MPD` does not go to
  zero as it should, it plateaus. Confirmed: in the lowest `θ` quintile DIYABC's
  `MPD` mean is **0.1942** against the predicted 0.202. And correcting the
  denominator by `f = 1 − exp(−a_79·θ)` collapses `MPD` back onto the coalescent
  prediction (ratio to theory 2.434 → 1.010 / 1.057 / 1.032 / 0.996 across
  strata) and takes the **`MPD <= 0.75*NSS` violations from 4.6% to 0.1%**. That
  `f` over-corrects in the lowest quintile only (0.805), because the per-locus µ
  is Gamma-dispersed (CV 0.71) and a mixture of Poissons has more zeros than a
  single Poisson of the same mean — an imperfect estimator of `f`, not a flaw in
  the mechanism.

  **Scope: `MPD` and `VPD`, and nothing else.** Predicted from the code, then
  confirmed blind on the reftable. Ratio DIYABC/ours by `θ` quintile:

  | `θ` | `MPD` | `VPD` | `NSS` | `PSS` | `NHA` | `MNS` | `MP2` | `MPB` | `HST` |
  |---|---|---|---|---|---|---|---|---|---|
  | ≤ 0.20 | **1.951** | **1.907** | 0.973 | 0.980 | 0.992 | 0.952 | 0.951 | 0.955 | 0.989 |
  | 0.20–0.52 | **1.206** | **1.177** | 0.979 | 0.997 | 0.992 | 0.982 | 0.967 | 0.965 | 0.999 |
  | 1.0–1.75 | 1.013 | 1.016 | 0.989 | 1.004 | 0.997 | 0.976 | 0.978 | 0.983 | 1.007 |
  | 1.75–3.88 | 0.995 | 0.974 | 0.986 | 1.001 | 0.992 | 0.985 | 0.981 | 0.987 | 1.020 |

  Only the two whose denominator reads the simulated sequences move;
  the seven whose `OK` comes from `samplesize()` are flat at ~1 with no `θ`
  dependence. `cal_vpd1p`'s gate is **`nd > 1`**, not `nd > 0` — one notch
  stricter, so it also drops loci with a single usable pair.
  `cal_dta1p` is **not** affected: its early return on `dnavar < 1` leaves
  `OKK = true`, so monomorphic loci are counted with D = 0, as ours are.

  **Why every earlier verification missed it.** Transcribing
  `cal_nsspl`/`cal_mpdpl` and running them on the **observed** G2 sequences
  reproduces `statobsRF.txt` to 6 decimals. That check passed because
  `statobsRF` is computed with `dnatrue = true`, where a monomorphic locus still
  gets its full 100 bases and is never "missing". **A verification on observed
  data does not validate the simulated path** — the two run different branches
  of `init_dnaseq` and of `cal_numvar`.

  **The frequency spectrum of DIYABC's sequences is correct** — measured directly
  on the dumped simulated sequences of locus 10, 200 (particle, sample) blocks:
  23.3% singletons against 24.1% expected, mean minor-allele count 7.77 against
  6.40, and Kingman-consistent in **every** stratum of `S` including `S = 1`. So
  the earlier inference of "a spectrum shifted to k ≈ 13–27 instead of 5.5" was
  **wrong**: that was the denominator artefact read through π, not a genealogy
  difference. Don't look for one.

  **`DTA` — a retraction and a small open item.** `DTA` was briefly written up as
  "a second defect of inverse sign" on the strength of a DIYABC/ours ratio of
  0.12–0.67. **That was the near-zero-mean trap.** The absolute means are 0.0015
  to 0.0509 against a standard deviation of 0.07–0.14, so the mean sits 20–50x
  below the spread and the ratio is noise. `cal_dta1p` has the correct
  denominator. The KS flag on `DTA_2_2` that remained (4 cells of 4, +0.011 to
  +0.031) was **not** a distributional difference: it was correlated noise from
  additive per-locus seeds, resolved 05/10 — see "`DTA_2_2` residual (05/10)" under
  Closed investigations. The `S = 1` guard candidate was never needed (`_tajima_d_per_locus`
  already returns 0 when the denominator is not positive).

  **Reproduced (02/10)**, as the fidelity rule demands — it needed a denominator,
  not a simulator. `compute_MPD` and `compute_VPD` now `continue` past any locus
  with `ts.num_sites == 0`, so such a locus leaves their denominator while
  `compute_NSS` (which divides by `len(tree_sequences)`) still counts it. The
  guard is a two-line block at the top of each loop, **preceded by a comment that
  states the defect and the exact lines to delete to restore the correct
  behaviour** — the user asked for the previous (correct) logic to stay recoverable.
  `num_sites == 0` is the right test: it is equivalent to DIYABC's `nmutot == 0`,
  since the `MatrixMutationModel` we use has a zero diagonal, so every mutation
  is real and several at one site still count as one site.
  Effect on the golden tests: `test_mean_pairwise_differences_per_group` and
  `test_variance_pairwise_differences_per_group` changed on **G2 only**, by
  exactly **5/4 = 1.25** on both populations — that fixture has 5 G2 loci of which
  1 carries no mutation — while G3 (5 of 5 polymorphic) stayed bit-identical. That
  asymmetry is the unit-level proof that the guard keys on the absence of
  mutation and nothing else (**superseded 05/10**: that fixture changed with the
  seeds and no longer has a monomorphic locus; the unit-level proof is now
  `test_mean_pairwise_differences_excludes_loci_without_mutation`). The new golden values carry a comment saying not to
  restore the old ones without removing the guard.
  **Validated against the real DIYABC on 05/10** (3 models × 2 replays, after the
  seed fix, every statistic without a KS flag, as reported). The expectations
  below were the ones set at the time; the ratio per `θ` quintile and the
  `MPD <= 0.75*NSS` violation rate were not re-measured separately. Original text:
  rerun the two replays of `toy_example2_ms_dna_50loci_K2P` (restart the Jupyter
  kernel first) and expect:
  `MPD`/`VPD` ratio DIYABC/ours **flat at ~1 across `θ` quintiles** instead of
  1.95 → 0.995; `MPD_2_1`, `MPD_2_2`, `VPD_*` **dropping out of the KS flags**;
  our own `MPD <= 0.75*NSS` violations **rising to ~4.6%** to match DIYABC's (it is
  a property of the bug, so a faithful port must now reproduce it too);
  `DTA_2_2` **remaining flagged** (it did not: see above).
  If the ratio does not flatten, the guard is not equivalent to DIYABC's and the
  per-sample vs per-locus distinction in `cal_mpdpl` is the first thing to recheck.
  **The other DNA datasets change too** (`toy_example2_ms_dna_{JK,K2P,TN}` at 5
  loci/group, the mixed path): anything with monomorphic loci. Their stored
  comparisons predate this and are no longer comparable to a fresh run.

  **How the sequences were obtained**, because this cost a whole session: the
  dump lives in `cal_nss1p` under `debuglevel == 9` **and** `kloc == 10` (the
  first G2 `<A>` `[S]` locus). The invocation is
  `general -p ./ -r 2 -R ALL -a 9`. **`-R ALL` is the load-bearing part**:
  without it `randomforest` stays false, `readHeader` goes into
  `readHeaderEntete` instead of `readHeaderAllStat` and **hangs at 100% CPU**,
  which is what made three earlier attempts (`-r 1 -g 1`, `-r 5 -g 5`, `-r 1000`)
  look like a slow simulation when they had never left the header. `-g` defaults
  to 100, so `-r 2` still simulates 100 particles — 19 s, 173k log lines. Use
  `nice -n 19` and one process at a time.

  Falsified along the way, so don't retry them: the discrete coalescent (see the
  `evalcriterium` entry under Closed investigations); `put_mutations` is
  textbook — per-branch `poisson(length * mus_rate * dnalength)`, so the
  allocation of mutations across branches is unbiased; `coal_pop`'s continuous
  branch is correct, including the subtlety that the new parent node carries the
  target `pop` before both `draw_node` calls yet can never be drawn as its own
  child because it holds the highest index; `cal_numvar` clears `nuvar` between
  loci; `liberednavar` runs after the whole stat loop; `sample_site_rates` is a
  faithful port, and `nsv = 90` means the **first 10** sites are the invariant
  ones with 90 mutable; `dnalength` is 100 both declared and real in the `.mss`;
  the tier-2 per-locus µ draw is active and unbiased on both sides; and "`MPD`
  normalised by polymorphic loci" was the right shape but was dismissed in error
  because `PSS` exceeds 1 — `PSS` is the count of **private** segregating sites,
  not a proportion.

  **A second latent bug found in passing, not triggered here.** In `mute`'s
  non-ACGT error branch, `n` is reused as the print loop counter and ends at
  `dna.length()`, and the `exit(1)` below it is commented out — so `switch
  (dna[n])` reads `dna[size()]` (`'\0'`), no case matches, `dnb` keeps the
  original base, and `dna[n] = dnb` writes out of range. Effect if it fires: the
  mutation is silently lost plus an out-of-range write. Same family as the
  documented `mutsit`/`sitefix` bug — **a loop counter reused in place of the
  intended variable**. Ruled out empirically: zero "probleme" lines in
  `diyabc_run.log` (432 lines, the full 1000-particle run). Also latent:
  `init_dnaseq`'s inverse-CDF loop `while (s < ra) { k++; s += mutsit[k]; }` is
  unbounded, so a normalized `mutsit` summing to 1−ε lets `k` run past
  `dnalength`; probability ~1e-16 per mutation, no guard.

  **Practical rule.** Beyond `θ ≈ 1` the ratio is 1.013 then 0.995, so the defect
  bites only on low-diversity loci. On such a dataset **DIYABC's `MPD` and `VPD`
  are not a trustworthy reference**, and a disagreement there is not evidence
  against our port.



## 2026-11-06 — `split` à k populations ancestrales (admixture multiple)

Demande : DIYABC n'admet que deux sources d'admixture (`split D A1 A2 r`). On veut k sources, sans équivalent DIYABC.
Session en mode mentor (l'utilisateur code, l'assistant guide).

**Décisions** (l'utilisateur) : syntaxe étendue plutôt qu'un nouveau mot-clé, champs `int` → `list`, taux absolus.

- **Syntaxe.** `t split D A1 … Ak r1 … r(k-1)` : `args = [D, A1..Ak, r1..r(k-1)]`, donc `len(args) = 2k`, `k = len(args) // 2`.
  La forme à 4 tokens est k = 2 : aucune régression sur les headers existants.
- **Dataclass.** `SplitEvent.ancestral_pops: list[int]`, `admixture_rates: list[str]` (longueur k − 1). Le i-ème ancêtre reçoit le
  taux i, le dernier reçoit le complément.
- **Erreurs du parseur : `ValueError`, jamais `NotImplementedError`.** `parse_header_scenarios` n'avale que
  `NotImplementedError` (bloc ignoré avec warning). Un `split` mal formé sous cette classe aurait fait disparaître le scénario
  sans bruit. Gardes : `len(args)` impair, k < 2, populations non entières (`isdigit` sur `args[:k+1]`). Un test remonte
  l'erreur jusqu'à `parse_header_scenarios` sur le vrai header human modifié par `.replace`.
- **Sémantique des taux.** Probabilités absolues, pas de « stick-breaking ». Pour k = 2 on retombe exactement sur
  `[r, 1 - r]`.
- **Builder.** `proportions = taux + [max(0.0, 1 - Σtaux)]`. Garde `Σtaux > 1 + 1e-9` → `ValueError` : la tolérance sépare
  le bruit flottant (somme 1.0000000000000002, complément −2e-16) d'une vraie erreur ; sans la garde, le `max` masquerait un
  complément très négatif. Un taux négatif lève aussi. `get_parameter_names_used_by_scenario` boucle sur les taux
  (`extract_referenced_names` attend UNE expression `str` : la liste faisait lever `TypeError` sur la regex).

**Validation.**

- k = 2 : rejeu apparié contre les reftables DIYABC des scénarios à `split` de human, toutes les valeurs concordent.
- k = 3 : aucune référence DIYABC. On compte les destinations des lignées de la population dérivée dans la table
  `migrations` de la `tree_sequence` et on les compare aux taux déclarés par un χ².

**Pièges rencontrés avec le test χ² (à relire avant d'en écrire un autre).**

1. **`chisquare` veut des effectifs, pas des fréquences.** Avec des fréquences la statistique est divisée par n : p ≈ 0,9 même
   pour des attendus faux, donc un test qui ne rejette jamais. Un premier p = 0,77 « qui concordait » ne valait rien.
   Le test n'est cru qu'une fois vu rouge : attendus permutés → p ≈ 1e-7 (n = 60), puis inversion volontaire de
   `proportions` dans le builder → test rouge.
2. **Il faut filtrer `migrations`.** `time == t1` ET `source == id(pop1)`. Les `merge` suivants (5000, 8000 sur human)
   y écrivent aussi des migrations ; sans filtre, 100 lignes au lieu de 60 et un p ≪ 0,001 avec les attendus corrects.
3. **L'ordre des ancêtres n'est pas l'ordre des identifiants.** `split 1 4 2 3 r1 r2` donne pop4 ← r1, pop2 ← r2, pop3 ←
   complément ; `np.unique(dest)` range par identifiant (pop2, pop3, pop4). Les attendus doivent suivre cet ordre-là.
   `np.unique` omet aussi une destination à effectif 0.
4. **Conditionnellement au nombre de lignées présentes à `t1`, les effectifs sont un multinomial** (chaque lignée choisit
   indépendamment) : les coalescences avant `t1` ne gênent pas, il faut prendre pour n le total filtré, pas le nombre
   d'échantillons. Puissance : n × Σ(p_vrai − p_testé)²/p_testé ; à n = 60, permuter 0,5/0,3 donne ≈ 13 (p ≈ 0,002), trop
   près d'un seuil de 0,001 ; le test pytest utilise 150 individus par population.

**Ouvert : tirage des taux par une loi de Dirichlet.** Un prior est aujourd'hui un nom = un scalaire (`Prior`,
`{nom: float}`, une colonne de reftable). Un Dirichlet tire un vecteur lié : dataclass propre (règle « sibling »), syntaxe
de header (piste : une loi `DI[α1,…,αk]` ; la regex `_PRIOR_LINE_RE` l'accepte déjà), k − 1 colonnes de reftable, trailer
régénéré avec ces noms, `is_constant_prior` et les contraintes d'ordre à écarter explicitement. Tirage par k Gamma(αᵢ)
normalisés avec le `random.Random` existant ; pour k = 2, Dirichlet(α1, α2) sur la première composante est une Beta(α1, α2),
Beta(1, 1) = Uniforme. Le chemin `UN` doit rester intact pour le rejeu de k = 2 : le Dirichlet est un ajout.

## 2026-11-12 — Prior de Dirichlet pour les taux d'un `split` à k ancêtres

Suite du chantier du 06/11 : les k − 1 taux d'un `split` sont tirés ensemble, de sorte que leur somme reste ≤ 1.
Session en mode mentor (l'utilisateur code, l'assistant guide).

**Décisions** (l'utilisateur).

- **Syntaxe.** `ra,rb A DI[min,max,0.0,0.0]` : les noms séparés par une virgule, catégorie `A` obligatoire, Dirichlet(1,…,1)
  (uniforme sur le simplexe, k = len(noms) + 1 parts). `mean` et `sdshape` sont ignorés. `min`/`max` bornent **chaque** part,
  complément compris. k = 2 : Dirichlet ≡ Beta(1,1) ≡ Uniforme.
- **Dataclass sœur.** `DirichletPrior(names: list[str], category, law, min, max, mean, sdshape)` plutôt qu'un `Prior`
  paramétré : un `Prior` générique avalait `DI` et les tests passaient au vert sans implémentation.
- **Garde-fous du parseur.** `min·k ≥ 1` (domaine vide ou réduit à un point) et `max·k ≤ 1` (les parts ne peuvent sommer à 1)
  lèvent ; `min = max` tombe donc toujours sur l'une des deux. Noms dupliqués entre `DI`, ou communs à un `DI` et à un prior
  classique : `ValueError`.
- **Tirage.** k Gamma(1,1) normalisées, acceptées si les k parts sont dans [min, max], `max_attempts = 1000`, sinon
  `ValueError` « bornes trop resserrées ». Les k − 1 premières parts sont les valeurs ; la dernière est le complément.
  `draw_parameter_values` appelle `_draw_dirichlet_values` pour un `DirichletPrior` et garde `_draw_one_value` pour un `Prior` ;
  `values` reste un `{nom: float}` plat, donc builder et reftable en aval n'ont pas changé.
- **Colonnes du reftable.** `parameter_names_of(priors)` aplatit les priors en `{nom: prior}` (un `DirichletPrior` apparaît
  sous chacun de ses noms) ; `_kept_param_names_by_scenario`, `_historical_columns_order` et `write_reftable_txt` passent par lui.
  Un Dirichlet n'est jamais constant (les gardes l'interdisent), donc `is_constant_prior` ne s'applique qu'aux `Prior`.
- **Contrôle de cohérence** `check_header_with_dirichlet_prior(priors, scenarios)`, appelé dans les 4 `run_reftable_simulation_*`
  et les 4 `replay_reftable_simulation_*` : pour chaque `SplitEvent`, aucun taux dans un Dirichlet → rien (k = 3 à priors
  `UN` indépendants reste légal) ; tous dans le même Dirichlet et exactement ses noms → ok ; sinon `ValueError` (événement
  mixte, plusieurs Dirichlet, ou noms différents).

**Validation.** Identité à graine égale sur un header sans `DI` (`compare_particles_snp`) : aucune différence. Tests : parsing
(valide/invalide), tirage (rejet compté par un `_FakeGamma`, complément), câblage, noms de colonnes, `.bin` relu octet par octet
(`nparam` du scénario à Dirichlet = celui du header d'origine + 1, `ra` puis `rb` adjacents), contrôle de cohérence, et un run
`run_reftable_simulation_snp` sur human en k = 3.

**Pièges rencontrés.**

1. **Un test qui passe n'est pas un test qui prouve** : à trois reprises un test était vert sans la fonctionnalité (priors
   générique avalant `DI`, `replace` ne touchant pas le bon scénario, `scenarios` reparsé depuis l'ancien texte). Chaque test
   a été vu rouge sur l'ancien code (`AttributeError: 'DirichletPrior' object has no attribute 'name'`).
2. **Un header modifié doit être réécrit dans `tmp_path`** avant l'appel à `run_*`, qui relit le disque ; le lecteur cherche
   `header.txt` puis `headerRF.txt` (une faute de nom de fichier donne un `FileNotFoundError`).
3. **`dict.update` et `list.append` renvoient `None`** : `x = {...}.update(...)` donne `None` (trouvé deux fois).
4. **`assert a <= b, c`** est un `assert` avec un message `c`, pas un chaînage de comparaisons.
5. **Deux comparaisons de listes à plat ne valent rien** pour le contrôle de cohérence (human a quatre `split` qui citent
   `ra rb`) : comparer événement par événement, avec `is` sur l'objet prior.
6. **Un `id()` n'est pas un objet** (`AttributeError: 'int' object has no attribute 'names'`).

**Parqué.**

- Probabilité d'acceptation théorique du rejet : P(toutes les parts dans [a,b]) = Σⱼ (−1)ʲ C(k,j) max(0, 1 − k·a − j(b−a))^(k−1)
  (vérifiée par simulation ; pour b = 1 : (1 − k·a)^(k−1)). Servirait à refuser au parsing les bornes trop serrées (seuil
  ~1e-3) et à dériver `max_attempts`.
- α ≠ 1 (Dirichlet non symétrique) : la syntaxe actuelle ignore mean/sdshape.
- Le test global `min > max` du parseur est commenté pour `DI` seulement ; à rendre cohérent pour toutes les lois.

## 2026-11-16 → 19 — Migrations continues `MIG` / `SMIG`

Session mentor (l'utilisateur code). Syntaxe : `t MIG source dest taux`, `t SMIG a b taux`. Aucun événement de migration dans le C++ de DIYABC : **pas de référence**, validation par tests structurels.

**Décisions**
- Sens backward, comme `split` : `source` = population où se trouve la lignée avant le saut (en temps réel les gènes vont de `dest` vers `source`). Fin d'une migration = une seconde ligne `MIG s d 0` (comme `varNe`), pas de temps de fin.
- Taux `m` = taux par lignée et par génération, **pas une probabilité** (peut dépasser 1). Littéral ou nom de paramètre ; catégorie de prior `M` (illisible par le vrai DIYABC). **Non rescalé** par `rescale_demography` (verrouillé par test, mutation vérifiée).
- `check_scenario_logic` transcrit `ScenarioC::checklogic` (`history.cpp:483`), appelée par `parse_header_scenarios` hors du `try`. Ajouts volontaires : `varNe` et existence des populations d'un `MIG`. Les contrôles sur les populations ancestrales sont commentés dans le C++ et **ne sont pas activés** (les `toy_example2*` font un `split` vers des populations jamais échantillonnées) ; 86/86 scénarios de `reference/` acceptés.

**Pièges msprime**
- `add_migration_rate_change` n'écrit pas `demography.migration_matrix` : lire `demography.debug().epochs`.
- Une population ancestrale d'un `split` est inactive avant lui, sauf `initially_active=True` (posé par `build_demography`) : sinon `Attempt to move a lineage into an inactive population`.
- Sans fusion finale : `Infinite waiting time` (aucun événement possible). Migration encore active après la fusion de la population : pas d'erreur (20 graines, un scénario).
- `ts.tables.migrations` : une ligne = un saut ; `node` = dernier nœud de la lignée qui saute (peut être interne).

**Rescaling (interprétation, non démontrée)** : le nombre de migrations suit le facteur en symétrique (≈ 0,75, 1000 réplicats). En asymétrique sans fusion, rapport rescalé/non rescalé non monotone : 0,94 / 0,85 / 0,80 / 0,84 / 0,96 pour m = 0,1 / 0,01 / 0,001 / 1e-4 / 1e-5, creux plat ≈ 0,80 ; saturation à m grand (au plus une migration par lignée source), plancher d'une migration à m petit. Un début de migration à t > 0 n'est pas rescalé (0,786 au lieu de 0,75).

**Ouvert** : ordre des dates (arrêt avant début) — condition `DRAW UNTIL` côté utilisateur ? ; effet de la migration non testé pour MicroSat, DNA et mixte.

## 2026-11-20 — Bottlenecks `bn` / `ibn`

Session mentor (l'utilisateur code), même chemin que `MIG` : dataclass → `scenario_parser` → `demography_builder` → `get_parameter_names_used_by_scenario` → tests. Syntaxe : `t bn pop proportion` (`add_simple_bottleneck`, `proportion` ∈ [0,1]) et `t ibn pop strength` (`add_instantaneous_bottleneck`, `strength` ≥ 0, en générations). Aucun équivalent dans le C++ : **pas de référence**, validation structurelle.

**Décisions**
- `BottleneckEvent(time_expr, pop, instantaneous, proportion, strength)`, valeur littérale ou nom de paramètre. `check_scenario_logic` exige que la population soit échantillonnée (comme `varNe`).
- **`rescale_demography` ne touche pas les bottlenecks** (elle ne multiplie que des tailles, jamais un temps) : `proportion` est une probabilité, `strength` est en générations et msprime l'applique avec la taille courante de la population (donc déjà rescalée). Verrouillé par un test (événements égaux avant/après). Une première consigne « rescaler `strength` comme un temps » était **fausse**.
- Catégorie de prior `B` pour `proportion` et `strength` (jamais arrondies ; `N`/`T` le sont, `parameter_sampling.py`). Piège évité : une proportion déclarée en `T` serait arrondie à 0 ou 1 en silence. `prior_parser` valide maintenant la catégorie ∈ {N, T, A, M, B} (`NotImplementedError` sinon, avant la branche `DI`) ; les 222 priors historiques de `reference/` + `tests/` n'utilisent que N, T, A.

**Pièges msprime (mesurés)**
- **Un bottleneck à `t = 0` est ignoré en silence**, quelle que soit la valeur (simple avec p = 0,7 : temps de coalescence identiques à « sans bottleneck » ; à t = 1e-9 il agit). `build_demography` le refuse (`time <= 0`, `ValueError`, testé). `t < 0` : laissé à msprime.
- **Un bottleneck neutre à `t > 0` (p = 0 ou strength = 0) change quand même le flux aléatoire** (20/20 graines différentes de « sans bottleneck », simple et instantané) : msprime tire un nombre par lignée même à probabilité nulle. Un test « neutre == sans bottleneck à graine égale » n'était vrai qu'à `t = 0`, donc trompeur ; **retiré**.
- **Assertion vide, aussi dans le test de migration** : `np.array_equal(d1.values(), d2.values())` sur des `dict_values` vaut toujours `False` (même pour deux dicts identiques), donc `not np.array_equal(...)` ne pouvait jamais échouer. Remplacée par `any(r1.summary_statistics != r2.summary_statistics ...)` (garde-fou) **et** par une assertion sur la moyenne d'une statistique avec un sens attendu : `FST2m_1.4` (migration `0.5` entre 1 et 4) `< 0,1 ×` la valeur de référence ; `HWm_1` (`bn` à `0.5` sur `pop1`, `proportion = 0.95`) `< 0,07 ×` la référence, 20 particules, 10 loci. Mutation vérifiée : l'effet remis à 0, les deux assertions échouent.
- Les `scenarios` passés à `run_reftable_simulation_snp` viennent de l'argument, les priors et le trailer du **header sur disque** : pour comparer deux scénarios, re-parser ET réécrire le header à chaque fois.

**Piège de conception du test** : `pop1` ne vit que jusqu'à `t1` (tiré dans [1, 30]), donc un bottleneck sur `pop1` doit avoir `t < 1` ; à cette date, `proportion = 0.7` n'a presque pas d'effet sur les longueurs de branches, il faut `proportion` proche de 1 (ou un `ibn` de force ~ N) pour un signal net.

**Ouvert** : effet non testé pour MicroSat/DNA/mixte ; échelle de temps de `strength` pour les loci `ploidy = 1` (`<X>/<Y>/<M>/<H>`, msprime l'utilise pour `ibn`) non étudiée.

## 2026-11-24 — Fuites mémoire de DIYABC sur des runs enchaînés (`-R ALL`, puis `-o`)

Session mentor (l'utilisateur écrit les scripts de mesure, puis me délègue la partie C++). Question de l'encadrant : sur 1000 points cibles
(données simulées), on prend les 100 plus proches dans l'espace des statistiques et on relance 1000 `diyabc` à partir de ces paramètres ;
au bout d'un moment le serveur sature en RAM. Y a-t-il une fuite ? Verdict et chiffres : `notes/results.md` §2 (24/11). Récit ici.

**Cadrage.** Chaque `./diyabc` (lancé par un script R) est un processus : l'OS reprend sa mémoire à la sortie. Une fuite C++ ne
peut donc pas s'accumuler d'un run à l'autre ; elle ne peut que gonfler le **pic d'un run**. À mesurer : `MemAvailable`
(`/proc/meminfo`, pas « free » : le page cache est récupérable), le pic de RAM par run (`/usr/bin/time -f %M`, pas `ru_maxrss` de
`RUSAGE_CHILDREN`, qui est un maximum cumulé), le nombre de `diyabc` vivants, la taille du dossier.

**Le script (`scripts/fuite_data.py`, `scripts/fuite_temoin.py`).** Une boucle de runs dans un dossier copié de `reference/` (jamais dans
`reference/`), une ligne CSV flushée par run (`run, t, return_code, mem_available_kb, alive_process, dir_size, peak_rss_kb, log_end, nrec`),
un run de chauffe (la conversion `.snp` → `.snp.bin`, ~8 s et ~50 Mo de fichiers, ne doit pas fausser le run 0). Le témoin lit
`MemAvailable` toutes les 5 s sans lancer DIYABC ; même horloge (`perf_counter` = `CLOCK_MONOTONIC`, partagée entre processus).

**Faux départs, dans l'ordre (à ne pas refaire).**
1. **Les premières séries étaient des runs sans simulation.** `-R ALL -r N` ne veut pas dire « N particules de plus » mais
   « amener la reftable à N enregistrements au total ». Sur la même reftable, seuls les 2-3 premiers runs simulaient ; les 997 suivants
   lisaient les données (0,42 s, 96 Mo) et s'arrêtaient. Indices : `reftableRF.bin` figé à 15:35:14 pendant 7 min de boucle ; premier entier
   du `.bin` (nombre d'enregistrements) = 102 après 1000 runs de `-r 100`. Corrigé : `reset_reftable()` avant chaque run, colonne `nrec`.
   Mes premières conclusions (« pic constant, DIYABC ne garde rien ») ne portaient donc que sur des runs sans simulation.
2. **`TIMEOUT = 30` s** (conseillé pour des runs d'une particule) tuait les vrais runs de 100 particules (~81 s) : deux `timeout` en tête de série.
3. **`log_end` faux deux fois.** Le log est `END\n\n` (run sans simulation) puis `END\n<nrec>\n` : « dernière ligne » puis « dernier mot » étaient
   faux ; `END` est le **premier** mot.
4. **Le témoin ne sépare pas DIYABC de la machine** : il mesure une grandeur du système entier, pendant que DIYABC tourne. Une courbe commune
   ne prouve rien. Ce qui a servi : le pic par run et la durée (constants), et les 4,2 h de témoin **après** la fin des runs (courbe plate :
   la pente de −28 Mo/h s'est arrêtée avec les runs ; les ~280 Mo perdus n'ont pas été rendus, cause non identifiée, trop petite pour compter).
5. **Mauvaise option.** Tout cela portait sur `-R ALL` (priors tirés). La fuite signalée est dans `-o` (paramètres imposés, `dosimstat` dans
   `simfile.cpp`), le cœur de la procédure de l'encadrant. Je ne l'avais pas demandé : « comment les runs sont-ils enchaînés ? » ne dit pas
   « avec quelle option ».

**Le C++ (`-o`).** Le dépôt `~/Documents/Github/diyabc` contient déjà le correctif de la PR (commits `0654cb9e`, `d9165d78`, avril 2024) ;
tout le diff depuis `b4564b2c` est `simfile.cpp` (+18/−2) et une ligne de CMake. Clone local dans la scratchpad (sous-modules `dcmt` et
`wingetopt` à copier à la main), deux `git worktree` (`0654cb9e^` et master), quatre builds : ASan (`-fsanitize=address -g -O1`) et normal,
pour chaque version. **Le build ASan de master a échoué deux fois** (`internal compiler error: Erreur de segmentation` de g++, à des
endroits différents) puis réussi en `-j2` : bruit du compilateur, pas du code. Jeu `tests/datasets/depindep` (SNP, 4 populations, 10 lignes de
paramètres, c'est le test `-o` du dépôt), puis `human`. Mesures : `notes/results.md` §2.

**Pièges de la mesure en `-o` (à retenir).**
- `-n "t:1;..."` crée des états de RNG pour **un seul thread** : `-t 4` échoue avec « I do not have enough states into RNG_state_0000.bin ».
  Recréer avec `t:16`.
- Le fichier de paramètres de `human` : la reftable brute (`first_records_of_the_reference_table_0.txt`) est **irrégulière** (chaque ligne ne porte que
  les paramètres de son scénario, dans l'ordre du trailer) et suivie de 130 statistiques. `-o` lit tous les mots comme des paramètres
  (ligne trop longue = écriture hors tampon) et attend **l'ordre du scénario** (apparition dans le texte : scénario 5 = `N1..N4 t11 ra t22 d3 Nbn3
  t33 d4 Nbn4 t44 Na`, pas `N1..N4 d3 Nbn3 d4 Nbn4 Na ra t11…`). Mauvais ordre : `t11 [1,30] 40 → rejecting particle`, `nphistarOK` < nombre de lignes.
- Un fichier sans ligne d'en-tête pour la version d'avant la PR (avec : écriture hors tampon).

**Où en est la cause du plantage de `migale`** : non trouvée (`notes/results.md` §4). Les fuites corrigées font ~1,9 Ko par ligne ; le dépassement
de tampon est la piste la plus plausible parmi celles testables (corruption du tas, dépendante de l'allocateur), non démontrée. Le `double free`
de la PR sur un serveur Linux distant n'est pas reproduit ici.

**Rangement.** Les 16 `ref_*.json` de la racine sont dans `ref_json/` ; les 4 `scripts/compare_particles_*.py` lisent/écrivent un nom sans dossier
dans `ref_json/` (créé au besoin).

## 2026-11-24 — Échelle de temps des bottlenecks : `time`, `proportion`, `strength` ne sont jamais rescalés

Question de l'utilisateur : le `strength` d'un `ibn` doit-il être rescalé comme une taille ? Réponse : non, et la mesure montre pourquoi.
Notre `rescale_demography` ramène les tailles à des nombres de copies de gènes N′ (ploïdie 1 pour `<X>/<Y>/<M>/<H>`, ploïdie 2 non rescalée
pour `<A>` à sex ratio 0,5). msprime applique `strength` comme une **durée de coalescent** : P(coalescence d'une paire au goulot)
= 1 − exp(−s / (ploïdie × N)), mesuré 0,392 (ploïdie 1) et 0,220 (ploïdie 2) pour s = 50 000, N = 10^5 (formule : 0,393 et 0,221). Avec les
tailles rescalées, `s` générations agissent au taux de coalescence du locus, donc le même `strength` pèse 4 fois plus sur `<M>`/`<Y>`
(N′ = N/2) que sur `<A>` : cohérent, mais à dire aux utilisateurs. `bn` : la proportion est une probabilité (paires coalescées au goulot =
`proportion`², à la date exacte, mesuré 0,252 pour 0,5), la date est en générations pour toute ploïdie. Cela ferme le point « ploïdie de `strength` »
resté ouvert le 20/11. Si l'encadrant veut une même probabilité de coalescence pour tous les types de locus, il faudrait rescaler `strength` par
type de locus : décision de sémantique, non prise.

Tests ajoutés (`tests/test_demography_builder.py`) : `test_simple_bottleneck_effect_is_not_rescaled`, `test_instantaneous_bottleneck_effect_scales_with_gene_copies`
(`A`, `X`, `Y`, `M` à sex ratio 0,5, par `build_demography` + `rescale_demography` avec le vrai `coalescence_coefficient`, 4000 réplicats, graine fixe,
test binomial exact `p > 1e-3`). Mutation faite sur une copie (plugin pytest qui remplace `rescale_demography`) : `strength`, date ou `proportion`
rescalés à tort, 3 cas sur 4 rouges ; `<A>` reste vert (facteur 1 : la faute est neutre). Pourquoi un test binomial : l'issue de chaque
réplicat est oui/non, le test exact dimensionne la tolérance sur n et p, sans approximation normale ; le bruit vaut √(p(1−p)/n) ≈ 0,008.
Hypothèse du test : la coalescence « de fond » avant le goulot est négligeable (N très grand, ~10⁻⁴ par paire). Limites : sex ratio 0,5 seulement
(le cas `<A>` à facteur ≠ 1 n'est pas couvert), une population.

## 2026-11-24 — `VARNELOG` (sortie logistique d'un bottleneck) : analyse, pas encore implémenté

L'encadrant a fait produire à un autre agent des livrables dans `docs/livrables_VARNELOG/` : `msp_varnelog.py` (version msprime), `diyabc_varnelog.patch`
et `diyabc_sources_modifiees/` (C++), `header_type_VARNELOG.txt`, `infer_NF_verhulst.R`, `validation_varnelog/`, un guide `.docx`. Syntaxe
`t VARNELOG pop NF r` : de `t` jusqu'à la **fondation** de `pop` (`merge` qui l'absorbe ou `split` qui la crée), N(k) = NS / (1 + A·exp(−r·k)), A = (NS − NF)/NF,
k = générations depuis la fondation, N(0) = NF exactement ; en C++, `seqCoal` découpe en `VARNELOG_K = 20` morceaux (pas égaux en ln N) de taille
constante = **moyenne harmonique discrète exacte**.

Question posée par l'utilisateur : une classe `VarNeLog` ou une fonction ? Réponse retenue (à confirmer) : une dataclass d'événement `VarNeLogEvent`
(comme `BottleneckEvent`, texte non évalué) + une **fonction pure** `varnelog_segments(t0, t1, tF, NF, NS, r, K)` qui transcrit `seqCoal`. Pas de
classe à comportement. Ce qui sort du schéma des événements existants : l'événement s'étend jusqu'à la fondation (regard en avant dans
`build_demography`) et dépend de la taille en vigueur avant (`NS`). `r` en catégorie `A`, jamais arrondie ; `NF` en `N`. Le patch ajoute à `checklogic` deux règles
(la population doit être fondée plus tard ; pas de `varNe`/`VARNELOG` de la même population avant la fondation), à transcrire dans `check_scenario_logic`.

Trois points à trancher ou à vérifier avant d'écrire du code :
1. `msp_varnelog.add_varnelog` appelle `varnelog_segments(tL, tF, tF, ...)` d'un bloc ; `seqCoal` est appelée par segment entre deux événements de la population,
   et les points de coupure (`br`) dépendent des bornes du segment. Équivalent seulement sans événement intermédiaire de cette population
   (un autre `sample`, par exemple) : lecture du code, non testée.
2. La démo simule le goulot avec `DiscreteTimeWrightFisher` puis le coalescent standard. Le verdict « coalescent discret non répliqué » (`evalcriterium`) a été établi pour de grandes
   tailles ; ici N(0) = NF peut valoir 2 à 200. Régime à part, à demander à l'encadrant ; le verdict n'est pas rouvert sans mesure.
3. **Le patch n'est pas dans le `master` du dépôt DIYABC** : le binaire officiel refuse `VARNELOG`. **Correction (25/11, l'utilisateur) : le patch C++ et `msp_varnelog.py` ont été écrits par un agent Claude, sans vérification humaine : ce ne sont pas des oracles.** Les comparer ne prouve que leur concordance. Oracles retenus : N(k) calculé à la main, `Σ 1/N(k)` par boucle sur les générations (sans la forme fermée de la moyenne harmonique), et la probabilité de coalescence d'une paire 1 − exp(−Σ 1/(2N(k))) contre une simulation msprime (essai du 25/11 : modes `harmonic` et `exact` compatibles, 20 000 réplicats). Compiler le patch ne sert plus que de test de cohérence.

Les tailles de ces segments doivent passer par `rescale_demography` (ce sont de vraies tailles, comme `varNe`), les temps et `r` non.

## 2026-11-27 — `VARNELOG` : implémenté

Fait, avec tests en vert (776) : `bridge/varnelog.py`, `VarNeLogEvent`, parseur et `check_scenario_logic`, `build_demography`, noms de paramètres.
Décisions : `NS` = taille en vigueur avant le `VARNELOG` (dernier `VarNeEvent` de la même population, sinon taille initiale ; le `merge` ne transfère
aucune taille ; **caduc depuis la syntaxe v22, voir 08/12**) ; `NF` catégorie `N`, `r` catégorie `B` (jamais arrondie, corrige la note du 24/11 qui disait `A`) ; mode `harmonic` par défaut, `exact` en option.
Tests : oracles mathématiques indépendants (le patch C++ et `msp_varnelog.py` n'en sont pas) ; `build_demography` comparé à une démographie msprime
construite à la main, dans les deux modes, avec `NS` issu d'un `VARNE`, avec rescale 0,5 (tailles seules) et avec un événement d'une autre population dans `[tL, tF]`.
Pièges : `demography.sort_events()` avant `debug()` ; comparer les tailles **dans** la boucle sur les époques ; le test de mode se paramètre, il ne se duplique pas.
Reste : convention k = tF − 1 − t à confirmer, découpe par bloc (nous) contre par segment (DIYABC), DTWF à petit `NF`, test d'effet MicroSat/DNA/mixte.

## 2026-12-08 — `VARNELOG` : passage à la syntaxe v22 (ligne écrite au temps de fondation)

Le guide de l'encadrant du 03/12 (`livrables_VARNELOG/guide_NF_Verhulst_operationnel_03-12-2026_v22.docx`, patch `diyabc_varnelog_v22.patch`)
change la syntaxe : `tF VARNELOG pop NF r`, la ligne est écrite **au temps de fondation**, comme le `merge`/`split` qui fonde la population,
avant ou après lui. Avant, le temps de la ligne était `tL` (début de la phase logistique) et la fondation était cherchée plus loin.

Ce que fait le C++ v22, et qui a guidé la transcription :
- fin de `read_events` : chaque événement `'L'` est retiré de sa place et réinséré **juste après le dernier `sample`**, son temps conservé dans `stF` ;
- tête de `checklogic` : pour chaque `'L'`, parcours des événements suivants dans cette liste déplacée ; un `VARNE`/`VARNELOG` de la même
  population avant la fondation → rejet ; aucune fondation → rejet ; temps de la fondation ≠ `stF` → rejet. La comparaison est **textuelle**
  (nom de paramètre ou entier).

Côté Python :
- `_check_varnelog_events` (appelée en tête de `check_scenario_logic`) reconstruit la liste déplacée puis applique les trois règles (`for/else`
  pour l'absence de fondation). L'ancienne branche, qui contrôlait la ligne à sa place dans le header, rejetait à tort une ligne écrite après
  le `merge` (cas T1b) : `existing_pop` avait déjà perdu la population et la fondation était avant l'indice. La règle « population échantillonnée »
  disparaît : une population fondée par un `merge`/`split` existe forcément. Premier jet : la condition extérieure portait aussi sur `VarNeEvent`
  (deux `varne` légaux rejetés), le `else` était accroché au `if` et non au `for`, et la fonction n'était pas appelée ; tests attrapés.
- `build_demography` : `tF` = temps de la ligne (`_founding_time` supprimée) ; `tL` = `_most_recent_time_samples_pop`, le **plus petit** temps
  d'échantillonnage de la population (`min` sur une liste, `ValueError` si vide) ; `NS` = taille de la ligne 1 (`_size_in_force` ne cherche plus de `VarNeEvent`).

Pourquoi `tL` = l'échantillon le plus récent (point qui a demandé une explication) : la taille est une propriété de la population, pas des
échantillons ; toute lignée présente à t subit N(t). Avec des échantillons à 0 et 20, prendre `tL = 20` laisserait les lignées de l'échantillon
du présent sous K entre 0 et 20 au lieu de Verhulst. Ne pas prendre 0 en dur non plus : avec un seul échantillon à 15, msprime donnerait la
même généalogie, mais le découpage en 20 morceaux de `[0, tF]` diffère de celui de DIYABC sur `[15, tF]`. `NS` (= K) est l'asymptote, la taille
d'aucun échantillon (le guide nomme ce paramètre `K4` pour éviter de le lire comme une taille actuelle).

Erreur faite en route : un premier `_max_time_samples_pop` prenait le maximum ; les tests passaient car le test sériel attendait 20 et les oracles
appelaient la fonction testée. Corrigé : valeur en dur dans les oracles, test paramétré sur un échantillon unique à 1/2/3 et `tL ∈ {0, 10}` dans
`test_demography_builder_with_varnelog`. Tests réécrits en syntaxe v22 avec `check_scenario_logic` en tête (`test_varnelog.py` T2 compris) :
796 tests verts.

Reste ouvert : sur un scénario sériel, DIYABC découpe probablement par segment entre deux événements de la population (donc `[0, 20]` et
`[20, tF]`), nous d'un bloc sur `[tL, tF]` ; comparaison avec le DIYABC patché v22 par rejeu apparié, avec un cas `ts > 0`.
