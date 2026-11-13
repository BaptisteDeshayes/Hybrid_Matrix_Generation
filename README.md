# Hybrid Matrix Generation

Ce dépôt contient un solveur de génération de colonnes pour des instances SONET. Le programme C++ utilise CPLEX pour le problème maître et les sous-problèmes classiques. Le solveur de pricing appelé par défaut utilise le recuit simulé de `dimod` via `src/quantum_Dwaves.py`.

## Organisation

```text
Hybrid_Matrix_Generation/
├── CG_Code/solvers_copy_23-06-2024/
│   ├── src/                 # Code C++, scripts Python et solveur
│   └── makefile
├── instances/
│   ├── sonet/slimsonet/     # Fichiers LP des instances
│   └── blocks/separatesonets/ # Fichiers de partition en blocs
└── result/magi_output/      # Résultats CSV
```

Chaque instance utilisée par `cpsolver` nécessite un fichier `.lp` et le fichier `.txt` décrivant ses blocs. Les deux fichiers doivent porter le même nom de base.

## Prérequis

- C++ et `make`.
- IBM ILOG CPLEX installé, avec les bibliothèques, les en-têtes et une licence valide.
- Python 3.12 et `dimod` pour le pricing par recuit simulé.

Le `makefile` définit actuellement `CPLEXDIR` comme `/softs/ibm/ILOG/cplex_studio2211/cplex`. Si CPLEX est installé ailleurs, adaptez cette variable dans `CG_Code/solvers_copy_23-06-2024/makefile`.

Le chemin de l'interpréteur Python est également défini en dur dans `src/pricing.cpp` (`~/env/qantumenv/bin/python3.12`). Avant l'exécution, vérifiez qu'il existe et que cet environnement contient `dimod`; sinon, remplacez-le par le chemin de votre interpréteur Python. Le script est lancé depuis le dossier `CG_Code/solvers_copy_23-06-2024`, donc le chemin `src/quantum_Dwaves.py` est relatif à ce dossier.

## Compiler

Depuis la racine du dépôt :

```bash
cd CG_Code/solvers_copy_23-06-2024
make
```

La compilation crée l'exécutable `cpsolver` dans ce dossier. Pour supprimer l'exécutable et les fichiers objets avant de recompiler :

```bash
make clean
make
```

## Exécuter l'instance 16.v2

Depuis `CG_Code/solvers_copy_23-06-2024`, lancer :

```bash
mkdir -p ../../result/magi_output

./cpsolver \
  ../../instances/sonet/slimsonet/ins.16.v2_nc_qc.lp \
  ../../instances/blocks/separatesonets/ins.16.v2_nc_qc.txt \
  ../../result/magi_output/ins_16_v2.csv \
  1 1 0 0 0 0 0 0 0 0 ins.16.v2
```

Le premier fichier est l'instance LP, le deuxième sa définition de blocs et le troisième le CSV de sortie. Les onzes valeurs finales sont les paramètres requis par le programme, dans l'ordre suivant :

| Position | Paramètre | Valeur de l'exemple |
| --- | --- | ---: |
| 1 | `par_pricing` | `1` |
| 2 | `BIGM_perc` | `1` |
| 3 | `earlystop` | `0` |
| 4 | `populate` | `0` |
| 5 | `addallcols` | `0` |
| 6 | `masterdel` | `0` |
| 7 | `onecol` | `0` |
| 8 | `swap` | `0` |
| 9 | `kframe` | `0` |
| 10 | `seed` | `0` |
| 11 | `dummy`| |`ins.16.v2`|

Le programme écrit les résultats et les statistiques par bloc dans `result/magi_output/ins_16_v2.csv`. Si le CSV existe déjà, les résultats de la même instance sont agrégés avec les exécutions précédentes; ils ne sont pas ajoutés comme des lignes d'historique distinctes.

## Utiliser une autre instance

Remplacez les deux chemins d'entrée par les fichiers `.lp` et `.txt` correspondants, en conservant le même nom de base. Par exemple, pour `ins.17.v2_nc_qc`, utilisez :

```text
../../instances/sonet/slimsonet/ins.17.v2_nc_qc.lp
../../instances/blocks/separatesonets/ins.17.v2_nc_qc.txt
```

Vous pouvez choisir un autre nom de CSV dans `../../result/magi_output/` pour séparer les résultats.

## Export optionnel du LP « arrow »

Un dernier argument facultatif permet de demander l'export du LP transformé par le constructeur de l'instance. Cet argument doit être un dossier existant et se terminer par `/`, car le programme lui concatène le nom du fichier. Sans cet argument, l'export n'est pas activé. Cet export est distinct du CSV des résultats.

## Dépannage

- `make` ne trouve pas CPLEX : vérifiez `CPLEXDIR` et la présence de `include/` et `lib/` dans l'installation.
- Le programme ne trouve pas les fichiers d'entrée : exécutez-le depuis `CG_Code/solvers_copy_23-06-2024` et vérifiez les chemins relatifs.
- Le pricing ne démarre pas ou aucune solution n'est lue : vérifiez le chemin Python dans `src/pricing.cpp`, l'installation de `dimod` et l'exécution depuis le dossier du projet.
