# Hybrid Matrix Generation

This repository contains a column-generation solver for SONET instances. The C++ program uses CPLEX for the master problem and classical subproblems. By default, the pricing solver uses `dimod`'s simulated annealing through `src/quantum_Dwaves.py`.

## Reference

This repository contains the code developed for the research article:

**"Decomposition for Binary Quadratic Problems: Combining Exact and Quantum Methods"** ([arXiv:XXXX.XXXXX](https://arxiv.org/abs/XXXX.XXXXX)).

The article is authored by:

- **Baptiste Deshayes** — Laboratoire d'Informatique de Paris Nord (LIPN), Université Sorbonne Paris Nord ([deshayes@lipn.univ-paris13.fr](mailto:deshayes@lipn.univ-paris13.fr)).
- **Silvia Di Gregorio** — Laboratoire d'Informatique de Paris Nord (LIPN), Université Sorbonne Paris Nord ([digregorio@lipn.univ-paris13.fr](mailto:digregorio@lipn.univ-paris13.fr)).
- **Lucas Létocart** — Laboratoire d'Informatique de Paris Nord (LIPN), Université Sorbonne Paris Nord ([letocart@lipn.univ-paris13.fr](mailto:letocart@lipn.univ-paris13.fr)).

If you use this code in your research, please cite the associated article.


## Repository layout

```text
Hybrid_Matrix_Generation/
├── CG_Code/solvers_copy_23-06-2024/
│   ├── src/                   # C++ code, Python scripts, and solver
│   └── makefile
├── instances/
│   ├── sonet/slimsonet/       # Instance LP files
│   └── blocks/separatesonets/ # Block partition files
└── result/magi_output/        # CSV results
```

Each instance used by `cpsolver` requires an `.lp` file and a `.txt` file describing its blocks. Both files must have the same base name.

## Requirements

- C++ and `make`.
- IBM ILOG CPLEX installed, with its libraries, headers, and a valid license.
- Python 3.12 and `dimod` for simulated-annealing pricing.

The `makefile` currently sets `CPLEXDIR` to `/softs/ibm/ILOG/cplex_studio2211/cplex`. If CPLEX is installed elsewhere, update this variable in `CG_Code/solvers_copy_23-06-2024/makefile`.

The Python interpreter path is hard-coded in `src/pricing.cpp` (`~/env/qantumenv/bin/python3.12`). Before running the program, make sure this path exists and that the environment contains `dimod`; otherwise, replace it with the path to your Python interpreter. The script is launched from `CG_Code/solvers_copy_23-06-2024`, so `src/quantum_Dwaves.py` is relative to that directory.

## Choose the pricing solver

The pricing solver is selected in `CG_Code/solvers_copy_23-06-2024/src/solver.cpp`, where the two alternatives are next to each other:

```cpp
auto quantum_solution = sub->solve_dwave(); // vector of unordered_map<string,int>
// auto quantum_solution = sub->solve_qaoa(); // vector of unordered_map<string,int>
```

To use QAOA instead of D-Wave, comment out the `solve_dwave()` line and uncomment the `solve_qaoa()` line. To switch back, do the reverse. Keep exactly one of these lines active, then rebuild the executable with `make` from `CG_Code/solvers_copy_23-06-2024`. CPLEX remains part of the existing pricing flow and is used by the solver's classical fallback logic.

## Build

From the repository root:

```bash
cd CG_Code/solvers_copy_23-06-2024
make
```

The build creates the `cpsolver` executable in this directory. To remove the executable and object files before rebuilding:

```bash
make clean
make
```

## Run instance 16.v2

From `CG_Code/solvers_copy_23-06-2024`, run:

```bash
mkdir -p ../../result/magi_output

./cpsolver \
  ../../instances/sonet/slimsonet/ins.16.v2_nc_qc.lp \
  ../../instances/blocks/separatesonets/ins.16.v2_nc_qc.txt \
  ../../result/ins_16_v2.csv \
  1 1 0 0 0 0 0 0 0 0 ins.16.v2
```

The first file is the instance LP, the second is its block definition, and the third is the output CSV. The final eleven values are the parameters required by the program, in this order:

| Position | Parameter | Example value |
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
| 11 | `dummy` | `ins.16.v2` |

The program writes results and per-block statistics to `result/magi_output/ins_16_v2.csv`. If the CSV already exists, results for the same instance are aggregated with previous runs rather than appended as separate history rows.

## Use another instance

Replace the two input paths with the corresponding `.lp` and `.txt` files, keeping the same base name. For example, for `ins.17.v2_nc_qc`, use:

```text
../../instances/sonet/slimsonet/ins.17.v2_nc_qc.lp
../../instances/blocks/separatesonets/ins.17.v2_nc_qc.txt
```

You can choose a different CSV filename in `../../result/magi_output/` to keep results separate.

## Optional arrow LP export

An optional final argument requests the export of the LP transformed by the instance builder. This argument must be an existing directory ending in `/`, because the program appends the filename to it. Without this argument, export is disabled. This export is separate from the results CSV.

## Troubleshooting

- `make` cannot find CPLEX: check `CPLEXDIR` and make sure the installation contains `include/` and `lib/`.
- The program cannot find the input files: run it from `CG_Code/solvers_copy_23-06-2024` and check the relative paths.
- Pricing does not start or no solution is read: check the Python path in `src/pricing.cpp`, the `dimod` installation, and that you are running from the project directory.
