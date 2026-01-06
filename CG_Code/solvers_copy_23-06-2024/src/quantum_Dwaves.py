import dimod
import re
from dimod import SimulatedAnnealingSampler
import sys
import os


DEBUG = False

# =====================================================================
# 0) Lecture de la version depuis la ligne de commande
# =====================================================================

if len(sys.argv) < 2:
    print("Erreur : version manquante")
    print("Usage : python quantum_Dwaves.py <version>")
    sys.exit(1)

version = sys.argv[1]

lp_file = f"pricing_problem_{version}.lp"

if not os.path.exists(lp_file):
    print(f"Erreur : fichier LP introuvable : {lp_file}")
    sys.exit(1)

#print(f"Lecture du fichier LP : {lp_file}")

# =====================================================================
# 1) Detection des variables actives (borne sup > 1)
# =====================================================================

def detect_active_vars(lp_file):
    """
    Détecte :
      - active_vars : variables qui ont une borne (0 <= x <= 1)
      - all_vars    : toutes les variables dans l'ordre d'apparition

    Cas gérés :
      • 0 <= x12 <= 1   → active
      • x13 = 0         → inactive
    """

    all_vars = []
    active_vars = []

    with open(lp_file, "r") as f:
        for line in f:

            # Cas 1 : borne classique (active)
            # Exemple : "0 <= x12 <= 1"
            m = re.match(r"\s*0\s*<=\s*(x\d+)\s*<=\s*1\s*", line)
            if m:
                var = m.group(1)
                all_vars.append(var)
                active_vars.append(var)
                continue

            # Cas 2 : variable fixée à 0 (inactive)
            # Exemple : "x13 = 0"
            m2 = re.match(r"\s*(x\d+)\s*=\s*0\s*", line)
            if m2:
                var = m2.group(1)
                all_vars.append(var)
                continue

    # Sécurité : si aucune active détectée
    if len(active_vars) == 0:
        return all_vars.copy(), all_vars

    return active_vars, all_vars


# =====================================================================
# 2) Parser + extraction du QUBO restreint aux variables actives
# =====================================================================

def parse_lp_objective_and_filter(lp_file, active_vars):
    """
    Parse l'objectif LP et ne garde que les variables actives
    """

    with open(lp_file, "r") as f:
        content = f.read()

    # Trouver l'objectif
    obj_match = re.search(
        r"Minimize\s+\w+:\s*(.*?)\s*Bounds",
        content,
        re.S | re.I
    )

    if not obj_match:
        raise ValueError("Impossible de trouver l'objectif LP")

    obj_str = obj_match.group(1).replace("\n", " ")

    # Nettoyage
    obj_str = obj_str.replace("[", "").replace("]", "")
    divisor = 2.0 if "/2" in obj_str else 1.0
    obj_str = obj_str.replace("/2", "")

    linear = {}
    quadratic = {}

    tokens = re.findall(
        r"([+-]?\s*\d*\.?\d*\s*\*?\s*x\d+(?:\s*\*\s*x\d+)?)",
        obj_str
    )

    for tok in tokens:
        tok = tok.replace(" ", "")

        # Quadratique
        if "*" in tok:
            parts = tok.split("*")
            try:
                coeff = float(parts[0])
                v1 = parts[1]
                v2 = parts[2]
            except:
                coeff = 1.0
                v1 = parts[0]
                v2 = parts[1]

            coeff /= divisor

            if v1 in active_vars and v2 in active_vars:
                key = tuple(sorted((v1, v2)))
                quadratic[key] = quadratic.get(key, 0.0) + coeff

        # Linéaire
        else:
            m = re.match(r"([+-]?\d*\.?\d*)(x\d+)", tok)
            if m:
                coeff_str, var = m.groups()
                coeff = float(coeff_str) if coeff_str not in ("", "+", "-") \
                    else (1.0 if coeff_str != "-" else -1.0)
                coeff /= divisor

                if var in active_vars:
                    linear[var] = linear.get(var, 0.0) + coeff

    return linear, quadratic


# =====================================================================
# 3) Construction du BQM restreint aux variables actives
# =====================================================================

def build_bqm(linear, quadratic, active_vars):
    return dimod.BinaryQuadraticModel(
        {v: linear.get(v, 0.0) for v in active_vars},
        {(a, b): quadratic[(a, b)] for (a, b) in quadratic},
        0.0,
        vartype=dimod.BINARY
    )


# =====================================================================
# 4) Reconstruction solution complète
# =====================================================================

def rebuild_full_solution(best_sample, all_vars, active_vars):
    full = {}
    for v in all_vars:
        full[v] = best_sample[v] if v in active_vars else 0
    return full


# =====================================================================
# 5) MAIN
# =====================================================================

# 1) Variables actives
active_vars, all_vars = detect_active_vars(lp_file)

# 2) Parser filtré
linear, quadratic = parse_lp_objective_and_filter(lp_file, active_vars)

# 3) BQM réduit
bqm = build_bqm(linear, quadratic, active_vars)

# 4) Solveur (Simulated Annealing)
sampler = SimulatedAnnealingSampler()
sampleset = sampler.sample(bqm, num_reads=20)

# 5) Élimination des doublons
unique_solutions = set()
solutions_list = []

for sample, energy in zip(sampleset.samples(), sampleset.data_vectors["energy"]):
    full_solution = rebuild_full_solution(sample, all_vars, active_vars)
    sol_tuple = tuple(full_solution[v] for v in all_vars)

    if sol_tuple not in unique_solutions:
        unique_solutions.add(sol_tuple)
        solutions_list.append((full_solution, energy))


# =====================================================================
# DEBUG
# =====================================================================

if DEBUG:
    print("Variables actives :", active_vars)
    print("Toutes les variables :", all_vars)
    print("BQM :", bqm)
    print("QUBO :", bqm.to_qubo())
    print("Nombre de solutions uniques :", len(solutions_list))


# =====================================================================
# 6) Sauvegarde des solutions
# =====================================================================

output_file = f"quantum_solution_{version}.txt"

with open(output_file, "w") as f:
    for idx, (sol, en) in enumerate(solutions_list):
        f.write(f"Solution {idx+1} :\n")
        for var in all_vars:
            f.write(f"{var} {sol[var]}\n")
        f.write(f"energy {en}\n\n")

#print(f"{len(solutions_list)} solutions uniques écrites dans {output_file}")
