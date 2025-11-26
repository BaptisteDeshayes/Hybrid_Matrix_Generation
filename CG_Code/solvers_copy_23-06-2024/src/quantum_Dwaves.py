#Pour activer l'environnment python : source ~/qantumenv/bin/activate

#Pour simuler Dwave
import dimod
from dimod import SimulatedAnnealingSampler
import re


def lp_to_bqm(lp_file):
    linear, quadratic, offset, variables = parse_lp_objective(lp_file)
    bqm = dimod.BinaryQuadraticModel(linear, quadratic, offset, vartype=dimod.BINARY)
    return bqm


def parse_lp_objective(lp_file):
    with open(lp_file, "r") as f:
        content = f.read()

    # --- Extraire l'objectif (obj: ou obj1:) ---
    obj_match = re.search(r"Minimize\s+\w+:\s*(.*?)\s*Bounds", content, re.S | re.I)
    if not obj_match:
        raise ValueError("Impossible de trouver l'objectif dans le fichier LP")
    obj_str = obj_match.group(1).replace("\n", " ")

    # --- Extraire les variables binaires ---
    bin_match = re.search(r"Binaries\s+(.*?)\s*End", content, re.S | re.I)
    if not bin_match:
        raise ValueError("Impossible de trouver la section Binary")
    variables = bin_match.group(1).split()

    # --- Parsing ---
    linear = {}
    quadratic = {}
    offset = 0.0

    # Enlever les crochets et le /2 si présents
    obj_str = obj_str.replace("[", "").replace("]", "")
    if "/2" in obj_str:
        obj_str = obj_str.replace("/2", "")
        divisor = 2.0
    else:
        divisor = 1.0

    # Découper les termes (linéaires et quadratiques)
    tokens = re.findall(r"([+-]?\s*\d*\.?\d*\s*\*?\s*\w+(?:\s*\*\s*\w+)?)", obj_str)

    for tok in tokens:
        tok = tok.replace(" ", "")
        if "*" in tok:  # Quadratique
            coeff_vars = tok.split("*")
            coeff = coeff_vars[0]
            try:
                coeff_val = float(coeff)
                var1, var2 = coeff_vars[1], coeff_vars[2]
            except ValueError:
                coeff_val = 1.0
                var1, var2 = coeff_vars[0], coeff_vars[1]

            coeff_val /= divisor

            if var1 > var2:
                var1, var2 = var2, var1
            quadratic[(var1, var2)] = quadratic.get((var1, var2), 0.0) + coeff_val
        else:  # Linéaire
            m = re.match(r"([+-]?\d*\.?\d*)(\w+)", tok)
            if m:
                coeff_str, var = m.groups()
                coeff_val = float(coeff_str) if coeff_str not in ("", "+", "-") else (1.0 if coeff_str != "-" else -1.0)
                coeff_val /= divisor
                linear[var] = linear.get(var, 0.0) + coeff_val

    return linear, quadratic, offset, variables


# Exemple de QUBO jouet : minimiser x1 + x2 - 2*x1*x2
#linear = {0: 1, 1: 1}
#quadratic = {(0, 1): -2}

#BinaryQuadraticModel(terme linéaire, terme quadratic, terme constant, type de la variable (SPIN pou -1/1 ou BINARY))
#bqm = dimod.BinaryQuadraticModel(linear, quadratic, 0.0, vartype=dimod.BINARY)
bqm = lp_to_bqm("pricing_problem.lp")
#print("Variables :", list(bqm.variables))
#print("Nombre de variables dans le fichier quantique :", len(bqm.variables))


#bqp = lp_to_bqm("test2.lp")

# Choix du simulateur (ici simulation d'annealing)
sampler = SimulatedAnnealingSampler()

# Résolution
sampleset = sampler.sample(bqm, num_reads=1)

#print("Résultats :")
#print(sampleset) #Pour afficher tout les resultats des differentes simulation faites

best = sampleset.first
#print("Meilleure solution :", best.sample, "Énergie :", best.energy)
#print("Énergie :", best.energy)
# ecris la so:tuon dans un fichier texte.
with open("quantum_solution.txt", "w") as f:
    for var, val in best.sample.items():
        f.write(f"{var} {val}\n")
    f.write(f"energy {best.energy}\n")



'''
#Pour utiliser l'ordi quantique dwave (il faut un compte dwave aussi)

from dwave.system import DWaveSampler, EmbeddingComposite

sampler = EmbeddingComposite(DWaveSampler())
sampleset = sampler.sample(bqm, num_reads=100)


'''





