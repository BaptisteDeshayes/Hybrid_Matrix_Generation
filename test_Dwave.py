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
    """
    Parse un fichier .lp avec uniquement :
      - une section Minimize
      - un objectif quadratique ou linéaire
      - une section Binary listant les variables
      - pas de contraintes
    Retourne (linear, quadratic, offset, variables)
    """
    with open(lp_file, "r") as f:
        content = f.read()

    # --- Extraire l'objectif ---
    obj_match = re.search(r"Minimize\s+obj:\s*(.*?)\s*Binary", content, re.S | re.I)
    if not obj_match:
        raise ValueError("Impossible de trouver l'objectif dans le fichier LP")
    obj_str = obj_match.group(1).replace("\n", " ")

    # --- Extraire les variables binaires ---
    bin_match = re.search(r"Binary\s+(.*?)\s*End", content, re.S | re.I)
    if not bin_match:
        raise ValueError("Impossible de trouver la section Binary")
    variables = bin_match.group(1).split()
    
    # --- Parsing des termes ---
    linear = {}
    quadratic = {}
    offset = 0.0

    # Nettoyer les +/-
    tokens = re.findall(r"([+-]?\s*\d*\.?\d*\s*\*?\s*\w+(?:\s*\*\s*\w+)?)", obj_str)

    for tok in tokens:
        tok = tok.replace(" ", "")
        if "*" in tok:
            # Produit quadratique ex: -2*x1*x2
            coeff_vars = tok.split("*")
            # coefficient
            coeff = coeff_vars[0]
            try:
                coeff_val = float(coeff)
            except ValueError:
                # si coeff est en fait une variable → coeff = 1
                coeff_val = 1.0
                coeff_vars = [coeff] + coeff_vars[1:]
            var1, var2 = coeff_vars[-2], coeff_vars[-1]
            if var1 > var2:  # ordonner pour éviter doublons
                var1, var2 = var2, var1
            quadratic[(var1, var2)] = quadratic.get((var1, var2), 0.0) + coeff_val
        else:
            # Terme linéaire ex: +x1 ou 3x2
            m = re.match(r"([+-]?\d*\.?\d*)(\w+)", tok)
            if m:
                coeff_str, var = m.groups()
                coeff_val = float(coeff_str) if coeff_str not in ("", "+", "-") else (1.0 if coeff_str != "-" else -1.0)
                linear[var] = linear.get(var, 0.0) + coeff_val

    return linear, quadratic, offset, variables

# Exemple de QUBO jouet : minimiser x1 + x2 - 2*x1*x2
#linear = {0: 1, 1: 1}
#quadratic = {(0, 1): -2}

#BinaryQuadraticModel(terme linéaire, terme quadratic, terme constant, type de la variable (SPIN pou -1/1 ou BINARY))
#bqm = dimod.BinaryQuadraticModel(linear, quadratic, 0.0, vartype=dimod.BINARY)
bqm = lp_to_bqm("test2.lp")


# Choix du simulateur (ici simulation d'annealing)
sampler = SimulatedAnnealingSampler()

# Résolution
sampleset = sampler.sample(bqm, num_reads=100)

print("Résultats :")
print(sampleset)

best = sampleset.first
print("Meilleure solution :", best.sample, "Énergie :", best.energy)




'''
#Pour utiliser l'ordi quantique dwave (il faut un compte dwave aussi)

from dwave.system import DWaveSampler, EmbeddingComposite

sampler = EmbeddingComposite(DWaveSampler())
sampleset = sampler.sample(bqm, num_reads=100)


'''





