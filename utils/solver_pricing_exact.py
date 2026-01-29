import os
import re
import itertools
import numpy as np
import csv
from openpyxl import Workbook

# ===================== PARAMÈTRES =====================
DOSSIER_LP = "pricing_test"
OUT_FILE_XLSX = "resultats_enumeration_sorted.xlsx"
OUT_FILE_CSV = "resultats_enumeration_sorted.csv"

MAX_SOL = 5       # nombre maximum de solutions à conserver
MAX_VAR_ENUM = 10 # maximum de variables actives pour énumération

# ===================== FONCTIONS =====================

def parse_lp_active_only(file_path):
    """Parse le LP et retourne les variables actives et la matrice Q"""
    with open(file_path, "r", encoding="ISO-8859-1") as f:
        text = f.read()

    # Identifier toutes les variables binaires non nulles
    active_vars_set = set()
    for m in re.findall(r"0\s*<=\s*(x\d+)\s*<=\s*1", text):
        active_vars_set.add(m)

    active_vars = sorted(active_vars_set, key=lambda x: int(x[1:]))
    k = len(active_vars)
    if k == 0:
        return [], np.array([])

    Q = np.zeros((k, k))
    name_to_idx = {name: i for i, name in enumerate(active_vars)}

    # Extraire la partie entre crochets [...] /2
    obj_match = re.search(r"\[([^\]]+)\]\s*/\s*2", text, re.DOTALL)
    if obj_match:
        obj_text = obj_match.group(1)

        # Termes diagonaux x_i^2
        for m in re.findall(r"([+-]?\s*[\d\.Ee+-]+)\s*x(\d+)\s*\^2", obj_text):
            coef = float(m[0].replace(" ", ""))
            var = f"x{m[1]}"
            if var in name_to_idx:
                i = name_to_idx[var]
                Q[i, i] = coef

        # Termes croisés x_i*x_j
        for m in re.findall(r"([+-]?\s*[\d\.Ee+-]+)\s*x(\d+)\s*\*\s*x(\d+)", obj_text):
            coef = float(m[0].replace(" ", ""))
            var1 = f"x{m[1]}"
            var2 = f"x{m[2]}"
            if var1 in name_to_idx and var2 in name_to_idx:
                i = name_to_idx[var1]
                j = name_to_idx[var2]
                Q[i, j] += coef/2
                Q[j, i] += coef/2  # symétrique

        # Diviser tous les coefficients par 2 (car le LP original divise par 2)
        Q /= 2

        

    return active_vars, Q

def enumerate_qubo(Q, var_names, max_sol=5):
    """Enumère toutes les solutions binaires et retourne les meilleures"""
    n = len(var_names)
    results = []
    for bits in itertools.product([0, 1], repeat=n):
        x = np.array(bits)
        val = float(x @ Q @ x)
        results.append((x, val))
    results.sort(key=lambda t: t[1])  # tri croissant (minimisation)
    return results[:max_sol]

def extract_a_b(filename):
    """
    Extrait a et b depuis pricing_problem_a_b.lp
    """
    m = re.search(r"pricing_problem_(\d+)_(\d+)\.lp", filename)
    if m:
        return int(m.group(1)), int(m.group(2))
    else:
        return 9999, 9999  # si format incorrect

# ===================== SCRIPT PRINCIPAL =====================

# Préparer Excel
wb = Workbook()
ws = wb.active
ws.title = "solutions"

# Entête
entete = ["lp_file"] + [f"solution_{i+1}" for i in range(MAX_SOL)]
ws.append(entete)

# Lister et trier les fichiers LP
files = [f for f in os.listdir(DOSSIER_LP) if f.endswith(".lp")]
files.sort(key=lambda f: extract_a_b(f))

all_data = []

for fichier in files:
    path = os.path.join(DOSSIER_LP, fichier)
    print(f"=== Lecture de {fichier} ===")

    active_vars, Q = parse_lp_active_only(path)

    if len(active_vars) == 0 or len(active_vars) > MAX_VAR_ENUM:
        continue

    best_sols = enumerate_qubo(Q, active_vars, MAX_SOL)

    # Construire la ligne
    ligne = [fichier]
    for x, val in best_sols:
        binary_str = ''.join(str(int(b)) for b in x)
        info_str = f"fval = {val*2} | x = {binary_str}"
        ligne.append(info_str)

    # Compléter si moins de solutions
    while len(ligne) < MAX_SOL + 1:
        ligne.append("")

    a, b = extract_a_b(fichier)
    all_data.append((a, b, ligne))

# Tri final sécurité (a puis b)
all_data.sort(key=lambda t: (t[0], t[1]))

# Écriture Excel
for _, _, ligne in all_data:
    ws.append(ligne)

wb.save(OUT_FILE_XLSX)
print(f"\n💾 Résultats Excel enregistrés dans : {OUT_FILE_XLSX}")

# Écriture CSV
with open(OUT_FILE_CSV, mode="w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(entete)
    for _, _, ligne in all_data:
        writer.writerow(ligne)

print(f"💾 Résultats CSV enregistrés dans : {OUT_FILE_CSV}")
