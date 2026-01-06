import pandas as pd
import glob
import os
import re

# Dossier contenant les CSV
INPUT_DIR = "../CG_Code/output/magi_output/"
OUTPUT_FILE = "multi_qaoa_multicol.csv"

# Récupération des fichiers CSV
files = sorted(glob.glob(os.path.join(INPUT_DIR, "*.csv")))

dfs = []

for file in files:
    # Nom de l'instance = nom du fichier sans extension
    instance_name = os.path.splitext(os.path.basename(file))[0]

    # Lecture du CSV
    df = pd.read_csv(
        file,
        sep=";",
        skiprows=1,
        encoding="utf-8"
    )

    # Nettoyage de la colonne input_name
    if "input_name" in df.columns:
        df["input_name"] = (
            df["input_name"]
            .apply(os.path.basename)                    # enlève le chemin
            .str.extract(r"(ins\.\d+\.v\d+)", expand=False)  # garde ins.XX.vY
            .fillna(df["input_name"])                  # sécurité si pas de match
        )

    # Ajout du nom de l'instance en première colonne
    df.insert(0, "instance", instance_name)

    dfs.append(df)

# Fusion de tous les DataFrames
merged_df = pd.concat(dfs, ignore_index=True, sort=False)

# Écriture du fichier final
merged_df.to_csv(
    OUTPUT_FILE,
    sep=";",
    index=False,
    encoding="utf-8"
)

print("Fusion et nettoyage terminés avec succès.")
