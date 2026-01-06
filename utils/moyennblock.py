import pandas as pd
from pathlib import Path
from collections import defaultdict
import re

# ========= PARAMÈTRES =========
BLOCKS_FOLDER = "../../instances/blocks/separatesonets"
DATA_CSV = "multi_qaoa_multicol.csv"
OUTPUT_CSV = "block_statistics_qaoa_multicol.csv"
CSV_SEPARATOR = ";"
# ==============================


def extract_input_name(filename):
    """
    ins.16.v1_nc_qc.txt -> ins.16.v1
    """
    m = re.search(r"(ins\.\d+\.v\d+)", filename)
    if not m:
        raise ValueError(f"Nom de fichier non reconnu : {filename}")
    return m.group(1)


def read_block_sizes(file_path):
    """
    Retourne une liste des tailles des blocs
    """
    with open(file_path, "r") as f:
        lines = [line.strip() for line in f if line.strip()]

    nb_blocks = int(lines[0])
    i = 1
    sizes = []

    for _ in range(nb_blocks):
        sizes.append(int(lines[i]))
        i += 2

    return sizes


def main():
    # Lecture du CSV global
    df_data = pd.read_csv(DATA_CSV, sep=CSV_SEPARATOR)

    # Accumulateur global
    stats = defaultdict(lambda: defaultdict(list))

    for file in Path(BLOCKS_FOLDER).glob("*.txt"):
        input_name = extract_input_name(file.name)

        # Ligne correspondante dans le CSV
        row = df_data.loc[df_data["input_name"] == input_name]

        if row.empty:
            print(f"⚠️ {input_name} non trouvé dans le CSV")
            continue

        row = row.iloc[0]

        # Lecture des tailles de blocs
        block_sizes = read_block_sizes(file)

        for k, block_size in enumerate(block_sizes, start=1):
            stats[block_size]["countQ"].append(row[f"block_{k}_countQ"])
            stats[block_size]["countC"].append(row[f"block_{k}_countC"])
            stats[block_size]["firstC"].append(row[f"block_{k}_firstC"])
            stats[block_size]["lastQ"].append(row[f"block_{k}_lastQ"])
            stats[block_size]["nbColumn"].append(row[f"block_{k}_nbColumn"])

    # Construction du DataFrame final
    # Construction du DataFrame final
    rows = []
    for block_size, values in stats.items():
        rows.append({
            "block_size": block_size,
            "countQ": sum(values["countQ"]) / len(values["countQ"]),
            "countC": sum(values["countC"]) / len(values["countC"]),
            "firstC": sum(values["firstC"]) / len(values["firstC"]),
            "lastQ": sum(values["lastQ"]) / len(values["lastQ"]),
            "nbColumn" : sum(values["nbColumn"]) / len(values["nbColumn"]),
            "num_blocks": len(values["countQ"])  # <-- nombre de blocs de cette taille
        })



    df_result = pd.DataFrame(rows).sort_values("block_size")

    df_result.to_csv(OUTPUT_CSV, index=False)

    print("✅ Analyse terminée")
    print(df_result)


if __name__ == "__main__":
    main()
