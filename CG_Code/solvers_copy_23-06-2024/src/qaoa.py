# qaoa_clean_simulator.py
"""
Simulateur QAOA non-bruité (analytique) avec PennyLane.
Version corrigée avec endianness cohérente et évaluation correcte de l'énergie QUBO.

Exigences :
  pip install pennylane scipy
"""

import re
import numpy as np
import pennylane as qml
from scipy.optimize import minimize

# ---------- CONFIG ----------
INPUT_FILE = "pricing_problem.lp"
P = 3
MAXITER = 200
DEBUG = False   # passer à True pour activer les prints détaillés


# ---------------------------------------------------------------------
# ---------- 1) Parser QUBO (variables actives seulement) -------------
# ---------------------------------------------------------------------
def parse_qubo_lp(filepath):
    """
    Parse un fichier LP QUBO et renvoie la matrice Q complète.
    """
    with open(filepath, "r", encoding="latin-1") as f:
        data = f.read()

    var_pattern = re.compile(r"\bx(\d+)\b")
    indices = sorted({int(m) for m in var_pattern.findall(data)})
    if len(indices) == 0:
        raise ValueError("Aucune variable xN trouvée.")
    n = max(indices)
    var_names = [f"x{i}" for i in range(1, n + 1)]
    Q = np.zeros((n, n), dtype=float)

    normalized = data.replace(" ", "").replace("\t", "")

    # Termes croisés
    cross_pattern = re.compile(r"([+\-]?\d+\.?\d*(?:[eE][+\-]?\d+)?)x(\d+)\*x(\d+)")
    for m in cross_pattern.finditer(normalized):
        coeff = float(m.group(1))
        i = int(m.group(2)) - 1
        j = int(m.group(3)) - 1
        Q[i, j] += coeff
        Q[j, i] += coeff

    # Termes carrés
    square_pattern = re.compile(r"([+\-]?\d+\.?\d*(?:[eE][+\-]?\d+)?)x(\d+)\^2")
    for m in square_pattern.finditer(normalized):
        coeff = float(m.group(1))
        i = int(m.group(2)) - 1
        Q[i, i] += coeff

    # Termes linéaires
    linear_pattern = re.compile(r"([+\-]?\d+\.?\d*(?:[eE][+\-]?\d+)?)x(\d+)(?![\*\^])")
    for m in linear_pattern.finditer(normalized):
        coeff = float(m.group(1))
        i = int(m.group(2)) - 1
        Q[i, i] += coeff

    if "/2" in normalized:
        Q = Q / 2.0

    return Q, var_names


def parse_active_qubo_lp(filepath):
    Q_full, var_names_full = parse_qubo_lp(filepath)
    n_full = len(var_names_full)

    active_vars = []
    with open(filepath, "r", encoding="latin-1") as f:
        for line in f:
            m = re.match(r"\s*0\s*<=\s*(x\d+)\s*<=\s*1", line)
            if m:
                active_vars.append(m.group(1))

    if len(active_vars) == 0:
        active_vars = var_names_full.copy()

    active_indices = [var_names_full.index(v) for v in active_vars]
    Q_active = Q_full[np.ix_(active_indices, active_indices)]
    var_names_active = [var_names_full[i] for i in active_indices]

    return Q_active, var_names_active, Q_full, n_full, active_indices


# ---------------------------------------------------------------------
# ---------- 2) QUBO → Hamiltonian Z ---------------------------------
# ---------------------------------------------------------------------
def qubo_to_hamiltonian(Q):
    Q = np.array(Q, dtype=float)
    n = Q.shape[0]
    Qs = 0.5 * (Q + Q.T)

    const = 0.25 * np.sum(Qs)

    coeffs = []
    ops = []

    # Linéaire
    linear = -0.5 * np.sum(Qs, axis=1)
    for i in range(n):
        if abs(linear[i]) > 1e-12:
            coeffs.append(float(linear[i]))
            ops.append(qml.PauliZ(i))

    # Quadratique
    for i in range(n):
        for j in range(i + 1, n):
            c = 0.25 * Qs[i, j]
            if abs(c) > 1e-12:
                coeffs.append(float(c))
                ops.append(qml.PauliZ(i) @ qml.PauliZ(j))

    if len(coeffs) == 0:
        ham = qml.Hamiltonian([0.0], [qml.Identity(0)])
    else:
        ham = qml.Hamiltonian(coeffs, ops)

    return ham, float(const)


# ---------------------------------------------------------------------
# ---------- 3) Device ------------------------------------------------
# ---------------------------------------------------------------------
def create_device(n_qubits):
    return qml.device("default.qubit", wires=n_qubits)


# ---------------------------------------------------------------------
# ---------- 4) QAOA templates ----------------------------------------
# ---------------------------------------------------------------------
def build_qaoa_qnodes(dev, ham, n_qubits, p):
    @qml.qnode(dev)
    def qaoa_expectation(params):
        gammas, betas = params[:p], params[p:]
        for i in range(n_qubits):
            qml.Hadamard(i)
        for layer in range(p):
            qml.templates.ApproxTimeEvolution(ham, gammas[layer], 1)
            for i in range(n_qubits):
                qml.RX(2 * betas[layer], wires=i)
        return qml.expval(ham)

    @qml.qnode(dev)
    def qaoa_probs(params):
        gammas, betas = params[:p], params[p:]
        for i in range(n_qubits):
            qml.Hadamard(i)
        for layer in range(p):
            qml.templates.ApproxTimeEvolution(ham, gammas[layer], 1)
            for i in range(n_qubits):
                qml.RX(2 * betas[layer], wires=i)
        return qml.probs(wires=range(n_qubits))

    return qaoa_expectation, qaoa_probs


# ---------------------------------------------------------------------
# ---------- 5) Utils -------------------------------------------------
# ---------------------------------------------------------------------
def probs_to_most_likely_bitstring(probs):
    idx = int(np.argmax(probs))
    n = int(np.log2(len(probs)))
    be = format(idx, f"0{n}b")
    return be[::-1]   # LITTLE-ENDIAN


def qubo_value_from_bitstring(Q, bitstring):
    x = np.array([int(b) for b in bitstring], dtype=int)  # LITTLE-ENDIAN
    return float(x @ Q @ x)


def reconstruct_full_bitstring(active_bitstring, n_full, active_indices):
    full = ["0"] * n_full
    for bit, idx in zip(active_bitstring, active_indices):
        full[idx] = bit
    return "".join(full)  # LITTLE-ENDIAN


def write_solution_to_file(bitstring, energy, filename="quantum_solution.txt"):
    with open(filename, "w") as f:
        for i, bit in enumerate(bitstring, start=1):
            f.write(f"x{i} {bit}\n")
        f.write(f"energy {energy}\n")


# ---------------------------------------------------------------------
# ---------- 6) MAIN PIPELINE -----------------------------------------
# ---------------------------------------------------------------------
def main():

    Q_active, var_names_active, Q_full, n_full, active_indices = parse_active_qubo_lp(INPUT_FILE)
    n_qubits = len(var_names_active)

    #print(f"Using {n_qubits} active variables out of {n_full}.")

    ham, const = qubo_to_hamiltonian(Q_active)
    dev = create_device(n_qubits)
    qaoa_expectation, qaoa_probs = build_qaoa_qnodes(dev, ham, n_qubits, P)

    init_params = 0.1 * np.random.randn(2 * P)

    def objective(params):
        return float(qaoa_expectation(params) + const)

    #print("Starting optimization...")
    res = minimize(objective, init_params, method="COBYLA", options={"maxiter": MAXITER})
    #print("Finished. Success:", res.success)
    #print("Message:", res.message)

    opt_params = res.x
    qval = float(res.fun)

    #print("Estimated minimal QUBO value (from expectation):", qval)
    #print("Opt params:", opt_params)

    probs = qaoa_probs(opt_params)
    best_active = probs_to_most_likely_bitstring(probs)
    best_full = reconstruct_full_bitstring(best_active, n_full, active_indices)
    qval_best_full = qubo_value_from_bitstring(Q_full, best_full)

    #print("Energy of best bitstring found:", qval_best_full)

    # Debug / affichage probabilités
    if DEBUG:
        print("\n--- TOP PROBABILITIES ---")
        pairs = [(i, format(i, f"0{n_qubits}b")[::-1], p) for i, p in enumerate(probs)]
        pairs = sorted(pairs, key=lambda x: x[2], reverse=True)
        for idx, bs, pr in pairs[:10]:
            print(f"{idx:3d}  {bs}  {pr:.6f}")

    write_solution_to_file(best_full, qval_best_full)


if __name__ == "__main__":
    main()
