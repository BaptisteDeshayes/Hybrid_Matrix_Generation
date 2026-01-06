"""
qaoa_clean_simulator_no_normalize_robust.py

Simulateur QAOA robuste (classique) avec PennyLane.
- Gère explicitement le cas dégénéré où le Hamiltonien est nul
- Écrit systématiquement les solutions trouvées dans un fichier
"""

import re
import sys
import os
import numpy as onp
import pennylane as qml
from pennylane import qaoa
from pennylane.optimize import AdamOptimizer
import pennylane.numpy as np


# ---------------------------------------------------------------------
# ---------- CONFIG & VERSION ----------------------------------------
# ---------------------------------------------------------------------

if len(sys.argv) < 2:
    print("Erreur : version manquante")
    print("Usage : python qaoa_clean_simulator_no_normalize_robust.py <version>")
    sys.exit(1)

version = sys.argv[1]

INPUT_FILE = f"pricing_problem_{version}.lp"
OUTPUT_FILE = f"quantum_solution_{version}.txt"

P = 1
MAXITER = 1
DEBUG = False
TOP_K = 5
STEPSIZE = 0.05
SELECT_BY_ENERGY = True

if not os.path.exists(INPUT_FILE):
    print(f"Erreur : fichier LP introuvable : {INPUT_FILE}")
    sys.exit(1)

#print(f"Lecture du fichier LP : {INPUT_FILE}")


# ---------------------------------------------------------------------
# ---------- 1) PARSER LP → QUBO --------------------------------------
# ---------------------------------------------------------------------

def parse_qubo_lp(filepath):
    with open(filepath, "r", encoding="latin-1") as f:
        data = f.read()

    var_pattern = re.compile(r"\bx\s*([0-9]+)\b")
    indices = sorted({int(m) for m in var_pattern.findall(data)})
    if not indices:
        raise ValueError("Aucune variable xN trouvée.")

    n = max(indices)
    var_names = [f"x{i}" for i in range(1, n + 1)]
    Q = onp.zeros((n, n), dtype=float)

    m_obj = re.search(r"Minimize(.*?)(?:Bounds|Binaries|End|$)", data, re.S | re.I)
    text = m_obj.group(1) if m_obj else data
    divide_by_two = bool(re.search(r"/\s*2\b", text))

    square_pattern = re.compile(
        r"([+\-]?\s*\d+(?:\.\d+)?(?:[eE][+\-]?\d+)?)\s*x\s*([0-9]+)\s*(?:\^\s*2|\*\s*x\s*\2)",
        re.I
    )
    for m in square_pattern.finditer(text):
        coeff = float(m.group(1).replace(" ", ""))
        i = int(m.group(2)) - 1
        Q[i, i] += coeff * 2

    cross_pattern = re.compile(
        r"([+\-]?\s*\d+(?:\.\d+)?(?:[eE][+\-]?\d+)?)\s*x\s*([0-9]+)\s*(?:\*|)\s*x\s*([0-9]+)",
        re.I
    )
    for m in cross_pattern.finditer(text):
        coeff = float(m.group(1).replace(" ", ""))
        i = int(m.group(2)) - 1
        j = int(m.group(3)) - 1
        if i == j:
            Q[i, i] += coeff
        else:
            Q[i, j] += coeff
            Q[j, i] += coeff

    linear_pattern = re.compile(
        r"([+\-]?\s*\d+(?:\.\d+)?(?:[eE][+\-]?\d+)?)\s*x\s*([0-9]+)(?!\s*(?:\*|\^))",
        re.I
    )
    for m in linear_pattern.finditer(text):
        coeff = float(m.group(1).replace(" ", ""))
        i = int(m.group(2)) - 1
        Q[i, i] += coeff

    if divide_by_two:
        Q = Q / 2.0

    return Q, var_names


def parse_active_qubo_lp(filepath):
    Q_full, var_names_full = parse_qubo_lp(filepath)
    n_full = len(var_names_full)

    with open(filepath, "r", encoding="latin-1") as f:
        data = f.read()

    active_vars = []
    bound_pattern = re.compile(r"0\s*<=\s*(x\s*[0-9]+)\s*<=\s*1", re.I)
    for m in bound_pattern.finditer(data):
        active_vars.append(m.group(1).replace(" ", ""))

    if not active_vars:
        active_vars = var_names_full.copy()

    active_indices = [var_names_full.index(v) for v in active_vars]
    Q_active = Q_full[onp.ix_(active_indices, active_indices)]
    var_names_active = [var_names_full[i] for i in active_indices]

    return Q_active, var_names_active, Q_full, n_full, active_indices


# ---------------------------------------------------------------------
# ---------- 2) QUBO → HAMILTONIEN -----------------------------------
# ---------------------------------------------------------------------

def qubo_to_hamiltonian_with_const(Q):
    Q = onp.array(Q, dtype=float)
    n = Q.shape[0]
    Qs = 0.5 * (Q + Q.T)

    const = 0.25 * onp.sum(Qs)
    coeffs, ops = [], []

    linear = -0.5 * onp.sum(Qs, axis=1)
    for i in range(n):
        if abs(linear[i]) > 1e-12:
            coeffs.append(float(linear[i]))
            ops.append(qml.PauliZ(i))

    for i in range(n):
        for j in range(i + 1, n):
            c = 0.25 * Qs[i, j]
            if abs(c) > 1e-12:
                coeffs.append(float(c))
                ops.append(qml.PauliZ(i) @ qml.PauliZ(j))

    if abs(const) > 1e-12:
        coeffs.append(float(const))
        ops.append(qml.Identity(0))

    return qml.Hamiltonian(coeffs, ops)


# ---------------------------------------------------------------------
# ---------- 3) UTILS ------------------------------------------------
# ---------------------------------------------------------------------

def is_zero_hamiltonian(H, tol=1e-12):
    return all(abs(c) < tol for c in H.coeffs)


def bit_rev_format(idx, n):
    return format(idx, f"0{n}b")


def reconstruct_full_bitstring(active_bs, n_full, active_indices):
    out = ["0"] * n_full
    for b, idx in zip(active_bs, active_indices):
        out[idx] = b
    return "".join(out)


def qubo_value_from_bitstring(Q, bs):
    x = onp.array([int(b) for b in bs], dtype=float)
    return float(x @ Q @ x)


def write_solutions_to_file(solutions, n_full, filename):
    with open(filename, "w") as f:
        for i, (bs, val) in enumerate(solutions, 1):
            f.write(f"Solution {i}:\n")
            for j, bit in enumerate(bs, 1):
                f.write(f"x{j} {bit}\n")
            f.write(f"energy {val}\n\n")


# ---------------------------------------------------------------------
# ---------- 4) MAIN -------------------------------------------------
# ---------------------------------------------------------------------

def main():
    Q_active, var_names_active, Q_full, n_full, active_indices = parse_active_qubo_lp(INPUT_FILE)
    n_qubits = len(var_names_active)

    cost_h = qubo_to_hamiltonian_with_const(Q_active)

    # ===== CAS DÉGÉNÉRÉ =====
    if is_zero_hamiltonian(cost_h):
        if DEBUG:
            print("⚠ Hamiltonien nul détecté → solution triviale")
        trivial_solution = "0" * n_full
        write_solutions_to_file([(trivial_solution, 0.0)], n_full, OUTPUT_FILE)
        return

    # ===== QAOA =====
    mixer_h = qml.Hamiltonian([1.0] * n_qubits, [qml.PauliX(i) for i in range(n_qubits)])
    dev = qml.device("default.qubit", wires=n_qubits)

    @qml.qnode(dev, interface="autograd")
    def qaoa_exp(params):
        gammas, betas = params[:P], params[P:]
        for i in range(n_qubits):
            qml.Hadamard(i)
        for l in range(P):
            qaoa.cost_layer(gammas[l], cost_h)
            qaoa.mixer_layer(betas[l], mixer_h)
        return qml.expval(cost_h)

    @qml.qnode(dev, interface="autograd")
    def qaoa_probs(params):
        gammas, betas = params[:P], params[P:]
        for i in range(n_qubits):
            qml.Hadamard(i)
        for l in range(P):
            qaoa.cost_layer(gammas[l], cost_h)
            qaoa.mixer_layer(betas[l], mixer_h)
        return qml.probs(wires=range(n_qubits))

    params = np.concatenate(
        [0.01 * np.ones(P), 0.01 * np.ones(P)], requires_grad=True
    )

    opt = AdamOptimizer(stepsize=STEPSIZE)
    for _ in range(MAXITER):
        params = opt.step(qaoa_exp, params)

    probs = onp.array(qaoa_probs(params))

    energies = []
    for idx in range(2 ** n_qubits):
        active_bs = bit_rev_format(idx, n_qubits)
        full_bs = reconstruct_full_bitstring(active_bs, n_full, active_indices)
        energy = qubo_value_from_bitstring(Q_full, full_bs)
        energies.append((full_bs, energy, probs[idx]))

    if SELECT_BY_ENERGY:
        best = sorted(energies, key=lambda x: x[1])[:TOP_K]
    else:
        best = sorted(energies, key=lambda x: x[2], reverse=True)[:TOP_K]

    solutions = [(bs, val) for bs, val, _ in best]
    write_solutions_to_file(solutions, n_full, OUTPUT_FILE)

    if DEBUG:
        print("\nTOP solutions :")
        for i, (bs, val) in enumerate(solutions, 1):
            print(f"{i}: {bs}  E={val}")


if __name__ == "__main__":
    main()
