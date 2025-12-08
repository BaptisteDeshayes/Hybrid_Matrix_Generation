# qaoa_clean_simulator.py
"""
Simulateur QAOA non-bruité (classique) avec PennyLane, inspiré du tutoriel 'Intro to QAOA'.
- Utilise qaoa.cost_layer / qaoa.mixer_layer pour construire les couches.
- Normalise le Hamiltonien, initialisation prudente, Adam optimizer (gradient-based).
- Conserve parsing .lp et sortie quantum_solution.txt.
Dépendances:
  pip install pennylane scipy
"""

import re
import numpy as onp                # pour parsing / fichiers (utilisation hors autograd)
import pennylane as qml
from pennylane import qaoa
from pennylane.optimize import AdamOptimizer
import pennylane.numpy as np      # pennylane.numpy pour paramètres différentiables
from scipy.optimize import minimize  # laissé en réserve si besoin

# ---------- CONFIG ----------
INPUT_FILE = "../pricing_problem.lp"
P = 5
MAXITER = 30
DEBUG = True # passer à True pour activer les prints détaillés
NUM_SOLUTIONS = 5  # nombre de solutions à écrire dans le fichier de sortie
STEPSIZE = 0.05  # pas pour Adam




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
    Q = onp.zeros((n, n), dtype=float)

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
    Q_active = Q_full[onp.ix_(active_indices, active_indices)]
    var_names_active = [var_names_full[i] for i in active_indices]

    return Q_active, var_names_active, Q_full, n_full, active_indices


# ---------------------------------------------------------------------
# ---------- 2) QUBO → Hamiltonian Z ---------------------------------
# ---------------------------------------------------------------------
def qubo_to_hamiltonian(Q):
    """
    Retourne (cost_hamiltonian, const_shift)
    cost_hamiltonian est construit en PauliZ & PauliZ@PauliZ terms,
    tel que la valeur d'énergie sur binaire x donne x^T Q x = <psi|HC|psi> + const
    (selon mapping b -> (1 - Z)/2).
    """
    Q = onp.array(Q, dtype=float)
    n = Q.shape[0]
    Qs = 0.5 * (Q + Q.T)

    const = 0.25 * onp.sum(Qs)

    coeffs = []
    ops = []

    # Linéaire
    linear = -0.5 * onp.sum(Qs, axis=1)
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
    # default.qubit backend (statevector) : exact & deterministic (no sampling noise)
    return qml.device("default.qubit", wires=n_qubits)


# ---------------------------------------------------------------------
# ---------- 4) Utils / conversion ------------------------------------
# ---------------------------------------------------------------------
def build_mixer_hamiltonian(n_qubits):
    coeffs = [1.0] * n_qubits
    ops = [qml.PauliX(i) for i in range(n_qubits)]
    return qml.Hamiltonian(coeffs, ops)


def probs_to_most_likely_bitstring(probs):
    idx = int(onp.argmax(probs))
    n = int(onp.log2(len(probs)))
    be = format(idx, f"0{n}b")
    return be[::-1]   # LITTLE-ENDIAN


def probs_to_sorted_bitstrings(probs, top_k):
    n_states = len(probs)
    n = int(onp.log2(n_states))
    idxs = onp.argsort(probs)[::-1]
    bitstrings = []
    for idx in idxs[:top_k]:
        be = format(int(idx), f"0{n}b")[::-1]
        bitstrings.append((be, float(probs[idx])))
    return bitstrings


def qubo_value_from_bitstring(Q, bitstring):
    x = onp.array([int(b) for b in bitstring], dtype=int)  # LITTLE-ENDIAN
    return float(x @ Q @ x)


def reconstruct_full_bitstring(active_bitstring, n_full, active_indices):
    full = ["0"] * n_full
    for bit, idx in zip(active_bitstring, active_indices):
        full[idx] = bit
    return "".join(full)  # LITTLE-ENDIAN


def write_solutions_to_file(solutions, n_full, filename="quantum_solution.txt"):
    with open(filename, "w") as f:
        for s_idx, (full_bs, energy) in enumerate(solutions, start=1):
            f.write(f"Solution {s_idx} :\n")
            for i, bit in enumerate(full_bs, start=1):
                f.write(f"x{i} {bit}\n")
            f.write(f"energy {float(energy)}\n\n")


# ---------------------------------------------------------------------
# ---------- 5) QAOA circuit construction                       -------
# ---------------------------------------------------------------------
def build_qaoa_qnodes(dev, cost_h, mixer_h, n_qubits, p):
    @qml.qnode(dev, interface="autograd")
    def qaoa_expectation(params):
        # params shape: (2*p,) -> gammas (p,) then betas (p,)
        gammas = params[:p]
        betas = params[p:]
        # initial state : uniform superposition
        for i in range(n_qubits):
            qml.Hadamard(wires=i)
        # p layers
        for layer in range(p):
            qaoa.cost_layer(gammas[layer], cost_h)
            qaoa.mixer_layer(betas[layer], mixer_h)
        return qml.expval(cost_h)

    @qml.qnode(dev, interface="autograd")
    def qaoa_probs(params):
        gammas = params[:p]
        betas = params[p:]
        for i in range(n_qubits):
            qml.Hadamard(wires=i)
        for layer in range(p):
            qaoa.cost_layer(gammas[layer], cost_h)
            qaoa.mixer_layer(betas[layer], mixer_h)
        return qml.probs(wires=range(n_qubits))

    return qaoa_expectation, qaoa_probs


# ---------------------------------------------------------------------
# ---------- 6) MAIN PIPELINE -----------------------------------------
# ---------------------------------------------------------------------
def main():
    Q_active, var_names_active, Q_full, n_full, active_indices = parse_active_qubo_lp(INPUT_FILE)
    n_qubits = len(var_names_active)

    if DEBUG:
        print(f"Using {n_qubits} active variables out of {n_full} total variables.")
        print("Active variable names:", var_names_active)

    # Construire cost Hamiltonian (Z, ZZ) et mixer (X)
    cost_h, const = qubo_to_hamiltonian(Q_active)
    mixer_h = build_mixer_hamiltonian(n_qubits)

    # Normalisation du Hamiltonien (pour stabiliser les angles & gradients)
    max_coeff = 0.0
    if hasattr(cost_h, "coeffs") and len(cost_h.coeffs) > 0:
        max_coeff = max(abs(c) for c in cost_h.coeffs)
    if max_coeff > 0:
        scale = max_coeff
        cost_h = qml.Hamiltonian([c / scale for c in cost_h.coeffs], cost_h.ops)
        const = const / scale
        if DEBUG:
            print(f"Hamiltonian normalized by factor {scale:.6g}")

    dev = create_device(n_qubits)
    qaoa_expectation, qaoa_probs = build_qaoa_qnodes(dev, cost_h, mixer_h, n_qubits, P)

    # Initialisation prudente (warm-start près de zéro) en utilisant pennylane.numpy (trainable)
    init_gammas = 0.01 * np.ones(P)
    init_betas = 0.01 * np.ones(P)
    params = np.concatenate([init_gammas, init_betas])  # pennylane numpy array -> trainable

    def objective(params_):
        # return expectation + const (on veut minimiser x^T Q x, donc minimiser expectation+const)
        return qaoa_expectation(params_) + const

    # Optimisation avec Adam (gradient-based)
    opt = AdamOptimizer(stepsize=STEPSIZE)

    if DEBUG:
        print("Starting gradient-based optimization (Adam)...")
        val0 = float(objective(params))
        print(f"Initial objective (est. QUBO energy) = {val0:.6f}")

    best_params = params.copy()
    best_val = float(objective(params))

    for it in range(MAXITER):
        params = opt.step(objective, params)
        val = float(objective(params))
        if val < best_val:
            best_val = val
            best_params = params.copy()
        if DEBUG and (it % max(1, MAXITER // 10) == 0 or it < 5):
            print(f"Iter {it+1:4d}/{MAXITER}  objective {val:.8f}")

    if DEBUG:
        print("Finished optimization.")
        print("Best estimated minimal QUBO value (from expectation):", float(best_val))
        # show first few params
        preview = onp.array(best_params)[:min(10, len(best_params))]
        print("Opt params (first 10):", preview)

    # Probabilities from the optimized circuit
    probs = qaoa_probs(best_params)

    # Récupérer top NUM_SOLUTIONS états par probabilité (sur les qubits actifs)
    top_active = probs_to_sorted_bitstrings(probs, NUM_SOLUTIONS * 3)
    unique_full = []
    solutions = []
    for active_bs, pr in top_active:
        full_bs = reconstruct_full_bitstring(active_bs, n_full, active_indices)
        energy = qubo_value_from_bitstring(Q_full, full_bs)
        if full_bs not in unique_full:
            unique_full.append(full_bs)
            solutions.append((full_bs, energy))
        if len(solutions) >= NUM_SOLUTIONS:
            break

    # Compléter si nécessaire avec le most likely
    if len(solutions) < NUM_SOLUTIONS:
        best_active = probs_to_most_likely_bitstring(probs)
        best_full = reconstruct_full_bitstring(best_active, n_full, active_indices)
        best_energy = qubo_value_from_bitstring(Q_full, best_full)
        if best_full not in [s[0] for s in solutions]:
            solutions.append((best_full, best_energy))

    # Debug / affichage probabilités
    if DEBUG:
        print("\n--- TOP PROBABILITIES (actifs) ---")
        pairs = [(i, format(i, f"0{n_qubits}b")[::-1], p) for i, p in enumerate(probs)]
        pairs = sorted(pairs, key=lambda x: x[2], reverse=True)
        for idx, bs, pr in pairs[:min(20, len(pairs))]:
            print(f"{idx:3d}  {bs}  {pr:.6f}")

        print("\nSolutions retenues (full bitstring little-endian, energy):")
        for i, (bs, en) in enumerate(solutions, start=1):
            print(f"{i}: {bs}  energy {en}")

    write_solutions_to_file(solutions, n_full, filename="quantum_solution.txt")
    if DEBUG:
        print(f"\nWrote {len(solutions)} solutions to quantum_solution.txt")


if __name__ == "__main__":
    main()
