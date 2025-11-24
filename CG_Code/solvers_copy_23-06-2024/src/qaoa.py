# qaoa_clean_simulator.py
"""
Simulateur QAOA non-bruité (analytique) avec PennyLane.

Exigences :
  pip install pennylane scipy

Usage :
  - Remplacer INPUT_FILE par le chemin vers ton fichier QUBO (format LP).
  - Le simulateur utilisé est analytique (default.qubit), pas de bruit, pas de QPU.
"""

import re
import numpy as np
import pennylane as qml
from scipy.optimize import minimize

# ---------- CONFIG ----------
INPUT_FILE = "pricing_problem.lp"   # chemin vers ton fichier QUBO (LP)
P = 3                        # nombre de couches QAOA
MAXITER = 200                # itérations de l'optimiseur


# ---------------------------------------------------------------------
# ---------- 1) Parser QUBO (variables actives seulement) -------------
# ---------------------------------------------------------------------
def parse_qubo_lp(filepath):
    """
    Parse un fichier LP (format simple attendu) et reconstruit la matrice Q complète.
    - Gère les termes : a x_i * x_j   ,   b x_i ^ 2   ,   c x_i
    - Retourne Q (numpy.ndarray) et la liste des noms de variables (x1..xn)
    """
    with open(filepath, "r", encoding="latin-1") as f:
        data = f.read()

    # Extraire tous les indices de variables présents pour déterminer n
    var_pattern = re.compile(r"\bx(\d+)\b")
    indices = sorted({int(m) for m in var_pattern.findall(data)})
    if len(indices) == 0:
        raise ValueError("Aucune variable 'xN' trouvée dans le fichier.")
    n = max(indices)
    var_names = [f"x{i}" for i in range(1, n+1)]
    Q = np.zeros((n, n), dtype=float)

    # Normaliser les espaces pour parsing plus simple
    normalized = data.replace(" ", "").replace("\t", "")

    # Termes quadratiques croisés: coeff xI*xJ  (ex: 2x1*x3 ou -1.5x2*x4)
    cross_pattern = re.compile(r"([+\-]?\d+\.?\d*(?:[eE][+\-]?\d+)?)x(\d+)\*x(\d+)")
    for m in cross_pattern.finditer(normalized):
        coeff = float(m.group(1))
        i = int(m.group(2)) - 1
        j = int(m.group(3)) - 1
        Q[i, j] += coeff
        Q[j, i] += coeff

    # Termes carrés: coeff xI^2  (ex: 3x5^2)
    square_pattern = re.compile(r"([+\-]?\d+\.?\d*(?:[eE][+\-]?\d+)?)x(\d+)\^2")
    for m in square_pattern.finditer(normalized):
        coeff = float(m.group(1))
        i = int(m.group(2)) - 1
        Q[i, i] += coeff

    # Termes linéaires (sans * ni ^): coeff xI  (ex: -4.2x3)
    # On évite de re-capturer ceux déjà pris par les patterns précédents car ceux contiennent * ou ^
    linear_pattern = re.compile(r"([+\-]?\d+\.?\d*(?:[eE][+\-]?\d+)?)x(\d+)(?![\*\^])")
    for m in linear_pattern.finditer(normalized):
        coeff = float(m.group(1))
        i = int(m.group(2)) - 1
        Q[i, i] += coeff

    # Si le fichier contenait une division globale par 2 (cas fréquent dans certaines notations), on la détecte.
    if "/2" in normalized:
        Q = Q / 2.0

    return Q, var_names

def parse_active_qubo_lp(filepath):
    """
    Retourne :
      Q_active, var_names_active, Q_full, n_full, active_indices
    Où 'active' = variables apparaissant dans les contraintes 0 <= x_i <= 1
    """
    Q_full, var_names_full = parse_qubo_lp(filepath)
    n_full = len(var_names_full)

    active_vars = []
    with open(filepath, "r", encoding="latin-1") as f:
        for line in f:
            m = re.match(r"\s*0\s*<=\s*(x\d+)\s*<=\s*1", line)
            if m:
                active_vars.append(m.group(1))

    if len(active_vars) == 0:
        # si aucune contrainte active trouvée, on considère toutes les variables actives
        active_vars = var_names_full.copy()

    active_indices = [var_names_full.index(v) for v in active_vars]
    Q_active = Q_full[np.ix_(active_indices, active_indices)]
    var_names_active = [var_names_full[i] for i in active_indices]

    return Q_active, var_names_active, Q_full, n_full, active_indices

# ---------------------------------------------------------------------
# ---------- 2) QUBO -> Hamiltonian Z mapping (PennyLane) -------------
# ---------------------------------------------------------------------
def qubo_to_hamiltonian(Q):
    """
    Convertit QUBO (matrice Q over {0,1} variables) en Hamiltonien sur Z:
    H = const + sum_i a_i Z_i + sum_{i<j} b_{ij} Z_i Z_j
    Basé sur standard transformation: x = (1 - Z)/2
    Renvoie (qml.Hamiltonian, const_shift)
    """
    Q = np.array(Q, dtype=float)
    n = Q.shape[0]
    Qs = 0.5 * (Q + Q.T)  # symétriser
    const = 0.25 * np.sum(Qs)

    coeffs = []
    ops = []

    # coefficients linéaires en Z_i
    linear = -0.5 * np.sum(Qs, axis=1)
    for i in range(n):
        if abs(linear[i]) > 1e-12:
            coeffs.append(float(linear[i]))
            ops.append(qml.PauliZ(i))

    # coefficients quadratiques Z_i Z_j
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
# ---------- 3) Device creation (non-bruité, analytique) --------------
# ---------------------------------------------------------------------
def create_device(n_qubits):
    """
    Retourne un device PennyLane analytique non-bruité pour simuler QAOA.
    Utilise 'default.qubit' (analytique, pas de shots par défaut).
    """
    dev = qml.device("default.qubit", wires=n_qubits)
    return dev

# ---------------------------------------------------------------------
# ---------- 4) QAOA templates ----------------------------------------
# ---------------------------------------------------------------------
def build_qaoa_qnodes(dev, ham, n_qubits, p):
    """Construit QNodes pour expectation et probabilités (analytique)."""
    @qml.qnode(dev)
    def qaoa_expectation(params):
        gammas, betas = params[:p], params[p:]
        # état initial uniforme
        for i in range(n_qubits):
            qml.Hadamard(wires=i)
        # couches QAOA
        for layer in range(p):
            # Phase separator: approx time evolution under Ham for time gamma
            # ApproxTimeEvolution fonctionne avec Hamiltonian
            qml.templates.ApproxTimeEvolution(ham, gammas[layer], 1)
            # Mixer
            for i in range(n_qubits):
                qml.RX(2 * betas[layer], wires=i)
        return qml.expval(ham)

    @qml.qnode(dev)
    def qaoa_probs(params):
        gammas, betas = params[:p], params[p:]
        for i in range(n_qubits):
            qml.Hadamard(wires=i)
        for layer in range(p):
            qml.templates.ApproxTimeEvolution(ham, gammas[layer], 1)
            for i in range(n_qubits):
                qml.RX(2 * betas[layer], wires=i)
        return qml.probs(wires=range(n_qubits))

    return qaoa_expectation, qaoa_probs

# ---------------------------------------------------------------------
# ---------- 5) Utils: QUBO value, bitstring --------------------------
# ---------------------------------------------------------------------
def qubo_value_from_bitstring(Q, bitstring):
    # bitstring attendu little-endian (LSB first)
    x = np.array([int(b) for b in bitstring[::-1]], dtype=int)
    return float(x @ Q @ x)

def probs_to_most_likely_bitstring(probs):
    idx = int(np.argmax(probs))
    n = int(np.log2(len(probs)))
    bitstr = format(idx, f"0{n}b")[::-1]  # little-endian
    return bitstr

def reconstruct_full_bitstring(active_bitstring, n_full, active_indices):
    full_bits = ["0"] * n_full
    for bit, idx in zip(active_bitstring, active_indices):
        full_bits[idx] = bit
    return "".join(full_bits)

# ---------------------------------------------------------------------
# ---------- 7) Écriture de la solution dans un fichier ---------------
# ---------------------------------------------------------------------
def write_solution_to_file(bitstring, energy, filename="quantum_solution.txt"):
    with open(filename, "w") as f:
        for i, bit in enumerate(bitstring, start=1):
            f.write(f"x{i} {bit}\n")
        f.write(f"energy {energy}\n")
    #print(f"Solution écrite dans {filename}")

# ---------------------------------------------------------------------
# ---------- 6) Pipeline principale -----------------------------------
# ---------------------------------------------------------------------
def main():

    # Parse QUBO actif
    Q_active, var_names_active, Q_full, n_full, active_indices = parse_active_qubo_lp(INPUT_FILE)
    n_qubits = len(var_names_active)
    print(f"Using {n_qubits} active variables out of {n_full} total.")

    # Hamiltonian
    ham, const = qubo_to_hamiltonian(Q_active)
    #print("Hamiltonian constructed. Constant shift =", const)

    # Device (analytique, non-bruité)
    dev = create_device(n_qubits)
    #print("Using PennyLane device:", dev.name)

    # QNodes
    qaoa_expectation, qaoa_probs = build_qaoa_qnodes(dev, ham, n_qubits, P)

    # Optimization
    init_params = 0.1 * np.random.randn(2 * P)
    def objective(params):
        return float(qaoa_expectation(params) + const)

    print("Starting optimization...")
    res = minimize(objective, init_params, method="COBYLA", options={"maxiter": MAXITER})
    print("Optimization finished. Success:", res.success, "Message:", res.message)

    opt_params = res.x
    qval = float(res.fun)
    print("Estimated minimal QUBO value (from expectation):", qval)
    print("Opt params:", opt_params)

    # Probabilities & best bitstring
    probs = qaoa_probs(opt_params)
    best_bitstring_active = probs_to_most_likely_bitstring(probs)
    best_bitstring_full = reconstruct_full_bitstring(best_bitstring_active, n_full, active_indices)
    qval_best_full = qubo_value_from_bitstring(Q_full, best_bitstring_full)

    #print("Best full bitstring (little-endian):", best_bitstring_full)
    #print("QUBO value for full bitstring:", qval_best_full)

    # Écriture
    write_solution_to_file(best_bitstring_full, qval_best_full)

    # Affichage top probabilités
    #print("Top probabilities (truncated):")
    pairs = [(format(i, f"0{n_qubits}b")[::-1], prob) for i, prob in enumerate(probs)]
    pairs_sorted = sorted(pairs, key=lambda x: x[1], reverse=True)
    #for bs, pr in pairs_sorted[:10]:
        #print(f"  {bs} : {pr:.6f}")

if __name__ == "__main__":
    main()
