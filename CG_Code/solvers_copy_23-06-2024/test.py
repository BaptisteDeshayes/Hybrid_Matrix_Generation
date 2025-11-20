"""
qaoa_noisy_pipeline.py

Exigences :
  pip install pennylane qiskit qiskit-aer qiskit-ibm-runtime scipy

Usage :
  - Remplace `INPUT_FILE` par le chemin vers ton fichier QUBO (format similaire à l'exemple).
  - Pour simuler avec bruit réaliste : laisse USE_HARDWARE=False (par défaut).
  - Pour exécuter sur un vrai QPU IBM : définis USE_HARDWARE=True et renseigne IBM_TOKEN + backend name.
"""

import re
import numpy as np
import pennylane as qml
from scipy.optimize import minimize

# ---------- CONFIG ----------
INPUT_FILE = "pricing_problem.lp"   # chemin vers ton fichier
P = 3                        # nombre de couches QAOA
SHOTS = 1                 # nombre de shots pour simulateur bruité / hardware
USE_HARDWARE = False         # False -> simulateur bruité, True -> QPU IBM
IBMQ_TOKEN = "TON_TOKEN_IBMQ"
IBMQ_BACKEND = "ibmq_montreal"
MAXITER = 200                # itérations de l'optimiseur

# ---------------------------------------------------------------------
# ---------- 1) Parser QUBO (variables actives seulement) -------------
# ---------------------------------------------------------------------
def parse_qubo_lp(filepath):
    """Parse le QUBO complet depuis le fichier."""
    with open(filepath, "r", encoding="latin-1") as f:
        data = f.read()

    # Toutes les variables x1..xn
    var_pattern = re.compile(r"\bx(\d+)\b")
    indices = sorted(set(int(m) for m in var_pattern.findall(data)))
    n = max(indices)
    var_names = [f"x{i}" for i in range(1, n+1)]
    Q = np.zeros((n, n), dtype=float)

    # Termes quadratiques et linéaires
    term_pattern = re.compile(
        r"([+\-]?\s*[0-9]*\.?[0-9]+(?:[eE][+\-]?[0-9]+)?)\s*x(\d+)\s*(?:\*\s*x(\d+)|\^\s*2)"
    )
    for match in term_pattern.finditer(data):
        coeff_str, i_str, j_str = match.groups()
        coeff = float(coeff_str.replace(" ", ""))
        i = int(i_str) - 1
        if j_str is None:
            Q[i, i] += coeff
        else:
            j = int(j_str) - 1
            Q[i, j] += coeff
            Q[j, i] += coeff

    # division par 2 si présente
    if "/ 2" in data or "/2" in data:
        Q = Q / 2.0

    # Termes linéaires x_i seuls
    lin_pattern = re.compile(r"([+\-]?\s*[0-9]*\.?[0-9]+)\s*x(\d+)(?!\s*\*|\s*\^)")
    for m in lin_pattern.finditer(data):
        coeff = float(m.group(1).replace(" ", ""))
        idx = int(m.group(2)) - 1
        Q[idx, idx] += coeff

    return Q, var_names

def parse_active_qubo_lp(filepath):
    """
    Retourne le QUBO réduit sur variables actives + info pour reconstruction complète.
    """
    Q_full, var_names_full = parse_qubo_lp(filepath)
    n_full = len(var_names_full)

    # Variables actives dans les bounds
    active_vars = []
    with open(filepath, "r", encoding="latin-1") as f:
        for line in f:
            m = re.match(r"\s*0\s*<=\s*(x\d+)\s*<=\s*1", line)
            if m:
                active_vars.append(m.group(1))

    # indices des variables actives
    active_indices = [var_names_full.index(v) for v in active_vars]

    # QUBO réduit
    Q_active = Q_full[np.ix_(active_indices, active_indices)]
    var_names_active = [var_names_full[i] for i in active_indices]

    return Q_active, var_names_active, Q_full, n_full, active_indices

# ---------------------------------------------------------------------
# ---------- 2) QUBO -> Hamiltonian Z mapping (PennyLane) -------------
# ---------------------------------------------------------------------
def qubo_to_hamiltonian(Q):
    """Conversion QUBO -> Hamiltonian PauliZ."""
    Q = np.array(Q, dtype=float)
    n = Q.shape[0]

    Qs = 0.5 * (Q + Q.T)
    const = 0.25 * np.sum(Qs)

    coeffs = []
    ops = []

    # termes linéaires Z_i
    linear = -0.5 * np.sum(Qs, axis=1)
    for i in range(n):
        if abs(linear[i]) > 1e-12:
            coeffs.append(linear[i])
            ops.append(qml.PauliZ(i))

    # termes quadratiques Z_i Z_j
    for i in range(n):
        for j in range(i + 1, n):
            c = 0.25 * Qs[i, j]
            if abs(c) > 1e-12:
                coeffs.append(c)
                ops.append(qml.PauliZ(i) @ qml.PauliZ(j))

    if len(coeffs) == 0:
        ham = qml.Hamiltonian([0.0], [qml.Identity(0)])
    else:
        ham = qml.Hamiltonian(coeffs, ops)

    return ham, float(const)

# ---------------------------------------------------------------------
# ---------- 3) Device creation ---------------------------------------
# ---------------------------------------------------------------------
def create_device(n_qubits, shots=2000, noisy=True, use_ibmq=False, ibmq_token=None, ibmq_backend=None):
    """Retourne un device PennyLane adapté."""
    if use_ibmq:
        if ibmq_token is None:
            raise ValueError("Please provide IBMQ token to use hardware backend.")
        dev = qml.device(
            "qiskit.ibmq",
            wires=n_qubits,
            backend=ibmq_backend,
            shots=shots,
        )
        return dev

    # simulateur Aer (bruité ou non)
    try:
        if noisy:
            from qiskit.providers.fake_provider import FakeVigo
            from qiskit_aer.noise import NoiseModel
            fake = FakeVigo()
            noise_model = NoiseModel.from_backend(fake)
            dev = qml.device(
                "qiskit.aer",
                wires=n_qubits,
                noise_model=noise_model,
                shots=shots,
            )
        else:
            dev = qml.device("qiskit.aer", wires=n_qubits, shots=shots)
    except Exception:
        # fallback shot-based pour gros qubits
        print("Warning: qiskit.aer unavailable, using default.mixed (shot-based).")
        dev = qml.device("default.mixed", wires=n_qubits, shots=shots)
    return dev

# ---------------------------------------------------------------------
# ---------- 4) QAOA templates ----------------------------------------
# ---------------------------------------------------------------------
def build_qaoa_qnodes(dev, ham, n_qubits, p):
    """Construit les QNodes pour expectation et probs."""
    @qml.qnode(dev)
    def qaoa_expectation(params):
        gammas, betas = params[:p], params[p:]
        for i in range(n_qubits):
            qml.Hadamard(wires=i)
        for layer in range(p):
            qml.templates.ApproxTimeEvolution(ham, gammas[layer], 1)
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
    x = np.array([int(b) for b in bitstring[::-1]])
    return float(x @ Q @ x)

def probs_to_most_likely_bitstring(probs):
    idx = int(np.argmax(probs))
    n = int(np.log2(len(probs)))
    bitstr = format(idx, f"0{n}b")[::-1]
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
    """
    Écrit la solution dans un fichier texte au format :
        x1 0
        x2 1
        ...
        energy <valeur>
    bitstring : little endian (comme dans le reste du script)
    """
    with open(filename, "w") as f:
        for i, bit in enumerate(bitstring, start=1):
            f.write(f"x{i} {bit}\n")
        f.write(f"energy {energy}\n")

    print(f"Solution écrite dans {filename}")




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
    print("Hamiltonian constructed. Constant shift =", const)

    # Device
    dev = create_device(
        n_qubits,
        shots=SHOTS,
        noisy=(not USE_HARDWARE),
        use_ibmq=USE_HARDWARE,
        ibmq_token=(IBMQ_TOKEN if USE_HARDWARE else None),
        ibmq_backend=(IBMQ_BACKEND if USE_HARDWARE else None),
    )
    print("Using PennyLane device:", dev.name)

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

    print("Best full bitstring (little-endian):", best_bitstring_full)
    print("QUBO value for full bitstring:", qval_best_full)
        # --- Écriture dans fichier ---
    write_solution_to_file(best_bitstring_full, qval_best_full)

    print("Top probabilities (truncated):")
    pairs = [(format(i, f"0{n_qubits}b")[::-1], prob) for i, prob in enumerate(probs)]
    pairs_sorted = sorted(pairs, key=lambda x: x[1], reverse=True)
    for bs, pr in pairs_sorted[:10]:
        print(f"  {bs} : {pr:.4f}")

if __name__ == "__main__":
    main()
