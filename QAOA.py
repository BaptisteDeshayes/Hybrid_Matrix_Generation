# pip install pennylane scipy
import numpy as np
import pennylane as qml
from scipy.optimize import minimize

# ---------- 1) conversion QUBO -> Hamiltonien en Z ----------
def qubo_to_hamiltonian(Q):
    """
    Q : numpy array (n x n) symmetric (QUBO matrix)
    returns (qml.Hamiltonian, constant_shift)
    """
    Q = np.array(Q)
    n = Q.shape[0]
    const = 0.25 * np.sum(Q)  # constant term
    linear = -0.5 * np.sum(Q, axis=1)  # coeff pour Z_i
    coeffs = []
    ops = []
    # termes linéaires Z_i
    for i in range(n):
        c = linear[i]
        if abs(c) > 1e-12:
            coeffs.append(c)
            ops.append(qml.PauliZ(i))
    # termes bilinéaires Z_i Z_j (i<j)
    for i in range(n):
        for j in range(i+1, n):
            c = 0.25 * Q[i, j]
            if abs(c) > 1e-12:
                coeffs.append(c)
                ops.append(qml.PauliZ(i) @ qml.PauliZ(j))
    ham = qml.Hamiltonian(coeffs, ops) if len(coeffs) > 0 else qml.Hamiltonian([0.0], [qml.Identity(0)])
    return ham, float(const)

# ---------- 2) exemple simple : QUBO à 3 variables ----------
# Exemple : AMtrice triangulaire sup.
Q = np.array([[-12.0, 0.0, 0.0],
              [0.0, 0.0, 0.0],
              [0.0, 0.0, 0.0]])
ham, const = qubo_to_hamiltonian(Q)
n_qubits = Q.shape[0]

# ---------- 3) QAOA circuit ----------
p = 50  # nombre de couches QAOA (p petits pour exemple)
dev = qml.device("default.qubit", wires=n_qubits)

@qml.qnode(dev)
def qaoa_expectation(params):
    """params : length 2*p -> [gamma_0..gamma_{p-1}, beta_0..beta_{p-1}]"""
    gammas = params[:p]
    betas = params[p:]
    # état initial |+>^n
    for i in range(n_qubits):
        qml.Hadamard(wires=i)
    # p couches QAOA
    for layer in range(p):
        # problem unitary ~ exp(-i * gamma * H)
        # ApproxTimeEvolution approxime exp(-i * time * H) en décomposant Hamiltonien
        qml.templates.ApproxTimeEvolution(ham, gammas[layer], 1)
        # mixer : RX on each qubit
        for i in range(n_qubits):
            qml.RX(2 * betas[layer], wires=i)
    # on renvoie l'espérance de H (sans la constante)
    return qml.expval(ham)

# ---------- 4) optimisation ----------
init_params = 0.1 * np.random.randn(2 * p)  # petit bruit
def objective(params):
    return float(qaoa_expectation(params) + const)  # ajouter la constante du QUBO

res = minimize(objective, init_params, method="COBYLA", options={"maxiter": 200})
opt_params = res.x
print("Opt result:", res.fun, " (valeur QUBO minimale estimée)")
print("Params opt:", opt_params)

# ---------- 5) obtenir la distribution et la meilleure solution ----------
@qml.qnode(dev)
def qaoa_probs(params):
    gammas = params[:p]
    betas = params[p:]
    for i in range(n_qubits):
        qml.Hadamard(wires=i)
    for layer in range(p):
        qml.templates.ApproxTimeEvolution(ham, gammas[layer], 1)
        for i in range(n_qubits):
            qml.RX(2 * betas[layer], wires=i)
    return qml.probs(wires=range(n_qubits))

probs = qaoa_probs(opt_params)
# trouve l'état le plus probable
best_idx = int(np.argmax(probs))
best_bitstring = format(best_idx, "0{}b".format(n_qubits))[::-1]  # little-endian -> reverse si besoin
print("Probabilities:", probs)
print("Meilleure configuration (bitstring little-endian):", best_bitstring)
print("Valeur QUBO (estimée) pour cette config:", objective(opt_params))
