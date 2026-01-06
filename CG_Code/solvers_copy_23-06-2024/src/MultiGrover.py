#https://github.com/qiskit-community/qiskit-optimization/blob/main/qiskit_optimization/algorithms/grover_optimizer.py

# ============================================================
# Imports
# ============================================================

import numpy as np
from qiskit import QuantumRegister
from qiskit.primitives import StatevectorSampler

from qiskit_optimization.problems import QuadraticProgram
from qiskit_optimization.converters import QuadraticProgramToQubo
from qiskit_optimization.algorithms import GroverOptimizer
from qiskit_optimization.algorithms.grover_optimizer import GroverOptimizationResult
from qiskit_optimization.algorithms.amplitude_amplifiers import Grover
from qiskit_optimization.algorithms.amplitude_amplifiers.grover import AmplificationProblem

# ============================================================
# Multi-solution Grover Optimizer
# ============================================================

class MultiSolutionGroverOptimizer(GroverOptimizer):

    def solve(self, problem: QuadraticProgram):

        if self._sampler is None:
            raise ValueError("A sampler must be provided.")

        # Vérifications standard Qiskit
        self._verify_compatibility(problem)
        problem_ = self._convert(problem, self._converters)

        self._num_key_qubits = len(problem_.objective.linear.to_array())
        n_key = self._num_key_qubits
        n_value = self._num_value_qubits

        qr = QuantumRegister(n_key + n_value)

        # Opérateur A et oracle
        a_operator = self._get_a_operator(qr, problem_)
        oracle, is_good_state = self._get_oracle(qr)

        print(oracle)

        amp_problem = AmplificationProblem(
            oracle=oracle,
            state_preparation=a_operator,
            is_good_state=is_good_state,
        )

        grover = Grover(iterations=self._n_iterations)

        circuit = grover.construct_circuit(
            problem=amp_problem,
            measurement=True,
        )
        print(circuit)

        # Exécution
        self._get_prob_dist(circuit)

        # ⚠️ Garder uniquement les key-qubits
        self._circuit_results = {
            bitstr[-n_key:]: amp
            for bitstr, amp in self._circuit_results.items()
        }

        raw_samples = self._eigenvector_to_solutions(
            self._circuit_results, problem
        )
        raw_samples.sort(key=lambda s: s.fval)

        samples, status = self._interpret_samples(
            problem, raw_samples, self._converters
        )

        best = raw_samples[0]

        return self._interpret(
            x=best.x,
            converters=self._converters,
            problem=problem,
            result_class=GroverOptimizationResult,
            samples=samples,
            raw_samples=raw_samples,
            operation_counts={0: circuit.count_ops()},
            n_input_qubits=n_key,
            n_output_qubits=n_value,
            intermediate_fval=best.fval,
            threshold=None,
        )

# ============================================================
# Utilitaires : réduction du QUBO
# ============================================================

def find_active_variables(qp: QuadraticProgram):
    """Variables apparaissant réellement dans l'objectif."""
    active = set()

    for v, c in qp.objective.linear.to_dict().items():
        if abs(c) > 1e-12:
            active.add(v)

    for (v1, v2), c in qp.objective.quadratic.to_dict().items():
        if abs(c) > 1e-12:
            active.add(v1)
            active.add(v2)

    return sorted(active)


def build_reduced_qubo(qp: QuadraticProgram, active_vars):
    """Construit un QUBO réduit uniquement sur les variables actives avec coefficients entiers."""
    reduced = QuadraticProgram()
    var_map = {v: f"y{i}" for i, v in enumerate(active_vars)}

    for v in active_vars:
        reduced.binary_var(var_map[v])

    # Arrondir tous les coefficients à des entiers
    linear = {
        var_map[v]: int(round(c/100))
        for v, c in qp.objective.linear.to_dict().items()
        if v in active_vars
    }

    quadratic = {
        (var_map[v1], var_map[v2]): int(round(c/100))
        for (v1, v2), c in qp.objective.quadratic.to_dict().items()
        if v1 in active_vars and v2 in active_vars
    }

    reduced.minimize(linear=linear, quadratic=quadratic)
    return reduced, var_map


def reconstruct_full_solution(qp: QuadraticProgram, result, var_map):
    """Reconstruit la solution complète du LP."""
    full = {v.name: 0 for v in qp.variables}
    inverse = {v2: v1 for v1, v2 in var_map.items()}

    for i, val in enumerate(result.x):
        full[inverse[f"y{i}"]] = int(val)

    return full


def save_top_k_solutions(result, qp, active_vars, k=5, filename="solution.txt"):
    """Sauvegarde les k meilleures solutions dans un fichier texte."""
    all_vars = [var.name for var in qp.variables]  # toutes les variables originales
    raw_samples = sorted(result.raw_samples, key=lambda s: -s.probability)

    with open(filename, "w") as f:
        for sol_idx, sample in enumerate(raw_samples[:k], start=1):
            full_solution = {v: 0 for v in all_vars}
            for idx, value in zip(active_vars, sample.x):
                var_name = f"x{idx+1}"  # Décalage si variables LP x1, x2, ...
                full_solution[var_name] = int(value)

            f.write(f"Solution {sol_idx}:\n")
            for var in all_vars:
                f.write(f"{var} {full_solution[var]}\n")
            f.write(f"energy {sample.fval}\n\n")

    print(f"{k} meilleures solutions sauvegardées dans {filename}")


# ============================================================
# MAIN
# ============================================================

if __name__ == "__main__":

    # 1) Lecture du fichier LP
    qp = QuadraticProgram()
    qp.read_from_lp_file("pricing.lp")

    # 2) Conversion en QUBO
    qubo = QuadraticProgramToQubo().convert(qp)

    # 3) Réduction aux variables actives
    active_vars = find_active_variables(qubo)
    reduced_qubo, var_map = build_reduced_qubo(qubo, active_vars)

    print(f"Variables actives ({len(active_vars)}) :", active_vars)

    # 4) Grover
    sampler = StatevectorSampler(seed=42)
    
    num_value_qubits = 11  # Ajuster selon le problème
    optimizer = MultiSolutionGroverOptimizer(
        num_value_qubits=num_value_qubits,
        sampler=sampler,
        num_iterations=int(np.pi*np.sqrt(num_value_qubits+len(active_vars))/4)
    )

    result = optimizer.solve(reduced_qubo)

    # 5) Résultats
    print(result)
    print("\nSolutions réduites :")
    for s in result.raw_samples:
        print(f" x = {s.x}, f = {s.fval}, p = {s.probability:.4f}")

    # 6) Reconstruction solution complète
    full_solution = reconstruct_full_solution(qp, result, var_map)

    
    save_top_k_solutions(result, qp, active_vars, k=3, filename="quantum_solution.txt")
