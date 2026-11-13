# ============================================================
# Imports
# ============================================================

import numpy as np
import os
import random
import pandas as pd

from qiskit import QuantumRegister
from qiskit.primitives import StatevectorSampler

from qiskit_optimization.problems import QuadraticProgram
from qiskit_optimization.converters import QuadraticProgramToQubo
from qiskit_optimization.algorithms import GroverOptimizer
from qiskit_optimization.algorithms.grover_optimizer import GroverOptimizationResult
from qiskit_optimization.algorithms.amplitude_amplifiers import Grover
from qiskit_optimization.algorithms.amplitude_amplifiers.grover import AmplificationProblem


# ============================================================
# Multi-solution Grover Optimizer (inchangé)
# ============================================================

class MultiSolutionGroverOptimizer(GroverOptimizer):

    def solve(self, problem: QuadraticProgram):

        if self._sampler is None:
            raise ValueError("A sampler must be provided.")

        self._verify_compatibility(problem)
        problem_ = self._convert(problem, self._converters)

        self._num_key_qubits = len(problem_.objective.linear.to_array())
        n_key = self._num_key_qubits
        n_value = self._num_value_qubits

        qr = QuantumRegister(n_key + n_value)

        a_operator = self._get_a_operator(qr, problem_)
        oracle, is_good_state = self._get_oracle(qr)

        amp_problem = AmplificationProblem(
            oracle=oracle,
            state_preparation=a_operator,
            is_good_state=is_good_state,
        )

        grover = Grover(iterations=self._n_iterations)

        circuit = grover.construct_circuit(
            problem=amp_problem,
            measurement=True
        )

        self._get_prob_dist(circuit)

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
# Utilitaires QUBO
# ============================================================

def find_active_variables(qp: QuadraticProgram):
    active = set()
    min_coeff = float('inf')
    sum_pos, sum_neg = 0.0, 0.0

    for v, c in qp.objective.linear.to_dict().items():
        if abs(c) > 1e-12:
            active.add(v)
            min_coeff = min(min_coeff, abs(c))
            sum_pos += abs(c) if c > 0 else 0
            sum_neg += abs(c) if c < 0 else 0

    for (v1, v2), c in qp.objective.quadratic.to_dict().items():
        if abs(c) > 1e-12:
            active.update([v1, v2])
            min_coeff = min(min_coeff, abs(c))
            sum_pos += abs(c) if c > 0 else 0
            sum_neg += abs(c) if c < 0 else 0

    if sum_neg < 1e-12:
        return None, None, None, None

    return (
        sorted(active),
        min_coeff,
        max(int(sum_pos / min_coeff), int(sum_neg / min_coeff)),
        sum_neg / (sum_pos + sum_neg),
    )


def build_reduced_qubo(qp: QuadraticProgram, active_vars, min_coeff):
    reduced = QuadraticProgram()
    var_map = {v: f"y{i}" for i, v in enumerate(active_vars)}

    for v in active_vars:
        reduced.binary_var(var_map[v])

    linear = {
        var_map[v]: int(round(c) / min_coeff)
        for v, c in qp.objective.linear.to_dict().items()
        if v in active_vars
    }

    quadratic = {
        (var_map[v1], var_map[v2]): int(round(c) / min_coeff)
        for (v1, v2), c in qp.objective.quadratic.to_dict().items()
        if v1 in active_vars and v2 in active_vars
    }

    reduced.minimize(linear=linear, quadratic=quadratic)
    return reduced, var_map


def solution_vector_to_dict(x_vec, active_vars):
    return {v: int(val) for v, val in zip(active_vars, x_vec)}


def compute_qubo_energy(qp: QuadraticProgram, x: dict):
    energy = 0.0
    for v, c in qp.objective.linear.to_dict().items():
        energy += c * x.get(v, 0)
    for (v1, v2), c in qp.objective.quadratic.to_dict().items():
        energy += c * x.get(v1, 0) * x.get(v2, 0)
    return energy


def analyze_grover_results(result, k=5):
    raw = result.raw_samples
    sorted_by_prob = sorted(raw, key=lambda s: -s.probability)
    top_k = sorted_by_prob[:k]
    n_negative = sum(1 for s in raw if s.fval < 0)
    return top_k, n_negative


import itertools

def exact_enumeration_top_k(qp: QuadraticProgram, active_vars, k=5):
    n = len(active_vars)
    results = []

    for bits in itertools.product([0, 1], repeat=n):
        x_dict = solution_vector_to_dict(bits, active_vars)
        fval = compute_qubo_energy(qp, x_dict)
        results.append((bits, fval))

    # tri par énergie croissante
    results.sort(key=lambda t: t[1])

    return results[:k]


# ============================================================
# MAIN
# ============================================================

import sys

if __name__ == "__main__":

    if len(sys.argv) < 3:
        raise ValueError(
            "❌ Usage: python MultiGroverTest.py <fichier.lp> <sortie.csv>"
        )

    lp_path = sys.argv[1]
    output_csv = sys.argv[2]

    lp_file = os.path.basename(lp_path)

    print(f"\n=== Test de l'instance : {lp_file} ===")


    qp = QuadraticProgram()
    qp.read_from_lp_file(lp_path)

    qubo = QuadraticProgramToQubo().convert(qp)

    active_vars, min_coeff, sum_coeffs, ratio = find_active_variables(qubo)
    if active_vars is None:
        print("⚠️ Aucun coefficient négatif, arrêt.")
        exit()

    reduced_qubo, _ = build_reduced_qubo(qubo, active_vars, min_coeff)

    n_vars = len(active_vars)

    m, l = 1, 8 / 7
    stop = True
    n_it = 0

    while stop:

        sampler = StatevectorSampler()
        optimizer = MultiSolutionGroverOptimizer(
            num_value_qubits=sum_coeffs.bit_length() + 1,
            sampler=sampler,
            num_iterations=random.randint(0, int(m)),
        )

        result = optimizer.solve(reduced_qubo)
        n_it += 1

        # === recalcul des fval originaux ===
        for s in result.raw_samples:
            x_dict = solution_vector_to_dict(s.x, active_vars)
            s.fval_original = compute_qubo_energy(qubo, x_dict)

        top_k, n_negative = analyze_grover_results(result)

        if top_k[0].fval_original < 0 or m > np.sqrt(2 ** n_vars):
            stop = False

        m *= l


    


    
    top_k_exact = exact_enumeration_top_k(
        qubo,
        active_vars,
        k=5
    )

    # ============================================================
    # CSV GLOBAL (append)
    # ============================================================

    

    row = {
    "instance": lp_file,
    "nb_variables_actives": n_vars,
    "iterations_grover": n_it,
    "nb_solutions_negatives": n_negative,
    }

    # Ajout des solutions sur la même ligne
    for i, s in enumerate(top_k, start=1):
        row[f"x_{i}"] = "{"+", ".join(map(str, s.x)) + "}"
        row[f"f_{i}"] = s.fval_original
        row[f"p_{i}"] = s.probability

    # Ajout des solutions exactes sur la même ligne
    for i, (x_bits, fval) in enumerate(top_k_exact, start=1):
        row[f"ex_x_{i}"] = "{"+", ".join(map(str, x_bits)) + "}"
        row[f"ex_f_{i}"] = fval


    df = pd.DataFrame([row])




    # append sans écraser
    if os.path.exists(output_csv):
        df.to_csv(output_csv, mode="a", header=False, index=False)
    else:
        df.to_csv(output_csv, mode="w", header=True, index=False)

    print(f"\n✅ Résultat ajouté dans : {output_csv}")
