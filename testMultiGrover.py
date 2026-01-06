# https://github.com/qiskit-community/qiskit-optimization/blob/main/qiskit_optimization/algorithms/grover_optimizer.py
import numpy as np
from qiskit_optimization.problems import QuadraticProgram
from qiskit_optimization.converters import QuadraticProgramToQubo
from qiskit_optimization.algorithms import GroverOptimizer
from qiskit.primitives import StatevectorSampler  # V2 primitive
from qiskit_optimization.algorithms.amplitude_amplifiers import Grover
from qiskit_optimization.algorithms.amplitude_amplifiers.grover import AmplificationProblem
from qiskit import QuantumRegister
from qiskit_optimization.algorithms.grover_optimizer import GroverOptimizationResult
import numpy as np


class MultiSolutionGroverOptimizer(GroverOptimizer):
    def solve(self, problem):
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

        # Exécution
        self._get_prob_dist(circuit)

        # CORRECTION CRITIQUE : garder uniquement les key bits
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


# --- Définition d'un QUBO (exemple) ---
Q = np.array([
    [-4, 1, 0, 1, 0, 0, 1],
    [1, 3, 1, 0, 1, 0, 0],
    [0, 1, 2, 1, 0, 1, 0],
    [1, 0, 1, 5, 1, 0, 1],
    [0, 1, 0, 1, 3, 1, 0],
    [0, 0, 1, 0, 1, 4, 1],
    [1, 0, 0, 1, 0, 1, 2]
])

# Crée le problème d'optimisation QUBO
qp = QuadraticProgram()
n = Q.shape[0]
for i in range(n):
    qp.binary_var(name=f"x{i}")

# Remplissage linéaire et quadratique
linear = np.diag(Q)
quadratic = {(f"x{i}", f"x{j}"): Q[i, j] for i in range(n) for j in range(i+1, n)}
qp.minimize(linear=linear, quadratic=quadratic)
print(qp)

# Conversion explicite en QUBO
converter = QuadraticProgramToQubo()
qubo = converter.convert(qp)

# Sampler compatible avec la version Qiskit >2.0
sampler = StatevectorSampler(seed=42)

# GroverOptimizer (choisir assez de qubits de valeurs)
# optimizer = GroverOptimizer(
#     num_value_qubits=7,  # nombre de bit pour ecoder la plage de solution
#     sampler=sampler,     # Sampler qui simule les etats quantiques
#     num_iterations=1     # itération du GAS
# )

optimizer = MultiSolutionGroverOptimizer(
    num_value_qubits=6,
    sampler=sampler,
    num_iterations=2  # nombre d'itérations Grover
)

result = optimizer.solve(qubo)
print(result)

# Affiche les solutions **négatives**
print("Solutions trouvées :")
for sample in result.raw_samples or []:
    print(f" x = {sample.x}, Q(x) = {sample.fval}, prob = {sample.probability:.4f}")
