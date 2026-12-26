"""Tests of long-running methods letting other Python threads run meanwhile."""

import os
import signal
import threading
import time
import unittest
from collections.abc import Callable

import numpy as np

from pylimer_tools_cpp import (
    EntanglementMode,
    HookeanForceEvaluator,
    MCUniverseGenerator,
    MEHPForceEvaluator,
    MEHPNonlinearSolverConfig,
    MEHPSimulator,
    NonGaussianSpringForceEvaluator,
    NonlinearOptimizationSolver,
    NonlinearSolverAlgorithm,
    NormalModeAnalyzer,
    PositionDistribution,
    ResistanceDistanceAnalysis,
    SLQConfig,
    detect_loop_entanglements,
)


def _build_generator(nr_of_crosslinkers: int) -> MCUniverseGenerator:
    nr_of_strands = 2 * nr_of_crosslinkers
    length = (nr_of_strands * 20 / 0.85) ** (1 / 3)
    generator = MCUniverseGenerator(length, length, length)
    generator.set_seed(1)
    generator.add_crosslinkers(nr_of_crosslinkers)
    generator.add_strands(nr_of_strands, [20] * nr_of_strands)
    generator.link_strands_to_conversion(0.95)
    return generator


def _build_simulator(
    nr_of_crosslinkers: int, evaluator: MEHPForceEvaluator
) -> MEHPSimulator:
    return _build_generator(nr_of_crosslinkers).get_mehp_simulator(
        entanglement_mode=EntanglementMode.NONE, force_evaluator=evaluator
    )


def _other_thread_ran_during(function: Callable[[], object]) -> bool:
    """Whether another Python thread could run in the middle of one call."""
    ticks: list[float] = []
    stop = threading.Event()

    def tick() -> None:
        while not stop.is_set():
            ticks.append(time.perf_counter())
            time.sleep(0.0005)

    thread = threading.Thread(target=tick)
    thread.start()
    try:
        start = time.perf_counter()
        function()
        end = time.perf_counter()
    finally:
        stop.set()
        thread.join()
    # with the GIL held, the thread could only run right before and after
    margin = 0.2 * (end - start)
    return any(start + margin < t < end - margin for t in ticks)


class _PythonHookeanEvaluator(MEHPForceEvaluator):
    """Evaluator called back from the solver, on whichever thread runs it."""

    def __init__(self) -> None:
        super().__init__()
        self.calling_threads: set[int] = set()

    def evaluate_spring_energy(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> float:
        self.calling_threads.add(threading.get_ident())
        return 0.5 * float(np.dot(spring_vec, spring_vec)) / contour_length

    def evaluate_spring_force(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> np.ndarray:
        return np.asarray(spring_vec) / contour_length


class _FailingEvaluator(_PythonHookeanEvaluator):
    def evaluate_spring_force(
        self, spring_vec: np.ndarray, contour_length: float
    ) -> np.ndarray:
        raise LookupError("no force today")


class TestGilRelease(unittest.TestCase):
    def assert_releases_the_gil(self, function: Callable[[], object]) -> None:
        # several attempts, as a busy machine may not schedule the other thread
        self.assertTrue(any(_other_thread_ran_during(function) for _ in range(5)))

    def test_long_calls_let_other_threads_run(self) -> None:
        universe = _build_generator(1000).get_universe()
        analyzer = NormalModeAnalyzer.from_universe(_build_generator(15).get_universe())
        resistances = ResistanceDistanceAnalysis.create_ring(400)

        def generate() -> None:
            MCUniverseGenerator(20.0, 20.0, 20.0).add_crosslinkers(
                1000, position_distribution=PositionDistribution.BLUE_NOISE
            )

        calls: dict[str, Callable[[], object]] = {
            "generator": generate,
            "loops": lambda: detect_loop_entanglements(universe),
            "exact modes": lambda: analyzer.solve_exact(decompose_components=False),
            "approximate modes": lambda: analyzer.solve_approx(SLQConfig()),
            "resistances": resistances.compute_kirchhoff_index_spectral,
        }
        for name, function in calls.items():
            with self.subTest(name):
                self.assert_releases_the_gil(function)

    def test_mehp_solvers_let_other_threads_run(self) -> None:
        evaluator = NonGaussianSpringForceEvaluator(1.0, 1.0)
        start = _build_simulator(1000, evaluator)
        solver = NonlinearOptimizationSolver(MEHPNonlinearSolverConfig())
        self.assert_releases_the_gil(
            lambda: MEHPSimulator(start.network, evaluator).run()
        )

        def solve() -> None:
            network = MEHPSimulator(start.network, evaluator).network
            solver.solve(network, np.zeros(3 * network.nr_of_links), evaluator)

        self.assert_releases_the_gil(solve)

    def test_python_evaluator_on_another_thread(self) -> None:
        reference = _build_simulator(20, HookeanForceEvaluator())
        reference.run(MEHPNonlinearSolverConfig())
        evaluator = _PythonHookeanEvaluator()
        simulator = _build_simulator(20, evaluator)
        thread = threading.Thread(
            target=lambda: simulator.run(MEHPNonlinearSolverConfig()), daemon=True
        )
        thread.start()
        # compete for the GIL, which the evaluator needs for every callback
        deadline = time.monotonic() + 60.0
        while thread.is_alive() and time.monotonic() < deadline:
            sum(range(100))
        self.assertFalse(thread.is_alive(), "deadlock in a Python callback")
        self.assertTrue(simulator.get_simulation_has_run())
        self.assertEqual(evaluator.calling_threads, {thread.ident})
        np.testing.assert_allclose(simulator.get_energy(), reference.get_energy())

    def test_python_evaluator_errors_propagate(self) -> None:
        simulator = _build_simulator(5, _FailingEvaluator())
        with self.assertRaisesRegex(LookupError, "no force today"):
            simulator.run()
        simulator.set_force_evaluator(HookeanForceEvaluator())
        simulator.run()
        self.assertTrue(simulator.get_simulation_has_run())

    @unittest.skipIf(os.name == "nt", "os.kill cannot send SIGINT to itself")
    def test_mehp_run_can_be_interrupted(self) -> None:
        # shells start background jobs with SIGINT ignored
        previous_handler = signal.signal(signal.SIGINT, signal.default_int_handler)
        self.addCleanup(signal.signal, signal.SIGINT, previous_handler)
        simulator = _build_simulator(200, NonGaussianSpringForceEvaluator(1.0, 1.0))
        endless = MEHPNonlinearSolverConfig(
            algorithm=NonlinearSolverAlgorithm.LN_NELDERMEAD,
            max_nr_of_steps=2_000_000_000,
            xtol=1e-300,
            ftol=1e-300,
        )
        # the timer thread can only run if the GIL is released
        timer = threading.Timer(0.2, os.kill, (os.getpid(), signal.SIGINT))
        start = time.perf_counter()
        with self.assertRaises(KeyboardInterrupt):
            timer.start()
            simulator.run(endless)
        self.assertLess(time.perf_counter() - start, 30.0)
        timer.join()
        self.assertFalse(simulator.get_simulation_has_run())
        simulator.run()
        self.assertTrue(simulator.get_simulation_has_run())


if __name__ == "__main__":
    unittest.main()
