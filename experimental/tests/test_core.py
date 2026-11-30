from __future__ import annotations
from dataclasses import replace
from pathlib import Path
import json
import tempfile
import unittest
import numpy as np

from physics_es.artifacts import Registry, write_json
from physics_es.benchmark import validate_contract
from physics_es.data import Structure, audit
from physics_es.es import Subspace, optimize
from physics_es.evaluation import evaluate
from physics_es.fitness import Score, fitness
from physics_es.statistics import paired_interval


def structure(id='a', split='fitness', atoms=2):
    return Structure(id, id, 'SiC', split, 'PBEsol', np.full(atoms, 14),
                     np.arange(atoms * 3).reshape(atoms, 3).astype(float), np.eye(3) * 20,
                     np.ones(3, dtype=bool), 0., np.zeros((atoms, 3)), np.zeros((3, 3)))


class Offset:
    def predict(self, s):
        return len(s.numbers) * 2., np.ones((len(s.numbers), 3)) * len(s.numbers), np.ones((3, 3)) * 3


def result():
    return evaluate(Offset(), [structure(), structure('b', atoms=3)], 'fitness',
                    {'task': 'efs', 'reference': 'PBEsol'}, [1], {'wall_seconds': 10, 'gpus': 0})


def spec():
    return {'failure_penalty': 100., 'terms': {k: {'scale': 1., 'weight': 1., 'maximum': 10.}
            for k in ('energy_rmse', 'force_rmse', 'stress_rmse')}}


def config():
    return dict(pairs=8, generations=5, sigma=.02, learning_rate=.1, normalization='none',
                seed=596, failure_penalty=1000., wall_seconds=100.)


class CoreTests(unittest.TestCase):
    def test_units_and_weighting(self):
        r = result()['metrics']
        self.assertEqual(r['energy_rmse'], 2.)
        self.assertAlmostEqual(r['force_rmse'], np.sqrt((2 * 4 + 3 * 9) / 5))
        self.assertEqual(r['stress_rmse'], 3.)

    def test_test_split_rejected(self):
        with self.assertRaises(ValueError):
            structure(split='test').validate()

    def test_parent_leakage(self):
        a = structure()
        b = replace(structure('b', 'validation'), parent=a.parent)
        with self.assertRaisesRegex(ValueError, 'Parent leakage'):
            audit([a, b], .001)

    def test_translated_periodic_duplicate(self):
        a = structure()
        b = replace(structure('b', 'validation'), positions=a.positions + [20.3, .1, .2])
        with self.assertRaisesRegex(ValueError, 'Geometry leakage'):
            audit([a, b], .001)

    def test_bad_pbc(self):
        with self.assertRaises(ValueError):
            replace(structure(), pbc=np.zeros(3)).validate()

    def test_bad_tensor(self):
        with self.assertRaises(ValueError):
            replace(structure(), stress=np.zeros(6)).validate()

    def test_reference_mismatch(self):
        with self.assertRaises(ValueError):
            evaluate(Offset(), [structure()], 'fitness', {'task': 'efs', 'reference': 'PBE'}, [1],
                     {'wall_seconds': 1, 'gpus': 0})

    def test_failure_retains_ids(self):
        class Broken:
            def predict(self, s):
                raise RuntimeError('failure')
        r = evaluate(Broken(), [structure()], 'fitness', {'task': 'efs', 'reference': 'PBEsol'},
                     [1], {'wall_seconds': 1, 'gpus': 0})
        self.assertEqual(r['records'][0]['id'], 'a')
        self.assertEqual(r['metrics'], {})
        self.assertFalse(fitness(r, spec()).eligible)

    def test_validation_is_not_reward(self):
        r = result()
        r['split'] = 'validation'
        with self.assertRaises(ValueError):
            fitness(r, spec())

    def test_held_out_property_rejected(self):
        s = spec()
        s['terms']['phonons'] = s['terms']['energy_rmse']
        with self.assertRaises(ValueError):
            fitness(result(), s)

    def test_hard_bound(self):
        s = spec()
        s['terms']['force_rmse']['maximum'] = 1.
        self.assertFalse(fitness(result(), s).eligible)

    def test_bad_scale(self):
        s = spec()
        s['terms']['force_rmse']['scale'] = 0
        with self.assertRaises(ValueError):
            fitness(result(), s)

    def test_immutable_atomic_write(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / 'record.json'
            write_json(p, {'v': 1})
            with self.assertRaises(FileExistsError):
                write_json(p, {'v': 2})
            self.assertEqual(json.loads(p.read_text()), {'v': 1})

    def test_registry_completeness(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                Registry(Path(tmp)).register({'version': 'x'})

    def test_registry_duplicate(self):
        with tempfile.TemporaryDirectory() as tmp:
            r = {key: None for key in ('parent', 'git_hash', 'config_hash', 'model_hash', 'data_hash',
                 'environment_hash', 'benchmark_revision', 'metrics', 'compute', 'outputs')}
            for key in ('config_hash', 'model_hash', 'data_hash', 'environment_hash'):
                r[key] = 'a' * 64
            r['git_hash'] = 'b' * 40
            r.update(version='x', seeds=[1], hypothesis='h', refutation='r', status='failed')
            registry = Registry(Path(tmp))
            registry.register(r)
            with self.assertRaises(FileExistsError):
                registry.register(r)

    def test_subspace(self):
        s = Subspace(5, [1, 4])
        np.testing.assert_array_equal(s.apply(np.zeros(5), np.array([2., 3.])), [0, 2, 0, 0, 3])

    def test_es_improves(self):
        with tempfile.TemporaryDirectory() as tmp:
            r = optimize(lambda x, seed: Score(float(np.sum((x - 1)**2)), True), 3, config(), Path(tmp) / 'run')
            self.assertLess(r['score']['value'], 3.)

    def test_infeasible_update_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            r = optimize(lambda x, seed: Score(-100., False), 2, config(), Path(tmp) / 'run')
            self.assertEqual(r['center'], [0., 0.])

    def test_restart_partial_generation(self):
        with tempfile.TemporaryDirectory() as tmp:
            objective = lambda x, seed: Score(float(np.sum((x - 1)**2)), True)
            expected = optimize(objective, 3, config(), Path(tmp) / 'full')
            calls = 0
            def interrupted(x, seed):
                nonlocal calls
                calls += 1
                if calls == 6:
                    raise RuntimeError('preempted')
                return objective(x, seed)
            with self.assertRaises(RuntimeError):
                optimize(interrupted, 3, config(), Path(tmp) / 'resumed')
            actual = optimize(objective, 3, config(), Path(tmp) / 'resumed', True)
            self.assertEqual(actual['center'], expected['center'])

    def test_restart_config_change(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'run'
            optimize(lambda x, seed: Score(1., True), 2, config(), path)
            c = config()
            c['sigma'] = 5.
            with self.assertRaises(ValueError):
                optimize(lambda x, seed: Score(1., True), 2, c, path, True)

    def test_paired_statistics(self):
        r = paired_interval([3, 4, 5], [2, 3, 4], 1)
        self.assertEqual(r['ci95'], [-1., -1.])

    def test_unfrozen_benchmark(self):
        with self.assertRaises(ValueError):
            validate_contract({'status': 'blocked'})


if __name__ == '__main__':
    unittest.main()
