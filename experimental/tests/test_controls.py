from pathlib import Path
import tempfile
import unittest
import numpy as np
from physics_es.comparators import random_search
from physics_es.controller import Decision, decide
from physics_es.fitness import Score
from physics_es.es import TorchParameters


class ControlTests(unittest.TestCase):
    def test_shadow_mode(self):
        with tempfile.TemporaryDirectory() as tmp:
            action = decide({'split': 'validation', 'remaining_gpu_hours': 1},
                            lambda state: Decision('full', .9),
                            {'actions': {'cheap': {'gpu_hours': .1}, 'full': {'gpu_hours': 1}},
                             'fallback': 'cheap', 'minimum_confidence': .8, 'shadow': True},
                            Path(tmp) / 'trace.json')
            self.assertEqual(action, 'cheap')

    def test_controller_service_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            def failed(state):
                raise RuntimeError('service unavailable')
            action = decide({'split': 'fitness', 'remaining_gpu_hours': 1}, failed,
                            {'actions': {'stop': {'gpu_hours': 0}}, 'fallback': 'stop',
                             'minimum_confidence': .8, 'shadow': False}, Path(tmp) / 'trace.json')
            self.assertEqual(action, 'stop')

    def test_controller_test_access(self):
        with self.assertRaises(ValueError):
            decide({'split': 'test'}, lambda s: Decision('stop', 1), {}, Path('unused'))

    def test_random_search_hard_gate(self):
        with tempfile.TemporaryDirectory() as tmp:
            r = random_search(lambda x, seed: Score(-10., False), 2,
                              {'candidates': 4, 'scale': .1, 'wall_seconds': 1, 'seed': 1,
                               'evaluation_seed': 2}, Path(tmp) / 'search')
            self.assertIsNone(r['score'])
            self.assertEqual(r['center'], [0., 0.])

    def test_torch_mask_does_not_change_other_parameters(self):
        try:
            import torch
        except ImportError:
            self.skipTest('Optional torch dependency is absent')
        model = torch.nn.Linear(3, 2).double()
        bias = model.bias.detach().clone()
        mask = TorchParameters(model, ['weight'])
        mask.assign(mask.base + 1)
        np.testing.assert_allclose(model.weight.detach().numpy().ravel(), mask.base + 1)
        self.assertTrue(torch.equal(bias, model.bias))
        mask.assign(mask.base)
        np.testing.assert_array_equal(model.weight.detach().numpy().ravel(), mask.base)


if __name__ == '__main__':
    unittest.main()
