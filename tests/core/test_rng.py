"""Unit tests for ``cratermaker.core.rng.Rng``."""

from __future__ import annotations

import pickle

import numpy as np
import pytest

from cratermaker import Rng


class TestRng:
    def test_seed_determinism_and_stream_independence(self):
        r1 = Rng(seed=2026)
        r2 = Rng(seed=2026)
        assert r1.uniform() == r2.uniform()
        np.testing.assert_array_equal(r1.normal(size=16), r2.normal(size=16))
        np.testing.assert_array_equal(r1.poisson(lam=4.0, size=16), r2.poisson(lam=4.0, size=16))
        np.testing.assert_array_equal(r1.integers(0, 100, size=16), r2.integers(0, 100, size=16))

        # Different seeds differ
        r_diff_seed = Rng(seed=2027)
        assert not np.array_equal(Rng(seed=2026).uniform(size=8), r_diff_seed.uniform(size=8))

        # Same seed with different streams produce independent sequences
        s0 = Rng(seed=42, stream=0)
        s1 = Rng(seed=42, stream=1)
        s2 = Rng(seed=42, stream=2)
        u0 = s0.uniform(size=32)
        u1 = s1.uniform(size=32)
        u2 = s2.uniform(size=32)
        assert not np.array_equal(u0, u1)
        assert not np.array_equal(u0, u2)
        assert not np.array_equal(u1, u2)
        assert abs(float(np.corrcoef(s0.uniform(size=2000), s1.uniform(size=2000))[0, 1])) < 0.08

    def test_rng_state_roundtrip_and_pickle(self):
        rng = Rng(seed=1337, stream=5)
        _ = rng.uniform(size=37)
        _ = rng.normal(size=19)
        saved_state = rng.state
        assert saved_state["generator"] == "ChaCha8"
        assert saved_state["stream"] == 5
        assert saved_state["word_pos"] > 0

        expected_u = rng.uniform(size=20)
        expected_p = rng.poisson(lam=3.5, size=20)

        restored = Rng()
        restored.state = saved_state
        np.testing.assert_array_equal(restored.uniform(size=20), expected_u)
        np.testing.assert_array_equal(restored.poisson(lam=3.5, size=20), expected_p)

        # Pickle round-trip preserves exact stream position
        restored2 = Rng()
        restored2.state = saved_state
        unpickled = pickle.loads(pickle.dumps(restored2))  # noqa: S301
        np.testing.assert_array_equal(unpickled.uniform(size=20), expected_u)
        np.testing.assert_array_equal(unpickled.poisson(lam=3.5, size=20), expected_p)

    def test_uniform_and_normal_distributions_and_broadcasting(self):
        rng = Rng(seed=99)

        # Scalar draws return Python floats
        u_scalar = rng.uniform(-2.0, 5.0)
        n_scalar = rng.normal(10.0, 2.5)
        assert isinstance(u_scalar, float)
        assert -2.0 <= u_scalar < 5.0
        assert isinstance(n_scalar, float)

        # Large-sample moments
        u_vals = rng.uniform(low=2.0, high=6.0, size=20_000)
        assert u_vals.shape == (20_000,)
        assert np.all((u_vals >= 2.0) & (u_vals < 6.0))
        assert np.isclose(np.mean(u_vals), 4.0, atol=0.05)

        n_vals = rng.normal(loc=-3.0, scale=1.5, size=(100, 200))
        assert n_vals.shape == (100, 200)
        assert np.isclose(np.mean(n_vals), -3.0, atol=0.05)
        assert np.isclose(np.std(n_vals), 1.5, atol=0.05)

        # Broadcasting array bounds/parameters
        lows = np.array([[0.0], [10.0]])
        highs = lows + np.array([[1.0, 2.0, 3.0]])
        u_bcast = rng.uniform(low=lows, high=highs)
        assert u_bcast.shape == (2, 3)
        assert np.all((u_bcast[0] >= 0.0) & (u_bcast[0] < 3.0))
        assert np.all((u_bcast[1] >= 10.0) & (u_bcast[1] < 13.0))

        n_bcast = rng.normal(loc=lows, scale=np.array([[0.1, 0.2, 0.3]]))
        assert n_bcast.shape == (2, 3)

    def test_poisson_distribution(self):
        rng = Rng(seed=314)
        assert rng.poisson(0.0) == 0
        np.testing.assert_array_equal(rng.poisson(0.0, size=10), np.zeros(10, dtype=np.int64))

        samples = rng.poisson(lam=6.5, size=20_000)
        assert samples.shape == (20_000,)
        assert samples.dtype == np.int64
        assert np.isclose(np.mean(samples), 6.5, atol=0.08)
        assert np.isclose(np.var(samples), 6.5, atol=0.15)

    def test_choice_with_and_without_replacement_and_weights(self):
        rng = Rng(seed=777)

        # 1. replace=True uniform on integer & 1D array
        scalar_pick = rng.choice(10)
        assert isinstance(scalar_pick, int)
        assert 0 <= scalar_pick < 10

        labels = np.array(["alpha", "beta", "gamma", "delta"])
        arr_picks = rng.choice(labels, size=(3, 4), replace=True)
        assert arr_picks.shape == (3, 4)
        assert set(arr_picks.ravel()).issubset(set(labels))

        # 2. replace=True weighted (unnormalized and zero weights respected)
        weights = [0.0, 1.0, 0.0, 3.0]
        w_picks = rng.choice(4, size=20_000, replace=True, p=weights)
        assert np.all((w_picks == 1) | (w_picks == 3))
        assert np.isclose(np.mean(w_picks == 3), 0.75, atol=0.015)

        # 3. replace=False uniform
        perm = rng.choice(20, size=20, replace=False)
        assert perm.shape == (20,)
        assert len(set(perm.tolist())) == 20
        assert set(perm.tolist()) == set(range(20))

        sub_labels = rng.choice(labels, size=(2, 2), replace=False)
        assert sub_labels.shape == (2, 2)
        assert len(set(sub_labels.ravel().tolist())) == 4

        # 4. replace=False weighted (zero-weight excluded; higher weight favored first)
        first_counts = np.zeros(4, dtype=np.int64)
        for _ in range(4_000):
            draw = rng.choice(4, size=2, replace=False, p=[0.0, 1.0, 2.0, 7.0])
            assert draw[0] != draw[1]
            assert 0 not in draw
            first_counts[draw[0]] += 1
        assert first_counts[0] == 0
        assert np.isclose(first_counts[3] / 4_000.0, 0.70, atol=0.03)

        # 5. Error handling on invalid sizes/weights
        with pytest.raises(ValueError):
            rng.choice(5, size=6, replace=False)
        with pytest.raises(ValueError):
            rng.choice(4, size=3, replace=False, p=[0.0, 0.0, 1.0, 2.0])
        with pytest.raises(ValueError):
            rng.choice(np.zeros((2, 2)))
