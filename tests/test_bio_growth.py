import numpy as np
import pytest

from bio_growth.models import (
    chemostat_curve,
    mu_haldane,
    mu_monod,
    simulate_batch,
    simulate_fed_batch,
)


def test_monod_yield_mass_conservation():
    t = np.linspace(0.0, 20.0, 80)
    res = simulate_batch(t, x0=0.5, s0=10.0, mu_max=0.4, ks=1.0, y_xs=0.5)
    delta_x = res["X"][-1] - res["X"][0]
    delta_s = res["S"][0] - res["S"][-1]
    assert delta_x / delta_s == pytest.approx(0.5, rel=1e-4)


def test_haldane_inhibition_slower_at_high_substrate():
    assert mu_haldane(20.0, 0.45, 1.2, 10.0) < mu_monod(20.0, 0.45, 1.2)


def test_chemostat_d_opt_matches_analytical():
    d = np.linspace(0.01, 0.44, 500)
    c = chemostat_curve(d, s_in=20.0, mu_max=0.45, ks=1.2, y_xs=0.5)
    d_num = float(d[np.argmax(c["DX"])])
    assert d_num == pytest.approx(float(c["D_opt"][0]), abs=0.005)


def test_fed_batch_respects_v_max():
    t = np.linspace(0.0, 30.0, 100)
    res = simulate_fed_batch(t, 2.0, 0.5, 5.0, 80.0, 0.2, 0.45, 1.2, 0.48, 5.0)
    assert res["V"][-1] == pytest.approx(5.0, abs=0.05)
    assert res["X"][-1] * res["V"][-1] > 1.0
