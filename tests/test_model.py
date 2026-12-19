# FCET-eSpinLab: electrospinning simulation
# SPDX-License-Identifier: MIT
"""Automatic checks of the model. Run from the repository root with:  python -m pytest"""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from model import GRESKE, PREDLOSCI, Mlaz, napravi, novo_otapalo  # noqa: E402,F401
from model import mlaz as M  # noqa: E402
from rsm import DATASETS, QuadraticRSM  # noqa: E402

PCL = "pcl_12_mravlja_octena"


def test_all_system_files_load():
    assert GRESKE == {} or not GRESKE
    assert len(PREDLOSCI) >= 5


@pytest.mark.parametrize("naziv", list(PREDLOSCI))
def test_every_system_gives_physical_values(naziv):
    s = napravi(naziv)
    assert 1.0 < s.kriticni_napon_kV() < 30.0
    assert s.struja_A() > 0
    assert np.all(np.isfinite(s.parametri()))


def test_critical_voltage_follows_needle_diameter():
    u = [napravi(PCL, igla_G=g).kriticni_napon_kV() for g in (8, 21, 30)]
    assert u[0] > u[1] > u[2]                       # a thicker needle needs a higher voltage
    assert u[1] == pytest.approx(6.06, abs=0.1)     # value quoted in README


def test_no_jet_below_critical_voltage():
    assert not napravi(PCL, napon_kV=3.0).ima_mlaz
    assert napravi(PCL, napon_kV=16.8).ima_mlaz


def test_jet_reaches_collector_and_is_reproducible():
    def racun():
        s = napravi(PCL, napon_kV=16.8, udaljenost_cm=13.0, protok_uL_min=14.0)
        m = Mlaz(s.parametri())
        while m.t < 0.03:
            m.napreduj(1e-3, 200_000)
        d = m.depozit()
        return M.statistika_depozita(d[len(d) // 4:]), len(d)

    st, n = racun()
    assert n > 50
    assert 100 < st["promjer_niti_nm"] < 5000        # fiber diameter in a realistic range
    assert 0.5 < st["promjer_sloja_cm"] < 30
    assert 0.5 < st["brzina_m_s"] < 100
    st2, n2 = racun()                                # fixed seed: the same result every time
    assert n2 == n
    assert st2["promjer_niti_nm"] == pytest.approx(st["promjer_niti_nm"], rel=1e-9)


@pytest.mark.parametrize("key", list(DATASETS))
def test_rsm_fits_every_data_set(key):
    ds = DATASETS[key]
    df = ds.load()
    for odziv in ds.odzivi:
        m = QuadraticRSM(list(ds.faktori), odziv).fit(df)
        assert 0.0 <= m.r2 <= 1.0
        assert m.r2_adj <= m.r2
        assert np.allclose(m.predict(df[list(ds.faktori)].to_numpy(float)) + m.reziduali, m.y)


def test_rsm_pcl_matches_reported_equation():
    ds = DATASETS["pcl"]
    m = QuadraticRSM(list(ds.faktori), "sirina_cm").fit(ds.load())
    assert m.r2 == pytest.approx(0.851, abs=1e-3)
    assert m.beta[0] == pytest.approx(18.21, abs=0.01)   # intercept of the coded equation
    assert m.beta[1] == pytest.approx(5.125, abs=0.005)  # voltage


def test_rsm_recovers_known_quadratic():
    import pandas as pd
    g = np.random.default_rng(0)
    X = g.uniform(-1, 1, size=(40, 2))
    X[:4] = [[-1, -1], [1, 1], [-1, 1], [1, -1]]
    y = 3 + 2 * X[:, 0] - X[:, 1] + 0.5 * X[:, 0] * X[:, 1] + 1.5 * X[:, 0] ** 2
    m = QuadraticRSM(["a", "b"], "y").fit(pd.DataFrame({"a": X[:, 0], "b": X[:, 1], "y": y}))
    assert m.r2 == pytest.approx(1.0, abs=1e-9)
    assert m.predict(np.array([[0.3, -0.2]]))[0] == pytest.approx(3 + 0.6 + 0.2 - 0.03 + 0.135, abs=1e-8)
