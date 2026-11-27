import math

import pytest

import damagetype

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

R = {"fire": 0.5, "ice": 0.0}


def _d():
    return damagetype.DamageType(R, 2.0)

CASES = [
    ("fire", lambda: abs(_d().mitigate(100.0, 'fire', 0.0) - 50.0) < 1e-9),
    ("ice", lambda: abs(_d().mitigate(100.0, 'ice', 0.0) - 100.0) < 1e-9),
    ("pen", lambda: _d().mitigate(100.0, 'fire', 0.5) > 50.0),
    ("immune", lambda: abs(_d().mitigate(100.0, 'fire', 1.0) - 100.0) < 1e-9),
    ("split", lambda: _d().split({'fire': 50.0, 'ice': 50.0}, 0.0) >= 0.0),
    ("split_sum", lambda: abs(_d().split({'fire': 100.0}, 0.0) - _d().mitigate(100.0, 'fire', 0.0)) < 1e-9),
    ("bad_resist", lambda: _raises(lambda: damagetype.DamageType({'fire': 1.5}, 2.0))),
    ("bad_kind", lambda: _raises(lambda: _d().mitigate(100.0, 'zz', 0.0))),
    ("bad_pen", lambda: _raises(lambda: _d().mitigate(100.0, 'fire', -0.1))),
    ("type", lambda: isinstance(_d().mitigate(100.0, 'fire', 0.0), float)),
    ("det", lambda: _d().mitigate(100.0, 'fire', 0.0) == _d().mitigate(100.0, 'fire', 0.0)),
    ("nan", lambda: _raises(lambda: _d().mitigate(float('nan'), 'fire', 0.0))),
    ("no_mut", lambda: _d().mitigate(10.0, 'ice', 0.0) is not None),
    ("split_type", lambda: isinstance(_d().split({'fire': 10.0}, 0.0), float)),
    ("cap", lambda: _d().mitigate(100.0, 'ice', 0.0) <= 200.0 + 1e-9),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
