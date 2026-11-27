import math

import pytest

import respawnwave

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

def _r():
    return respawnwave.RespawnWave(1.0, 3, 5, 1)

CASES = [
    ("schedule", lambda: len(_r().schedule(4)) == 4),
    ("spacing", lambda: abs(_r().schedule(4)[1] - _r().schedule(4)[0] - 1.0) < 1e-9),
    ("count", lambda: _r().count(0) <= 5),
    ("monotone", lambda: all(a < b for a, b in zip(_r().schedule(4), _r().schedule(4)[1:]))),
    ("det", lambda: _r().schedule(3) == _r().schedule(3)),
    ("seed_diff", lambda: _r().schedule(3) != respawnwave.RespawnWave(1.0, 3, 5, 2).schedule(3)),
    ("bad_interval", lambda: _raises(lambda: respawnwave.RespawnWave(0.0, 3, 5, 1))),
    ("bad_per_wave", lambda: _raises(lambda: respawnwave.RespawnWave(1.0, 0, 5, 1))),
    ("bad_cap", lambda: _raises(lambda: respawnwave.RespawnWave(1.0, 3, 0, 1))),
    ("bad_n", lambda: _raises(lambda: _r().schedule(0))),
    ("type", lambda: isinstance(_r().schedule(3), list)),
    ("float_first", lambda: isinstance(_r().schedule(2)[0], float)),
    ("nan", lambda: _raises(lambda: _r().count(float('nan')))),
    ("no_mut", lambda: _r().schedule(2) is not None),
    ("count_type", lambda: isinstance(_r().count(0), int)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
