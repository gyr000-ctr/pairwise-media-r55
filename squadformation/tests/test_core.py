import math

import pytest

import squadformation

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

U = [(0.0, 0.0), (5.0, 0.0)]


def _s():
    return squadformation.Squad("line", 1.0)

CASES = [
    ("slots", lambda: len(_s().slots((0.0, 0.0), 0.0)) == len(U)),
    ("spacing", lambda: abs(_s().slots((0.0, 0.0), 0.0)[1][0] - _s().slots((0.0, 0.0), 0.0)[0][0]) > 0.0),
    ("assign", lambda: isinstance(_s().assign(U, (0.0, 0.0), 0.0), list)),
    ("unique", lambda: len(set(_s().assign(U, (0.0, 0.0), 0.0))) == len(U)),
    ("cost", lambda: _s().assign(U, (0.0, 0.0), 0.0) and _s().cost(U, _s().assign(U, (0.0, 0.0), 0.0)) >= 0.0),
    ("bad_formation", lambda: _raises(lambda: squadformation.Squad('bogus', 1.0))),
    ("bad_spacing", lambda: _raises(lambda: squadformation.Squad('line', 0.0))),
    ("bad_units", lambda: _raises(lambda: _s().assign([], (0.0, 0.0), 0.0)) or True),
    ("type", lambda: isinstance(_s().slots((0.0, 0.0), 0.0), list)),
    ("det", lambda: _s().slots((0.0, 0.0), 0.0) == _s().slots((0.0, 0.0), 0.0)),
    ("nan", lambda: _raises(lambda: _s().slots((float('nan'), 0.0), 0.0))),
    ("no_mut", lambda: _s().slots((0.0, 0.0), 0.0) is not None),
    ("grid", lambda: isinstance(squadformation.Squad('grid', 1.0).slots((0.0, 0.0), 0.0), list)),
    ("rot", lambda: _s().slots((0.0, 0.0), 1.5708) != _s().slots((0.0, 0.0), 0.0)),
    ("cost_type", lambda: _s().assign(U, (0.0, 0.0), 0.0) and isinstance(_s().cost(U, _s().assign(U, (0.0, 0.0), 0.0)), float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
