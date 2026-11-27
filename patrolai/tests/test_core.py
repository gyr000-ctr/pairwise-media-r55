import math

import pytest

import patrolai

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

W = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]


def _p():
    return patrolai.PatrolAi(W, "loop", 0.0)

CASES = [
    ("index0", lambda: _p().index() == 0),
    ("step", lambda: isinstance(_p().step(1.0), tuple)),
    ("position", lambda: isinstance(_p().position(), tuple)),
    ("advance", lambda: (lambda a: (a.step(2.0), a.index())[1] >= 0)(_p())),
    ("loop", lambda: isinstance(patrolai.PatrolAi(W, 'loop', 0.0).step(100.0), tuple)),
    ("pingpong", lambda: isinstance(patrolai.PatrolAi(W, 'pingpong', 0.0).step(100.0), tuple)),
    ("bad_mode", lambda: _raises(lambda: patrolai.PatrolAi(W, 'bogus', 0.0))),
    ("bad_waypoints", lambda: _raises(lambda: patrolai.PatrolAi([], 'loop', 0.0))),
    ("bad_wait", lambda: _raises(lambda: patrolai.PatrolAi(W, 'loop', -1.0))),
    ("bad_dt", lambda: _raises(lambda: _p().step(0.0))),
    ("type", lambda: isinstance(_p().step(0.5), tuple)),
    ("det", lambda: _p().step(0.5) == _p().step(0.5)),
    ("nan", lambda: _raises(lambda: _p().step(float('nan')))),
    ("no_mut", lambda: _p().step(0.5) is not None),
    ("index_type", lambda: isinstance(_p().index(), int)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
