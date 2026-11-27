import math

import pytest

import navmeshgrid

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

P = [[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]]


def _n():
    return navmeshgrid.NavMesh(P)

CASES = [
    ("contains", lambda: _n().contains(0, (0.5, 0.5)) is True),
    ("outside", lambda: _n().contains(0, (5.0, 5.0)) is False),
    ("closest", lambda: len(_n().closest((5.0, 0.5))) == 2),
    ("closest_on_edge", lambda: abs(_n().closest((5.0, 0.5))[0] - 1.0) < 1e-9),
    ("portal", lambda: isinstance(_n().portal(0, 0), tuple)),
    ("bad_polys", lambda: _raises(lambda: navmeshgrid.NavMesh([]))),
    ("bad_index", lambda: _raises(lambda: _n().contains(9, (0.5, 0.5)))),
    ("bad_poly_pts", lambda: _raises(lambda: navmeshgrid.NavMesh([[(0.0, 0.0), (1.0, 0.0)]]))),
    ("type", lambda: isinstance(_n().contains(0, (0.5, 0.5)), bool)),
    ("det", lambda: _n().closest((0.5, 0.5)) == _n().closest((0.5, 0.5))),
    ("nan", lambda: _raises(lambda: _n().closest((float('nan'), 0.0)))),
    ("no_mut", lambda: _n().closest((0.2, 0.2)) is not None),
    ("closest_type", lambda: isinstance(_n().closest((0.2, 0.2)), tuple)),
    ("inside_closest", lambda: abs(_n().closest((0.5, 0.5))[0] - 0.5) < 1e-9),
    ("portal_type", lambda: isinstance(_n().portal(0, 0), tuple)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
