"""patrolai 约束测试：覆盖题面的每一条硬性要求。"""

import itertools
import math
import random
import time

import pytest

import patrolai
from patrolai import PatrolAi


def _brute_length(points):
    n = len(points)

    def length(order):
        total = 0.0
        for i in range(n - 1):
            a, b = points[order[i]], points[order[i + 1]]
            total += math.hypot(a[0] - b[0], a[1] - b[1])
        a, b = points[order[-1]], points[order[0]]
        return total + math.hypot(a[0] - b[0], a[1] - b[1])

    if n <= 2:
        return length(list(range(n)))
    return min(length((0,) + tail)
               for tail in itertools.permutations(range(1, n)))


# ---------------------------------------------------------------------------
# 回路质量
# ---------------------------------------------------------------------------
def test_tour_matches_brute_force_for_small_sets():
    random.seed(1)
    for n in range(2, 6):
        for _ in range(15):
            pts = [(random.uniform(-100, 100), random.uniform(-100, 100))
                   for _ in range(n)]
            agent = PatrolAi(pts, "loop", 0.0)
            assert abs(agent.loop_length() - _brute_length(pts)) <= 1e-9


def test_tour_within_five_percent_of_brute_force():
    random.seed(2)
    for n in range(3, 9):
        for _ in range(10):
            pts = [(random.uniform(-100, 100), random.uniform(-100, 100))
                   for _ in range(n)]
            agent = PatrolAi(pts, "loop", 0.0)
            best = _brute_length(pts)
            assert agent.loop_length() <= best * 1.05 + 1e-9


def test_route_is_a_permutation_of_waypoints():
    random.seed(3)
    for n in (1, 2, 3, 8, 12, 40, 200):
        pts = [(random.uniform(-50, 50), random.uniform(-50, 50))
               for _ in range(n)]
        assert sorted(PatrolAi(pts, "loop", 0.0).route()) == list(range(n))


# ---------------------------------------------------------------------------
# 两种模式的位置解析式
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("mode", ["loop", "pingpong"])
@pytest.mark.parametrize("wait", [0.0, 0.75])
def test_step_matches_analytic_formula(mode, wait):
    pts = [(0.0, 0.0), (5.0, 0.0), (5.0, 5.0), (0.0, 5.0), (2.5, 9.0)]
    analytic = PatrolAi(pts, mode, wait)
    simulated = PatrolAi(pts, mode, wait)
    elapsed = 0.0
    for k in range(1, 300):
        elapsed += 0.011 * k
        pos = simulated.step(0.011 * k)
        ref = analytic.position_at(elapsed)
        assert abs(pos[0] - ref[0]) <= 1e-9
        assert abs(pos[1] - ref[1]) <= 1e-9
        assert simulated.index() == analytic.index_at(elapsed)


@pytest.mark.parametrize("mode", ["loop", "pingpong"])
def test_cycle_time_is_closed_form(mode):
    pts = [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0)]
    wait = 1.5
    agent = PatrolAi(pts, mode, wait)
    n = len(pts)
    if mode == "loop":
        expected = agent.loop_length() + n * wait
    else:
        expected = 2 * agent.open_length() + 2 * (n - 1) * wait
    assert abs(agent.cycle_time() - expected) <= 1e-9


def test_arrival_uses_remaining_distance_threshold_and_never_overshoots():
    eps = patrolai.ARRIVAL_EPS
    # 剩余距离略小于阈值（留出浮点表示余量）时应吸附到路点。
    agent = PatrolAi([(0.0, 0.0), (10.0, 0.0)], "loop", 0.0)
    assert agent.step(10.0 - eps / 2) == (10.0, 0.0)
    # 剩余距离明显大于阈值时不吸附，且不越过路点。
    agent = PatrolAi([(0.0, 0.0), (10.0, 0.0)], "loop", 0.0)
    pos = agent.step(10.0 - 100 * eps)
    assert 9.0 < pos[0] < 10.0
    agent = PatrolAi([(0.0, 0.0), (10.0, 0.0)], "loop", 0.0)
    assert agent.step(9.0) == (9.0, 0.0)
    random.seed(4)
    agent = PatrolAi([(0.0, 0.0), (10.0, 0.0)], "pingpong", 0.0)
    for _ in range(2000):
        x, y = agent.step(random.uniform(1e-6, 0.7))
        assert -1e-12 <= x <= 10.0 + 1e-12 and abs(y) <= 1e-12


def test_waiting_duration_matches_closed_form():
    agent = PatrolAi([(0.0, 0.0), (10.0, 0.0)], "loop", 2.5)
    assert agent.position_at(10.0) == (10.0, 0.0)
    assert agent.position_at(12.4999) == (10.0, 0.0)  # 仍在等待
    # 等待结束的瞬间继续前进（离开路点）
    assert agent.position_at(12.5 + 1e-9)[0] < 10.0


# ---------------------------------------------------------------------------
# 目标丢失恢复
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("mode", ["loop", "pingpong"])
def test_recovery_reaches_nearest_waypoint_within_one_step(mode):
    random.seed(5)
    pts = [(random.uniform(-10, 10), random.uniform(-10, 10))
           for _ in range(6)]
    agent = PatrolAi(pts, mode, 0.25)
    agent.step(0.3)
    target = agent.lose_target()
    nearest = min(range(len(pts)),
                  key=lambda i: math.hypot(agent.position()[0] - pts[i][0],
                                           agent.position()[1] - pts[i][1]))
    assert target == nearest
    step = 0.05
    for _ in range(10000):
        if agent.position() == pts[target]:
            break
        agent.step(step)
    assert agent.position() == pts[target]


def test_return_to_nearest_is_immediate():
    pts = [(0.0, 0.0), (10.0, 0.0), (0.0, 10.0)]
    agent = PatrolAi(pts, "loop", 0.0)
    agent.step(3.0)
    target = agent.return_to_nearest()
    assert agent.position() == pts[target]
    assert agent.nearest_distance() <= 1e-12


# ---------------------------------------------------------------------------
# 性能与报错
# ---------------------------------------------------------------------------
def test_hundred_thousand_updates_within_400ms():
    pts = [(10 * math.cos(2 * math.pi * i / 8),
            10 * math.sin(2 * math.pi * i / 8)) for i in range(8)]
    agent = PatrolAi(pts, "loop", 0.3)
    start = time.perf_counter()
    for _ in range(100000):
        agent.step(0.01)
    assert time.perf_counter() - start <= 0.4


def test_invalid_waypoints_and_errors_are_distinguishable():
    def raises(fn, exc):
        try:
            fn()
        except exc:
            return True
        return False

    assert raises(lambda: PatrolAi([], "loop", 0.0),
                  patrolai.InvalidWaypointError)
    assert raises(lambda: PatrolAi([(0.0, 0.0), (1.0,)], "loop", 0.0),
                  patrolai.InvalidWaypointError)
    assert raises(lambda: PatrolAi([(float("nan"), 0.0)], "loop", 0.0),
                  patrolai.InvalidWaypointError)
    assert raises(lambda: PatrolAi("ab", "loop", 0.0),
                  patrolai.InvalidWaypointError)
    assert raises(lambda: PatrolAi([(0.0, 0.0)], "bogus", 0.0),
                  patrolai.InvalidModeError)
    assert raises(lambda: PatrolAi([(0.0, 0.0)], "loop", -1.0),
                  patrolai.InvalidParameterError)
    for exc in (patrolai.InvalidWaypointError, patrolai.InvalidModeError,
                patrolai.InvalidParameterError):
        assert issubclass(exc, ValueError)


# ---------------------------------------------------------------------------
# 确定性与不可变
# ---------------------------------------------------------------------------
def test_deterministic_and_inputs_not_mutated():
    pts = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0)]
    a = PatrolAi(pts, "loop", 0.2)
    b = PatrolAi(pts, "loop", 0.2)
    for _ in range(20):
        assert a.step(0.37) == b.step(0.37)
    pts.append((9.0, 9.0))
    assert len(a.waypoints) == 3
    route = a.route()
    route.append(42)
    assert len(a.route()) == 3
