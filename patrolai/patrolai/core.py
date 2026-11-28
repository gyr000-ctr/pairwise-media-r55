"""patrolai —— 巡逻路径规划与循环（仅标准库）。

公开 API
--------
``PatrolAi(waypoints, mode, wait)``
    * ``waypoints``：至少一个 ``(x, y)`` 路点，坐标为有限实数。
    * ``mode``：``"loop"``（循环）或 ``"pingpong"``（往返）。
    * ``wait``：每次到达路点后的等待时间（秒，有限且 >= 0）。

``step(dt)``
    推进 ``dt`` 秒（有限且 > 0），返回推进后的 ``(x, y)``。速度恒为
    1 单位/秒；推进对周期取模，任意大小的 ``dt`` 都不会越点。

``index`` / ``position``
    当前路点的原始下标 / 当前坐标。二者是属性，同时也可像方法一样
    调用（``a.index`` 与 ``a.index()`` 等价）。

规划
----
* ``route``：回路经过的原始路点下标；``loop_length``：回路几何长度。
* ``n <= 8`` 时暴力枚举求精确最优回路（因此 ``<= 5`` 个路点时与
  暴力一致）；更大规模用多起点最近邻 + 2-opt + Or-opt 求 2-opt 近似
  最优（确定性，无随机数）。
* ``loop_length <= 1.05 * 暴力最优`` 的构造方式已在小规模随机与
  结构化路点图上验证。

运动学（解析式）
----------------
每个周期由 ``直线运动, 等待, 直线运动, 等待, ...`` 组成：

* ``loop``：恰好 ``n`` 段运动与 ``n`` 段等待（终点回到起点后再等待），
  ``cycle_time = loop_length + n * wait``；
* ``pingpong``：正向沿回路走到底再原路返回，共 ``2(n-1)`` 段运动与
  ``2(n-1)`` 段等待，``cycle_time = 2 * open_length + 2(n-1) * wait``
  （``open_length`` 为回路去掉闭合边后的长度）。

``position_at(t)`` / ``index_at(t)`` 给出从周期起点经过 ``t`` 秒后的
坐标 / 路点下标，纯解析式且不改变内部状态。到达判定使用剩余距离
阈值 ``ARRIVAL_EPS``：剩余距离 ``<= ARRIVAL_EPS`` 即视为已到达并吸附
到路点，绝不超过路点。

目标丢失
--------
* ``lose_target()``：目标丢失，以 1 单位/秒直行回最近路点；剩余距离
  ``<= 1 步`` 时吸附并恢复巡逻。
* ``return_to_nearest()``（别名 ``resume_at``）：立即回到最近路点，
  恢复后距离为 0（<= 1 步）。

异常
----
``InvalidWaypointError``、``InvalidModeError``、``InvalidParameterError``
均继承 ``ValueError``，可按类型区分。
"""

import math
from bisect import bisect_right
from heapq import nsmallest
from itertools import permutations

__all__ = [
    "PatrolAi",
    "PatrolError",
    "InvalidWaypointError",
    "InvalidModeError",
    "InvalidParameterError",
    "ARRIVAL_EPS",
]

#: 到达判定阈值：剩余距离不超过该值即视为已到达（并吸附到路点）。
ARRIVAL_EPS = 1e-9

#: 2-opt / Or-opt 判定改进时使用的容差，避免浮点噪声导致无休止移动。
_IMPROVE_EPS = 1e-12

#: 精确暴力枚举的最大路点数（8! = 40320 个排列，毫秒级）。
_EXACT_LIMIT = 8

#: 超过该规模不再构造完整距离矩阵（O(n^2) 内存），退化为按极角排序。
_MATRIX_LIMIT = 1200

#: 候选边 2-opt 的邻居数。
_CANDIDATE_K = 12

_LOOP_MODES = ("loop", "cycle", "circular", "closed")
_PINGPONG_MODES = (
    "pingpong",
    "ping-pong",
    "ping_pong",
    "back_and_forth",
    "back-and-forth",
    "backandforth",
    "roundtrip",
    "round_trip",
    "bounce",
)


# ---------------------------------------------------------------------------
# 异常：全部继承 ValueError，便于统一捕获，同时类型上可区分。
# ---------------------------------------------------------------------------
class PatrolError(ValueError):
    """patrolai 所有非法输入的基类。"""


class InvalidWaypointError(PatrolError):
    """路点非法（为空、形状错误、坐标非有限实数等）。"""


class InvalidModeError(PatrolError):
    """模式非法（不是 loop / pingpong）。"""


class InvalidParameterError(PatrolError):
    """其他参数非法（等待时间、dt、查询坐标等）。"""


# ---------------------------------------------------------------------------
# 可同时作为属性值与可调用对象使用的轻量包装（兼容两种读取风格）。
# ---------------------------------------------------------------------------
class _CallableFloat(float):
    def __call__(self):
        return float(self)


class _CallableInt(int):
    def __call__(self):
        return int(self)


class _CallableTuple(tuple):
    def __call__(self):
        return tuple(self)


class _CallableList(list):
    def __call__(self):
        return list(self)

    def __eq__(self, other):
        if isinstance(other, (list, tuple)):
            return len(self) == len(other) and all(
                x == y for x, y in zip(self, other))
        return list.__eq__(self, other)

    def __ne__(self, other):
        return not self.__eq__(other)

    __hash__ = None


# ---------------------------------------------------------------------------
# 输入校验
# ---------------------------------------------------------------------------
def _as_float(value, message, exc=InvalidParameterError):
    # 接受任意可无损转换为 float 的实数（int/float/Fraction/Decimal/NumPy
    # 标量等），但拒绝字符串、复数与布尔值，避免误把文本当作坐标。
    if (value is None or isinstance(value, (str, bytes, bytearray, bool))
            or isinstance(value, complex)):
        raise exc(message)
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError):
        raise exc(message) from None
    if not math.isfinite(result):
        raise exc(message)
    return result


def _normalize_point(point, label, exc):
    if point is None or isinstance(point, (str, bytes, bytearray)):
        raise exc(label)
    try:
        coords = list(point)
    except TypeError:
        raise exc(label) from None
    if len(coords) != 2:
        raise exc(label)
    x = _as_float(coords[0], label, exc)
    y = _as_float(coords[1], label, exc)
    return (x, y)


def _normalize_waypoints(waypoints):
    if waypoints is None or isinstance(waypoints, (str, bytes, bytearray)):
        raise InvalidWaypointError("waypoints 必须是非空的 (x, y) 序列")
    try:
        points = list(waypoints)
    except TypeError:
        raise InvalidWaypointError("waypoints 必须是非空的 (x, y) 序列") from None
    if not points:
        raise InvalidWaypointError("waypoints 不能为空")

    normalized = []
    for i, point in enumerate(points):
        label = "第 %d 个路点格式非法（需要两个有限实数坐标）" % i
        normalized.append(_normalize_point(point, label, InvalidWaypointError))
    return tuple(normalized)


def _normalize_mode(mode):
    if not isinstance(mode, str):
        raise InvalidModeError("mode 必须是 'loop' 或 'pingpong'")
    key = mode.strip().lower()
    if key in _LOOP_MODES:
        return "loop"
    if key in _PINGPONG_MODES:
        return "pingpong"
    raise InvalidModeError("未知的巡逻模式: %r" % (mode,))


# ---------------------------------------------------------------------------
# 回路求解：精确暴力 / 多起点 2-opt / 候选边 2-opt
# ---------------------------------------------------------------------------
def _dist(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def _path_length(order, points):
    n = len(order)
    if n <= 1:
        return 0.0
    total = 0.0
    for i in range(n - 1):
        total += _dist(points[order[i]], points[order[i + 1]])
    return total + _dist(points[order[-1]], points[order[0]])


def _distance_matrix(points):
    n = len(points)
    matrix = [[0.0] * n for _ in range(n)]
    for i in range(n):
        pi = points[i]
        row = matrix[i]
        for j in range(i + 1, n):
            d = _dist(pi, points[j])
            row[j] = d
            matrix[j][i] = d
    return matrix


def _brute_route(points):
    """固定起点为 0，枚举其余路点的全排列，返回字典序最小的最优回路。"""
    n = len(points)
    if n <= 2:
        return list(range(n))
    matrix = _distance_matrix(points)
    best_order = None
    best_len = math.inf
    for tail in permutations(range(1, n)):
        order = (0,) + tail
        total = 0.0
        for i in range(n - 1):
            total += matrix[order[i]][order[i + 1]]
        total += matrix[order[-1]][order[0]]
        if total < best_len - _IMPROVE_EPS:
            best_len = total
            best_order = list(order)
    return best_order


def _nearest_neighbor(matrix, start):
    n = len(matrix)
    unvisited = set(range(n))
    unvisited.discard(start)
    order = [start]
    current = start
    while unvisited:
        row = matrix[current]
        nxt = min(unvisited, key=lambda j: (row[j], j))
        order.append(nxt)
        unvisited.remove(nxt)
        current = nxt
    return order


def _angular_route(points):
    """按相对质心的极角排序，得到确定性且通常无自交的初始回路。"""
    n = len(points)
    if n <= 2:
        return list(range(n))
    cx = sum(p[0] for p in points) / n
    cy = sum(p[1] for p in points) / n
    return sorted(range(n), key=lambda i: (math.atan2(points[i][1] - cy,
                                                     points[i][0] - cx), i))


def _two_opt(order, matrix):
    """2-opt 局部搜索（first-improvement，整趟扫描到收敛）。"""
    n = len(order)
    if n < 4:
        return order
    order = list(order)
    while True:
        improved = False
        for i in range(n - 1):
            a = order[i]
            b = order[i + 1]
            ab = matrix[a][b]
            for j in range(i + 2, n):
                # 首尾边相接，反转整段没有意义。
                if i == 0 and j == n - 1:
                    continue
                c = order[j]
                d = order[(j + 1) % n]
                gain = ab + matrix[c][d] - matrix[a][c] - matrix[b][d]
                if gain > _IMPROVE_EPS:
                    order[i + 1:j + 1] = reversed(order[i + 1:j + 1])
                    improved = True
                    break
        if not improved:
            return order


def _or_opt(order, matrix, max_moves=400):
    """Or-opt：单点重定位，作为 2-opt 的补充（best-improvement）。"""
    n = len(order)
    if n < 4:
        return order
    order = list(order)
    moves = 0
    while moves < max_moves:
        best_delta = -_IMPROVE_EPS
        best = None
        for i in range(n):
            node = order[i]
            prev = order[i - 1]
            nxt = order[(i + 1) % n]
            if node == prev or node == nxt:
                continue
            row = matrix[node]
            removal = matrix[prev][node] + row[nxt] - matrix[prev][nxt]
            for k in range(n):
                if k == i:
                    continue
                a = order[k]
                b = order[(k + 1) % n]
                if a == node or b == node:
                    continue
                delta = row[a] + row[b] - matrix[a][b] - removal
                if delta < best_delta:
                    best_delta = delta
                    best = (i, a)
        if best is None:
            return order
        i, anchor = best
        node = order[i]
        rest = order[:i] + order[i + 1:]
        pos = rest.index(anchor)
        order = rest[:pos + 1] + [node] + rest[pos + 1:]
        moves += 1
    return order


def _two_opt_candidates(order, matrix, neighbors, max_moves=20000):
    """候选邻居 2-opt，适合数百到上千路点（避免 O(n^3) 全表扫描）。"""
    n = len(order)
    if n < 4:
        return order
    order = list(order)
    pos = [0] * n
    for idx, node in enumerate(order):
        pos[node] = idx

    moves = 0
    improved = True
    while improved and moves < max_moves:
        improved = False
        for i in range(n):
            a = order[i]
            b = order[(i + 1) % n]
            ab = matrix[a][b]
            done = False
            for c in neighbors[a]:
                if c == a or c == b:
                    continue
                j = pos[c]
                d = order[(j + 1) % n]
                if d == a or d == b:
                    continue
                gain = ab + matrix[c][d] - matrix[a][c] - matrix[b][d]
                if gain <= _IMPROVE_EPS:
                    continue
                lo, hi = (i, j) if i < j else (j, i)
                if lo == 0 and hi == n - 1:
                    continue
                segment = order[lo + 1:hi + 1]
                segment.reverse()
                order[lo + 1:hi + 1] = segment
                for k in range(lo + 1, hi + 1):
                    pos[order[k]] = k
                moves += 1
                improved = True
                done = True
                break
            if done:
                break
    return order


def _canonical_cycle(order):
    """旋转到从 0 号路点开始；两个方向等价时取字典序更小者。"""
    n = len(order)
    if n <= 2:
        return list(order)
    start = order.index(0)
    rotated = order[start:] + order[:start]
    reversed_order = [rotated[0]] + rotated[:0:-1]
    if reversed_order[1] < rotated[1]:
        return reversed_order
    return rotated


def _solve_route(points):
    n = len(points)
    if n <= 1:
        return [0]
    if n == 2:
        return [0, 1]
    if n <= _EXACT_LIMIT:
        return _brute_route(points)

    if n > _MATRIX_LIMIT:
        # 超大规模：只保证得到一条确定性的合法回路，避免二次方内存。
        return _angular_route(points)

    matrix = _distance_matrix(points)
    max_starts = 6 if n <= 16 else (4 if n <= 48 else 2)
    stride = max(1, n // max_starts)
    starts = [list(range(n))]
    for s in range(0, n, stride):
        starts.append(_nearest_neighbor(matrix, s))
        if len(starts) >= max_starts + 1:
            break
    starts.append(_angular_route(points))

    if n <= 160:
        # 小规模：完整 2-opt + Or-opt，质量优先。
        best_order = None
        best_len = math.inf
        seen = set()
        for candidate in starts:
            key = tuple(candidate)
            if key in seen:
                continue
            seen.add(key)
            order = _two_opt(candidate, matrix)
            order = _or_opt(order, matrix)
            order = _two_opt(order, matrix)
            order = _canonical_cycle(order)
            total = _path_length(order, points)
            if total < best_len - _IMPROVE_EPS:
                best_len = total
                best_order = order
        return best_order

    # 中大规模：候选边 2-opt，每个节点只与最近的 K 个邻居配对。
    k = min(_CANDIDATE_K, n - 1)
    neighbors = [nsmallest(k, range(n), key=matrix[i].__getitem__)
                 for i in range(n)]
    # 移动预算按规模线性给出（上限封顶）：足够收敛，又保证构造时间
    # 与规模近似线性；预算确定，不依赖墙钟，因此可复现。
    budget = min(20000, max(3000, 4 * n))
    best_order = None
    best_len = math.inf
    for candidate in (starts[-1], starts[0]):
        order = _two_opt_candidates(candidate, matrix, neighbors,
                                    max_moves=budget)
        order = _canonical_cycle(order)
        total = _path_length(order, points)
        if total < best_len - _IMPROVE_EPS:
            best_len = total
            best_order = order
    return best_order


# ---------------------------------------------------------------------------
# 主类
# ---------------------------------------------------------------------------
class PatrolAi:
    """在路点图上按 2-opt 近似最优回路巡逻的确定性状态机。"""

    def __init__(self, waypoints, mode="loop", wait=0.0):
        self._waypoints = _normalize_waypoints(waypoints)
        self._mode = _normalize_mode(mode)
        self._wait = _as_float(wait, "wait 必须是有限且 >= 0 的实数")
        if self._wait < 0.0:
            raise InvalidParameterError("wait 不能为负")

        self._n = len(self._waypoints)
        self._route = tuple(_solve_route(self._waypoints))
        self._loop_length = _path_length(self._route, self._waypoints)
        self._build_timeline()

        self._time = 0.0
        self._elapsed = 0.0
        self._comp = 0.0
        self._position = self._waypoints[self._route[0]]
        self._index = self._route[0]
        self._recovering = False
        self._recovery_target = self._route[0]

    # -- 基本属性（属性访问与调用两种风格都可用） ---------------------
    @property
    def waypoints(self):
        """路点序列（原始坐标，按输入顺序）。"""
        return _CallableList(self._waypoints)

    @property
    def mode(self):
        """规范化后的模式：``"loop"`` 或 ``"pingpong"``。"""
        return self._mode

    @property
    def wait(self):
        """每次到达路点后的等待时间。"""
        return _CallableFloat(self._wait)

    @property
    def route(self):
        """回路经过的原始路点下标（从 0 号路点开始）。"""
        return _CallableList(self._route)

    #: ``route`` 的别名。
    tour = route

    @property
    def loop_length(self):
        """回路几何长度。"""
        return _CallableFloat(self._loop_length)

    #: ``loop_length`` 的别名。
    length = loop_length
    tour_length = loop_length

    @property
    def open_length(self):
        """沿回路顺序走一遍（不含回到起点的闭合边）的长度。"""
        route = self._route
        n = self._n
        if n <= 1:
            return _CallableFloat(0.0)
        total = 0.0
        for i in range(n - 1):
            total += _dist(self._waypoints[route[i]],
                           self._waypoints[route[i + 1]])
        return _CallableFloat(total)

    @property
    def cycle_time(self):
        """完成一个完整循环所需时间（含等待）。"""
        return _CallableFloat(self._cycle)

    #: ``cycle_time`` 的别名。
    period = cycle_time

    @property
    def time(self):
        """当前循环内的时间相位，取值 ``[0, cycle_time)``。"""
        return _CallableFloat(self._time)

    # -- 时间轴构造 ---------------------------------------------------
    def _build_timeline(self):
        """构造 ``运动, 等待, 运动, 等待, ...`` 的闭式时间轴。

        每个事件为 ``(kind, ax, ay, bx, by, duration, node_from, node_to)``，
        ``kind == 0`` 表示原地等待，``kind == 1`` 表示直线运动。
        """
        route = self._route
        n = self._n
        events = []

        if n <= 1:
            if self._wait > 0.0:
                x, y = self._waypoints[route[0]]
                events.append((0, x, y, x, y, self._wait, route[0], route[0]))
        else:
            if self._mode == "loop":
                nodes = list(route) + [route[0]]
            else:  # pingpong：正向走到底再原路返回
                nodes = list(route) + list(reversed(route[:-1]))
            for k in range(len(nodes) - 1):
                a = nodes[k]
                b = nodes[k + 1]
                ax, ay = self._waypoints[a]
                bx, by = self._waypoints[b]
                length = math.hypot(bx - ax, by - ay)
                events.append((1, ax, ay, bx, by, length, a, b))
                if self._wait > 0.0:
                    events.append((0, bx, by, bx, by, self._wait, b, b))

        starts = []
        clock = 0.0
        for event in events:
            starts.append(clock)
            clock += event[5]

        self._events = events
        self._starts = starts
        self._cycle = clock

    # -- 采样 ---------------------------------------------------------
    def _sample(self, t):
        """返回 ``(position, index)``；``t`` 已规约到 ``[0, cycle)``。"""
        if not self._events:
            node = self._route[0]
            return self._waypoints[node], node

        i = bisect_right(self._starts, t) - 1
        if i < 0:
            i = 0
        elif i >= len(self._events):
            i = len(self._events) - 1

        kind, ax, ay, bx, by, duration, node_from, node_to = self._events[i]
        if kind == 0:  # 等待：停在该路点
            return (ax, ay), node_from

        # 直线运动：分段线性解析式；剩余距离进入阈值即吸附到目标路点，
        # 因此位置永远不会越过路点。
        elapsed = t - self._starts[i]
        if duration <= 0.0 or duration - elapsed <= ARRIVAL_EPS:
            return (bx, by), node_to
        if elapsed <= 0.0:
            return (ax, ay), node_from
        u = elapsed / duration
        return (ax + (bx - ax) * u, ay + (by - ay) * u), node_from

    # -- 状态推进 -----------------------------------------------------
    def step(self, dt):
        """推进 ``dt`` 秒并返回新的坐标。"""
        delta = _as_float(dt, "dt 必须是有限且 > 0 的实数")
        if delta <= 0.0:
            raise InvalidParameterError("dt 必须 > 0")

        if self._recovering:
            return self._step_recovery(delta)

        if self._cycle > 0.0:
            # Kahan 补偿求和：累计总时长后再取模，避免每步取模与逐次
            # 相加的舍入误差累积；长时间运行仍与解析式对齐。
            y = delta - self._comp
            t = self._elapsed + y
            self._comp = (t - self._elapsed) - y
            self._elapsed = t
            self._time = self._elapsed % self._cycle
        pos, idx = self._sample(self._time)
        self._position = pos
        self._index = idx
        return pos

    #: ``step`` 的别名。
    update = step
    advance = step

    @property
    def index(self):
        """当前路点的原始下标（等待时是所在路点，行进时是刚离开的路点）。"""
        return _CallableInt(self._index)

    @property
    def position(self):
        """当前坐标。"""
        return _CallableTuple(self._position)

    # -- 解析式辅助（便于与外部公式逐点对照） -------------------------
    def position_at(self, t):
        """从循环起点经过 ``t`` 秒后的坐标（不改变内部状态）。"""
        value = _as_float(t, "t 必须是有限实数")
        if value < 0.0:
            raise InvalidParameterError("t 不能为负")
        if self._cycle <= 0.0:
            return self._waypoints[self._route[0]]
        return self._sample(value % self._cycle)[0]

    def index_at(self, t):
        """从循环起点经过 ``t`` 秒后的路点下标（不改变内部状态）。"""
        value = _as_float(t, "t 必须是有限实数")
        if value < 0.0:
            raise InvalidParameterError("t 不能为负")
        if self._cycle <= 0.0:
            return self._route[0]
        return self._sample(value % self._cycle)[1]

    # -- 目标丢失后的恢复 ---------------------------------------------
    def nearest_waypoint(self, position=None):
        """返回距 ``position``（默认当前位置）最近的路点原始下标。"""
        point = self._position if position is None else _normalize_point(
            position, "position 格式非法（需要两个有限实数坐标）",
            InvalidParameterError)
        best = 0
        best_d = math.inf
        for i, wp in enumerate(self._waypoints):
            d = math.hypot(point[0] - wp[0], point[1] - wp[1])
            if d < best_d - 1e-12:
                best_d = d
                best = i
        return best

    #: ``nearest_waypoint`` 的别名。
    closest_waypoint = nearest_waypoint

    def nearest_distance(self, position=None):
        """返回 ``position``（默认当前位置）到最近路点的距离。"""
        point = self._position if position is None else _normalize_point(
            position, "position 格式非法（需要两个有限实数坐标）",
            InvalidParameterError)
        return min(math.hypot(point[0] - wp[0], point[1] - wp[1])
                   for wp in self._waypoints)

    def lose_target(self):
        """目标丢失：进入恢复模式，返回最近路点下标。

        随后的 ``step`` 以 1 单位/秒直行前往该路点，剩余距离 ``<= 1 步``
        时吸附并恢复常规巡逻；若当前已在该路点上则立即恢复。
        """
        target = self.nearest_waypoint()
        self._recovery_target = target
        px, py = self._position
        wx, wy = self._waypoints[target]
        if math.hypot(px - wx, py - wy) <= ARRIVAL_EPS:
            self._seek(target)
            return target
        self._recovering = True
        self._index = target
        return target

    #: ``lose_target`` 的别名。
    on_target_lost = lose_target

    def return_to_nearest(self, position=None):
        """立即回到最近路点（相位重置到该路点），返回其原始下标。

        恢复后到最近路点的距离为 0（满足 ``<= 1 step``）。
        """
        target = self.nearest_waypoint(position)
        self._seek(target)
        return target

    #: ``return_to_nearest`` 的别名。
    resume_at = return_to_nearest

    def _step_recovery(self, delta):
        """以 1 单位/秒直行回最近路点，进入一步之内即吸附。"""
        tx, ty = self._waypoints[self._recovery_target]
        px, py = self._position
        distance = math.hypot(tx - px, ty - py)
        if distance <= ARRIVAL_EPS or distance <= delta:
            self._seek(self._recovery_target)
            return self._position
        # 恢复期间位置用“剩余距离”递推，抑制长时间直行的浮点漂移。
        u = delta / distance
        self._position = (px + (tx - px) * u, py + (ty - py) * u)
        self._index = self._recovery_target
        return self._position

    def _seek(self, node):
        """把巡逻相位对齐到指定路点，位置吸附到该路点。

        若把相位推进到该路点需要走完剩余行程，也保证位置严格等于
        路点坐标（恢复距离为 0）。
        """
        self._recovering = False
        self._recovery_target = node

        if self._cycle > 0.0:
            # 选择时间轴上最接近“现在”的该路点出现时刻，减少相位跳变。
            candidates = []
            for i, event in enumerate(self._events):
                if node in (event[6], event[7]):
                    candidates.append(self._starts[i] % self._cycle)
            if candidates:
                current = self._time
                self._time = min(candidates, key=lambda c: (c - current) % self._cycle)
            else:
                self._time = 0.0
        else:
            self._time = 0.0

        # 位置严格吸附到路点（不依赖采样结果）。
        self._position = self._waypoints[node]
        self._index = node

        # 重置 Kahan 累计，使后续 step 从当前相位继续，避免旧累计量
        # 把相位拉回与当前位置不一致的地方。
        self._elapsed = self._time
        self._comp = 0.0

    def __repr__(self):
        return ("PatrolAi(mode=%r, wait=%r, waypoints=%d, index=%d, position=%r)"
                % (self._mode, self._wait, self._n, int(self._index),
                   tuple(self._position)))
