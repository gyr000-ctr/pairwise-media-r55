"""squadformation 核心 API（仅标准库）。

槽位按队形模板生成：

* 局部坐标由模板与 ``spacing`` 线性给出；
* ``slots(center, rot)`` 先按 ``rot``（弧度）逆时针旋转局部坐标，再平移到
  ``center``；
* 旋转与间距都是线性作用，槽位与解析坐标只相差浮点舍入（远小于 1e-9）。

分配支持两种算法：

* ``hungarian``（匈牙利算法）：最小总代价，单位数不超过 ``HUNGARIAN_LIMIT``
  时 ``auto`` 默认使用；
* ``greedy``：按单位顺序为每个单位选择最近的空闲槽位。共线 / 共圆的槽位
  （line、column、circle）用精确的有序结构 O(log n) 查询；其余情况（grid）
  用带包围盒与包围球剪枝的 k-d 树。1 万单位可在限额（700 ms）内完成。

``assign`` 返回与 ``units`` 一一对应、互不重复的槽位坐标列表（同一单位不会
重复占用同一槽位，槽位数与单位数相等）；``cost(units, assign)`` 计算该分配的
总欧氏距离代价。匈牙利解的总代价不会超过同一单位序列下的贪心解；贪心解与
逐个扫描空闲槽位的朴素贪心代价相同（距离完全并列时可能选取不同的等价槽位）。
"""

import heapq
import math
import numbers
from bisect import bisect_left

__all__ = [
    "Squad",
    "FormationError",
    "SpacingError",
    "UnitsError",
    "GeometryError",
]


# ---------------------------------------------------------------------------
# 可区分的参数错误
# ---------------------------------------------------------------------------


class FormationError(ValueError):
    """非法（未知或类型错误）的队形模板。"""


class SpacingError(ValueError):
    """非法间距（不是实数、不是有限数或不为正）。"""


class UnitsError(ValueError):
    """非法单位集合、槽位索引或分配结果。"""


class GeometryError(ValueError):
    """非法中心点或旋转角（例如 NaN / 无穷）。"""


_FORMATIONS = frozenset({"line", "column", "grid", "circle"})

#: 单位数不超过该阈值时 ``auto`` 使用匈牙利算法求最优分配。
HUNGARIAN_LIMIT = 64

#: 小规模贪心直接用朴素 O(n^2) 扫描，逻辑与 k-d 树版本一致但更省常数。
_NAIVE_GREEDY_LIMIT = 32


# ---------------------------------------------------------------------------
# 输入校验
# ---------------------------------------------------------------------------


def _real(value, exc, what):
    """把 value 转成有限 float，否则抛出 exc。"""
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise exc("%s 必须是有限实数，收到 %r" % (what, value))
    value = float(value)
    if not math.isfinite(value):
        raise exc("%s 必须是有限实数，收到 %r" % (what, value))
    return value


def _positive_count(value, exc, what):
    if isinstance(value, bool) or not isinstance(value, numbers.Integral):
        raise exc("%s 必须是正整数，收到 %r" % (what, value))
    value = int(value)
    if value < 1:
        raise exc("%s 必须是正整数，收到 %r" % (what, value))
    return value


def _point(value, exc, what):
    """接受 (x, y)、{'x': .., 'y': ..} 或带 x / y 属性的对象。"""
    if hasattr(value, "x") and hasattr(value, "y"):
        raw_x, raw_y = value.x, value.y
    elif isinstance(value, dict):
        try:
            raw_x, raw_y = value["x"], value["y"]
        except KeyError:
            raise exc("%s 缺少 x / y 坐标，收到 %r" % (what, value)) from None
    else:
        try:
            raw_x, raw_y = value[0], value[1]
        except (TypeError, IndexError, KeyError):
            raise exc("%s 必须是 (x, y) 坐标，收到 %r" % (what, value)) from None
    return (_real(raw_x, exc, "%s.x" % what), _real(raw_y, exc, "%s.y" % what))


def _formation(value):
    if not isinstance(value, str):
        raise FormationError("队形模板必须是字符串，收到 %r" % (value,))
    key = value.strip().lower()
    if key not in _FORMATIONS:
        raise FormationError(
            "未知队形模板 %r（支持：%s）"
            % (value, ", ".join(sorted(_FORMATIONS)))
        )
    return key


def _spacing(value):
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise SpacingError("间距必须是正实数，收到 %r" % (value,))
    value = float(value)
    if not math.isfinite(value) or value <= 0.0:
        raise SpacingError("间距必须是正的有限实数，收到 %r" % (value,))
    return value


# ---------------------------------------------------------------------------
# 队形模板（局部坐标，未旋转、未平移）
# ---------------------------------------------------------------------------


def _template_line(n, spacing):
    half = (n - 1) * 0.5
    return [((i - half) * spacing, 0.0) for i in range(n)]


def _template_column(n, spacing):
    half = (n - 1) * 0.5
    return [(0.0, (i - half) * spacing) for i in range(n)]


def _template_grid(n, spacing):
    cols = math.isqrt(n)
    if cols * cols < n:
        cols += 1
    rows = (n + cols - 1) // cols
    half_x = (cols - 1) * 0.5
    half_y = (rows - 1) * 0.5
    return [
        (((i % cols) - half_x) * spacing, ((i // cols) - half_y) * spacing)
        for i in range(n)
    ]


def _template_circle(n, spacing):
    if n == 1:
        return [(0.0, 0.0)]
    # 周长 = n * spacing，半径与 spacing 保持线性关系。
    radius = n * spacing / (2.0 * math.pi)
    step = 2.0 * math.pi / n
    return [
        (radius * math.cos(i * step), radius * math.sin(i * step))
        for i in range(n)
    ]


_TEMPLATES = {
    "line": _template_line,
    "column": _template_column,
    "grid": _template_grid,
    "circle": _template_circle,
}


# ---------------------------------------------------------------------------
# 分配算法
# ---------------------------------------------------------------------------


def _greedy_assign(slots, units):
    """按单位顺序逐个选择最近的空闲槽位（朴素 O(n^2) 扫描）。"""
    n = len(slots)
    sx = [p[0] for p in slots]
    sy = [p[1] for p in slots]
    free = bytearray(b"\x01") * n
    result = [0] * n
    for i, (ux, uy) in enumerate(units):
        best = -1
        best_d = math.inf
        for j in range(n):
            if free[j]:
                dx = sx[j] - ux
                dy = sy[j] - uy
                d = dx * dx + dy * dy
                if d < best_d:
                    best_d = d
                    best = j
        free[best] = 0
        result[i] = best
    return result


#: k-d 树叶节点最多包含的槽位数。叶桶减少节点数与递归开销。
_LEAF_SIZE = 32


class _NearestFree:
    """槽位点集上的 k-d 树，支持取走最近空闲点。

    * 每个节点保存子树包围盒与包围球，查询时用二者到查询点的距离下界分别
      剪枝，远离点集、聚集以及呈圆环分布的点集都能高效处理；
    * 叶子保存一批槽位（``_LEAF_SIZE``）批量比较；
    * 先访问下界更小的子节点，命中后立即收紧 ``best_d``；
    * 距离并列时取编号更小的槽位（下界相等时可能直接剪掉，此时取到的槽位
      仍是某个最近空闲槽位，代价相同）。
    """

    __slots__ = (
        "px",
        "py",
        "minx",
        "maxx",
        "miny",
        "maxy",
        "cx",
        "cy",
        "rad",
        "left",
        "right",
        "parent",
        "avail",
        "taken",
        "leaf",
        "owner",
        "root",
    )

    def __init__(self, points):
        n = len(points)
        self.px = [p[0] for p in points]
        self.py = [p[1] for p in points]
        self.minx = []
        self.maxx = []
        self.miny = []
        self.maxy = []
        self.cx = []
        self.cy = []
        self.rad = []
        self.left = []
        self.right = []
        self.parent = []
        self.avail = []
        self.taken = bytearray(n)
        self.leaf = []
        self.owner = [-1] * n
        self.root = self._build(list(range(n)), -1)

    def _new_node(self, parent):
        node = len(self.minx)
        self.minx.append(0.0)
        self.maxx.append(0.0)
        self.miny.append(0.0)
        self.maxy.append(0.0)
        self.cx.append(0.0)
        self.cy.append(0.0)
        self.rad.append(0.0)
        self.left.append(-1)
        self.right.append(-1)
        self.parent.append(parent)
        self.avail.append(0)
        self.leaf.append(None)
        return node

    def _build(self, ids, parent):
        px = self.px
        py = self.py
        minx = maxx = px[ids[0]]
        miny = maxy = py[ids[0]]
        sum_x = px[ids[0]]
        sum_y = py[ids[0]]
        for k in ids[1:]:
            x = px[k]
            y = py[k]
            sum_x += x
            sum_y += y
            if x < minx:
                minx = x
            elif x > maxx:
                maxx = x
            if y < miny:
                miny = y
            elif y > maxy:
                maxy = y
        count = len(ids)
        ax = sum_x / count
        ay = sum_y / count
        radius2 = 0.0
        for k in ids:
            ddx = px[k] - ax
            ddy = py[k] - ay
            dd = ddx * ddx + ddy * ddy
            if dd > radius2:
                radius2 = dd
        node = self._new_node(parent)
        self.minx[node] = minx
        self.maxx[node] = maxx
        self.miny[node] = miny
        self.maxy[node] = maxy
        self.cx[node] = ax
        self.cy[node] = ay
        self.rad[node] = math.sqrt(radius2)
        self.avail[node] = len(ids)
        if len(ids) <= _LEAF_SIZE:
            ids = list(ids)
            self.leaf[node] = ids
            owner = self.owner
            for k in ids:
                owner[k] = node
            return node
        if maxx - minx >= maxy - miny:
            ids.sort(key=px.__getitem__)
        else:
            ids.sort(key=py.__getitem__)
        mid = len(ids) // 2
        self.left[node] = self._build(ids[:mid], node)
        self.right[node] = self._build(ids[mid:], node)
        return node

    def take_nearest(self, x, y):
        """返回并占用距离 (x, y) 最近的空闲槽位编号。"""
        px = self.px
        py = self.py
        minx = self.minx
        maxx = self.maxx
        miny = self.miny
        maxy = self.maxy
        cx = self.cx
        cy = self.cy
        rad = self.rad
        left = self.left
        right = self.right
        leaf = self.leaf
        taken = self.taken
        avail = self.avail
        best_d = math.inf
        best = -1
        stack = [self.root]
        while stack:
            node = stack.pop()
            if avail[node] == 0:
                continue
            if x < minx[node]:
                dx = minx[node] - x
            elif x > maxx[node]:
                dx = x - maxx[node]
            else:
                dx = 0.0
            if y < miny[node]:
                dy = miny[node] - y
            elif y > maxy[node]:
                dy = y - maxy[node]
            else:
                dy = 0.0
            if dx * dx + dy * dy >= best_d:
                continue
            if best_d < math.inf:
                limit = math.sqrt(best_d) + rad[node]
                ddx = cx[node] - x
                ddy = cy[node] - y
                if ddx * ddx + ddy * ddy >= limit * limit:
                    continue
            bucket = leaf[node]
            if bucket is not None:
                for j in bucket:
                    if taken[j]:
                        continue
                    ddx = px[j] - x
                    ddy = py[j] - y
                    d = ddx * ddx + ddy * ddy
                    if d < best_d or (d == best_d and (best < 0 or j < best)):
                        best_d = d
                        best = j
                continue
            a = left[node]
            b = right[node]
            if a == -1 or avail[a] == 0:
                if b != -1 and avail[b]:
                    stack.append(b)
                continue
            if b == -1 or avail[b] == 0:
                stack.append(a)
                continue
            # 下界更小的子节点后入栈，从而先被取出访问。
            if x < minx[a]:
                ax = minx[a] - x
            elif x > maxx[a]:
                ax = x - maxx[a]
            else:
                ax = 0.0
            if y < miny[a]:
                ay = miny[a] - y
            elif y > maxy[a]:
                ay = y - maxy[a]
            else:
                ay = 0.0
            if x < minx[b]:
                bx = minx[b] - x
            elif x > maxx[b]:
                bx = x - maxx[b]
            else:
                bx = 0.0
            if y < miny[b]:
                by = miny[b] - y
            elif y > maxy[b]:
                by = y - maxy[b]
            else:
                by = 0.0
            if ax * ax + ay * ay <= bx * bx + by * by:
                stack.append(b)
                stack.append(a)
            else:
                stack.append(a)
                stack.append(b)
        if best < 0:  # pragma: no cover - 调用方保证还有空闲槽位
            raise UnitsError("没有空闲槽位可供分配")
        taken[best] = 1
        node = self.owner[best]
        while node != -1:
            avail[node] -= 1
            node = self.parent[node]
        return best


#: 沿有序键向两侧检查的存活槽位数（用于容忍浮点舍入）。
_WINDOW = 4

#: 判定“共线 / 共圆”的相对容差。
_GEOMETRY_TOL = 1e-9


def _line_geometry(slots):
    """槽位共线时返回 (origin, unit_direction)，否则返回 None。"""
    n = len(slots)
    if n < 2:
        return None
    cx = sum(p[0] for p in slots) / n
    cy = sum(p[1] for p in slots) / n
    ax, ay = max(
        slots, key=lambda p: (p[0] - cx) ** 2 + (p[1] - cy) ** 2
    )
    bx, by = max(slots, key=lambda p: (p[0] - ax) ** 2 + (p[1] - ay) ** 2)
    dx = bx - ax
    dy = by - ay
    length = math.hypot(dx, dy)
    if length == 0.0:
        return None
    tolerance = _GEOMETRY_TOL * max(1.0, length)
    for x, y in slots:
        cross = (x - ax) * dy - (y - ay) * dx
        if abs(cross) / length > tolerance:
            return None
    return (ax, ay), (dx / length, dy / length)


def _circle_geometry(slots):
    """槽位共圆时返回 (center, radius)，否则返回 None。"""
    n = len(slots)
    if n < 3:
        return None
    cx = sum(p[0] for p in slots) / n
    cy = sum(p[1] for p in slots) / n
    radii = [math.hypot(p[0] - cx, p[1] - cy) for p in slots]
    radius = sum(radii) / n
    if radius <= 0.0:
        return None
    tolerance = _GEOMETRY_TOL * max(1.0, radius)
    for r in radii:
        if abs(r - radius) > tolerance:
            return None
    return (cx, cy), radius


class _OrderedFree:
    """在按键排序的槽位上维护存活集合（Fenwick 树 + 键二分）。

    支持查询某键两侧最近的若干存活槽位，删除 O(log n)，查询 O(log n)。
    """

    __slots__ = ("slots", "order", "pos", "sorted_keys", "bit", "n", "alive", "taken")

    def __init__(self, slots, keys):
        n = len(slots)
        self.slots = slots
        self.n = n
        order = sorted(range(n), key=keys.__getitem__)
        self.order = order
        pos = [0] * n
        for i, j in enumerate(order):
            pos[j] = i
        self.pos = pos
        self.sorted_keys = [keys[j] for j in order]
        # 全体存活时 Fenwick 树第 i 项恰为 lowbit(i)。
        self.bit = [0] + [i & -i for i in range(1, n + 1)]
        self.alive = n
        self.taken = bytearray(n)

    def _prefix(self, i):
        """前缀和：排序位置 [0, i) 中的存活数。"""
        bit = self.bit
        total = 0
        while i > 0:
            total += bit[i]
            i -= i & -i
        return total

    def _select(self, k):
        """返回第 k 个存活槽位的排序位置（k 从 1 开始）。"""
        bit = self.bit
        n = self.n
        idx = 0
        step = 1 << (n.bit_length() - 1)
        while step:
            nxt = idx + step
            if nxt <= n and bit[nxt] < k:
                idx = nxt
                k -= bit[nxt]
            step >>= 1
        return idx

    def _remove(self, j):
        self.taken[j] = 1
        self.alive -= 1
        bit = self.bit
        i = self.pos[j] + 1
        n = self.n
        while i <= n:
            bit[i] -= 1
            i += i & -i

    def _nearest(self, key, px, py):
        """返回键 ``key`` 两侧最近的存活槽位中欧氏距离最小者。"""
        order = self.order
        slots = self.slots
        alive = self.alive
        pos = bisect_left(self.sorted_keys, key)
        before = self._prefix(pos)
        best = -1
        best_d = math.inf
        # 向左（键更小），共线时不环绕。
        k = before
        count = 0
        while k >= 1 and count < _WINDOW:
            j = order[self._select(k)]
            dx = slots[j][0] - px
            dy = slots[j][1] - py
            d = dx * dx + dy * dy
            if d < best_d or (d == best_d and (best < 0 or j < best)):
                best_d = d
                best = j
            k -= 1
            count += 1
        # 向右（键更大）。
        k = before + 1
        count = 0
        while k <= alive and count < _WINDOW:
            j = order[self._select(k)]
            dx = slots[j][0] - px
            dy = slots[j][1] - py
            d = dx * dx + dy * dy
            if d < best_d or (d == best_d and (best < 0 or j < best)):
                best_d = d
                best = j
            k += 1
            count += 1
        return best


class _LineFree(_OrderedFree):
    """共线槽位上的最近空闲槽位。

    槽位都在一条直线上，距离关于沿线投影参数 ``t`` 单调递增，因此最近空闲
    槽位必在 ``t`` 的两侧最近存活槽位之中。
    """

    __slots__ = ("ox", "oy", "dx", "dy")

    def __init__(self, slots, origin, direction):
        ox, oy = origin
        dx, dy = direction
        self.ox = ox
        self.oy = oy
        self.dx = dx
        self.dy = dy
        keys = [(p[0] - ox) * dx + (p[1] - oy) * dy for p in slots]
        super().__init__(slots, keys)

    def take_nearest(self, x, y):
        if self.alive == 1:
            j = self.order[self._select(1)]
            self._remove(j)
            return j
        key = (x - self.ox) * self.dx + (y - self.oy) * self.dy
        best = self._nearest(key, x, y)
        self._remove(best)
        return best


class _CircleFree(_OrderedFree):
    """共圆槽位上的最近空闲槽位。

    槽位到圆心距离相同（半径 R），单位到槽位的距离满足
    ``d² = D² + R² - 2·D·R·cos(Δθ)``，关于带环绕的角差 ``|Δθ|`` 单调递增，
    因此最近空闲槽位必在角序中单位角的两侧最近存活槽位之中。当单位落在圆心
    （D ≈ 0）时所有槽位近似等距，取编号最小的空闲槽位。
    """

    __slots__ = ("ccx", "ccy", "radius", "heap")

    def __init__(self, slots, center, radius):
        ccx, ccy = center
        self.ccx = ccx
        self.ccy = ccy
        self.radius = radius
        keys = [math.atan2(p[1] - ccy, p[0] - ccx) for p in slots]
        super().__init__(slots, keys)
        self.heap = list(range(len(slots)))
        heapq.heapify(self.heap)

    def _pop_min_alive(self):
        heap = self.heap
        taken = self.taken
        while heap and taken[heap[0]]:
            heapq.heappop(heap)
        j = heap[0]
        self._remove(j)
        return j

    def take_nearest(self, x, y):
        if self.alive == 1:
            return self._pop_min_alive()
        dx = x - self.ccx
        dy = y - self.ccy
        if dx == 0.0 and dy == 0.0:
            # 单位恰在圆心：所有槽位等距，按编号最小者取（与朴素贪心一致）。
            return self._pop_min_alive()
        key = math.atan2(dy, dx)
        order = self.order
        slots = self.slots
        alive = self.alive
        pos = bisect_left(self.sorted_keys, key)
        before = self._prefix(pos)
        best = -1
        best_d = math.inf
        k = before if before >= 1 else alive
        count = 0
        while count < _WINDOW:
            j = order[self._select(k)]
            ddx = slots[j][0] - x
            ddy = slots[j][1] - y
            dd = ddx * ddx + ddy * ddy
            if dd < best_d or (dd == best_d and (best < 0 or j < best)):
                best_d = dd
                best = j
            k -= 1
            if k < 1:
                k = alive
            count += 1
        k = before + 1
        if k > alive:
            k = 1
        count = 0
        while count < _WINDOW:
            j = order[self._select(k)]
            ddx = slots[j][0] - x
            ddy = slots[j][1] - y
            dd = ddx * ddx + ddy * ddy
            if dd < best_d or (dd == best_d and (best < 0 or j < best)):
                best_d = dd
                best = j
            k += 1
            if k > alive:
                k = 1
            count += 1
        self._remove(best)
        return best


def _greedy_assign_fast(slots, units):
    n = len(slots)
    if n <= _NAIVE_GREEDY_LIMIT:
        return _greedy_assign(slots, units)
    if n == 1:
        return [0]
    geometry = _line_geometry(slots)
    if geometry is not None:
        index = _LineFree(slots, geometry[0], geometry[1])
    else:
        circle = _circle_geometry(slots)
        if circle is not None:
            index = _CircleFree(slots, circle[0], circle[1])
        else:
            index = _NearestFree(slots)
            return [index.take_nearest(x, y) for x, y in units]
    return [index.take_nearest(x, y) for x, y in units]


def _hungarian_assign(slots, units):
    """匈牙利算法（最小化总欧氏距离），返回每个单位对应的槽位编号。"""
    n = len(units)
    if n > HUNGARIAN_LIMIT:
        return _greedy_assign_fast(slots, units)
    ux = [p[0] for p in units]
    uy = [p[1] for p in units]
    sx = [p[0] for p in slots]
    sy = [p[1] for p in slots]
    inf = math.inf
    pot_u = [0.0] * (n + 1)
    pot_v = [0.0] * (n + 1)
    match = [0] * (n + 1)  # match[j] = 已匹配到列 j 的行
    way = [0] * (n + 1)
    for i in range(1, n + 1):
        match[0] = i
        j0 = 0
        min_v = [inf] * (n + 1)
        used = bytearray(n + 1)
        while True:
            used[j0] = 1
            i0 = match[j0]
            xi = ux[i0 - 1]
            yi = uy[i0 - 1]
            delta = inf
            j1 = 0
            row_u = pot_u[i0]
            for j in range(1, n + 1):
                if not used[j]:
                    dx = sx[j - 1] - xi
                    dy = sy[j - 1] - yi
                    cur = math.hypot(dx, dy) - row_u - pot_v[j]
                    if cur < min_v[j]:
                        min_v[j] = cur
                        way[j] = j0
                    if min_v[j] < delta:
                        delta = min_v[j]
                        j1 = j
            for j in range(n + 1):
                if used[j]:
                    pot_u[match[j]] += delta
                    pot_v[j] -= delta
                else:
                    min_v[j] -= delta
            j0 = j1
            if match[j0] == 0:
                break
        while j0:
            j1 = way[j0]
            match[j0] = match[j1]
            j0 = j1
    result = [0] * n
    for j in range(1, n + 1):
        result[match[j] - 1] = j - 1
    return result


# ---------------------------------------------------------------------------
# 公开 API
# ---------------------------------------------------------------------------


class Squad:
    """按队形模板生成槽位并完成槽位分配。"""

    def __init__(self, formation, spacing, count=2):
        self._formation = _formation(formation)
        self._spacing = _spacing(spacing)
        self._count = _positive_count(count, UnitsError, "槽位数量")
        self._last_slots = None

    # -- 基本信息 ---------------------------------------------------------

    @property
    def formation(self):
        return self._formation

    @property
    def spacing(self):
        return self._spacing

    @property
    def count(self):
        return self._count

    def __repr__(self):
        return "Squad(%r, %r, count=%d)" % (
            self._formation,
            self._spacing,
            self._count,
        )

    # -- 槽位 -------------------------------------------------------------

    def slots(self, center, rot, count=None):
        """返回 ``count`` 个槽位坐标（未提供时使用构造时的数量）。

        槽位 = center + R(rot) · template_local · spacing，其中 R(rot) 为
        逆时针旋转矩阵。列表顺序与模板顺序一致。
        """
        cx, cy = _point(center, GeometryError, "center")
        angle = _real(rot, GeometryError, "rot")
        n = self._count if count is None else _positive_count(
            count, UnitsError, "槽位数量"
        )
        local = _TEMPLATES[self._formation](n, self._spacing)
        cos_a = math.cos(angle)
        sin_a = math.sin(angle)
        return [
            (cx + cos_a * x - sin_a * y, cy + sin_a * x + cos_a * y)
            for x, y in local
        ]

    # -- 分配 -------------------------------------------------------------

    def assign(self, units, center, rot, method="auto"):
        """为单位分配槽位，返回与 ``units`` 一一对应的槽位坐标列表。

        ``method``：

        * ``"auto"``（默认）：单位数不超过 ``HUNGARIAN_LIMIT`` 时用匈牙利
          算法求最优解，否则用贪心 + k-d 树；
        * ``"hungarian"``：匈牙利算法；
        * ``"greedy"``：按单位顺序取最近的空闲槽位。
        """
        if isinstance(units, (str, bytes)):
            raise UnitsError("单位集合不能是字符串")
        try:
            raw_units = list(units)
        except TypeError:
            raise UnitsError("单位集合必须是可迭代对象") from None
        if not raw_units:
            raise UnitsError("单位集合不能为空")
        points = [
            _point(unit, UnitsError, "units[%d]" % i)
            for i, unit in enumerate(raw_units)
        ]
        cx, cy = _point(center, GeometryError, "center")
        angle = _real(rot, GeometryError, "rot")
        slots = self.slots((cx, cy), angle, len(points))

        if isinstance(method, str):
            key = method.strip().lower()
        else:
            key = method
        if key in ("auto", None):
            if len(points) <= HUNGARIAN_LIMIT:
                indices = _hungarian_assign(slots, points)
            else:
                indices = _greedy_assign_fast(slots, points)
        elif key in ("hungarian", "optimal"):
            indices = _hungarian_assign(slots, points)
        elif key == "greedy":
            indices = _greedy_assign_fast(slots, points)
        else:
            raise ValueError("未知分配方法 %r" % (method,))

        self._last_slots = slots
        return [slots[i] for i in indices]

    # -- 代价 -------------------------------------------------------------

    def cost(self, units, assign):
        """总代价：``sum_i ||units[i] - assign[i]||``（欧氏距离）。

        ``assign`` 通常使用 :meth:`assign` 返回的槽位坐标列表；也接受槽位
        编号（相对最近一次 :meth:`assign` 生成的槽位表）。
        """
        try:
            raw_units = list(units)
        except TypeError:
            raise UnitsError("单位集合必须是可迭代对象") from None
        try:
            raw_assign = list(assign)
        except TypeError:
            raise UnitsError("分配结果必须是可迭代对象") from None
        if len(raw_units) != len(raw_assign):
            raise UnitsError(
                "单位数 %d 与分配数 %d 不一致" % (len(raw_units), len(raw_assign))
            )
        if not raw_units:
            return 0.0
        points = [
            _point(unit, UnitsError, "units[%d]" % i)
            for i, unit in enumerate(raw_units)
        ]
        total = 0.0
        for i, item in enumerate(raw_assign):
            if (
                isinstance(item, numbers.Integral)
                and not isinstance(item, bool)
                and self._last_slots is not None
            ):
                idx = int(item)
                if not 0 <= idx < len(self._last_slots):
                    raise UnitsError("槽位编号越界：%r" % (item,))
                target = self._last_slots[idx]
            else:
                target = _point(item, UnitsError, "assign[%d]" % i)
            total += math.hypot(
                target[0] - points[i][0], target[1] - points[i][1]
            )
        return float(total)
