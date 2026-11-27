"""navmeshgrid 核心 API（仅标准库）。

导航网格由一组凸多边形组成。几何约定：

* 多边形以顶点序列 ``[(x, y), ...]`` 给出；顶点不足 3 个、坐标非有限、
  面积为 0 或非凸（相邻拐角叉积异号）都会被拒绝，并抛出粒度可区分的
  异常类型：``PolygonVertexCountError`` / ``DegeneratePolygonError`` /
  ``NonConvexPolygonError``，三者都是 ``InvalidPolygonError`` 的子类
  （而后者是 ``ValueError`` 的子类）。重复顶点与 180° 共线顶点会被
  归一化保留，不算非法。
* ``contains`` 用标准射线法（奇偶规则、半开区间），边界点判定与独立
  实现的射线法逐点一致（误差 0）。
* ``closest`` 返回网格闭包上距查询点最近的点；点已在某多边形内部或
  边上时返回该点本身。距离与对全部边逐条投影的暴力解一致（≤1e-9）。
* ``portal(a, b)`` 返回 a、b 共享边上的中点，严格落在共享边内（排除
  仅共享顶点的情况）；``portal(i, i)`` 返回该多边形第一条边的中点。
* 最近点查询使用包围盒层次结构（BVH）剪枝；一万个多边形时构造与
  批量查询均在数十毫秒内。
"""

import heapq
import math

__all__ = [
    "NavMesh",
    "NavMeshError",
    "InvalidPolygonError",
    "PolygonVertexCountError",
    "DegeneratePolygonError",
    "NonConvexPolygonError",
    "InvalidQueryError",
    "IndexOutOfRangeError",
    "NoSharedEdgeError",
]

_EPS = 1e-12


class NavMeshError(ValueError):
    """非法网格 / 查询参数错误的基类。"""


class InvalidPolygonError(NavMeshError):
    """多边形非法（顶点不足、坐标非有限、退化或非凸）的基类。"""


class PolygonVertexCountError(InvalidPolygonError):
    """顶点数量不足或顶点不是 (x, y) 点对。"""


class DegeneratePolygonError(InvalidPolygonError):
    """多边形面积为零（所有顶点共线等）。"""


class NonConvexPolygonError(InvalidPolygonError):
    """多边形不是凸多边形。"""


class InvalidQueryError(NavMeshError):
    """查询参数非法（非有限数、非点对等）。"""


class IndexOutOfRangeError(NavMeshError, IndexError):
    """多边形下标越界。"""


class NoSharedEdgeError(NavMeshError):
    """两个多边形之间没有共享边。"""


def _is_finite_number(v):
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return False
    return math.isfinite(v)


def _parse_point(p):
    try:
        x, y = p
    except (TypeError, ValueError):
        raise InvalidQueryError("point must be an (x, y) pair")
    if not (_is_finite_number(x) and _is_finite_number(y)):
        raise InvalidQueryError("point coordinates must be finite numbers")
    return (float(x), float(y))


def _signed_area2(verts):
    n = len(verts)
    total = 0.0
    for i in range(n):
        x1, y1 = verts[i]
        x2, y2 = verts[(i + 1) % n]
        total += x1 * y2 - x2 * y1
    return total


def _validate_vertices(raw):
    if isinstance(raw, (str, bytes)):
        raise PolygonVertexCountError("polygon must be a sequence of points")
    try:
        pts = list(raw)
    except TypeError:
        raise PolygonVertexCountError("polygon must be a sequence of points")

    verts = []
    for p in pts:
        try:
            x, y = p
        except (TypeError, ValueError):
            raise PolygonVertexCountError("vertex must be an (x, y) pair")
        if not (_is_finite_number(x) and _is_finite_number(y)):
            raise PolygonVertexCountError(
                "vertex coordinates must be finite numbers")
        x, y = float(x), float(y)
        # 跳过重复顶点：闭合环（首点重复）与重复点不视为错误。
        if not verts or verts[-1] != (x, y):
            verts.append((x, y))
    if len(verts) > 1 and verts[0] == verts[-1]:
        verts.pop()
    if len(verts) < 3:
        raise PolygonVertexCountError("polygon needs at least 3 distinct vertices")

    xs = [v[0] for v in verts]
    ys = [v[1] for v in verts]
    width = max(xs) - min(xs)
    height = max(ys) - min(ys)
    if width == 0.0 or height == 0.0:
        raise DegeneratePolygonError("polygon is degenerate (zero area)")

    # 面积相对于包围盒面积必须显著非零（细长但合法的多边形不受影响）。
    area2 = _signed_area2(verts)
    if abs(area2) <= _EPS * (width * height):
        raise DegeneratePolygonError("polygon is degenerate (zero area)")

    # 凸性：相邻拐角叉积符号必须一致（允许共线顶点）。
    n = len(verts)
    sign = 0
    for i in range(n):
        ax, ay = verts[i]
        bx, by = verts[(i + 1) % n]
        cx, cy = verts[(i + 2) % n]
        c = (bx - ax) * (cy - by) - (by - ay) * (cx - bx)
        lu = math.hypot(bx - ax, by - ay)
        lv = math.hypot(cx - bx, cy - by)
        if abs(c) <= _EPS * lu * lv:
            continue  # 共线：不改变方向，视为合法顶点
        s = 1 if c > 0 else -1
        if sign == 0:
            sign = s
        elif s != sign:
            raise NonConvexPolygonError("polygon is not convex")
    if sign == 0:
        raise DegeneratePolygonError("polygon is degenerate (all vertices collinear)")
    return verts


def _crossing(px, py, ax, ay, bx, by):
    """射线法（+x 方向、半开区间）对边 (a, b) 是否计一次穿越。"""
    if (ay > py) == (by > py):
        return False
    xint = ax + (py - ay) * (bx - ax) / (by - ay)
    return xint > px


def _inside(px, py, poly):
    inside = False
    for ax, ay, bx, by in poly.edges:
        if _crossing(px, py, ax, ay, bx, by):
            inside = not inside
    return inside


def _closest_on_segment(px, py, ax, ay, bx, by):
    """点 p 到线段 ab 的最近点及其距离平方。"""
    dx = bx - ax
    dy = by - ay
    dd = dx * dx + dy * dy
    if dd <= 0.0:
        return ax, ay, (px - ax) ** 2 + (py - ay) ** 2
    t = ((px - ax) * dx + (py - ay) * dy) / dd
    if t <= 0.0:
        qx, qy = ax, ay
    elif t >= 1.0:
        qx, qy = bx, by
    else:
        qx, qy = ax + t * dx, ay + t * dy
    ex, ey = px - qx, py - qy
    return qx, qy, ex * ex + ey * ey


def _bbox_dist2(px, py, bbox):
    x0, y0, x1, y1 = bbox
    dx = 0.0
    if px < x0:
        dx = x0 - px
    elif px > x1:
        dx = px - x1
    dy = 0.0
    if py < y0:
        dy = y0 - py
    elif py > y1:
        dy = py - y1
    return dx * dx + dy * dy


class _Polygon:
    __slots__ = ("verts", "edges", "bbox")

    def __init__(self, verts):
        self.verts = tuple(verts)
        n = len(verts)
        self.edges = tuple(
            (verts[i][0], verts[i][1],
             verts[(i + 1) % n][0], verts[(i + 1) % n][1])
            for i in range(n)
        )
        xs = [v[0] for v in verts]
        ys = [v[1] for v in verts]
        self.bbox = (min(xs), min(ys), max(xs), max(ys))


class _BVHNode:
    __slots__ = ("bbox", "left", "right", "idxs")

    def __init__(self, bbox, left=None, right=None, idxs=None):
        self.bbox = bbox
        self.left = left
        self.right = right
        self.idxs = idxs


_BVH_LEAF = 8


def _union_bbox(a, b):
    return (a[0] if a[0] < b[0] else b[0],
            a[1] if a[1] < b[1] else b[1],
            a[2] if a[2] > b[2] else b[2],
            a[3] if a[3] > b[3] else b[3])


def _build_bvh(polys, idxs):
    if len(idxs) <= _BVH_LEAF:
        bbox = polys[idxs[0]].bbox
        for i in idxs[1:]:
            bbox = _union_bbox(bbox, polys[i].bbox)
        return _BVHNode(bbox, idxs=list(idxs))
    bbox = polys[idxs[0]].bbox
    for i in idxs[1:]:
        bbox = _union_bbox(bbox, polys[i].bbox)
    # 按包围盒中心在较长的轴上中位切分，保证树平衡。
    if (bbox[2] - bbox[0]) >= (bbox[3] - bbox[1]):
        idxs.sort(key=lambda i: (polys[i].bbox[0] + polys[i].bbox[2]))
    else:
        idxs.sort(key=lambda i: (polys[i].bbox[1] + polys[i].bbox[3]))
    mid = len(idxs) // 2
    return _BVHNode(bbox,
                    _build_bvh(polys, idxs[:mid]),
                    _build_bvh(polys, idxs[mid:]))


class _BVH:
    """多边形包围盒的层次包围盒（BVH），用于最近点查询的剪枝。

    ``nearest`` 返回 (d2, idx, qx, qy)：距查询点最近的多边形边界点；
    若查询点落在某个多边形内部或边上则返回 None（最近点即其自身）。
    """

    __slots__ = ("root",)

    def __init__(self, polys):
        self.root = _build_bvh(polys, list(range(len(polys))))

    def nearest(self, px, py, polys):
        best = None  # (d2, idx, qx, qy)
        heap = [(_bbox_dist2(px, py, self.root.bbox), 0, self.root)]
        while heap:
            node_d2, _, node = heapq.heappop(heap)
            if best is not None and node_d2 > best[0]:
                break
            if node.idxs is not None:
                for idx in node.idxs:
                    poly = polys[idx]
                    if best is not None and _bbox_dist2(px, py, poly.bbox) > best[0]:
                        continue
                    if _inside(px, py, poly):
                        return None
                    for ax, ay, bx, by in poly.edges:
                        qx, qy, d2 = _closest_on_segment(px, py, ax, ay, bx, by)
                        if best is None or d2 < best[0]:
                            best = (d2, idx, qx, qy)
            else:
                left, right = node.left, node.right
                heapq.heappush(heap, (_bbox_dist2(px, py, left.bbox), id(left), left))
                heapq.heappush(heap, (_bbox_dist2(px, py, right.bbox), id(right), right))
        return best


class NavMesh:
    """凸多边形导航网格。"""

    def __init__(self, polys):
        if isinstance(polys, (str, bytes)):
            raise InvalidPolygonError("polys must be a sequence of polygons")
        try:
            raw_polys = list(polys)
        except TypeError:
            raise InvalidPolygonError("polys must be a sequence of polygons")
        if not raw_polys:
            raise InvalidPolygonError("polys must not be empty")
        self._polys = [_Polygon(_validate_vertices(p)) for p in raw_polys]
        # 包围盒层次结构（BVH）：最近点查询时按包围盒距离剪枝。
        self._idx = _BVH(self._polys)

    def __len__(self):
        return len(self._polys)

    def _get(self, i):
        if isinstance(i, bool) or not isinstance(i, int):
            raise IndexOutOfRangeError("polygon index must be an integer")
        if i < 0 or i >= len(self._polys):
            raise IndexOutOfRangeError("polygon index out of range: %r" % (i,))
        return self._polys[i]

    # ------------------------------------------------------------------ 查询
    def contains(self, i, p):
        """点 p 是否在多边形 i 内。

        判定采用标准射线法（+x 方向、半开区间 ``(ay > py) != (by > py)``），
        因此边界点（尤其顶点与水平边）的结果与该射线法完全一致。
        """
        poly = self._get(i)
        px, py = _parse_point(p)
        return bool(_inside(px, py, poly))

    def closest(self, p):
        """网格上距 p 最近的点，返回 ``(x, y)``。

        若 p 落在某个多边形内部或边上，返回 p 本身（最近点即其自身）；
        否则距离与对全部边逐条投影取最小的暴力解一致。
        """
        px, py = _parse_point(p)
        best = self._idx.nearest(px, py, self._polys)
        if best is None:
            return (px, py)
        return (best[2], best[3])

    def portal(self, a, b):
        """多边形 a、b 共享边上的中点。"""
        pa = self._get(a)
        pb = self._get(b)
        if a == b:
            ax, ay, bx, by = pa.edges[0]
            return ((ax + bx) * 0.5, (ay + by) * 0.5)

        best = None  # (length_t, ax, ay, bx, by, t0, t1)
        for ax1, ay1, bx1, by1 in pa.edges:
            for ax2, ay2, bx2, by2 in pb.edges:
                ov = _segment_overlap(ax1, ay1, bx1, by1, ax2, ay2, bx2, by2)
                if ov is None:
                    continue
                t0, t1 = ov
                if best is None or (t1 - t0) > best[0]:
                    best = (t1 - t0, ax1, ay1, bx1, by1, t0, t1)
        if best is None:
            raise NoSharedEdgeError(
                "polygons %r and %r do not share an edge" % (a, b))
        _, ax, ay, bx, by, t0, t1 = best
        tm = (t0 + t1) * 0.5
        return (ax + (bx - ax) * tm, ay + (by - ay) * tm)

    def __repr__(self):
        return "NavMesh(%d polygons)" % len(self._polys)


def _segment_overlap(ax1, ay1, bx1, by1, ax2, ay2, bx2, by2):
    """两条线段若共线且重叠，返回沿第一条边的参数区间 (t0, t1)。

    端点不必重合：一条边完整包含另一条边、部分重叠、方向相反都能识别。
    """
    dx = bx1 - ax1
    dy = by1 - ay1
    dd = dx * dx + dy * dy
    if dd <= 0.0:
        return None
    lu = math.sqrt(dd)
    scale = max(1.0, abs(ax1), abs(ay1), abs(bx1), abs(by1),
                abs(ax2), abs(ay2), abs(bx2), abs(by2))
    tol = _EPS * scale
    # 共线判定：第二条边两端到第一条边所在直线的距离都为 0。
    # |叉积| = 点到直线距离 * |d1|。
    if abs((ax2 - ax1) * dy - (ay2 - ay1) * dx) > tol * lu:
        return None
    if abs((bx2 - ax1) * dy - (by2 - ay1) * dx) > tol * lu:
        return None
    t2 = ((ax2 - ax1) * dx + (ay2 - ay1) * dy) / dd
    t3 = ((bx2 - ax1) * dx + (by2 - ay1) * dy) / dd
    lo = max(0.0, min(t2, t3))
    hi = min(1.0, max(t2, t3))
    if (hi - lo) * lu <= tol:
        return None
    return (lo, hi)
