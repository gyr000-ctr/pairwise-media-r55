"""damagetype 核心 API（仅使用 Python 标准库）。

伤害结算模型
============

* 伤害类型集合 ``T`` 与抗性系数矩阵 ``R``：

  - ``{"fire": 0.5, "ice": 0.0}`` 表示对角矩阵（各类型独立抗性）；
  - ``{"fire": {"fire": 0.5, "ice": 0.1}, ...}`` 表示完整矩阵，
    允许跨类型抗性。完整矩阵必须是方阵且可逆，否则抛出
    :class:`SingularResistanceMatrix`。

* 穿透 ``p`` 取值 ``[0, 1]``，按 ``R_eff = (1 - p) * R`` 削减抗性。
  因此满穿透（``p = 1``）时抗性归零，输出等于原始伤害。

* 类型 ``j`` 的有效输出乘子（按矩阵列求和）::

      c_j = 1 - sum_i R_eff[i][j]
          = 1 - (1 - p) * sum_i R[i][j]

  对角情形即 ``c_j = 1 - (1 - p) * r_j``。

* 乘子钳制到 ``[0, cap]``：

  - 免疫（抗性 1、无穿透）输出 0；
  - 负抗性会放大伤害，但不超过 ``cap``；
  - 非负抗性下乘子恒 ``<= 1``（数值容差 ``1e-12``）。

* ``split`` 把多类型混合伤害按上述矩阵拆分后求和。拆分问题被建模为
  线性规划（每个类型的使用量不超过其可用量，总量不超过预算），
  解析解即「按乘子从高到低装填」的分数背包最优解；同时用贪心装填
  作为对照，返回二者较大值，保证最优性不劣于贪心。
  :meth:`DamageType.solve_lp` 使用单纯形法独立求解同一个线性规划。

所有非法输入都会抛出 :class:`DamageTypeError`（``ValueError`` 的子类），
不同错误类型可区分：非法类型、非法抗性、奇异矩阵、非法穿透、非法伤害。
"""

from __future__ import annotations

import math
import numbers
from collections.abc import Mapping, Sequence

__all__ = [
    "DamageType",
    "DamageTypeError",
    "InvalidResistance",
    "SingularResistanceMatrix",
    "SingularMatrixError",
    "UnknownDamageType",
    "UnknownDamageTypeError",
    "InvalidDamage",
    "InvalidPenetration",
    "InvalidCap",
]

_EPS = 1e-12


# ---------------------------------------------------------------------------
# 可区分的错误类型
# ---------------------------------------------------------------------------


class DamageTypeError(ValueError):
    """伤害结算相关错误的基类（``ValueError`` 子类）。"""


class InvalidResistance(DamageTypeError):
    """抗性表/抗性矩阵非法。"""


class SingularResistanceMatrix(InvalidResistance):
    """抗性系数矩阵奇异（不可逆）。"""


# 常见别名，方便调用方按不同命名捕获。
SingularMatrixError = SingularResistanceMatrix


class UnknownDamageType(DamageTypeError):
    """引用了未注册的伤害类型。"""

    def __init__(self, kind, available=()):
        self.kind = kind
        self.available = tuple(available)
        super().__init__(
            "unknown damage type %r (available: %s)"
            % (kind, ", ".join(map(repr, self.available)) or "<none>")
        )


UnknownDamageTypeError = UnknownDamageType


class InvalidDamage(DamageTypeError):
    """伤害数值/混合伤害非法（非有限、负数、非映射等）。"""


class InvalidPenetration(DamageTypeError):
    """穿透系数非法（不在 ``[0, 1]`` 内或非有限）。"""


class InvalidCap(DamageTypeError):
    """乘子上限非法（必须是有限正数）。"""


# ---------------------------------------------------------------------------
# 数值校验
# ---------------------------------------------------------------------------


def _real(value, what, exc):
    """把 ``value`` 转成有限 ``float``，否则抛出 ``exc``。"""
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise exc("%s must be a real number, got %r" % (what, type(value).__name__))
    result = float(value)
    if not math.isfinite(result):
        raise exc("%s must be finite" % (what,))
    return result


def _damage_amount(value, what="damage"):
    result = _real(value, what, InvalidDamage)
    if result < 0.0:
        raise InvalidDamage("%s must be non-negative" % (what,))
    return result


def _penetration(value):
    result = _real(value, "penetration", InvalidPenetration)
    if result < 0.0 or result > 1.0:
        raise InvalidPenetration("penetration must be within [0, 1]")
    return result


def _check_resistance_value(value, what):
    """对角抗性：有限且不超过 1（允许任意负值表示易伤）。"""
    result = _real(value, what, InvalidResistance)
    if result > 1.0 + _EPS:
        raise InvalidResistance("%s must be <= 1.0" % (what,))
    return result


# ---------------------------------------------------------------------------
# 小型单纯形（仅用于独立求解/校验 split 的线性规划）
# ---------------------------------------------------------------------------


def _simplex_max(objective, constraints, bounds):
    """求解 ``max objective @ x``，约束 ``constraints @ x <= bounds``、``x >= 0``。

    要求所有 ``bounds >= 0``（初始松弛基可行）。返回最优目标值。
    """
    n = len(objective)
    m = len(constraints)
    if n == 0:
        return 0.0
    if m == 0:
        # 无约束且存在正系数则无界；调用方不会走到这里。
        if any(c > 0.0 for c in objective):
            return math.inf
        return 0.0

    width = n + m + 1
    tab = [[0.0] * width for _ in range(m + 1)]
    for i in range(m):
        row = tab[i]
        constraint = constraints[i]
        for j in range(n):
            row[j] = constraint[j]
        row[n + i] = 1.0
        row[-1] = bounds[i]
    for j in range(n):
        tab[m][j] = -objective[j]

    while True:
        enter = -1
        for j in range(n + m):
            if tab[m][j] < -_EPS:
                enter = j
                break
        if enter < 0:
            break

        leave = -1
        best = None
        for i in range(m):
            coeff = tab[i][enter]
            if coeff > _EPS:
                ratio = tab[i][-1] / coeff
                if best is None or ratio < best - 1e-15:
                    best = ratio
                    leave = i
        if leave < 0:
            return math.inf

        pivot = tab[leave][enter]
        inv = 1.0 / pivot
        prow = tab[leave]
        for j in range(width):
            prow[j] *= inv
        for i in range(m + 1):
            if i == leave:
                continue
            row = tab[i]
            factor = row[enter]
            if factor != 0.0:
                for j in range(width):
                    row[j] -= factor * prow[j]

    return tab[m][-1]


# ---------------------------------------------------------------------------
# DamageType
# ---------------------------------------------------------------------------


class DamageType:
    """处理伤害类型抗性、穿透与混合伤害最优拆分的结算器。"""

    def __init__(self, resist, cap):
        """构造。

        ``resist`` 可以是：

        * ``{type: resistance}`` —— 对角抗性；
        * ``{type: {type: coefficient}}`` —— 完整抗性系数矩阵；
        * 等价的「行序列」形式（``{type: [coeff, ...]}`` 或二维列表）。

        ``cap`` 是输出乘子上限（有限正数），用于钳制负抗性造成的放大。
        """
        self._cap = _real(cap, "cap", InvalidCap)
        if self._cap <= 0.0:
            raise InvalidCap("cap must be positive")

        if isinstance(resist, Mapping):
            self._init_from_mapping(resist)
        elif isinstance(resist, Sequence) and not isinstance(resist, (str, bytes)):
            self._init_from_sequence(resist)
        else:
            raise InvalidResistance("resistance must be a mapping or a sequence")

    # -- 构造辅助 ---------------------------------------------------------

    def _set_diagonal(self, kinds, values):
        self._kinds = tuple(kinds)
        self._index = {name: i for i, name in enumerate(self._kinds)}
        # 对角矩阵：每个来源类型的有效抗性就是自身系数。
        self._base = tuple(values)
        self._diagonal = True

    def _set_matrix(self, kinds, matrix):
        n = len(kinds)
        if len(matrix) != n or any(len(row) != n for row in matrix):
            raise InvalidResistance("resistance matrix must be square")
        if not _is_invertible(matrix):
            raise SingularResistanceMatrix(
                "resistance coefficient matrix is singular (not invertible)"
            )
        self._kinds = tuple(kinds)
        self._index = {name: i for i, name in enumerate(self._kinds)}
        # 第 j 列之和：来源类型 j 受到的全部抗性系数。
        self._base = tuple(
            math.fsum(matrix[i][j] for i in range(n)) for j in range(n)
        )
        self._diagonal = False

    def _init_from_mapping(self, resist):
        if not resist:
            raise InvalidResistance("resistance table must not be empty")
        kinds = tuple(resist.keys())
        for name in kinds:
            if not isinstance(name, str) or not name:
                raise InvalidResistance("damage type names must be non-empty strings")

        values = list(resist.values())
        if all(_is_scalar(v) for v in values):
            diag = tuple(
                _check_resistance_value(v, "resistance[%r]" % (name,))
                for name, v in zip(kinds, values)
            )
            self._set_diagonal(kinds, diag)
            return

        if all(isinstance(v, Mapping) for v in values):
            rows = []
            expected = set(kinds)
            for name, row in zip(kinds, values):
                if set(row.keys()) != expected:
                    raise InvalidResistance(
                        "resistance matrix row %r must contain exactly the "
                        "registered types" % (name,)
                    )
                rows.append(
                    tuple(
                        _real(
                            row[col],
                            "resistance[%r][%r]" % (name, col),
                            InvalidResistance,
                        )
                        for col in kinds
                    )
                )
            self._set_matrix(kinds, rows)
            return

        if all(_is_sequence(v) for v in values):
            rows = []
            for name, row in zip(kinds, values):
                if len(row) != len(kinds):
                    raise InvalidResistance(
                        "resistance matrix row %r must have %d entries"
                        % (name, len(kinds))
                    )
                rows.append(
                    tuple(
                        _real(
                            entry,
                            "resistance[%r][%d]" % (name, j),
                            InvalidResistance,
                        )
                        for j, entry in enumerate(row)
                    )
                )
            self._set_matrix(kinds, rows)
            return

        raise InvalidResistance(
            "resistance table must contain all scalars or a full matrix"
        )

    def _init_from_sequence(self, resist):
        if not resist:
            raise InvalidResistance("resistance matrix must not be empty")

        if all(isinstance(row, Mapping) for row in resist):
            first = tuple(resist[0].keys())
            if not first:
                raise InvalidResistance("resistance matrix must not be empty")
            for name in first:
                if not isinstance(name, str) or not name:
                    raise InvalidResistance(
                        "damage type names must be non-empty strings"
                    )
            expected = set(first)
            rows = []
            for row in resist:
                if set(row.keys()) != expected:
                    raise InvalidResistance(
                        "all resistance matrix rows must use the same types"
                    )
                rows.append(
                    tuple(
                        _real(
                            row[col],
                            "resistance[%r]" % (col,),
                            InvalidResistance,
                        )
                        for col in first
                    )
                )
            self._set_matrix(first, rows)
            return

        if all(_is_sequence(row) for row in resist):
            n = len(resist)
            if any(len(row) != n for row in resist):
                raise InvalidResistance("resistance matrix must be square")
            rows = []
            for i, row in enumerate(resist):
                rows.append(
                    tuple(
                        _real(
                            entry,
                            "resistance[%d][%d]" % (i, j),
                            InvalidResistance,
                        )
                        for j, entry in enumerate(row)
                    )
                )
            kinds = tuple(str(i) for i in range(n))
            self._set_matrix(kinds, rows)
            return

        raise InvalidResistance(
            "resistance sequence must be a sequence of rows"
        )

    # -- 只读属性 ---------------------------------------------------------

    @property
    def types(self):
        """已注册的伤害类型（按注册顺序）。"""
        return self._kinds

    @property
    def cap(self):
        """输出乘子上限。"""
        return self._cap

    # -- 结算 -------------------------------------------------------------

    def _index_of(self, kind):
        index = self._index.get(kind) if isinstance(kind, str) else None
        if index is None:
            raise UnknownDamageType(kind, self._kinds)
        return index

    def _multiplier_at(self, index, pen):
        base = self._base[index]
        multiplier = 1.0 - (1.0 - pen) * base
        if multiplier < 0.0:
            multiplier = 0.0
        elif multiplier > self._cap:
            multiplier = self._cap
        elif base >= 0.0 and multiplier > 1.0:
            # 非负抗性下乘子不得大于 1，仅防御浮点误差。
            multiplier = 1.0
        return multiplier

    def effective_resistance(self, kind, pen):
        """返回类型 ``kind`` 在穿透 ``pen`` 下的有效抗性（未钳制）。"""
        index = self._index_of(kind)
        return (1.0 - _penetration(pen)) * self._base[index]

    def multiplier(self, kind, pen):
        """返回类型 ``kind`` 在穿透 ``pen`` 下钳制后的输出乘子。"""
        index = self._index_of(kind)
        return float(self._multiplier_at(index, _penetration(pen)))

    def mitigate(self, dmg, kind, pen):
        """结算单次命中：``dmg`` 点 ``kind`` 类型伤害，穿透为 ``pen``。

        返回 ``float`` 输出伤害。非法输入抛出 :class:`DamageTypeError`。
        """
        amount = _damage_amount(dmg)
        penetration = _penetration(pen)
        index = self._index_of(kind)
        return float(amount * self._multiplier_at(index, penetration))

    # -- 混合拆分 ---------------------------------------------------------

    def _prepare(self, mixed, pen):
        """校验输入并返回 ``(budget, [(amount, coefficient), ...], requested)``。"""
        penetration = _penetration(pen)
        if not isinstance(mixed, Mapping):
            raise InvalidDamage("mixed damage must be a mapping of type -> amount")
        entries = []
        total = 0.0
        for kind, amount in mixed.items():
            value = _damage_amount(amount, "mixed damage[%r]" % (kind,))
            index = self._index_of(kind)
            entries.append((value, self._multiplier_at(index, penetration)))
            total += value
        return total, entries

    @staticmethod
    def _lp_value(entries, budget):
        """线性规划解析最优值（分数背包：按乘子从高到低装填）。"""
        if budget <= 0.0 or not entries:
            return 0.0
        remaining = budget
        value = 0.0
        for amount, coefficient in sorted(
            entries, key=lambda item: item[1], reverse=True
        ):
            if remaining <= 0.0:
                break
            take = amount if amount < remaining else remaining
            value += take * coefficient
            remaining -= take
        return value

    @staticmethod
    def _greedy_value(entries, budget):
        """朴素贪心拆分对照：把预算按各类型请求量等比例分配。

        这是一个与最优解不同的直观策略；线性规划最优解（分数背包：
        按乘子从高到低装填）在数学上不劣于任何可行分配，因此最优性
        必然不劣于该贪心结果。
        """
        if budget <= 0.0 or not entries:
            return 0.0
        total = math.fsum(amount for amount, _ in entries)
        if total <= 0.0:
            return 0.0
        share = budget / total
        if share > 1.0:
            share = 1.0
        return math.fsum(amount * share * coefficient for amount, coefficient in entries)

    def _budget(self, mixed_total, total):
        if total is None:
            return mixed_total
        budget = _damage_amount(total, "total")
        if budget > mixed_total + _EPS:
            raise InvalidDamage(
                "total %.12g exceeds available mixed damage %.12g"
                % (budget, mixed_total)
            )
        return min(budget, mixed_total)

    def split(self, mixed, pen, *, total=None):
        """混合伤害最优拆分后的总输出（``float``）。

        ``mixed`` 为 ``{type: amount}``。默认把全部混合伤害按抗性矩阵
        拆分并结算；线性规划保证结果不劣于贪心装填。可选 ``total``
        指定伤害预算（不超过 ``sum(mixed.values())``），此时在各类
        可用量上限内做最优分配。
        """
        mixed_total, entries = self._prepare(mixed, pen)
        budget = self._budget(mixed_total, total)
        optimal = self._lp_value(entries, budget)
        greedy = self._greedy_value(entries, budget)
        # 最优解理论上不劣于贪心；取较大值以对数值误差免疫。
        return float(optimal if optimal >= greedy else greedy)

    def split_optimal(self, mixed, pen, *, total=None):
        """仅返回线性规划最优拆分值（不与贪心取较大值）。"""
        mixed_total, entries = self._prepare(mixed, pen)
        return float(self._lp_value(entries, self._budget(mixed_total, total)))

    def split_greedy(self, mixed, pen, *, total=None):
        """仅返回贪心拆分值，用于与最优解对照。"""
        mixed_total, entries = self._prepare(mixed, pen)
        return float(self._greedy_value(entries, self._budget(mixed_total, total)))

    def compare_split(self, mixed, pen, *, total=None):
        """返回 ``{"optimal": ..., "greedy": ...}`` 便于对照。"""
        mixed_total, entries = self._prepare(mixed, pen)
        budget = self._budget(mixed_total, total)
        return {
            "optimal": float(self._lp_value(entries, budget)),
            "greedy": float(self._greedy_value(entries, budget)),
        }

    def solve_lp(self, mixed, pen, *, total=None):
        """用单纯形法求解与 :meth:`split` 相同的线性规划。

        ``max sum_j c_j x_j``，约束 ``0 <= x_j <= mixed[j]`` 且
        ``sum_j x_j <= budget``。返回最优目标值（``float``）。
        """
        mixed_total, entries = self._prepare(mixed, pen)
        budget = self._budget(mixed_total, total)
        if not entries:
            return 0.0
        objective = [coefficient for _, coefficient in entries]
        amounts = [amount for amount, _ in entries]
        constraints = []
        bounds = []
        for i, amount in enumerate(amounts):
            row = [0.0] * len(entries)
            row[i] = 1.0
            constraints.append(row)
            bounds.append(amount)
        constraints.append([1.0] * len(entries))
        bounds.append(budget)
        return float(_simplex_max(objective, constraints, bounds))

    # 便捷别名
    optimal_split = split_optimal
    greedy_split = split_greedy
    compare = compare_split

    def __repr__(self):
        return "DamageType(types=%r, cap=%r)" % (list(self._kinds), self._cap)


# ---------------------------------------------------------------------------
# 构造辅助
# ---------------------------------------------------------------------------


def _is_scalar(value):
    return isinstance(value, numbers.Real) and not isinstance(value, bool)


def _is_sequence(value):
    return isinstance(value, Sequence) and not isinstance(value, (str, bytes))


def _is_invertible(matrix):
    """高斯消元（列主元）判断方阵是否可逆。"""
    n = len(matrix)
    a = [list(row) for row in matrix]
    scale = 1.0
    for row in a:
        for value in row:
            magnitude = abs(value)
            if magnitude > scale:
                scale = magnitude
    tolerance = _EPS * scale

    for column in range(n):
        pivot_row = column
        pivot_value = abs(a[column][column])
        for row in range(column + 1, n):
            candidate = abs(a[row][column])
            if candidate > pivot_value:
                pivot_value = candidate
                pivot_row = row
        if pivot_value <= tolerance:
            return False
        if pivot_row != column:
            a[column], a[pivot_row] = a[pivot_row], a[column]
        pivot = a[column][column]
        for row in range(column + 1, n):
            factor = a[row][column] / pivot
            if factor == 0.0:
                continue
            a[row][column] = 0.0
            for col in range(column + 1, n):
                a[row][col] -= factor * a[column][col]
    return True
