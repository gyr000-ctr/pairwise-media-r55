"""respawnwave —— 重生波次（预算与难度曲线双约束，仅标准库）。

公开 API
--------
``RespawnWave(interval, per_wave, cap, seed)``
    * ``interval``：相邻波次的间隔（有限正数）。
    * ``per_wave``：每个波次由预算授予的重生数量（正整数）。
    * ``cap``：难度曲线允许的单波数量上限（正整数）。
    * ``seed``：决定波次相位的种子；同一种子完全可复现。

``schedule(n)``
    返回 ``n`` 个重生时刻的列表，``t[i] = phase + i * interval``，
    因而相邻间隔恒为 ``interval``（与解析式误差在浮点舍入量级），
    且严格单调递增。``phase`` 由 ``seed`` 派生并落在 ``[0, interval)``。

``count(wave)``
    返回第 ``wave`` 波的数量：``min(per_wave, cap)``。

约束说明
--------
* **预算与难度曲线**：每波预算只授予 ``per_wave`` 个名额，难度曲线以
  ``cap`` 限制单波数量，故实际数量取两者较小值。若 ``per_wave > cap``，
  被上限挡下的名额不会丢弃，而是累积为顺延量（``pending(w)``），
  满足 ``已生成 + 顺延 == 预算总量``（整数恒等，误差 0）。
* **时间曲线**：``phase`` 由种子的 SHA-256 摘要派生，跨进程稳定；
  均匀间隔由闭式解直接给出，不做累计求和，避免误差随波次增长。
* **可复现**：同种子同参数下 ``schedule`` 与 ``count`` 完全一致。
* **非法参数**：间隔、每波数量、上限、波次下标、种子各自抛出
  可区分的 ``ValueError`` 子类（``InvalidIntervalError``、
  ``InvalidPerWaveError``、``InvalidCapError``、``InvalidWaveError``、
  ``InvalidSeedError``），调用方可以按类型或消息区分。

参数校验与每波数量均为 O(1)，``schedule(n)`` 为 O(n)，
一万波可在数百毫秒以内完成。
"""

import hashlib
import math
import operator

__all__ = [
    "RespawnWave",
    "RespawnWaveError",
    "InvalidIntervalError",
    "InvalidPerWaveError",
    "InvalidCapError",
    "InvalidWaveError",
    "InvalidSeedError",
]


class RespawnWaveError(ValueError):
    """respawnwave 参数错误的基类（继承 ValueError，便于通用捕获）。"""


class InvalidIntervalError(RespawnWaveError):
    """间隔非法（非有限数或 <= 0）。"""


class InvalidPerWaveError(RespawnWaveError):
    """每波预算数量非法（非正整数）。"""


class InvalidCapError(RespawnWaveError):
    """单波上限非法（非正整数）。"""


class InvalidWaveError(RespawnWaveError):
    """波次下标非法（非非负整数，含 NaN）。"""


class InvalidSeedError(RespawnWaveError):
    """种子类型非法或不可复现。"""


# 2**64，用于把 64 位摘要映射到 [0, 1)。
_TWO64 = 1 << 64


def _as_positive_int(value, exc, name):
    """校验正整数，返回 Python ``int``；布尔不算合法整数。"""
    if isinstance(value, bool):
        raise exc("%s must be a positive integer, got bool" % name)
    try:
        ivalue = operator.index(value)
    except TypeError:
        raise exc("%s must be a positive integer, got %r" % (name, value))
    if ivalue <= 0:
        raise exc("%s must be a positive integer, got %r" % (name, value))
    return int(ivalue)


def _as_positive_float(value, exc, name):
    """校验有限正实数，返回 ``float``。"""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise exc("%s must be a finite number > 0, got %r" % (name, value))
    fvalue = float(value)
    if not math.isfinite(fvalue) or fvalue <= 0.0:
        raise exc("%s must be a finite number > 0, got %r" % (name, value))
    return fvalue


def _seed_key(seed):
    """把种子转成可跨进程复现的字节串键。

    只接受整型、有限浮点、``str`` 与 ``bytes``：这些类型的字符串表示
    在不同进程间稳定。``None``（系统熵）与任意对象（``repr`` 可能含
    地址）都无法保证复现，因此拒绝。
    """
    if isinstance(seed, bool):
        # 布尔是整型子类，按 0/1 处理，语义明确。
        return b"int:" + str(int(seed)).encode("ascii")
    if isinstance(seed, int):
        return b"int:" + str(seed).encode("ascii")
    if isinstance(seed, float):
        if not math.isfinite(seed):
            raise InvalidSeedError("seed must be finite, got %r" % (seed,))
        # repr 对同一浮点值稳定（跨进程一致）。
        return b"float:" + repr(seed).encode("ascii")
    if isinstance(seed, str):
        return b"str:" + seed.encode("utf-8")
    if isinstance(seed, (bytes, bytearray)):
        return b"bytes:" + bytes(seed)
    raise InvalidSeedError(
        "seed must be int, finite float, str or bytes, got %r" % (seed,)
    )


def _phase_from_seed(seed, interval):
    """由种子派生波次相位，返回 ``[0, interval)`` 内的 ``float``。

    使用 SHA-256 而非内置 ``hash``/``random``，保证在不同进程和不同
    ``PYTHONHASHSEED`` 下同一 (seed, interval) 得到完全相同的相位。
    """
    key = _seed_key(seed)
    digest = hashlib.sha256(b"respawnwave:" + key).digest()
    fraction = int.from_bytes(digest[:8], "big") / _TWO64
    # 乘区间得到相位；fraction < 1，故相位 < interval（舍入后仍成立）。
    phase = fraction * interval
    if phase >= interval:
        phase = math.nextafter(interval, 0.0)
    return float(phase)


class RespawnWave:
    """预算 + 难度曲线上限约束下的重生波次生成器。"""

    def __init__(self, interval, per_wave, cap, seed):
        """构造。

        ``interval`` 有限且 > 0；``per_wave``、``cap`` 为正整数；
        ``seed`` 为可稳定复现的整型/有限浮点/字符串/字节串。
        """
        self._interval = _as_positive_float(
            interval, InvalidIntervalError, "interval"
        )
        self._per_wave = _as_positive_int(
            per_wave, InvalidPerWaveError, "per_wave"
        )
        self._cap = _as_positive_int(cap, InvalidCapError, "cap")
        self._seed_key = _seed_key(seed)
        self._phase = _phase_from_seed(seed, self._interval)
        # 两约束同时生效：数量取预算与上限的较小值。
        self._count = min(self._per_wave, self._cap)

    # ------------------------------------------------------------------
    # 只读属性（便于检查与调试；不改变公开行为）
    # ------------------------------------------------------------------
    @property
    def interval(self):
        return self._interval

    @property
    def per_wave(self):
        return self._per_wave

    @property
    def cap(self):
        return self._cap

    @property
    def phase(self):
        return self._phase

    @property
    def seed(self):
        return self._seed_key

    def __repr__(self):
        return "RespawnWave(interval=%r, per_wave=%r, cap=%r, seed=%r)" % (
            self._interval,
            self._per_wave,
            self._cap,
            self._seed_key,
        )

    # ------------------------------------------------------------------
    # 时间表
    # ------------------------------------------------------------------
    def schedule(self, n):
        """返回前 ``n`` 波的重生时刻（``list[float]``，严格递增）。

        第 ``i`` 波时刻为 ``phase + i * interval``：直接闭式求值，
        不做累计加法，因此误差不随 ``i`` 累积；相邻间隔
        ``schedule[i+1] - schedule[i]`` 与 ``interval`` 的差仅在
        浮点舍入量级（通常 ≤ 1e-12，远小于 1e-9）。
        """
        if isinstance(n, bool):
            raise InvalidWaveError(
                "schedule n must be a positive integer, got bool"
            )
        try:
            count = operator.index(n)
        except TypeError:
            raise InvalidWaveError(
                "schedule n must be a positive integer, got %r" % (n,)
            )
        if count <= 0:
            raise InvalidWaveError(
                "schedule n must be a positive integer, got %r" % (n,)
            )
        interval = self._interval
        phase = self._phase
        # 列表推导保持 O(n)；float 常量在循环外取出。
        return [phase + i * interval for i in range(count)]

    # ------------------------------------------------------------------
    # 每波数量
    # ------------------------------------------------------------------
    def count(self, wave):
        """返回第 ``wave`` 波（0 起）的数量，始终为 ``int``。

        数量为 ``min(per_wave, cap)``；超出的预算不丢弃，
        见 :meth:`pending`。
        """
        self._check_wave(wave)
        return self._count

    def pending(self, wave):
        """返回第 ``wave`` 波结束后顺延到下一波的数量（``int``）。

        ``pending(w)`` 等于截至该波被上限挡下的累计名额：
        ``max(0, (w + 1) * (per_wave - cap))``。它只增不减地累积，
        且与 :meth:`count` 满足守恒：``spawned(w) + pending(w) ==
        (w + 1) * per_wave``（整数恒等）。
        """
        index = self._check_wave(wave)
        if self._per_wave <= self._cap:
            return 0
        return (index + 1) * (self._per_wave - self._cap)

    def spawned(self, wave):
        """返回截至第 ``wave`` 波（含）累计生成的数量。"""
        index = self._check_wave(wave)
        return (index + 1) * self._count

    def budget(self, wave):
        """返回截至第 ``wave`` 波（含）累计授予的预算名额。"""
        index = self._check_wave(wave)
        return (index + 1) * self._per_wave

    def counts(self, n):
        """返回前 ``n`` 波的每波数量列表（``n`` 个相同整数）。"""
        if isinstance(n, bool):
            raise InvalidWaveError(
                "counts n must be a positive integer, got bool"
            )
        try:
            count = operator.index(n)
        except TypeError:
            raise InvalidWaveError(
                "counts n must be a positive integer, got %r" % (n,)
            )
        if count <= 0:
            raise InvalidWaveError(
                "counts n must be a positive integer, got %r" % (n,)
            )
        return [self._count] * count

    # ------------------------------------------------------------------
    # 内部校验
    # ------------------------------------------------------------------
    @staticmethod
    def _check_wave(wave):
        """校验波次下标：非负整数；``float('nan')`` 等一律 ValueError。"""
        if isinstance(wave, bool):
            raise InvalidWaveError(
                "wave index must be a non-negative integer, got bool"
            )
        try:
            index = operator.index(wave)
        except TypeError:
            raise InvalidWaveError(
                "wave index must be a non-negative integer, got %r" % (wave,)
            )
        if index < 0:
            raise InvalidWaveError(
                "wave index must be a non-negative integer, got %r" % (wave,)
            )
        return int(index)
