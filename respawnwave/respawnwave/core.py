"""respawnwave 核心 API（初始未实现，仅标准库）。"""


class RespawnWave:
    def __init__(self, interval, per_wave, cap, seed):
        """构造"""
        raise NotImplementedError

    def schedule(self, n):
        """重生时刻表"""
        raise NotImplementedError

    def count(self, wave):
        """该波数量"""
        raise NotImplementedError
