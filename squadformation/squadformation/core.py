"""squadformation 核心 API（初始未实现，仅标准库）。"""


class Squad:
    def __init__(self, formation, spacing):
        """构造"""
        raise NotImplementedError

    def slots(self, center, rot):
        """槽位"""
        raise NotImplementedError

    def assign(self, units, center, rot):
        """分配"""
        raise NotImplementedError

    def cost(self, units, assign):
        """总代价"""
        raise NotImplementedError
