"""damagetype 核心 API（初始未实现，仅标准库）。"""


class DamageType:
    def __init__(self, resist, cap):
        """构造"""
        raise NotImplementedError

    def mitigate(self, dmg, kind, pen):
        """结算"""
        raise NotImplementedError

    def split(self, mixed, pen):
        """混合拆分"""
        raise NotImplementedError
