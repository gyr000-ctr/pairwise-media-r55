"""navmeshgrid 核心 API（初始未实现，仅标准库）。"""


class NavMesh:
    def __init__(self, polys):
        """构造"""
        raise NotImplementedError

    def contains(self, i, p):
        """是否在内"""
        raise NotImplementedError

    def closest(self, p):
        """最近点"""
        raise NotImplementedError

    def portal(self, a, b):
        """端口中点"""
        raise NotImplementedError
