"""patrolai 核心 API（初始未实现，仅标准库）。"""


class PatrolAi:
    def __init__(self, waypoints, mode, wait):
        """构造"""
        raise NotImplementedError

    def step(self, dt):
        """推进"""
        raise NotImplementedError

    def index(self):
        """当前路点"""
        raise NotImplementedError

    def position(self):
        """当前坐标"""
        raise NotImplementedError
