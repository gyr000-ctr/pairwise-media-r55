# patrolai

## 题面（可直接粘贴）

巡逻路径规划与循环。约束：路点图必须求 2-opt 近似的巡逻回路，回路长度不超过暴力最优的 105%（≤5 个路点时与暴力一致）；往返/循环两种模式的位置与解析式 ≤1e-9；到达判定用剩余距离阈值且不越点；等待时间为闭式解；目标丢失后回到最近路点（距离 ≤1 step）；10 万次更新不超过 400 ms；非法路点可区分报错。 工作目录为仓库内的 patrolai/。 验收：cd patrolai && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd patrolai && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：游戏开发
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
