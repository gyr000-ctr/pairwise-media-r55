# respawnwave

## 题面（可直接粘贴）

重生波次（预算与曲线双约束）。约束：每波数量受预算与难度曲线同时约束，种类 ≤6 时必须与整数规划暴力最优对照（总价值差 ≤0）；重生时刻按间隔均匀分布且与解析式 ≤1e-9；溢出顺延到下一波且不丢量（总量守恒 ≤1e-12）；同种子可复现；1 万波不超过 500 ms；非法间隔与非法上限可区分报错。 工作目录为仓库内的 respawnwave/。 验收：cd respawnwave && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd respawnwave && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：游戏开发
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
