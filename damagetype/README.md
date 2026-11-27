# damagetype

## 题面（可直接粘贴）

伤害类型与最优拆分。约束：多类型混合伤害按抗性矩阵拆分，必须解线性规划求最大输出并与贪心拆分对照（最优性不劣于贪心）；抗性系数矩阵必须可逆，奇异时报错；单类型穿透后乘子 ≤1（≤1e-12）；免疫输出 0；负抗性放大但钳制到上限；1 万次结算不超过 400 ms；非法类型可区分报错。 工作目录为仓库内的 damagetype/。 验收：cd damagetype && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd damagetype && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：游戏开发
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
