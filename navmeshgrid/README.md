# navmeshgrid

## 题面（可直接粘贴）

导航网格（凸多边形）与最近点查询。约束：点在多边形内判定与射线法一致（≤1e-12）；最近点在多边形边上或内部，距离与暴力逐边投影一致（≤1e-9）；跨多边形路径的端口中点必须落在共享边上（≤1e-9）；1 万多边形不超过 500 ms；非法多边形可区分报错。 工作目录为仓库内的 navmeshgrid/。 验收：cd navmeshgrid && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd navmeshgrid && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：游戏开发
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
