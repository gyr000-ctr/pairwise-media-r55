# squadformation

## 题面（可直接粘贴）

编队槽位分配。约束：槽位按队形模板生成且与解析坐标一致（≤1e-9）；分配用匈牙利/贪心，总代价不超过贪心解（可测）；同一单位不重复占槽；旋转与间距参数线性作用；1 万单位不超过 700 ms；非法队形与非法间距可区分报错。 工作目录为仓库内的 squadformation/。 验收：cd squadformation && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd squadformation && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：游戏开发
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
