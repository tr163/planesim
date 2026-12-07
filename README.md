# planesim — 平面钣金/板件仿真 + 拓扑优化

把一块**平面钣金/板件**的 DXF 变成：网格 → 平面应力有限元（von Mises / 主应力流向 / 位移）→ 应力导向减重 → 圆弧化 DXF 导出 → 面积校验全流程。

面向的是**面内受力**的薄板件（如机械臂大臂/小臂、连接板、支架），载荷在板平面内，按 **2D plane-stress** 计算即可，比 3D 快很多。

## 能力

| 模块 | 功能 |
|---|---|
| `planesim.geometry` | 读 DXF → 材料区域 Polygon（外轮廓 + 全部孔）；自动识别大孔与螺栓群 |
| `planesim.mesh` | 三角网格（`triangle`，带孔） |
| `planesim.fea` | 平面应力 CST 求解：von Mises、σ1/σ2、主应力方向 θ、位移；场插值 |
| `planesim.topo` | ① 应力导向放孔减重 `stress_lighten`；② 低应力孔扩大 `enlarge_low_stress_holes`；③ 沿 σ1 加细筋 `add_principal_bridges` |
| `planesim.dxfio` | 稠密多段线导出 / **真圆弧化**导出（圆孔→CIRCLE，其余→最少的弧段）/ 回读面积校验 |
| `planesim.plotting` | 应力云图 + 主应力流向(quiver) + 位移云图 |

单位：**mm / N / MPa / t·mm⁻³**。材料库：6061-T6、5052-H32/H34、7075-T6、2024-T3、Q235、304。

## 安装

```bash
cd 平面仿真
pip install -r requirements.txt
# 或者可编辑安装，获得 `planesim` 命令
pip install -e .
```

## 快速开始（CLI）

```bash
# 列出材料
python -m planesim materials

# 跑一次 FEA（自动识别大孔=加载端、顶部螺栓群=固定端）
python -m planesim fea --dxf part.dxf --material 6061-T6 --thickness 4 \
        --force 49.03 --load-dir -1,0 --out result

# 应力导向减重 + 复算（已经是多孔件时自动改为“扩大低应力孔”）
python -m planesim optimize --dxf part.dxf --material 6061-T6 --thickness 4 \
        --force 49.03 --target-removed 0.20 --arc --out part_opt.dxf

# 把任意 DXF 圆弧化（闭合实体、少节点）
python -m planesim arcify --dxf part.dxf --out part_arc.dxf --level balanced --ref-area 18093.5

# 只校验 DXF 的材料面积/切除率
python -m planesim verify --dxf part_arc.dxf --ref-area 18093.5
```

`fea` 会输出 `result.png`（三视图）和 `result.txt`（数值）；`optimize` 输出优化件 DXF、`*_FEA.png` 和前后对比。

手动指定支撑/加载（不用自动识别）：

```bash
python -m planesim fea --dxf part.dxf --fixed-xy 216,679 --fixed-xy 224,665 \
        --load-xy 272,403 --load-r 50 --fixed-r 6 --load-dir -1,0 --force 49.03
```

## Python API

```python
from planesim import geometry, materials, fea, plotting, topo, dxfio

part, circles, _ = geometry.read_dxf("part.dxf")
mat = materials.get_material("6061-T6")
sup = geometry.auto_supports(part, circles)      # bore + fixed bolts

case = fea.run_case(part, fixed_pts=sup["fixed_pts"], load_pt=sup["bore"][:2],
                    load_dir=(-1, 0), F=49.03, material=mat, thickness=4.0,
                    load_r=sup["bore"][2] + 15)
print(case["res"]["vm"][case["res"]["body"]].max())

s = plotting.plot_fea(case, "fea.png", label="6061-T6", force=49.03,
                      thickness=4.0, bore_xy=sup["bore"])

field = fea.make_field(case["res"])
part2, n, grow, rem = topo.enlarge_low_stress_holes(part, field, 0.20, body_max=s["body_max"])
dxfio.export_arc_dxf(part2, "part_opt.dxf", level="balanced")
dxfio.measure_dxf("part_opt.dxf", reference_area=part.area)
```

## 目录

```
planesim/            核心库（geometry/mesh/fea/topo/dxfio/plotting/cli）
examples/            示例脚本
tests/               自检（轴向杆解析解 + DXF 往返面积）
docs/WORKFLOW.md     完整工作流说明
skills/plane-sheet-fea/SKILL.md   给 agent 加载的 skill 定义
```

## 约定与限制

- **仅面内载荷**：适合横向弯剪/拉压；有面外弯、扭转、失稳时需 3D 或壳单元。
- 输入 DXF 需要**闭合轮廓**。`read_dxf` 会按圆孔包围盒自动裁切图纸。
- 网格为 CST（常应变三角），位移偏刚；结果用于方案比较足够，关键件建议在 SW/PrePoMax 复核。
- 应力峰值在**边界尖点**是奇异性，报告用“去掉 1.5 mm 边界后的实体最大值”。
- 圆弧化默认 `balanced`：圆孔转 CIRCLE、其余用尽量少的真弧段，并回读校验面积。
- 厚度统一：应力 ≈ 1/t、位移 ≈ 1/t，可先按 4 mm 算再线性换算。

## 许可
MIT License（见 [LICENSE](LICENSE)）。
