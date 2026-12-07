---
name: plane-sheet-fea
description: 平面钣金/板件(plane-stress)有限元仿真与应力导向拓扑优化：导入 DXF → 三角网格 → von Mises 云图 / 主应力流向 / 位移 → 应力导向减重(放孔或扩大低应力孔) / 沿σ1加筋 → 圆弧化 DXF 导出并回读校验面积。适用于面内受力的薄板、机械臂连杆、连接板、支架；材料含 6061-T6 / 5052 / 7075 / 2024 / 钢。Use for 2D sheet-metal or plate FEA, in-plane loads, DXF in/out, topology lightening, stress-flow plots, and clean arc DXF export.
trigger_keywords: ["平面应力", "钣金", "板件", "DXF仿真", "有限元", "FEA", "plane stress", "sheet metal", "topology optimization", "拓扑优化", "减重", "轻量化", "应力流向", "主应力", "σ1", "sigma1", "von Mises", "位移", "形变", "安全系数", "圆弧化", "下料", "6061", "5052", "7075", "2024", "大臂", "小臂", "连杆", "连接板", "支架"]
---

# plane-sheet-fea

一套“**平面受力板件**”的仿真 + 拓扑优化 + 下料 DXF 导出工具。载荷在板平面内时，用 2D plane-stress 计算，速度快、结果用于方案比较足够。

## 工具位置
```bash
export PLANESIM_HOME="D:/Users/LEGLON-TR/Desktop/平面仿真"   # 默认位置，可覆盖
cd "$PLANESIM_HOME"
python -m planesim --help
```
依赖：numpy / scipy / shapely / ezdxf / triangle / matplotlib（见 `requirements.txt`）。

## 何时使用
- 有一张平面零件 DXF（外轮廓 + 孔），关心**面内**弯剪/拉压下的应力与位移。
- 想按应力做减重（轻量化）、看主应力流向、并把结果导出成可激光下料的圆弧 DXF。
- 不适用：面外弯曲、扭转、失稳屈曲、复杂 3D 装配（改用壳单元/3D 软件）。

## 标准流程（详见 `docs/WORKFLOW.md`）
1. `geometry.read_dxf` 读几何；`geometry.auto_supports` 自动找“大孔=加载端 / 顶部螺栓群=固定端”。
2. `fea.run_case` 平面应力求解；`plotting.plot_fea` 出 **von Mises + σ1 流向 + 位移** 三图。
3. `topo.stress_lighten`（实心板放孔）或 `topo.enlarge_low_stress_holes`（已多孔件扩孔）；
   需要时可 `topo.add_principal_bridges` 沿 σ1 加细筋。
4. `dxfio.export_arc_dxf` 圆弧化导出；`dxfio.measure_dxf` 回读实测面积/切除率。
5. 对优化件再次 `fea.run_case`，对比应力、位移、安全系数。

## 常用命令
```bash
# FEA + 三视图（自动识别支撑/加载）
python -m planesim fea --dxf part.dxf --material 6061-T6 --thickness 4 --force 49.03 \
        --load-dir -1,0 --out result

# 应力导向减重 + 复算（多孔件自动改为扩大低应力孔）
python -m planesim optimize --dxf part.dxf --material 6061-T6 --thickness 4 \
        --force 49.03 --target-removed 0.20 --arc --out part_opt.dxf

# 仅圆弧化 DXF（圆孔→CIRCLE，其余→最少的真弧）
python -m planesim arcify --dxf part.dxf --out part_arc.dxf --level balanced

# 校验某 DXF 的材料面积/切除率
python -m planesim verify --dxf part_arc.dxf --ref-area 18093.5
```

手动指定边界（自动识别不可靠时）：
```bash
python -m planesim fea --dxf part.dxf --fixed-xy 216,679 --fixed-xy 224,665 \
        --load-xy 272,403 --fixed-r 6 --load-r 50 --load-dir -1,0 --force 49.03
```

## Python API（最小示例）
```python
from planesim import geometry, materials, fea, plotting, topo, dxfio

part, circles, _ = geometry.read_dxf("part.dxf")
mat = materials.get_material("6061-T6")
sup = geometry.auto_supports(part, circles)
case = fea.run_case(part, fixed_pts=sup["fixed_pts"], load_pt=sup["bore"][:2],
                    load_dir=(-1,0), F=49.03, material=mat, thickness=4.0,
                    load_r=sup["bore"][2]+15)
s = plotting.plot_fea(case, "fea.png", label="6061-T6", force=49.03,
                      thickness=4.0, bore_xy=sup["bore"])
field = fea.make_field(case["res"])
part2, n, grow, rem = topo.enlarge_low_stress_holes(part, field, 0.20, body_max=s["body_max"])
dxfio.export_arc_dxf(part2, "part_opt.dxf", level="balanced")
dxfio.measure_dxf("part_opt.dxf", reference_area=part.area)
```

## 关键约定（务必遵守）
- **单位**：mm / N / MPa；密度 t·mm⁻³。
- **只算面内载荷**；横向悬臂载荷当作最坏弯曲工况。
- 报告用 **body-max**（去掉边界 1.5 mm 的实体最大值）；**raw max** 是边界尖点奇异，不能当设计应力。
- **应力与 E 无关**（ν 相同）：换材料只改位移(∝1/E)与安全系数。
- 厚度缩放：应力、位移都 ≈ **1/t**（4 mm 的结果可线性换算到 3 mm 等）。
- 圆弧化 `level`：`faithful` 最贴形 / `balanced` 默认 / `simple` 节点更少但孔形会简化；导出后**必须** `measure_dxf` 回读面积。
- 保留高应力外缘带、通往轴承孔的主筋、轴承座圈(≥5 mm)、螺栓凸台。

## 材料库（`python -m planesim materials`）
| 牌号 | E (MPa) | 屈服 (MPa) |
|---|---|---|
| 6061-T6 | 68900 | 276 |
| 5052-H32 | 70000 | 193 |
| 5052-H34 | 70000 | 215 |
| 7075-T6 | 71700 | 503 |
| 2024-T3 | 73100 | 345 |
| Q235 | 206000 | 235 |
| 304 | 193000 | 205 |

## 输出
- `*.png`：von Mises + σ1 主应力流向 + 位移 三视图。
- `*.txt`：body-max、raw max、位移、安全系数。
- 优化件 DXF（闭合多段线/圆弧 + CIRCLE），及回读面积校验。
