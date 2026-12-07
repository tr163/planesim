# 完整工作流：从 DXF 到可下料的减重板件

本文件描述一套已经验证过的、可重复的流程。所有步骤都可用 `python -m planesim`
或 Python API 完成。

## 0. 输入要求
- 一张**平面**零件 DXF：外轮廓 + 孔（减重孔、轴承孔、螺栓孔）。
- 已知：材料、板厚、载荷（大小/方向/作用点）、固定区域。
- 只适用于**面内受力**（弯剪/拉压）。有面外弯、扭转、失稳时改用壳/3D。

## 1. 读几何
```python
from planesim import geometry
part, circles, faces = geometry.read_dxf("part.dxf")
```
- `part` 是 Shapely `Polygon`：外轮廓 + 全部孔。
- `circles` 保留原始圆实体，用于识别轴承孔/螺栓孔。
- 自动裁切：按圆孔包围盒裁掉图纸其它内容；`region=(x0,x1,y0,y1)` 可手动指定。

## 2. 定义工况
典型悬臂（机械臂连杆）：
- **固定端**：顶部螺栓群（6×M5 之类）。
- **加载端**：底部大轴承孔，横向力 F（N）。
```python
sup = geometry.auto_supports(part, circles)   # {'bore':(x,y,r), 'fixed_pts':[(x,y)...]}
```
自动规则：最大圆=加载端；包围盒上部 62% 带内、半径<4 mm 的圆群（取出现最多的半径）=
固定螺栓。特殊件请显式给 `fixed_pts` / `load_pt`。

## 3. 平面应力 FEA
```python
from planesim import materials, fea, plotting
mat = materials.get_material("6061-T6")
case = fea.run_case(part, fixed_pts=sup["fixed_pts"], load_pt=sup["bore"][:2],
                    load_dir=(-1, 0), F=49.03, material=mat, thickness=4.0,
                    load_r=sup["bore"][2] + 15)
s = plotting.plot_fea(case, "fea.png", label="6061-T6", force=49.03, thickness=4.0,
                      bore_xy=sup["bore"])
```
输出：
- **body-max von Mises**：去掉边界 1.5 mm 的实体最大值（设计应力）。
- **raw max**：含边界尖点奇异，偏大，不作为设计值。
- **位移**：最大点 + 加载孔端位移矢量。
- **安全系数** = 屈服 / body-max。

要点：
- 线弹性平面应力下**应力场与 E 无关**（ν 相同），换材料只改位移（∝1/E）和安全系数。
- 应力/位移对厚度近似 **∝1/t**，可先算一种厚度再线性换算。

## 4. 应力导向拓扑减重
两种算法，按零件状态自动选择：

**A. 还比较“实心”的板 → 放减重孔** `topo.stress_lighten`
- 在低应力区按主应力方向布置槽孔，二分生长到目标切除率；
- 保留 `margin` 的外缘皮。

**B. 已经是多孔结构 → 扩大低应力孔** `topo.enlarge_low_stress_holes`
- 只扩大“孔周应力 < 0.30×body-max”的异形减重孔；
- 自动保护小功能孔（拟合半径 ≤3.5 mm）和大轴承孔；
- 逐步扩大，若会导致零件断开则停止；保留 `skin` 外缘皮。

**C. 加筋** `topo.add_principal_bridges`
- 在最大减重孔内，沿 **σ1 主应力方向**加细筋（直线或曲线），提高刚度；
- 跳过安装孔/轴承孔。

## 5. 复算与校验
```python
case2 = fea.run_case(part2, fixed_pts=sup["fixed_pts"], load_pt=sup["bore"][:2],
                     load_dir=(-1,0), F=49.03, material=mat, thickness=4.0,
                     load_r=sup["bore"][2]+15)
```
对比：面积(质量)、body-max、位移、安全系数。

## 6. 圆弧化 DXF 导出（激光下料友好）
```python
from planesim import dxfio
info = dxfio.export_arc_dxf(part2, "part_opt.dxf", level="balanced")
m = dxfio.measure_dxf("part_opt.dxf", reference_area=part.area)
print(m["material_area"], m["removed"])
```
- 圆孔 → `CIRCLE`；其余轮廓 → **最少的真圆弧段**（bulge 多段线），全部闭合。
- `level`: `faithful`（更贴形、节点多）/ `balanced`（默认）/ `simple`（更少节点、形状会略有简化）。
- 导出后**回读实测面积**，保证和报告的切除率一致。

## 7. 经验规则
- 保留外缘高应力带、通往轴承孔的斜向主筋、轴承座圈（≥5 mm）、螺栓凸台。
- 减重孔尽量沿**臂长方向**拉长（顺 σ1），不要横向切断主筋。
- 圆弧化越激进→节点越少但孔形越简化；优先用 `balanced`，关键孔用 `faithful`。
- CST 位移偏刚 5–15%；安全系数富余很大时问题不大，关键件用商业软件复核。
