# bioSCI-Skills

我们用高级 Agent 把实际科研项目中的操作、判断依据和核验步骤蒸馏成可复用的 Skills。这里的第一个工具是 **[vina-dock-figure](Skills/vina-dock-figure/)**，用于蛋白质与小分子对接、共晶验证和科研作图。

![vina-dock-figure 分子对接与科研作图。人源 CRBN 口袋中的 S 型泊马度胺代表构象，画面为同一构象的视角旋转](docs/images/vina-dock-figure.gif)

[快速上手](#快速上手) · [使用说明](Skills/vina-dock-figure/references/使用说明.md) · [案例与数据来源](Skills/vina-dock-figure/references/案例记录.md) · [Skill 入口](Skills/vina-dock-figure/SKILL.md)

## 用一个共晶结构检验对接结果

把泊马度胺从人源 CRBN 的共晶结构中取出，再从 SMILES 独立生成起始构象，能找回原来的结合姿势吗？

我们选用 [PDB 8OIZ](https://www.rcsb.org/structure/8OIZ) 的 B 链，以共晶配体 [Y70](https://www.rcsb.org/ligand/Y70) 定位口袋。在 5 次 AutoDock Vina 搜索中，每次取排名第一的构象，再选出评分居中的那一个。它与共晶姿势的 **20 个重原子 RMSD 为 0.316 Å**，在受体坐标系内直接计算，未先拟合两个配体。

| 预测姿势与共晶对照 | 同一预测构象的口袋特写 |
|:---:|:---:|
| ![蓝色是预测构象，橙色是共晶 Y70](Skills/vina-dock-figure/assets/crbn/examples/Crystal_overlay.png) | ![S 型泊马度胺与 His378、Trp380、Trp400 的距离](Skills/vina-dock-figure/assets/crbn/examples/S-POM_Pocket.png) |
| 蓝色为预测，橙色为共晶。图中数值保留两位小数。 | 蓝色虚线标出最近重原子距离，单位为 Å。 |
| [叠图 PDF](Skills/vina-dock-figure/assets/crbn/examples/Crystal_overlay.pdf) · [五场景 PyMOL 会话](Skills/vina-dock-figure/assets/crbn/examples/CRBN_S_POM_compare.pse) | [含受体全景的整图](Skills/vina-dock-figure/assets/crbn/examples/S-POM.png) · [SVG](Skills/vina-dock-figure/assets/crbn/examples/S-POM.svg) · [双语图注](Skills/vina-dock-figure/assets/crbn/examples/S-POM.md) |

这个结果回答了在已知口袋中能否重现晶体姿势。它不能代表对未知靶点的预测精度。

## 从评分表看候选分子的结构

用同一个 CRBN 受体和搜索框比较 8 个分子。下图按各分子五次首位评分的中位数从低到高排列，展示前三个结构。对照它们的氨基和羰基位置，可以更快看出分子间的差别。

![S 型沙利度胺、泊马度胺和来那度胺的二维化学结构及 Vina 评分](Skills/vina-dock-figure/assets/crbn/examples/Candidates.png)

[查看 8 个分子的原始评分表](Skills/vina-dock-figure/assets/crbn/screening.csv) · [打开候选结构 PDF](Skills/vina-dock-figure/assets/crbn/examples/Candidates.pdf)

`shortlist` 读取已有评分表，支持自选 Top N，输出入选 CSV、分页图和每个分子的独立 SVG。宣传片的“一万选十”是规模示意。本仓库的 `run` 每次计算一个配体，批量任务需另行调度。

## 两种不同的口袋画法

| CRBN · S 型沙利度胺 | IDO1 · 吲哚-3-甲醛 |
|:---:|:---:|
| ![沙利度胺口袋，显示三处最近重原子距离](Skills/vina-dock-figure/assets/crbn/examples/S-THA_Pocket.png) | ![IDO1 保留血红素和铁原子，显示五处近邻](Skills/vina-dock-figure/assets/ido1/examples/Pocket.png) |
| 选取三个近邻，保持配体轮廓清晰。[测距表](Skills/vina-dock-figure/assets/crbn/examples/S-THA_contacts.csv) · [PyMOL 会话](Skills/vina-dock-figure/assets/crbn/examples/S-THA.pse) | 保留血红素和铁原子，可切换为[三处测距的精简版](Skills/vina-dock-figure/assets/ido1/examples/Pocket_three.png)。 |

图中 Affinity 为 Vina 预测评分，单位为 kcal/mol。评分供筛选参考，实验亲和力和生物活性仍需验证。单凭距离不能确定氢键或金属配位。

## 快速上手

**只想看图**　点击上方任一图片，或下载仓库后用浏览器打开 `Skills/vina-dock-figure/示例图册.html`。浏览图册无需安装计算软件。

**通过 Agent 使用**　把整个 [vina-dock-figure 文件夹](Skills/vina-dock-figure/) 放入智能体的技能目录，保留其中的 `assets`、`references` 和 `scripts`。可在支持本地 Skills 与脚本执行的 WorkBuddy、Codex 等环境中按各自方式加载。下面是一条 Codex 调用示例。

> 用 $vina-dock-figure 重绘内置的 CRBN 与泊马度胺案例，给我共晶叠图、口袋测距图和可编辑的 PyMOL 会话。保留原构象，不重新对接。

**通过命令行复现**　以下命令从仓库根目录运行。完整环境在 Linux x86_64 和 Python 3.12 上验证过。首次安装依赖需要联网，内置案例可离线重绘。

```bash
S="Skills/vina-dock-figure"
python3.12 -m venv .venv-vina
P=".venv-vina/bin/python"
"$P" -m pip install --only-binary=:all: -r "$S/scripts/linux-py312.lock"
"$P" "$S/scripts/workflow.py" doctor

# 从已保存的构象重绘，核对共晶偏差
"$P" "$S/scripts/workflow.py" example --case crbn --out results/crbn

# 从已有评分表生成前三名的二维结构图
"$P" "$S/scripts/workflow.py" shortlist "$S/assets/crbn/screening.csv" --top 3 --out results/top3
```

每次选择新的输出目录。重绘后，先打开 `results/crbn/figure/Panel.png` 看全景与口袋，再看 `results/crbn/qa/overlay.json` 核对偏差。要从已制备受体重新运行搜索，在 `example` 命令中加 `--recompute`。

| 你手里的材料 | 使用入口 | 参考文件 |
|---|---|---|
| 受体 PDB、已有三维 SDF | `plot` 重绘并保留构象 | [无图号配置](Skills/vina-dock-figure/assets/crbn/plot.json) |
| 已核实的受体、口袋与配体 | `run` 对接、汇总并出图 | [单配体配置](Skills/vina-dock-figure/assets/crbn/run.json) |
| 含 `id,smiles,score` 的 CSV | `shortlist` 排序并绘制结构 | [示例 CSV](Skills/vina-dock-figure/assets/crbn/screening.csv) |

更换体系时，请重新核对物种、受体状态、口袋、配体手性和辅基。具体准备方法、参数与交付文件见[使用说明](Skills/vina-dock-figure/references/使用说明.md)。
