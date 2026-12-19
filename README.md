# bioSCI-Skills

**简体中文** · [English](README.en.md)

我们把实际科研项目中的操作、判断依据和核验步骤整理成可复用的 Agent Skills。这里有两个独立工具，分别用于寻找结合姿势和跟踪姿势随时间的变化。

[快速上手](#快速上手) · [分子动力学案例](#分子动力学) · [分子对接案例](#分子对接)

[![gmx-md-figure 分子动力学与科研作图。NLRP3 口袋中的 BAL-1516 与配体重原子 RMSD 同步回放](docs/images/gmx-md-figure.gif)](Skills/gmx-md-figure/)

**[gmx-md-figure](Skills/gmx-md-figure/SKILL.md)** · [使用说明](Skills/gmx-md-figure/references/使用说明.md) · 32 秒宣传片 [横版 MP4](docs/videos/gmx-md-figure-16x9.mp4?raw=true) / [竖版 MP4](docs/videos/gmx-md-figure-9x16.mp4?raw=true)

[![vina-dock-figure 分子对接与科研作图。人源 CRBN 口袋中的 S 型泊马度胺代表构象，画面为同一构象的视角旋转](docs/images/vina-dock-figure.gif)](Skills/vina-dock-figure/)

**[vina-dock-figure](Skills/vina-dock-figure/SKILL.md)** · [使用说明](Skills/vina-dock-figure/references/使用说明.md) · [案例与数据来源](Skills/vina-dock-figure/references/案例记录.md)

## 分子动力学

**配体在口袋里移动了多少？** 我们以 [PDB 9IHN](https://www.rcsb.org/structure/9IHN) 的 NLRP3 与 BAL-1516 复合物为起点，回放三条各 2 ns 的 GROMACS 轨迹。每条轨迹使用不同的初速度。对齐时只用起始配体 8 Å 内的口袋主链，配体本身不参与拟合。

分子动力学动图取自种子 73121，每 20 ps 显示一个实际构象。青色线框是最小化前的参考姿势，右下角是当前帧的配体重原子 RMSD。完整宣传片以 10 ps 间隔回放，并展示三次重复和科研图。

| 位移与接触随时间的变化 | 哪些残基持续接触配体？ |
|:---:|:---:|
| [![配体及口袋 RMSD、起始接触保留率和最近重原子距离](Skills/gmx-md-figure/assets/figures/Dynamics.png)](Skills/gmx-md-figure/assets/figures/Dynamics.pdf) | [![最初接触配体的 18 个残基在最后 1 ns 的接触占有率与 Cα 波动](Skills/gmx-md-figure/assets/figures/Contacts.png)](Skills/gmx-md-figure/assets/figures/Contacts.pdf) |
| 每点为 50 ps 窗口均值。[PDF](Skills/gmx-md-figure/assets/figures/Dynamics.pdf) · [SVG](Skills/gmx-md-figure/assets/figures/Dynamics.svg) · [分窗数据](Skills/gmx-md-figure/assets/figures/trends.csv) | 以 4 Å 为接触阈值。[PDF](Skills/gmx-md-figure/assets/figures/Contacts.pdf) · [SVG](Skills/gmx-md-figure/assets/figures/Contacts.svg) · [逐残基表](Skills/gmx-md-figure/assets/figures/residues.csv) |

最后 1 ns，配体重原子 RMSD 的三次均值分别为 0.903、0.813 和 0.877 Å，等权汇总为 **0.864 ± 0.046 Å**（重复间均值 ± 样本标准差）。这组数据描述短程位移，不能据此判断长期稳定性、亲和力或活性。

每条轨迹的原始统计表每 2 ps 记录一次，最后 1 ns 有 500 个观测。留存坐标在前 250 ps 每 2 ps 一帧，续跑段每 10 ps 一帧。仅用最后 1 ns 的 100 帧坐标复算，结果为 0.872 ± 0.041 Å。独立重复数始终为 3。

[按重复汇总](Skills/gmx-md-figure/assets/figures/replicates.csv) · [中英文图注](Skills/gmx-md-figure/assets/figures/Results.md) · [质控记录](Skills/gmx-md-figure/assets/figures/quality.json) · [案例与数据来源](Skills/gmx-md-figure/references/案例记录.md)

## 分子对接

### 用一个共晶结构检验对接结果

把泊马度胺从人源 CRBN 的共晶结构中取出，再从 SMILES 独立生成起始构象，能找回原来的结合姿势吗？

我们选用 [PDB 8OIZ](https://www.rcsb.org/structure/8OIZ) 的 B 链，以共晶配体 [Y70](https://www.rcsb.org/ligand/Y70) 定位口袋。在 5 次 AutoDock Vina 搜索中，每次取排名第一的构象，再选出评分居中的那一个。它与共晶姿势的 **20 个重原子 RMSD 为 0.316 Å**，在受体坐标系内直接计算，未先拟合两个配体。

| 预测姿势与共晶对照 | 同一预测构象的口袋特写 |
|:---:|:---:|
| ![蓝色是预测构象，橙色是共晶 Y70](Skills/vina-dock-figure/assets/crbn/examples/Crystal_overlay.png) | ![S 型泊马度胺与 His378、Trp380、Trp400 的距离](Skills/vina-dock-figure/assets/crbn/examples/S-POM_Pocket.png) |
| 蓝色为预测，橙色为共晶。图中数值保留两位小数。 | 蓝色虚线标出最近重原子距离，单位为 Å。 |
| [叠图 PDF](Skills/vina-dock-figure/assets/crbn/examples/Crystal_overlay.pdf) · [五场景 PyMOL 会话](Skills/vina-dock-figure/assets/crbn/examples/CRBN_S_POM_compare.pse) | [含受体全景的整图](Skills/vina-dock-figure/assets/crbn/examples/S-POM.png) · [SVG](Skills/vina-dock-figure/assets/crbn/examples/S-POM.svg) · [双语图注](Skills/vina-dock-figure/assets/crbn/examples/S-POM.md) |

这个结果回答了在已知口袋中能否重现晶体姿势。它不能代表对未知靶点的预测精度。

### 从评分表看候选分子的结构

用同一个 CRBN 受体和搜索框比较 8 个分子。下图按各分子五次首位评分的中位数从低到高排列，展示前三个结构。对照它们的氨基和羰基位置，可以更快看出分子间的差别。

![S 型沙利度胺、泊马度胺和来那度胺的二维化学结构及 Vina 评分](Skills/vina-dock-figure/assets/crbn/examples/Candidates.png)

[查看 8 个分子的原始评分表](Skills/vina-dock-figure/assets/crbn/screening.csv) · [打开候选结构 PDF](Skills/vina-dock-figure/assets/crbn/examples/Candidates.pdf)

`shortlist` 读取已有评分表，支持自选 Top N，输出入选 CSV、分页图和每个分子的独立 SVG。宣传片的“一万选十”是规模示意。`vina-dock-figure` 的 `run` 每次计算一个配体，批量任务需另行调度。

### 两种不同的口袋画法

| CRBN · S 型沙利度胺 | IDO1 · 吲哚-3-甲醛 |
|:---:|:---:|
| ![沙利度胺口袋，显示三处最近重原子距离](Skills/vina-dock-figure/assets/crbn/examples/S-THA_Pocket.png) | ![IDO1 保留血红素和铁原子，显示五处近邻](Skills/vina-dock-figure/assets/ido1/examples/Pocket.png) |
| 选取三个近邻，保持配体轮廓清晰。[测距表](Skills/vina-dock-figure/assets/crbn/examples/S-THA_contacts.csv) · [PyMOL 会话](Skills/vina-dock-figure/assets/crbn/examples/S-THA.pse) | 保留血红素和铁原子，可切换为[三处测距的精简版](Skills/vina-dock-figure/assets/ido1/examples/Pocket_three.png)。 |

图中 Affinity 为 Vina 预测评分，单位为 kcal/mol。评分供筛选参考，实验亲和力和生物活性仍需验证。单凭距离不能确定氢键或金属配位。

## 快速上手

**先看效果**　下载仓库后，用浏览器打开对应 Skill 目录中的 [分子动力学图册](Skills/gmx-md-figure/示例图册.html) 或 [分子对接图册](Skills/vina-dock-figure/示例图册.html)。查看图册无需安装计算软件。

**通过 Agent 使用**　从 [Skills](Skills/) 中选择 `gmx-md-figure` 或 `vina-dock-figure`，将完整文件夹放入智能体的技能目录。两者可以并存。WorkBuddy、Codex 等支持本地 Skills 的智能体还需具备脚本执行权限和相应的科学计算环境。可直接尝试以下请求。

> 用 $gmx-md-figure 复算内置的 9IHN 存档，按初速度汇总最后 1 ns 的配体 RMSD，给我接触占有率图、Cα RMSF 图和中文结果。

> 用 $vina-dock-figure 重绘内置的 CRBN 与泊马度胺案例，给我共晶叠图、口袋测距图和可编辑的 PyMOL 会话。保留原构象，不重新对接。

**通过命令行复现**　以下命令从仓库根目录运行，按需选择一个或两个独立环境。已在 Linux x86_64 和 Python 3.12 上验证。首次安装依赖需要联网，内置案例可离线复现。每次运行请使用新的输出目录。

### 复算分子动力学轨迹

```bash
S="Skills/gmx-md-figure"
python3.12 -m venv .venv-md
P=".venv-md/bin/python"
"$P" -m pip install -r "$S/requirements.txt"
"$P" "$S/scripts/workflow.py" doctor
"$P" "$S/scripts/workflow.py" example --out results/9ihn
```

先看 `results/9ihn/Results.md` 和 `replicates.csv`，再打开 `Dynamics.pdf` 和 `Contacts.pdf`。这一步只复算已有数据，无需 GROMACS。

| 你手里的材料 | 使用入口 | 参考文件 |
|---|---|---|
| 参考 GRO 和已有 XTC | `index` 生成映射草稿，核对后用 `analyze` 复算 | [轨迹输入与时间轴](Skills/gmx-md-figure/references/轨迹输入.md) |
| 已参数化并装盒的溶质 | `prepare` 加水、加盐和最小化，`run` 分阶段运行 | [GROMACS 运行说明](Skills/gmx-md-figure/references/GROMACS.md) |
| 本工具生成的任务与检查点 | `extend` 续跑，`collect` 按独立初速度汇总 | [续跑和质控](Skills/gmx-md-figure/references/GROMACS.md) |

新模拟需另装 GROMACS 并核实拓扑、力场、质子化和约束。对接得到的三维姿势可作为建模起点，仍需完成参数化。`run` 默认只生成计划，正式计算使用 `--mode production`。

### 复现分子对接与候选结构图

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

更换体系时，请重新核对物种、受体状态、口袋、配体手性和辅基。具体准备方法、参数与交付文件见[对接使用说明](Skills/vina-dock-figure/references/使用说明.md)。
