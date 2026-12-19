# NLRP3 · BAL-1516 (9IHN)

归档回放。每条重复的 RMSD 来自 2 ps 间隔的原始统计表，接触指标来自留存 XTC。0–250 ps 的坐标间隔为 2 ps，260–2,000 ps 为 10 ps。每点为 50 ps 不重叠时间窗内所有对应观测的均值，绘于窗中心，左开右闭，首窗含 0 ps。

汇总窗口为 1000 < t ≤ 2000 ps。每条重复使用 500 个 RMSD 观测和 100 帧接触坐标。先在各重复内平均，后对 3 条重复等权汇总。± 表示重复均值的样本标准差。配体重原子 RMSD 为 **0.864 ± 0.046 Å**，口袋主链 RMSD 为 1.070 ± 0.181 Å。时间帧相关，不能充当独立重复。作为采样间隔对照，若仅用末段每条 100 帧留存坐标，配体 RMSD 为 0.872 ± 0.041 Å。

配体原子映射固定，以输入 GRO 为参考，仅拟合口袋主链。示例使用最小化前坐标。短程观察受截断封端、末端弱约束、质子化及力场假设影响。仅描述窗口内的几何变化，不能据此判断长期稳定性、收敛、亲和力或活性。接触距离本身不能证明氢键。

## 独立图注

**Dynamics · NLRP3 · BAL-1516 (9IHN)**　a，配体重原子 RMSD。b，口袋主链 RMSD。c，起始蛋白接触残基的保留百分比。d，蛋白与配体最近重原子距离。取起始配体 8 Å 内蛋白残基的 N、Cα、C、O 作刚体拟合，配体不参与拟合。接触阈值为重原子间距小于 4 Å。图例代表 3 条重复。归档回放。每条重复的 RMSD 来自 2 ps 间隔的原始统计表，接触指标来自留存 XTC。0–250 ps 的坐标间隔为 2 ps，260–2,000 ps 为 10 ps。每点为 50 ps 不重叠时间窗内所有对应观测的均值，绘于窗中心，左开右闭，首窗含 0 ps。

**Contacts · NLRP3 · BAL-1516 (9IHN)**　a，初始接触残基在汇总窗内的接触占有率。b，同一批残基的 Cα 相对于各自时间均值的均方根波动。逐重复统计，窗口 1000 < t ≤ 2000 ps，每条 100 帧，零占有率的柱高为零。两图的图例顺序均为 r73121, r73123, r73127。

**Dynamics · NLRP3 · BAL-1516 (9IHN).** a, Ligand heavy-atom RMSD. b, Pocket backbone RMSD. c, Fraction of initial protein contact residues retained. d, Minimum protein–ligand heavy-atom distance. Structures were fitted to the reference using only backbone N, Cα, C and O atoms of protein residues within 8 Å of the initial ligand. Ligand atom identities were fixed. Contacts required a heavy-atom distance below 4 Å. Colors and markers denote individual runs (n = 3). Panels a and b use archived 2-ps statistics, c and d use retained coordinates (every 2 ps through 250 ps and every 10 ps thereafter). Points represent all observations in successive 50-ps bins plotted at their centers. The first bin includes time zero. Other bins exclude their left endpoint.

**Contacts · NLRP3 · BAL-1516 (9IHN).** a, Contact occupancy of each initial contact residue. b, Cα root-mean-square fluctuation about its run-specific mean after the same fit. Bars show individual runs (n = 3, 100 coordinate frames per run, 1000 < t ≤ 2000 ps).
