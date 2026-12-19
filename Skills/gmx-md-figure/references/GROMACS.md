# 已参数化复合物的 GROMACS 流程

以下 Bash 命令沿用[使用说明](使用说明.md)中的 S、P、W。计算从已参数化的溶质或已最小化体系开始。正式生产命令按实际任务运行，初次查看示例用 example 即可。每个输出目录独立，默认使用 CPU 和 4 个 OpenMP 线程。可指定 `--threads 8`、`--device auto` 或在支持非键与 PME GPU 加速时使用 `--device gpu`。

## 可选的重新制备

```bash
"$P" -B "$S/scripts/workflow.py" prepare --out "$W/prepared"
"$P" -B "$S/scripts/workflow.py" run --system "$W/prepared" --seed 73121 --mode preflight --out "$W/check"
```

默认从已装盒的 9IHN 溶质和配套拓扑重新加水、加盐及最小化。自有体系用 `prepare --input 数据目录`。该目录需与 [9IHN](../assets/9ihn/) 输入结构一致，含 start_solute.gro、index.json 及 system/md.top 和同层引用的 itp。必须是盒矢量有效、已核对原子顺序的干溶质。使用单个显式溶质键表和兼容的 SOL、NA、CL 名称。脚本仅从 molecules 表去除上述三类计数，需预先分开处理结构离子、保留水和其他组分。index.json 还需包含 heavy 重原子列表、n_bonds 显式键数。该分支面向与样例兼容的蛋白和配体拓扑，不能直接用于膜、共价或非标准金属中心。

原体系已用 1.2 nm 十二面体边距装盒。通过 spc216.gro 加溶剂坐标，水的相互作用由拓扑定义。0.15 M NaCl 加中和离子，替换水的种子为 3127。使用 HEAVY 位置约束，最陡下降最多 12,000 步，最大力低于 800 kJ mol⁻¹ nm⁻¹。检查蛋白 Cα 和分支手性、非键重原子近接、配体与辅因子位移。重新生成的水环境和最小化终点可能与原存档不同。

## 分阶段运行

```bash
"$P" -B "$S/scripts/workflow.py" run --seed 73121 --out "$W/plan"
"$P" -B "$S/scripts/workflow.py" run --mode smoke --seed 73121 --out "$W/smoke"
"$P" -B "$S/scripts/workflow.py" extend "$W/smoke" --until 0.4 --out "$W/smoke-ext"
```

不传 --system 时直接使用随包的最小化体系。自定义目录需有 md.top、em.gro、groups.ndx、mincheck.json 以及全部同层 itp。groups.ndx 含 System、Solute、Bath 且分组独立完整。按先溶质后溶剂排序，拓扑提供 HEAVY、BACKBONE、ENDS 宏和对应位置约束文件。mincheck.json 记录真实最大力 force、手性 worst_L、inverted_branch 和 min_nonbond 数组，来自已审查的最小化，不要构造虚假通过记录。

| 模式 | 实际动作 |
|---|---|
| plan | 复制体系、写入三份 MDP 和输入摘要，未调用模拟引擎 |
| preflight | 再执行 NVT 的 grompp，检查首阶段拓扑与索引，未执行积分 |
| smoke | 三阶段分别 100 步即 0.2 ps，实际写出坐标和检查点。跳过温度和密度达标判定，仅用于验证程序 |
| production | 50 ps 重原子约束 NVT、100 ps 主链约束 NPT、默认 250 ps 生产段。可用 --ps 指定至少 40 ps 的偶数生产时长 |

正式计算沿用本案例 2 fs 步长、含氢键长约束、PME、1 nm 短程截断、300 K V-rescale、1 bar C-rescale 和生产期片段末端 Cα 弱位置约束（100 kJ mol⁻¹ nm⁻²）。配体生产期无位置约束。每 2 ps 输出溶质。检查任务正常结束、LINCS 和非有限值、能量及轨迹时间范围，按名称匹配能量列。后半段平均温度须在 295–305 K 内，NPT 与生产段密度须在 950–1,100 kg/m³ 内。这些是本协议的工程门槛，换用其他体系时重新评估。另需人工检查漂移、平衡和采样充分性。

## 生产、延长与汇总

以下为新计算示例，先检查拟用资源与时长。若改用 prepared 目录，在每条 run 命令中使用相同的 --system。首次试运行通过工程检查后再继续各重复。保留所有失败项和预定重复。

```bash
for seed in 73121 73123 73127
do
  "$P" -B "$S/scripts/workflow.py" run --mode production --seed "$seed" --out "$W/r$seed" || break
  "$P" -B "$S/scripts/workflow.py" extend "$W/r$seed" --until 2000 --out "$W/e$seed" || break
done
"$P" -B "$S/scripts/workflow.py" collect --chain "$W/r73121" "$W/e73121" --chain "$W/r73123" "$W/e73123" --chain "$W/r73127" "$W/e73127" --window 1000 2000 --out "$W/results"
```

extend 读取已完成任务的 job.json、末态 CPT 和 TPR，核对校验值与检查点时间。通过 convert-tpr -until 设置总生产终点，再用 mdrun -cpi 和 -noappend 另写续段。正式延长须在 2 ps 网格上并增加至少 42 ps 以满足能量检查。该入口不原地恢复中断任务。中断时先保留完整目录、核实版本与检查点输出关系，参见 [GROMACS 检查点与续跑](https://manual.gromacs.org/2026.0/user-guide/managing-simulations.html)。

collect 每个 --chain 代表一个初速度，按顺序列原段和各续段。自有体系必须用 --template 指定该体系的参考 GRO、映射和距离选择配置，见[轨迹输入](轨迹输入.md)。脚本核对重复种子、相同起始体系、父检查点、XTC 摘要与能量门槛。仅分析实际保留的 XTC。无本工具 job.json 的外部任务直接用 analyze。输出内 case.json 使用指向原任务的相对路径，归档时连同各段 XTC 保持目录关系。
