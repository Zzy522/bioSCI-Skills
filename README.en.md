# bioSCI-Skills

[简体中文](README.md) · **English**

Where might a ligand bind, and how does its pose change over time? These two independent Agent Skills tackle those questions with molecular docking and molecular dynamics. Each includes example data, runnable scripts, figures and checks you can repeat on your own computer.

[Quick start](#quick-start) · [Molecular dynamics](#molecular-dynamics) · [Molecular docking](#molecular-docking)

[![gmx-md-figure shows BAL-1516 moving in the NLRP3 pocket alongside a synchronized trace of ligand heavy-atom RMSD](docs/images/gmx-md-figure.gif)](Skills/gmx-md-figure/)

**[gmx-md-figure](Skills/gmx-md-figure/SKILL.md)** · [User guide](Skills/gmx-md-figure/references/使用说明.md) · 32-second video [Landscape MP4](docs/videos/gmx-md-figure-16x9.mp4?raw=true) / [Portrait MP4](docs/videos/gmx-md-figure-9x16.mp4?raw=true)

[![vina-dock-figure rotates the camera around a single predicted pose of (S)-pomalidomide in the human CRBN pocket](docs/images/vina-dock-figure.gif)](Skills/vina-dock-figure/)

**[vina-dock-figure](Skills/vina-dock-figure/SKILL.md)** · [User guide](Skills/vina-dock-figure/references/使用说明.md) · [Case notes and sources](Skills/vina-dock-figure/references/案例记录.md)

The full Skill instructions, guides and video titles are in Chinese. This page includes English prompts, commands and explanations of the results. The linked figure captions are bilingual.

## Molecular dynamics

**How far did BAL-1516 move inside the NLRP3 pocket?** We analyzed three archived GROMACS trajectories of the NLRP3–BAL-1516 complex, each 2 ns long and initialized with a different velocity seed. The starting model came from [PDB 9IHN](https://www.rcsb.org/structure/9IHN). We aligned each frame to the reference using only the backbone atoms of protein residues within 8 Å of the starting ligand. The ligand was free to move relative to that reference frame.

The animation above shows one saved conformation every 20 ps from seed 73121. The cyan outline marks the ligand pose before energy minimization. The trace at the bottom right tracks the ligand heavy-atom root-mean-square deviation (RMSD) at the displayed time. The full video uses 10 ps intervals and shows results from all three runs.

| How did the pose and contacts change over time? | Which residues stayed in contact with the ligand? |
|:---:|:---:|
| [![Ligand and pocket RMSD, fraction of initial contacts retained and minimum protein–ligand heavy-atom distance](Skills/gmx-md-figure/assets/figures/Dynamics.png)](Skills/gmx-md-figure/assets/figures/Dynamics.pdf) | [![Contact occupancy and Cα fluctuations for the 18 initial contact residues over the final nanosecond](Skills/gmx-md-figure/assets/figures/Contacts.png)](Skills/gmx-md-figure/assets/figures/Contacts.pdf) |
| Each point averages a 50 ps window. [PDF](Skills/gmx-md-figure/assets/figures/Dynamics.pdf) · [SVG](Skills/gmx-md-figure/assets/figures/Dynamics.svg) · [Window averages](Skills/gmx-md-figure/assets/figures/trends.csv) | A contact requires a heavy-atom distance below 4 Å. [PDF](Skills/gmx-md-figure/assets/figures/Contacts.pdf) · [SVG](Skills/gmx-md-figure/assets/figures/Contacts.svg) · [Residue data](Skills/gmx-md-figure/assets/figures/residues.csv) |

Over the final 1 ns, the three runs had mean ligand heavy-atom RMSDs of 0.903, 0.813 and 0.877 Å. Giving each run equal weight yields **0.864 ± 0.046 Å** (mean ± sample standard deviation across runs). These short trajectories describe displacement within the observed window. They cannot establish long-term stability, binding affinity or biological activity.

**Why does recalculating RMSD from coordinates give a slightly different value?** The archive contains two sampling schedules. The original statistics cover every 2 ps throughout each run. The saved coordinates cover every 2 ps through 250 ps and every 10 ps thereafter.

| Data used for the final 1 ns | Observations per run | Ligand heavy-atom RMSD |
|---|---:|---:|
| Original statistics | 500 | 0.864 ± 0.046 Å |
| Retained XTC coordinates alone | 100 | 0.872 ± 0.041 Å |

Both estimates use **three independent runs**. Frames within a run are correlated. The analysis checks the archived values wherever coordinates are available and uses the retained coordinates for contact analysis.

[Per-run results](Skills/gmx-md-figure/assets/figures/replicates.csv) · [Bilingual captions](Skills/gmx-md-figure/assets/figures/Results.md) · [Quality checks](Skills/gmx-md-figure/assets/figures/quality.json) · [Case notes and sources](Skills/gmx-md-figure/references/案例记录.md)

## Molecular docking

### Can docking recover the crystal pose?

We removed pomalidomide from its co-crystal structure with human CRBN and generated a fresh starting conformation from SMILES. We used chain B of [PDB 8OIZ](https://www.rcsb.org/structure/8OIZ) as the receptor and centered the search box on the crystallographic ligand [Y70](https://www.rcsb.org/ligand/Y70).

We took the top-ranked pose from each of five AutoDock Vina searches and selected the pose with the median score. Its **RMSD over 20 heavy atoms was 0.316 Å** relative to the crystal pose. We measured the deviation directly in the receptor coordinate frame, without superimposing the ligands.

| Predicted and crystal poses | The same predicted pose in the pocket |
|:---:|:---:|
| ![Predicted pose in blue and crystallographic Y70 in orange](Skills/vina-dock-figure/assets/crbn/examples/Crystal_overlay.png) | ![Distances from (S)-pomalidomide to His378, Trp380 and Trp400](Skills/vina-dock-figure/assets/crbn/examples/S-POM_Pocket.png) |
| Blue shows the prediction and orange shows the crystal pose. The figure rounds RMSD to two decimal places. | Blue dashed lines mark the closest heavy-atom distances in Å. |
| [Overlay PDF](Skills/vina-dock-figure/assets/crbn/examples/Crystal_overlay.pdf) · [Five-scene PyMOL session](Skills/vina-dock-figure/assets/crbn/examples/CRBN_S_POM_compare.pse) | [Receptor overview and pocket](Skills/vina-dock-figure/assets/crbn/examples/S-POM.png) · [SVG](Skills/vina-dock-figure/assets/crbn/examples/S-POM.svg) · [Bilingual captions](Skills/vina-dock-figure/assets/crbn/examples/S-POM.md) |

This redocking test measures how well the workflow recovered one pose in a known pocket. Accuracy on unfamiliar targets remains an open question.

### Compare structures from a score table

We evaluated eight compounds with the same CRBN receptor and search box. The figure shows the three lowest median scores, each calculated from the top pose in five searches. Compare the positions of the amino and carbonyl groups across the three structures.

![Structures and Vina scores for (S)-thalidomide, (S)-pomalidomide and (S)-lenalidomide](Skills/vina-dock-figure/assets/crbn/examples/Candidates.png)

[Scores for all eight compounds](Skills/vina-dock-figure/assets/crbn/screening.csv) · [Structure panel PDF](Skills/vina-dock-figure/assets/crbn/examples/Candidates.pdf)

`shortlist` reads an existing score table. Choose how many compounds to keep and it exports a CSV, paginated figures and an SVG for each selected compound. The docking promo illustrates selecting 10 out of 10,000 compounds. The supplied example contains eight. The `run` command processes one ligand at a time, so larger screens require separate scheduling.

### Two ways to show a binding pocket

| CRBN · (S)-thalidomide | IDO1 · Indole-3-carbaldehyde |
|:---:|:---:|
| ![Three nearest heavy-atom distances in the thalidomide pocket](Skills/vina-dock-figure/assets/crbn/examples/S-THA_Pocket.png) | ![Five neighbors of indole-3-carbaldehyde with heme and iron retained](Skills/vina-dock-figure/assets/ido1/examples/Pocket.png) |
| Three neighbors keep the ligand outline visible. [Distances](Skills/vina-dock-figure/assets/crbn/examples/S-THA_contacts.csv) · [PyMOL session](Skills/vina-dock-figure/assets/crbn/examples/S-THA.pse) | This view retains heme and iron. See the [three-distance view](Skills/vina-dock-figure/assets/ido1/examples/Pocket_three.png) for a simpler comparison. |

The figures label the AutoDock Vina score as *Affinity* in kcal/mol. Use these scores for prioritization. Binding affinity and biological activity require experimental validation. Distance alone cannot establish a hydrogen bond or metal coordination.

## Quick start

**Browse the figures offline.** Download and extract the repository, then open the [molecular dynamics gallery](Skills/gmx-md-figure/示例图册.html) or [docking gallery](Skills/vina-dock-figure/示例图册.html) in a browser. Keep each gallery beside its `assets` directory. Viewing the figures requires no scientific software.

**Use an agent.** Copy either or both complete folders from [Skills](Skills/) into the directory your agent uses for local Skills. Agents such as WorkBuddy and Codex need permission to run scripts and access to the Python environments described below. Try these prompts.

> Use `$gmx-md-figure` to reanalyze the bundled 9IHN trajectories. Report the mean ligand RMSD for each velocity seed over the final 1 ns. Plot contact occupancy and Cα root-mean-square fluctuation (RMSF), and summarize the results in English.

> Use `$vina-dock-figure` to redraw the CRBN–pomalidomide example from the saved pose. Keep the coordinates unchanged and skip redocking. Return a crystal overlay, a pocket view with distances and an editable PyMOL session.

**Run the commands yourself.** Start in the repository root. Each Skill has its own environment, so you can install either one independently. We tested the commands on Linux x86-64 with Python 3.12. The initial dependency installation needs internet access. The bundled examples run offline after setup. Choose a fresh output directory for each run.

### Reanalyze the molecular dynamics archive

```bash
S="Skills/gmx-md-figure"
python3.12 -m venv .venv-md
P=".venv-md/bin/python"
"$P" -m pip install -r "$S/requirements.txt"
"$P" "$S/scripts/workflow.py" doctor
"$P" "$S/scripts/workflow.py" example --out results/9ihn
```

In `results/9ihn/`, start with `Results.md` and `replicates.csv`, then open `Dynamics.pdf` and `Contacts.pdf`. This command reanalyzes archived data and runs without GROMACS.

| Starting material | Commands | Guide |
|---|---|---|
| A reference GRO file and XTC trajectories | Create a draft atom mapping with `index`, review it, then run `analyze`. | [Trajectory inputs and timing](Skills/gmx-md-figure/references/轨迹输入.md) |
| A parameterized solute in a simulation box | Use `prepare` to add water and ions and minimize the system. Use `run` for the simulation stages. | [GROMACS workflow](Skills/gmx-md-figure/references/GROMACS.md) |
| Runs and checkpoints created by this Skill | Continue a run with `extend`. Use `collect` to group segments by independent velocity seed. | [Continuation and quality checks](Skills/gmx-md-figure/references/GROMACS.md) |

For new simulations, install GROMACS separately and verify the topology, force field, protonation states and restraints. A docked pose can provide starting coordinates. You still need force-field parameters for the system. By default, `run` only writes a plan. Use `--mode production` to start a production run.

### Reproduce the docking and candidate figures

```bash
S="Skills/vina-dock-figure"
python3.12 -m venv .venv-vina
P=".venv-vina/bin/python"
"$P" -m pip install --only-binary=:all: -r "$S/scripts/linux-py312.lock"
"$P" "$S/scripts/workflow.py" doctor

# Redraw the saved pose and check its RMSD against the crystal structure
"$P" "$S/scripts/workflow.py" example --case crbn --out results/crbn

# Draw the three highest-ranked structures from the existing score table
"$P" "$S/scripts/workflow.py" shortlist "$S/assets/crbn/screening.csv" --top 3 --out results/top3
```

Open `results/crbn/figure/Panel.png` for the receptor overview and pocket detail. Check `results/crbn/qa/overlay.json` for the deviation from the crystal pose. To run fresh searches against the prepared receptor, add `--recompute` to the `example` command and choose a new output directory.

| Starting material | Command | Example |
|---|---|---|
| Receptor PDB and an existing 3D pose in SDF format | `plot` redraws the pose and preserves the coordinates. | [Plot configuration without a panel label](Skills/vina-dock-figure/assets/crbn/plot.json) |
| A verified receptor, pocket and ligand | `run` docks the ligand, summarizes the scores and generates figures. | [Single-ligand configuration](Skills/vina-dock-figure/assets/crbn/run.json) |
| A CSV with `id,smiles,score` columns | `shortlist` ranks compounds and draws the selected structures. | [Example CSV](Skills/vina-dock-figure/assets/crbn/screening.csv) |

When switching systems, check the species, receptor state, pocket, ligand stereochemistry and cofactors. See the [docking guide](Skills/vina-dock-figure/references/使用说明.md) for preparation steps, parameters and output files.
