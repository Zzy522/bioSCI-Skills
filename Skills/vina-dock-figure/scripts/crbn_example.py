"""Run the CRBN illustrations, validating archived results independently of fresh runs."""
import csv
import json
from pathlib import Path
from statistics import median
import shutil

from rdkit import Chem
from project import process, check, read_one

CASE = Path(__file__).resolve().parents[1] / "assets/crbn"


def records(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def example(case, recompute):
    pom = case == "crbn"
    prefix = "" if pom else "tha-"
    mode = "run" if recompute else "plot"
    config = CASE / (prefix + mode + ".json")
    name = json.loads(config.read_text())["name"]
    process(config, mode)
    pose = Path("calc/ligand_representative.sdf" if recompute else "input/pose.sdf")
    if not recompute:
        for table in ["scores", "top1"]:
            shutil.copyfile(CASE / f"calc/{name}_{table}.csv", f"calc/{table}.csv")
        if pom:
            shutil.copyfile(CASE / "input/Y70_crystal.sdf", "input/native.sdf")
    info, = (r for r in records(Path("calc/scores.csv")) if r["role"] == "ligand")
    scores = [r for r in records(Path("calc/top1.csv")) if r["role"] == "ligand"]
    mol = read_one(pose)
    Chem.AssignStereochemistryFrom3D(mol)
    expected_key = json.loads((CASE / (prefix + "run.json")).read_text())["inchikey"]
    check(Chem.MolToInchiKey(mol) == info["InChIKey"] == expected_key, "Check pose identity")
    score = float(mol.GetProp("score_kcal_mol"))
    check(len(scores) == len({r["seed"] for r in scores}) == int(info["n"]) == 5,
          "Expected five distinct searches")
    check(all(r["rank"] == "1" for r in scores) and mol.GetProp("rank") == "1",
          "Expected top poses")
    check(score == median(float(r["score_kcal_mol"]) for r in scores) == float(info["median_score"]),
          "Score is not the median of the five first poses")
    chosen, = (r for r in scores if r["seed"] == info["rep_seed"] == mol.GetProp("seed"))
    check(float(chosen["score_kcal_mol"]) == score, "Representative seed mismatch")
    shown = {r["chain_resi"]:float(r["distance_A"]) for r in records(Path("calc/contacts.csv"))
             if r["shown"] == "True"}
    if not recompute:
        distances = [2.78512, 3.04388, 3.33325] if pom else [2.82575, 3.10322, 3.29020]
        for key, expected in zip(["B:378","B:380","B:400"], distances):
            check(abs(shown[key]-expected) < .001, "Archived contacts changed")
    report = dict(case=case, new_search=recompute, ligand=name, score_kcal_mol=score,
                  representative_seed=info["rep_seed"], shown_A=shown)
    if pom:
        from crbn_overlay import compare
        rmsd = compare(pose)
        report["representative_RMSD_A"] = rmsd
        if not recompute:
            check(abs(rmsd - .31610813) < .0001, "Check the archived pose and Y70")
    captions = Path("figure/Captions.md")
    label = "泊马度胺" if pom else "沙利度胺"
    en = "pomalidomide" if pom else "thalidomide"
    heading = (f"# 人源 CRBN 与 S 型{label} · PDB 8OIZ B 链\n\n"
               f"Human CRBN and (S)-{en} · PDB 8OIZ, chain B\n\n")
    extra = ("\n\n图中标出 His378、Trp380、Trp400。5 次搜索取各自首位评分的中位数。"
             "\n\nHis378, Trp380 and Trp400 are shown. The score is the median of five top poses.")
    if pom:
        extra += (f"\n\n蓝色为代表构象，橙色为共晶 Y70。20 个重原子在受体坐标系内的 RMSD 为 {rmsd:.2f} Å，未做配体拟合。"
                  f"\n\nBlue, representative pose. Orange, crystal Y70. Direct RMSD over 20 heavy atoms in the receptor frame was {rmsd:.2f} Å without ligand fitting.")
    captions.write_text(heading+captions.read_text(encoding="utf-8").rstrip()+extra+"\n",encoding="utf-8")
    Path("qa/crbn.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))
