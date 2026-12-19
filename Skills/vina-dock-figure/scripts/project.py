"""A reviewed rigid receptor and one small molecule per run. No IDO1 defaults."""
import csv
import json
import math
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np
from scipy.spatial import cKDTree
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from meeko import MoleculePreparation, PDBQTWriterLegacy
from vina import Vina

D = Path("calc")


def check(test, message):
    if not test:
        raise ValueError(message)


def table(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_one(path):
    supplier = Chem.SDMolSupplier(str(path))
    check(len(supplier) == 1, f"Expected one SDF record in {path}")
    m = supplier[0]
    check(m is not None and m.GetConformer().Is3D() and len(Chem.GetMolFrags(m)) == 1,
          f"Expected one connected 3D molecule in {path}")
    check(np.isfinite(m.GetConformer().GetPositions()).all(), "Invalid SDF coordinates")
    return m


def receptor(path, qt=False):
    lines = path.read_text().splitlines()
    check(sum(x.startswith("MODEL") for x in lines) <= 1, "Choose one receptor model")
    rows = [x for x in lines if x.startswith(("ATOM  ", "HETATM"))]
    check(rows and all(x[16] == " " for x in rows), "Check receptor and resolve alternate locations")
    if qt:
        rows = [x for x in rows if x.split()[-1] not in ("H", "HD", "HS")]
    else:
        check(all(x[76:78].strip() for x in rows), "Populate PDB element columns 77–78")
        rows = [x for x in rows if x[76:78].strip() not in ("H", "D")]
    coords = np.array([xyz(x) for x in rows])
    check(len(rows) and np.isfinite(coords).all(), "Invalid receptor coordinates")
    return coords


def xyz(line):
    return [float(line[i:i+8]) for i in (30, 38, 46)]


def prepare_ligand(smiles, label, expected_key=None):
    m = Chem.MolFromSmiles(smiles)
    check(m is not None and len(Chem.GetMolFrags(m)) == 1 and m.GetNumHeavyAtoms() > 1,
          "Provide one connected ligand in the intended protonation state")
    check(not any(s.specified == Chem.StereoSpecified.Unspecified for s in Chem.FindPotentialStereo(m)),
          "Resolve unspecified stereochemistry before docking")
    key = Chem.MolToInchiKey(m)
    check(key and (not expected_key or key == expected_key), f"Check identity, computed InChIKey {key}")
    m = Chem.AddHs(m)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = 48789
    ids = AllChem.EmbedMultipleConfs(m, 20, ps)
    check(len(ids) and AllChem.MMFFHasAllMoleculeParams(m), "ETKDG or MMFF parameters unavailable")
    energies = AllChem.MMFFOptimizeMoleculeConfs(m, mmffVariant="MMFF94s", maxIters=500)
    valid = [(energy, cid) for cid, (status, energy) in zip(ids, energies) if status == 0]
    check(valid, "No MMFF94s conformer converged")
    m = Chem.Mol(m, False, min(valid)[1])
    m.GetConformer().SetId(0)
    m.SetProp("_Name", label)
    Chem.MolToMolFile(m, str(D / (label + ".mol")))
    setup, = MoleculePreparation().prepare(m)
    text, success, reason = PDBQTWriterLegacy.write_string(setup, add_index_map=True)
    check(success, reason)
    (D / (label + ".pdbqt")).write_text(text)
    return Chem.RemoveHs(m)


def poses(text, template):
    check(text.rstrip().endswith("ENDMDL"), "Incomplete Vina output")
    for block in text.split("ENDMDL")[:-1]:
        lines = block.strip().splitlines()
        score = float(next(x for x in lines if x.startswith("REMARK VINA RESULT:")).split()[3])
        pairs = [int(i) for x in lines if x.startswith("REMARK INDEX MAP") for i in x.split()[3:]]
        index = dict(zip(pairs[::2], pairs[1::2], strict=True))
        coords = {int(x[6:11]): xyz(x) for x in lines if x.startswith(("ATOM  ", "HETATM"))}
        m = Chem.Mol(template)
        for i in range(m.GetNumAtoms()):
            m.GetConformer().SetAtomPosition(i, coords[index[i+1]])
        check(math.isfinite(score) and np.isfinite(m.GetConformer().GetPositions()).all(), "Bad pose")
        yield m, score


def search(label, mol, config, native=None):
    all_rows, tops = [], []
    with Chem.SDWriter(str(D / (label + "_ranked.sdf"))) as f:
        for seed in config["seeds"]:
            job = Vina(sf_name="vina", cpu=2, seed=seed, verbosity=0)
            job.set_receptor("input/receptor.pdbqt")
            job.set_ligand_from_file(str(D / (label + ".pdbqt")))
            job.compute_vina_maps(center=config["center"], box_size=config["size"], spacing=0.375)
            job.dock(exhaustiveness=config["exhaustiveness"], n_poses=12, min_rmsd=1.0)
            text = job.poses(n_poses=12, energy_range=6.0)
            (D / "runs" / f"{label}_{seed}.pdbqt").write_text(text)
            for rank, (pose, score) in enumerate(poses(text, mol), 1):
                rms = "" if native is None else round(rdMolAlign.CalcRMS(pose, native, maxMatches=100000), 4)
                row = dict(role=label, seed=seed, rank=rank, score_kcal_mol=score, native_heavy_RMSD_A=rms)
                pose.SetProp("_Name", f"{label}_{seed}_{rank}")
                for k, v in row.items():
                    pose.SetProp(k, str(v))
                f.write(pose)
                all_rows.append(row)
                if rank == 1:
                    tops.append((row, pose))
                    print(label, seed, score, rms, flush=True)
    check(len(tops) == len(config["seeds"]), "One or more runs returned no top pose")
    tops.sort(key=lambda item: item[0]["score_kcal_mol"])
    row, rep = tops[len(tops)//2]
    with Chem.SDWriter(str(D / (label + "_representative.sdf"))) as f:
        f.write(rep)
    values = [r["score_kcal_mol"] for r, _ in tops]
    rmsd = "" if native is None else float(np.median([r["native_heavy_RMSD_A"] for r, _ in tops]))
    summary = dict(role=label, n=len(tops), InChIKey=Chem.MolToInchiKey(mol),
                   median_score=row["score_kcal_mol"], min_score=min(values), max_score=max(values),
                   rep_seed=row["seed"], median_top1_native_RMSD_A=rmsd,
                   max_top1_RMSD_to_rep_A=round(max(rdMolAlign.CalcRMS(p, rep, maxMatches=100000)
                                                    for _, p in tops), 4))
    return all_rows, summary


def triple(values):
    a = np.asarray(values, dtype=float)
    check(a.shape == (3,) and np.isfinite(a).all(), "Expected three finite coordinates or box dimensions")
    return a


def process(path, mode):
    config = json.loads(path.read_text(encoding="utf-8"))
    allowed = {"name", "receptor_pdb", "residues", "panel", "rotation", "contact_count"}
    if mode == "run":
        allowed.update(("receptor_pdbqt", "smiles", "inchikey", "native_sdf", "center", "size",
                        "seeds", "exhaustiveness"))
    else:
        allowed.update(("pose_sdf", "vina_score"))
    check(set(config) <= allowed, f"Unknown options for {mode}: {set(config) - allowed}")
    check(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9+_.-]{0,13}", config["name"]),
          "Use a short Latin ligand label, up to 14 characters")
    check(re.fullmatch(r"[a-zA-Z]?", config.get("panel", "M")), "Use one panel letter or an empty string")
    if "rotation" in config:
        triple(config["rotation"])
    if "contact_count" in config:
        n = config["contact_count"]
        check(type(n) is int and 1 <= n <= 5 and "residues" not in config,
              "Use contact_count from 1 to 5 or supply residues, not both")
    if "residues" in config:
        keys = config["residues"]
        check(isinstance(keys, list) and 1 <= len(keys) <= 5 and len(set(keys)) == len(keys),
              "Select one to five unique chain:resi entries")
    Path("input").mkdir()
    (D / "runs").mkdir(parents=True)
    for key, fname in (("receptor_pdb", "receptor.pdb"), ("receptor_pdbqt", "receptor.pdbqt"),
                       ("native_sdf", "native.sdf"), ("pose_sdf", "pose.sdf")):
        if key in config:
            dest = Path("input", fname)
            shutil.copyfile(path.parent / config[key], dest)
            config[key] = dest.as_posix()
    pdb = Path(config["receptor_pdb"])
    coords = receptor(pdb)
    if mode == "run":
        qt = Path("input/receptor.pdbqt")
        if not qt.exists():
            check(not any(x.startswith("HETATM") for x in pdb.read_text().splitlines()),
                  "Provide a reviewed matching receptor_pdbqt for a structure with HETATM records")
            with open("qa/meeko.log", "wb") as log:
                subprocess.run([shutil.which("mk_prepare_receptor.py"), "--read_pdb", str(pdb), "-p", str(qt)],
                               stdout=log, stderr=subprocess.STDOUT, check=True)
            config["receptor_pdbqt"] = str(qt)
        q = receptor(qt, True)
        dist, idx = cKDTree(q).query(coords)
        check(len(q) == len(coords) == len(set(idx)) and max(dist) < 0.01,
              "PDB and PDBQT must contain the same receptor heavy atoms in the same frame")
        native = read_one(config["native_sdf"]) if "native_sdf" in config else None
        if native is not None:
            ref = native.GetConformer().GetPositions()
            config.setdefault("center", ref.mean(0).round(4).tolist())
            check(cKDTree(q).query(ref)[0].min() > 0.1, "Native ligand may still be in the receptor")
        check("center" in config, "Supply a verified center or a co-crystal native_sdf")
        center, size = triple(config["center"]), triple(config["size"])
        check((size > 0).all() and cKDTree(q).query(center)[0] < np.linalg.norm(size)/2,
              "Box does not appear to be near the receptor")
        if native is not None:
            check((np.abs(ref - center) < size/2).all(), "Native ligand lies outside the search box")
        config.update(center=center.tolist(), size=size.tolist())
        seeds = config.setdefault("seeds", [1103, 2207, 3301, 4409, 5501])
        check(len(seeds) % 2 == 1 and len(set(seeds)) == len(seeds)
              and all(type(s) is int and 0 < s < 2**31 for s in seeds), "Use an odd count of distinct positive integer seeds")
        effort = config.setdefault("exhaustiveness", 24)
        check(type(effort) is int and effort > 0, "Expected positive integer exhaustiveness")
        Path("config.json").write_text(json.dumps(config, indent=2))
        test = prepare_ligand(config["smiles"], "ligand", config.get("inchikey"))
        rows, summaries = [], []
        if native is not None:
            control = prepare_ligand(Chem.MolToSmiles(native), "control", Chem.MolToInchiKey(native))
            results, summary = search("control", control, config, native)
            rows.extend(results)
            summaries.append(summary)
        results, summary = search("ligand", test, config)
        rows.extend(results)
        summaries.append(summary)
        table(D / "all_poses.csv", rows)
        table(D / "top1.csv", [r for r in rows if r["rank"] == 1])
        table(D / "scores.csv", summaries)
        pose_path = D / "ligand_representative.sdf"
        score = summary["median_score"]
    else:
        pose_path = Path(config["pose_sdf"])
        pose = read_one(pose_path)
        score = config.get("vina_score")
        if score is not None:
            check(type(score) in (int, float) and math.isfinite(score), "Invalid Vina score")
            if pose.HasProp("score_kcal_mol"):
                check(abs(float(pose.GetProp("score_kcal_mol")) - score) <= 0.0051, "Score disagrees with SDF")
        Path("config.json").write_text(json.dumps(config, indent=2))
    from panel import build
    build(config, pose_path, score, mode)
