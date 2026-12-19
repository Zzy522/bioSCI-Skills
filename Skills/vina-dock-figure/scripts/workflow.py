"""Portable entry point. Write only to a new run directory."""
from pathlib import Path
import argparse
import hashlib
from importlib import import_module, metadata
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ASSETS = HERE.parent / "assets" / "ido1"
os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1",
                  PYTHONUTF8="1", MPLBACKEND="Agg")
sys.dont_write_bytecode = True
os.environ["PATH"] = str(Path(sys.executable).parent) + os.pathsep + os.environ.get("PATH", "")


def doctor(shortlist=False):
    report = {"python": platform.python_version(), "system": platform.system(), "arch": platform.machine()}
    issues = []
    for spec in (HERE / "requirements.txt").read_text().splitlines():
        package, expected = spec.split("==")
        if shortlist and package not in {"rdkit", "numpy", "matplotlib", "pillow"}:
            continue
        try:
            actual = metadata.version(package)
            report[package] = actual
            if actual != expected:
                print(f"Version differs: {package} {actual}, tested {expected}")
        except metadata.PackageNotFoundError:
            issues.append("missing " + package)
    modules = ["rdkit.Chem.Draw.rdMolDraw2D", "matplotlib.pyplot", "PIL.Image"]
    if not shortlist:
        modules.extend(["rdkit.Chem.AllChem", "meeko", "vina", "gemmi", "Bio.SeqUtils", "scipy.spatial",
                        "pymupdf", "pymol"])
    for mod in modules:
        try:
            import_module(mod)
        except Exception as e:
            issues.append(f"{mod}: {e}")
    if not shortlist and not shutil.which("mk_prepare_receptor.py"):
        issues.append("missing mk_prepare_receptor.py in Python environment")
    if not shortlist and not issues:
        from pymol import cmd
        report["PyMOL runtime"] = cmd.get_version()[0]
    print(json.dumps(report, indent=2), flush=True)
    if issues:
        raise SystemExit("\n".join(issues) + "\nCheck scripts/requirements.txt with this interpreter.")
    return report


def example(recompute):
    shutil.copytree(ASSETS / "input", "input")
    if recompute:
        steps = ["prepare", "dock", "sensitivity", "analyze", "contact_geometry",
                 "render 2128", "compose", "verify", "four_contacts 2192", "compose_contacts", "verify_contacts"]
    else:
        shutil.copytree(ASSETS / "calc", "calc")
        # Only the exact archived pose may use the already ray-traced layers.
        for image in (ASSETS / "renders").glob("*.png"):
            shutil.copyfile(image, Path("figure", image.name))
        steps = ["four_contacts 0", "heme_view 0", "distance_view 0"]
    if recompute:
        steps += ["heme_view 2192", "compose_heme", "verify_heme", "distance_view 2192"]
    steps += ["compose_distances", "verify_distances"]
    for step in steps:
        name, *args = step.split()
        log = Path("qa", name + ".log")
        print("IDO1", step, flush=True)
        with log.open("wb") as stream:
            result = subprocess.run([sys.executable, "-B", str(HERE / "ido1" / (name + ".py")), *args],
                                    stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode:
            print(log.read_text(errors="replace")[-2000:], file=sys.stderr)
            raise SystemExit(f"Stopped at {step}. See {log.resolve()}. Fixed annotations require the reference pose.")
    caption = (ASSETS / "Captions.md").read_text(encoding="utf-8")
    if not recompute:
        caption = caption[caption.index("## 单色测距版"):]
    Path("figure/Captions.md").write_text(caption, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("doctor", help="check runtime imports and versions")
    for task in ("example", "run", "plot", "shortlist"):
        p = sub.add_parser(task)
        if task == "example":
            p.add_argument("--case", choices=("ido1","crbn","crbn-tha"), default="ido1",
                           help="ido1 (default), crbn for S-POM + crystal overlay, crbn-tha for S-THA")
            p.add_argument("--recompute", action="store_true", help="repeat Vina searches instead of redrawing the saved pose")
        elif task == "shortlist":
            p.add_argument("config", metavar="scores.csv", type=Path, help="precomputed scores: id,smiles,score")
            p.add_argument("--top", type=int, default=10, help="number to keep (default 10)")
        else:
            p.add_argument("config", type=Path, help="JSON file. Input paths are relative to this file.")
        p.add_argument("--out", type=Path, required=True, help="new directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use normal Python without -O. Verification requires assertions.")
    if args.command == "shortlist" and args.top < 1:
        parser.error("--top must be positive")
    if args.command == "doctor":
        doctor()
        return
    if hasattr(args, "config"):
        args.config = args.config.resolve(strict=True)
    root = args.out.resolve()
    if root.is_relative_to(HERE.parent):
        parser.error("Choose a workspace outside the installed skill.")
    if root.exists():
        parser.error("Output already exists. Pick another folder to preserve previous results.")
    info = doctor(shortlist=args.command == "shortlist")
    root.mkdir(parents=True)
    os.chdir(root)
    Path("qa").mkdir()
    Path("figure").mkdir()
    mode = args.command
    if mode == "example":
        mode = args.case + ("-recompute" if args.recompute else "-replay-no-new-search")
    Path("qa/runtime.json").write_text(json.dumps(dict(mode=mode, **info), indent=2))
    if args.command == "example":
        if args.case == "ido1":
            example(args.recompute)
        else:
            from crbn_example import example as crbn
            crbn(args.case, args.recompute)
    elif args.command == "shortlist":
        from shortlist import build
        build(args.config, args.top)
    else:
        from project import process
        process(args.config, args.command)
    files = sorted(p for p in Path(".").rglob("*") if p.is_file())
    with open("SHA256SUMS.txt", "w", encoding="utf-8") as out:
        for path in files:
            out.write(hashlib.sha256(path.read_bytes()).hexdigest() + "  " + path.as_posix() + "\n")
    print(f"Completed {mode} → {root}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="vina-fig-") as tmp:
        os.environ["MPLCONFIGDIR"] = tmp
        main()
