"""Draw structures for the lowest supplied Vina scores. This module performs no docking."""
import csv
from io import BytesIO
import json
import math
from pathlib import Path
import re
import shutil
from statistics import median

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdDepictor, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D


def load(file):
    rows, ids = [], set()
    with file.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames or []
        if not {"id","smiles","score"} <= set(fields) or len(set(fields)) != len(fields):
            raise ValueError("CSV needs unique headers including id,smiles,score")
        seeds = [field for field in fields if re.fullmatch(r"seed_[0-9]+", field)]
        for line, row in enumerate(reader, 2):
            if None in row or None in row.values():
                raise ValueError(f"Row {line}: check CSV field count")
            code, smiles = row["id"].strip(), row["smiles"].strip()
            if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.+-]{0,13}", code) or code in ids:
                raise ValueError(f"Row {line}: expected a unique short ID (1-14 characters)")
            ids.add(code)
            score = float(row["score"])
            if not math.isfinite(score):
                raise ValueError(f"{code}: non-finite score")
            if seeds:
                values = [float(row[field]) for field in seeds]
                if not all(map(math.isfinite,values)) or abs(score - median(values)) > .00051:
                    raise ValueError(f"{code}: score disagrees with per-seed median")
            if any(c.isspace() for c in smiles):
                raise ValueError(f"{code}: expected a single SMILES without a name")
            mol = Chem.MolFromSmiles(smiles)
            if not mol or len(Chem.GetMolFrags(mol)) != 1:
                raise ValueError(f"{code}: expected one valid connected molecule")
            key = Chem.MolToInchiKey(mol)
            if not key or row.get("InChIKey","").strip() not in ("",key):
                raise ValueError(f"{code}: check structure and InChIKey")
            formula = rdMolDescriptors.CalcMolFormula(mol)
            if row.get("formula","").strip() not in ("",formula):
                raise ValueError(f"{code}: formula does not match SMILES")
            rows.append(dict(id=code, score=score, smiles=smiles, InChIKey=key, formula=formula))
    if not rows:
        raise ValueError("No scores found")
    return sorted(rows,key=lambda r:(r["score"],r["id"]))


def draw_structures(group):
    # Use one common projection where a whole depicted molecule fits the largest.
    mols = [Chem.MolFromSmiles(r["smiles"]) for r in group]
    template = max(mols,key=lambda m:m.GetNumHeavyAtoms())
    rdDepictor.Compute2DCoords(template)
    for mol,row in zip(mols,group):
        if mol is not template:
            match = template.GetSubstructMatch(mol,useChirality=True)
            if match:
                rdDepictor.GenerateDepictionMatching2DStructure(mol,template,list(zip(match,range(len(match)))))
            else:
                rdDepictor.Compute2DCoords(mol)
        for engine in (rdMolDraw2D.MolDraw2DSVG, rdMolDraw2D.MolDraw2DCairo):
            d = engine(930,525)
            opt = d.drawOptions()
            opt.padding = .045
            opt.bondLineWidth = 7
            opt.maxFontSize = 65
            opt.updateAtomPalette({6:(.11,.18,.27),7:(.06,.34,.72),8:(.82,.2,.16)})
            rdMolDraw2D.PrepareAndDrawMolecule(d,mol)
            d.FinishDrawing()
            drawing = d.GetDrawingText()
            if isinstance(drawing,str):
                Path(f"figure/structures/{row['rank']:03d}.svg").write_text(drawing,encoding="utf-8")
            else:
                yield Image.open(BytesIO(drawing)).convert("RGB")


def sheet(rows, count, total, page):
    cols = min(3,len(rows))
    lines = math.ceil(len(rows)/cols)
    w,h = 202*cols, 54+lines*183
    ink,teal,rule = "#142C43","#047B75","#CBDCE4"
    fig = plt.figure(figsize=(w/72,h/72),dpi=300)
    def text(x,y,s,sz,color=ink,align="left",weight="normal"):
        fig.text(x/w,1-y/h,s,fontsize=sz,color=color,ha=align,va="center",weight=weight)
    def line(x0,y0,x1,y1):
        fig.add_artist(Line2D([x0/w,x1/w],[1-y0/h,1-y1/h],color=rule,lw=.65))
    if cols>1:
        text(14,22,f"Top {count} of {total}",14.5,weight="bold")
        text(w-14,22,"AutoDock Vina   /   kcal/mol",10,align="right")
    else:
        text(14,15,f"Top {count} of {total}",12,weight="bold")
        text(14,32,"AutoDock Vina   /   kcal/mol",9)
    line(14,44,w-14,44)
    for j,(row,pic) in enumerate(zip(rows,draw_structures(rows),strict=True)):
        x,y=202*(j%cols),44+183*(j//cols)
        if j%cols: line(x,y+10,x,y+173)
        if j>=cols: line(x+12,y,x+190,y)
        text(x+14,y+18,f"{row['rank']:02d}",9,teal,weight="bold")
        text(x+40,y+18,row["id"],10.5,weight="bold")
        ax = fig.add_axes([(x+12)/w,1-(y+138)/h,178/w,102/h])
        ax.set_axis_off()
        ax.imshow(pic,interpolation="lanczos")
        text(x+101,y+157,f"{row['score']:.3f}".replace("-","−"),13,teal,"center","bold")
    stem = "Candidates" if page == 1 else f"Candidates_{page:02d}"
    for ext in ("png","pdf","svg"):
        fig.savefig(f"figure/{stem}.{ext}",dpi=300,facecolor="white")
    plt.close(fig)


def build(path,top):
    rows = load(path)
    selected = rows[:top]
    for i,row in enumerate(selected,1):
        row["rank"] = i
    Path("input").mkdir()
    shutil.copyfile(path,"input/scores.csv")
    Path("figure/structures").mkdir()
    with Path("shortlist.csv").open("w",newline="",encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f,fieldnames=["rank","id","score","smiles","InChIKey","formula"])
        writer.writeheader()
        writer.writerows(selected)
    with mpl.rc_context({"pdf.fonttype":42,"svg.fonttype":"none","font.family":"DejaVu Sans"}):
        for start in range(0,len(selected),12):
            sheet(selected[start:start+12],len(selected),len(rows),1+start//12)
    report = dict(input_rows=len(rows), requested=top, kept=len(selected), new_search=False,
                  order="Vina kcal/mol ascending, then ID", pages=math.ceil(len(selected)/12))
    Path("qa/shortlist.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report))
