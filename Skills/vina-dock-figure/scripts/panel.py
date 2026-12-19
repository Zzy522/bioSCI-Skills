"""Coordinate-based PyMOL views and editable distance labels. No docking here."""
from pathlib import Path
from xml.etree import ElementTree
import json
import sys
import numpy as np
from scipy.spatial.distance import cdist, pdist
from scipy.spatial.transform import Rotation
from pymol import cmd
from PIL import Image
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import pymupdf
from project import table, read_one, check

sys.path.insert(0, str(Path(__file__).parent / "ido1"))
from sci_style import RC, save_figure

F = Path("figure")
ASPECT = 1.375
COLORS = {"ribbon": "9292CF", "mist": "C9CBE5", "warm": "E67C60", "fresh": "39B854",
          "oxy": "E52D33", "nitro": "335ECB",
          "cofactor": "BB8944", "metallic": "CD742A", "distblue": "2D608D",
          "ink": "253247", "ligink": "146434", "coink": "8B5016"}


def contacts(config):
    rec = cmd.get_model("Receptor").atom
    lig = cmd.get_model("Ligand").atom
    r, l = (np.array([a.coord for a in atoms]) for atoms in (rec, lig))
    distances = cdist(r, l)
    check(distances.min() > 0.1, "Overlapping ligand and receptor coordinates. Check site occupancy.")
    groups = {}
    for i, a in enumerate(rec):
        groups.setdefault(f"{a.chain}:{a.resi}", []).append(i)
    rows, data = [], {}
    for key, indices in groups.items():
        ii, j = np.unravel_index(distances[indices].argmin(), (len(indices), len(lig)))
        i = indices[ii]
        a, b = rec[i], lig[j]
        d = float(distances[i, j])
        if d > 5:
            continue
        check(len({rec[k].resn for k in indices}) == 1, f"Ambiguous residue identifier {key}")
        row = dict(chain_resi=key, resn=a.resn, receptor_atom=a.name, ligand_element=b.symbol,
                   ligand_pymol_index=b.index, distance_A=round(d, 5))
        rows.append(row)
        data[key] = dict(row=row, atoms=r[indices], ids=[rec[k].index for k in indices],
                         start=r[i], end=l[j], first=f"Receptor and index {a.index}",
                         second=f"Ligand and index {b.index}", hetero=bool(a.hetatm))
    rows.sort(key=lambda row: row["distance_A"])
    limit = config.get("contact_count", 4)
    keys = config.get("residues", [row["chain_resi"] for row in rows[:limit]])
    if "contact_count" in config:
        check(len(keys) == limit, f"Only {len(keys)} contacts within 5 Å. Requested {limit}.")
    check(keys and all(k in data for k in keys), f"Check contacts within 5 Å. Available: {list(data)}")
    for row in rows:
        row["shown"] = row["chain_resi"] in keys
    table(Path("calc/contacts.csv"), rows)
    items = [data[k] for k in keys]
    multi = len({k.split(":")[0] for k in keys}) > 1
    for item in items:
        row = item["row"]
        chain, resi = row["chain_resi"].split(":")
        name = row["resn"] if item["hetero"] else row["resn"].title()
        item["label"] = (chain + ":" if multi else "") + name + resi
        item["value"] = f"{row['distance_A']:.2f} Å"
    return r, l, items


def view_for(lig, items):
    # Prefer a clear projection of every measured segment and separate ligand and residue atoms.
    groups = [i["atoms"] for i in items]
    other = np.vstack(groups)
    ids = np.repeat(np.arange(len(groups)), [len(g) for g in groups])
    between = pdist(ids[:, None]) > 0
    mids = np.vstack([np.linspace(i["start"], i["end"], 7)[1:-1] for i in items])
    pairs = np.array([i["start"] - i["end"] for i in items])
    pairs /= np.linalg.norm(pairs, axis=1)[:, None]
    def quality(R):
        a, b = (p @ R[:2].T for p in (lig, other))
        spread = np.linalg.norm(pairs @ R[:2].T, axis=1)
        occlusion = np.clip(1.1 - cdist(a, b), 0, None).sum()
        occlusion += 0.62*np.clip(0.9-pdist(b)[between], 0, None).sum()
        occlusion += np.clip(.55-cdist(mids @ R[:2].T, np.vstack([a,b])), 0, None).sum()
        crowd = np.clip(0.8 - pdist(a), 0, None).sum()
        extent = np.ptp(np.vstack([a, b]), axis=0)
        return 6*spread.min() + spread.mean() - occlusion - crowd - 0.09*max(extent[0], ASPECT*extent[1])
    return max(Rotation.random(2400, random_state=457).as_matrix(), key=quality)


def camera(coords, R, extra):
    moved = coords @ R.T
    center = (moved.min(0) + moved.max(0)) / 2
    c = R.T @ center
    span = max(np.ptp(moved[:, 0]) + extra, (np.ptp(moved[:, 1]) + extra)*ASPECT)
    z = span / (2*ASPECT*np.tan(np.deg2rad(10)))
    depth = min(z-0.5, np.ptp(moved[:, 2])/2 + 5)
    cmd.set_view([*R.T.ravel().tolist(), 0., 0., -z, *c.tolist(), z-depth, z+depth, 20.], animate=0)
    def uv(p):
        return 0.5 + (p - c) @ R[:2].T * [1, -ASPECT] / span
    def world(u, v):
        return (c + R.T @ (span*np.array([u-.5, (.5-v)/ASPECT, 0.]))).tolist()
    return uv, world


def label_positions(uv, items, lig, name):
    # Work in final millimetres so the text clearance is stable across structures.
    wh = np.array([84., 84./ASPECT])
    groups = [lig] + [i["atoms"] for i in items]
    segments = [np.linspace(i["start"], i["end"], 11) for i in items]
    occupied = uv(np.vstack(groups + segments))*wh
    placed, labels = [], []
    for n, atoms in enumerate(groups):
        item = items[n-1] if n else None
        title = item["label"] if n else name
        color = ("coink" if item["hetero"] else "ink") if item else "ligink"
        width, height = max(10, len(title)*2.12)+1, 7.4 if n else 4.8
        hh = np.array([width, height])/2
        cloud = uv(atoms)*wh
        xs, ys = (np.arange(h+1.35, total-h-1.35, 1.0) for h, total in zip(hh, wh))
        candidates = np.stack(np.meshgrid(xs, ys), axis=-1).reshape(-1, 2)
        for pos, half in placed:
            candidates = candidates[(np.abs(candidates-pos) > hh+half+0.9).any(axis=1)]
        check(len(candidates), "Choose fewer contacts or a shorter label")
        cost = np.linalg.norm(candidates-cloud.mean(0), axis=1) + cdist(candidates, cloud).min(axis=1)
        for pt in occupied:
            cost += 12*np.clip(1.25 - (np.abs(candidates-pt)-hh).max(axis=1), 0, None)
        pos = candidates[cost.argmin()]
        placed.append((pos, hh))
        u, v = pos/wh
        labels.append((title, float(u), float(v - (1.5/wh[1] if n else 0)), color))
        if n:
            labels.append((item["value"], float(u), float(v + 1.55/wh[1]), "distblue"))
    return labels


def scene(config, path):
    cmd.reinitialize()
    cmd.viewport(1100, 800)
    cmd.bg_color("white")
    for name, value in COLORS.items():
        cmd.set_color(name, [int(value[i:i+2], 16)/255 for i in (0, 2, 4)])
    for name, value in dict(orthoscopic=1, field_of_view=20, ray_shadows=0, ray_trace_fog=0,
                            depth_cue=0, ray_opaque_background=1, antialias=2, ambient=.45,
                            specular=.28, shininess=38, max_threads=4, cartoon_fancy_helices=1,
                            cartoon_flat_sheets=1, stick_quality=24, sphere_quality=3, auto_zoom=0,
                            dash_color="distblue", dash_radius=.05, dash_gap=.2, dash_length=.22,
                            scene_buttons=1, scene_animation_duration=0, float_labels=1).items():
        cmd.set(name, value)
    cmd.load(config["receptor_pdb"], "Receptor", format="pdb")
    cmd.load(str(path), "Ligand", format="sdf")
    cmd.remove("hydro")
    cmd.hide("everything")
    cmd.alter("Ligand", 'resn="LIG";chain="L";resi="1";hetatm=1')
    check(cmd.count_atoms("Receptor and polymer.protein and name CA") > 0, "No protein in PDB")
    r, lig, items = contacts(config)
    indices = [i for row in items for i in row["ids"]]
    cmd.select_list("Neighbors", "Receptor", indices, mode="index")
    cmd.disable("Neighbors")
    cmd.color("ribbon", "Receptor")
    cmd.color("warm", "Neighbors")
    cmd.color("cofactor", "Receptor and hetatm")
    cmd.color("fresh", "Ligand")
    for elem, color in (("O","oxy"), ("N","nitro"), ("S","yelloworange"), ("Fe+Zn+Mn+Mg","metallic"),
                        ("P","orange"), ("Cl+F","palegreen"), ("Br","brown")):
        cmd.color(color, "(Ligand or Neighbors or hetatm) and elem " + elem)
    cmd.show("cartoon", "Receptor and polymer.protein")
    cmd.set("cartoon_color", "ribbon", "Receptor")
    cmd.set("cartoon_transparency", .17, "Receptor")
    cmd.show("sticks", "Ligand or Neighbors or (Receptor and hetatm and not solvent)")
    cmd.show("spheres", "(Receptor and metals) or (Neighbors and not bound_to all)")
    cmd.set("sphere_scale", .33)
    cmd.set("stick_radius", .13, "Receptor")
    cmd.set("stick_radius", .2, "Ligand")
    cmd.set("valence", 1, "Ligand")
    cmd.set("valence_size", .09, "Ligand")
    cmd.deselect()
    region = np.vstack([lig] + [i["atoms"] for i in items])
    R = np.linalg.svd(r-r.mean(0), full_matrices=False)[2]
    if (lig.mean(0)-r.mean(0)) @ R[2] < 0:
        R[2] *= -1
    R[1] = np.cross(R[2], R[0])
    uv, _ = camera(np.vstack([r, lig]), R, 8)
    box = uv(region)
    front = [a.index for a in cmd.get_model("Receptor and polymer.protein and name CA").atom
             if (a.coord-lig.mean(0)) @ R[2] > 0 and
             np.linalg.norm((a.coord-lig.mean(0)) @ R[:2].T) < 9]
    if front:
        cmd.select_list("Foreground", "Receptor", front, mode="index")
        cmd.disable("Foreground")
        cmd.set("cartoon_transparency", .78, "byres Foreground")
    cmd.scene("01_Overview", "store")
    def shot(stem):
        cmd.png(str(F / (stem + ".png")), width=1760, height=1280, dpi=500, ray=1, quiet=1)
    shot("overview")
    R = (Rotation.from_euler("xyz", config["rotation"], degrees=True).as_matrix()
         if "rotation" in config else view_for(lig, items))
    uv, world = camera(region, R, 5.5)
    cmd.hide("everything")
    cmd.set("cartoon_color", "mist", "Receptor")
    cmd.set("cartoon_transparency", .64, "Receptor")
    back = [a.index for a in cmd.get_model("Receptor and polymer.protein and name CA").atom
            if (a.coord-lig.mean(0)) @ R[2] < -2.5]
    if back:
        cmd.select_list("Backdrop", "Receptor", back, mode="index")
        cmd.show("cartoon", "byres Backdrop")
        cmd.disable("Backdrop")
    cmd.show("sticks", "Ligand or Neighbors")
    cmd.show("spheres", "Ligand or Neighbors")
    cmd.hide("spheres", "Neighbors and hetatm and (bound_to all) and not metals")
    cmd.set("sphere_scale", .135, "Neighbors")
    cmd.set("sphere_scale", .18, "Ligand")
    cmd.show("spheres", "Neighbors and metals")
    cmd.set("sphere_scale", .35, "Neighbors and metals")
    for n, item in enumerate(items, 1):
        obj = f"Distance_{n}"
        cmd.distance(obj, item["first"], item["second"])
        cmd.hide("labels", obj)
    shot("pocket")
    labels = label_positions(uv, items, lig, config["name"])
    for n, (label, u, v, color) in enumerate(labels, 1):
        cmd.pseudoatom("Labels", pos=world(u, v), label=label.replace(" Å", ""), resi=str(n))
        cmd.set("label_color", color, f"Labels and resi {n}")
    cmd.hide("everything", "Labels")
    cmd.show("labels", "Labels")
    cmd.set("label_size", 20, "Labels")
    cmd.set("label_bg_color", "white", "Labels")
    cmd.set("label_bg_transparency", .18, "Labels")
    cmd.deselect()
    # Object-level settings persist across scenes. Store scene-specific ribbon colors instead.
    cmd.unset("cartoon_color", "Receptor")
    cmd.color("mist", "Receptor and polymer.protein and not Neighbors")
    cmd.set("cartoon_color", "mist", "Neighbors and polymer.protein")
    cmd.set("cartoon_transparency", .17, "Receptor")
    cmd.scene("02_Pocket", "store")
    cmd.save("complex.pdb", "Receptor or Ligand")
    cmd.set("session_version", 2.5)
    cmd.save("complex.pse")
    cmd.reinitialize()
    cmd.load("complex.pse")
    check(cmd.get_scene_list() == ["01_Overview", "02_Pocket"], "Check saved scenes")
    ref = read_one(path).GetConformer().GetPositions()
    for scene_name in cmd.get_scene_list():
        cmd.scene(scene_name, "recall", animate=0)
        visible = cmd.get_names("objects", enabled_only=1)
        check(("Labels" in visible) == (scene_name == "02_Pocket"), "Check scene labels")
        check(cmd.count_atoms("Neighbors and metals and rep spheres") == cmd.count_atoms("Neighbors and metals"),
              "Selected metal is hidden")
        check(sum(s.startswith("Distance_") for s in visible) == (len(items) if scene_name == "02_Pocket" else 0),
              "Check scene measurements")
        coords = cmd.get_coords("Ligand")
        check(len(coords) == len(ref) and cdist(coords, ref).min(axis=1).max() < 0.001, "Pose changed")
        check(np.allclose(cmd.get_coords("Receptor"), r, atol=0.0001, rtol=0), "Receptor changed")
    for item in items:
        d = cmd.get_distance(item["first"], item["second"])
        check(abs(d-item["row"]["distance_A"]) < 0.0001, "Distance mismatch after reload")
    Path("qa/scene.json").write_text(json.dumps(dict(labels=labels, rotation=R.tolist(),
         scenes=cmd.get_scene_list(), distances_checked=len(items)), indent=2))
    return labels, box


def compose(labels, box, score, letter, overview):
    width_mm = 89.0
    width = width_mm
    y0 = 64.0 if overview else 1.5
    h = 84/ASPECT
    height = y0 + h + (10.5 if score is not None else 1.5)
    prefix = F / ("Panel" if overview else "Pocket")
    with mpl.rc_context({**RC, "font.family":"sans-serif", "font.sans-serif":["Arial","Helvetica","DejaVu Sans"],
                         "image.composite_image":False, "pdf.fonttype":42, "svg.fonttype":"none"}):
        fig = plt.figure(figsize=(width/25.4, height/25.4), dpi=300)
        ax = fig.add_axes([1/width, 1/height, 1-2/width, 1-2/height])
        ax.set_axis_off()
        def put(stem, y):
            image = np.asarray(Image.open(F / (stem+".png")).convert("RGB"))
            ax.imshow(image, extent=(2.5, 86.5, y+h, y), origin="upper", interpolation="none")
        put("pocket", y0)
        if overview:
            put("overview", 1.25)
            if letter:
                ax.text(2.1, 2.2, letter, fontsize=13.8, weight="bold", va="top", color="#141824")
            x, y = np.array([2.5, 1.25]) + box.min(0)*[84, h] - 1.1
            bw, bh = np.ptp(box, axis=0)*[84, h] + 2.2
            for col, lw in [("white", 1.5), ("#48556A", .55)]:
                ax.add_patch(Rectangle((x,y), bw, bh, fill=False, lw=lw, edgecolor=col))
                for a,b in [(x,2.5),(x+bw,86.5)]:
                    ax.plot([a,b], [y+bh,y0], color=col, lw=lw, ls="solid" if col=="white" else (0,(3,3)))
            ax.add_patch(Rectangle((2.5,y0), 84,h, fill=False, lw=.55, edgecolor="#48556A", ls=(0,(3,3))))
        for label,u,v,color in labels:
            dist = color == "distblue"
            ax.text(2.5+u*84, y0+v*h, label, ha="center", va="center", color="#"+COLORS[color],
                    weight="normal" if dist else "bold", fontsize=6.9 if dist else 7.6,
                    bbox=dict(facecolor="white", edgecolor="none", alpha=.84, pad=.36))
        if score is not None:
            line = "Affinity: " + f"{score:.2f}".replace("-","−") + " kcal/mol"
            ax.text(width/2, y0+h+5, line, ha="center", va="center", color="#202633", fontsize=9.5)
        ax.set(xlim=(1,width-1), ylim=(height-1,1), aspect="equal")
        save_figure(fig, prefix)
        plt.close(fig)
    with pymupdf.open(prefix.with_suffix(".pdf")) as pdf:
        text = pdf[0].get_text()
        check(all(s[0] in text for s in labels), "Missing label")
        check((line in text) if score is not None else ("Affinity" not in text), "Caption score mismatch")
        check(all(pdf.extract_font(f[0])[-1] for f in pdf[0].get_fonts()), "PDF font missing")
        pdf[0].get_pixmap(dpi=300).save(f"qa/{prefix.name}_proof.png")
    svg = ElementTree.parse(prefix.with_suffix(".svg"))
    check(len(svg.findall(".//{http://www.w3.org/2000/svg}text")) >= len(labels), "SVG labels missing")


def build(config, pose_path, score, mode):
    labels, box = scene(config, pose_path)
    for overview in (True, False):
        compose(labels, box, score, config.get("panel", "M"), overview)
    name = config["name"]
    note = f"**{name} 与受体的空间位置。** 整体和局部视图来自同一构象。蓝色虚线表示所选重原子对的距离（Å）。"
    en = f"**{name} in the receptor pocket.** Both views show the same pose. Blue dashed lines indicate selected heavy-atom distances (Å)."
    if mode == "run":
        n = len(config["seeds"])
        note += f"图示为 {n} 个随机种子各自排名第一的构象中，评分居中的一个。"
        en += f" The displayed pose has the median score among the top-ranked poses from {n} Vina runs."
        if "native_sdf" not in config:
            note += "未进行共晶配体回对接。"
            en += " No co-crystal redocking control was run."
    else:
        note += "根据提供的构象重绘，未重新对接。"
        en += " The supplied pose was visualized without redocking."
    if score is not None:
        note += f"Affinity 为 AutoDock Vina 预测评分（{score:.2f} kcal/mol），不能据此推断实验解离常数。"
        en += f" Affinity denotes the predicted AutoDock Vina score ({score:.2f} kcal/mol)."
    (F/"Captions.md").write_text(note+"\n\n"+en+"\n", encoding="utf-8")
