"""Validate the two new publications and the contacts of the saved session."""
from pathlib import Path
import csv,json
from xml.etree import ElementTree
import numpy as np
import pymupdf
from pymol import cmd
from render import moldata,NAMES
from heme_labels import annotations
from heme_view import reference,bonds
stem='IDO1_IAld_Sa_heme'
with open('calc/heme_contacts.csv') as f:
    rows=list(csv.DictReader(f))
assert len(rows)==5
l,mp=moldata('Sa')
cmd.reinitialize()
cmd.load(stem+'.pse')
assert cmd.count_atoms('IDO1 and chain A and name CA')==381
assert cmd.count_atoms('Heme')==43 and cmd.count_atoms('Heme and elem Fe')==1
assert cmd.count_atoms('IAld')==11 and len(cmd.get_bonds('IAld'))==12
coords=np.array([cmd.get_atom_coords('IAld and name '+a) for a in NAMES])
assert abs(coords-l).max()<.0002
print('Ligand coordinates checked against the Sa representative SDF.')
assert cmd.get_scene_list()==['01_Overview','02_Heme_contacts','03_Heme_face']
assert cmd.count_atoms('Four_residues')==30
pdbqt=[s for s in Path('calc/Sa.pdbqt').read_text().splitlines() if s[17:26]=='HEM A 501']
assert len(pdbqt)==43
for line in pdbqt:
    coord=np.array([float(line[i:i+8]) for i in (30,38,46)])
    assert abs(coord-cmd.get_atom_coords('Heme and name '+line[12:16].strip())).max()<.0001
assert reference()==bonds()
assert cmd.count_atoms('Heme and elem N and neighbor (Heme and elem Fe)')==4
print('All 43 cofactor coordinates match the Sa PDBQT input. All 50 internal HEM connections match PDB 5WMU A.')
for scene in cmd.get_scene_list():
    cmd.scene(scene,'recall',animate=0)
    on=cmd.get_names('objects',enabled_only=1)
    assert ('Labels' in on)==(scene=='02_Heme_contacts')
    assert cmd.count_atoms('Four_residues and rep sticks')==(0 if scene=='03_Heme_face' else 30)
    assert cmd.count_atoms('IAld and rep sticks')==11
    assert cmd.count_atoms('Heme and rep sticks')==43
    print(scene,'43 heme and 11 ligand atoms visible.',on)
    for r in rows:
        name=r['residue']
        if name=='Heme':
            assert ('O_Fe_distance' in on)==(scene!='01_Overview')
            d=cmd.get_distance('Heme and elem Fe','IAld and name O1')
            assert abs(d-float(r['distance_A']))<.0001
            if scene=='02_Heme_contacts':print('Heme iron to IAld O1',d,'A')
            continue
        assert ('Contact_'+name in on)==(scene=='02_Heme_contacts')
        num=int(name[3:])
        assert cmd.count_atoms('Four_residues and resi '+str(num))=={130:7,163:11,264:5,379:7}[num]
        pa=r['protein_atom']
        la=r['ligand_atom']
        d=cmd.get_distance(f'IDO1 and resi {num} and name {pa}',f'IAld and name {la}')
        closest=min(np.linalg.norm(p-a) for (k,s),p in mp.items() if k==num for a in l)
        assert abs(d-float(r['distance_A']))<.0001 and abs(d-closest)<.0001
        if scene=='02_Heme_contacts':print(name,pa,'to IAld',la,f'{d:.5f} A')
for stem in (stem,'Panel_M_heme'):
    path=Path('figure')/stem
    with pymupdf.open(path.with_suffix('.pdf')) as pdf:
        assert len(pdf)==1
        t=pdf[0].get_text()
        assert 'Affinity: −7.24 kcal/mol' in t
        for label,*_ in annotations(rows):assert label in t
        assert all(len(pdf.extract_font(f[0])[-1])>0 for f in pdf[0].get_fonts())
        pdf[0].get_pixmap(dpi=170).save('qa/'+stem+'_proof.png')
        svg=ElementTree.parse(path.with_suffix('.svg')).getroot()
        assert len(svg.findall('.//{http://www.w3.org/2000/svg}text'))>=17
        audit=json.loads(path.with_suffix('.audit.json').read_text())
        assert audit['collisions']['verdict']=='PASS' and audit['export']['size_ok']
        print(stem,'PASS',t.strip().replace('\n',' | '))
print('All checks passed.')
