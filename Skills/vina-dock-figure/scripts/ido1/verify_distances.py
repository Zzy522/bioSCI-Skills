"""Check the PSE, unchanged molecular coordinates, distances and legend-free artwork."""
from pathlib import Path
from xml.etree import ElementTree
import json
import numpy as np
import pymupdf
from pymol import cmd
from heme_view import bonds,reference
from distance_view import rows,obj,omitted,annotations,STEM,SHORT,CONTACTS,INK
def coords(path):
    cmd.reinitialize()
    cmd.load(path)
    return [cmd.get_coords(o) for o in ('IDO1','Heme','IAld')]
old=coords('IDO1_IAld_Sa_heme.pse')
new=coords(STEM+'.pse')
for a,b in zip(old,new):assert np.array_equal(a,b)
assert bonds()==reference()
assert 'Labels' in cmd.get_names('objects',enabled_only=1)
assert cmd.get_scene_list()==['01_Overview',CONTACTS,'03_Heme_face',SHORT]
print('Identical IDO1, heme and ligand coordinates. Heme internal connectivity matches 5WMU.')
for short,scene in [(False,CONTACTS),(True,SHORT)]:
    cmd.scene(scene,'recall',animate=0)
    visible=cmd.get_names('objects',enabled_only=1)
    for selection,n in [('Four_residues',30),('Heme',43),('IAld',11)]:
        assert cmd.count_atoms(selection+' and rep sticks')==n
    assert cmd.count_atoms('Labels and rep labels')==(10 if short else 12)
    for r in rows:
        name=obj(r)
        assert (name in visible)==(not short or not omitted(r))
        assert cmd.get('dash_color',name)=='distance_blue'
        protein='Heme and elem Fe' if r['residue']=='Heme' else 'IDO1 and resi '+r['residue'][3:]+' and name '+r['protein_atom']
        assert abs(cmd.get_distance(protein,'IAld and name '+r['ligand_atom'])-float(r['distance_A']))<.0001
    print(scene,visible)
    for base in [STEM,'Panel_M_distances']:
        stem=base+('_three' if short else '')
        path=Path('figure')/stem
        with pymupdf.open(path.with_suffix('.pdf')) as pdf:
            assert len(pdf)==1
            t=pdf[0].get_text()
            assert 'Affinity: −7.24 kcal/mol' in t
            assert not any(key in t for key in ('Hydrophobic','Putative','C···O','O···Fe'))
            if short:assert '3.05' not in t and '2.72' not in t
            for label,*_ in annotations(short):assert label in t
            assert t.count('Å')==(3 if short else 5)
            assert all(len(pdf.extract_font(f[0])[-1])>0 for f in pdf[0].get_fonts())
            pdf[0].get_pixmap(dpi=153).save('qa/'+stem+'_proof.png')
            svg=ElementTree.parse(path.with_suffix('.svg')).getroot()
            texts=svg.findall('.//{http://www.w3.org/2000/svg}text')
            assert len(texts)>=(11 if short else 13)
            for label in texts:
                if 'Å' in ''.join(label.itertext()):assert '#'+INK.lower() in label.attrib['style'].lower()
            audit=json.loads(path.with_suffix('.audit.json').read_text())
            assert audit['collisions']['verdict']=='PASS' and audit['export']['size_ok']
            print(stem,'PASS',t.strip().replace('\n',' | '))
print('All checks passed.')
