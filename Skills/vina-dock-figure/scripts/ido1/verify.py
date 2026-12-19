from pathlib import Path
import numpy as np, json,sys
from pymol import cmd
from rdkit import Chem
from geometry import moldata
import csv
from xml.etree import ElementTree
import pymupdf
for site in ['Sa','Si']:
    cmd.reinitialize()
    cmd.load(f'IDO1_IAld_{site}.pse')
    assert cmd.count_atoms('IDO1 and name CA')==381
    assert cmd.count_atoms('Heme')==43 and cmd.count_atoms('Heme and elem Fe')==1
    assert cmd.count_atoms('IAld')==11 and len(cmd.get_bonds('IAld'))==12
    assert cmd.count_atoms('IDO1 and chain A and resi 346 and name NE2')==1
    assert cmd.count_atoms('Distal_Trp_CN')==17 if site=='Si' else 'Distal_Trp_CN' not in cmd.get_names()
    print(site,cmd.get_names('objects'),cmd.get_scene_list())
    assert cmd.get_scene_list()==['01_Overview','02_Pocket']
    ref=moldata(site)[0]
    for sc in cmd.get_scene_list():
        cmd.scene(sc,'recall',animate=0)
        enabled=cmd.get_names('objects',enabled_only=1)
        print(site,sc,enabled)
        assert ('Labels' in enabled)==(sc=='02_Pocket')
        assert 'Distal_Trp_CN' not in enabled
        if '--proof' in sys.argv:
            cmd.set('antialias',1)
            cmd.png(f'qa/{site}_{sc}.png',width=914,height=600,ray=1,quiet=1)
    key_atoms=['O1','C10','C3','C2','N1','C7A','C7','C6','C5','C4','C3A']
    def checkpos(name):
        coords=np.array([cmd.get_atom_coords(name+' and name '+a) for a in key_atoms])
        assert abs(coords-ref).max()<.0002
        print('IAld maximum coordinate rounding difference',np.max(np.abs(coords-ref)))
    checkpos('IAld')
    for sel,d in ([('Heme and elem Fe',2.716),('IDO1 and resi 264 and name N',2.986)] if site=='Sa' else [('IDO1 and resi 343 and name NH2',3.058)]):
        obs=cmd.get_distance('IAld and name O1',sel)
        print(sel,obs)
        assert abs(obs-d)<.001
    cmd.reinitialize()
    cmd.load(f'IDO1_IAld_{site}.pdb','model_pdb')
    assert cmd.count_atoms('model_pdb and resn IAL')==11
    checkpos('model_pdb and resn IAL')
    assert cmd.count_atoms('resn HEM')==43
    assert cmd.count_atoms('model_pdb and polymer and name CA and resi 12-403')==381
    m=Chem.SDMolSupplier(f'calc/poses/{site}_IAld_representative.sdf')[0]
    assert Chem.MolToInchiKey(m)=='OLNJUISKUQQNIM-UHFFFAOYSA-N'
    print('SDF InChIKey',Chem.MolToInchiKey(m))
for prefix in ['Panel_M','IDO1_IAld_Sa','IDO1_IAld_Si']:
    doc=pymupdf.open('figure/'+prefix+'.pdf')
    print(prefix,doc[0].get_text().strip().replace('\n',' / '),doc[0].get_fonts())
    assert all(len(doc.extract_font(f[0])[-1])>0 for f in doc[0].get_fonts())
    xml=ElementTree.parse('figure/'+prefix+'.svg').getroot()
    assert len(xml.findall('.//{http://www.w3.org/2000/svg}text'))>=9
    assert json.loads(Path('figure/'+prefix+'.audit.json').read_text())['collisions']['verdict']=='PASS'
    doc[0].get_pixmap(dpi=188).save('qa/'+prefix+'_pdf.png')
print('All checks passed.')
