"""Run from the IDO1_IAld directory with mk_prepare_receptor.py on PATH."""
from pathlib import Path
import subprocess, json, shutil
from Bio.SeqUtils import seq1
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem,rdMolDescriptors
from meeko import MoleculePreparation, PDBQTWriterLegacy
D=Path('calc')
D.mkdir(exist_ok=True)
def xyz(x):
    return np.array([float(x[i:i+8]) for i in (30,38,46)])
def het(x):
    return x[17:20] if x.startswith('HETATM') else ''
def resi(x):
    return int(x[22:26])
def atom(x):
    return x[12:16].strip()
def rigid(x,n):
    # Rigid auxiliary groups for the Vina score only, not AD4.
    a=atom(x)
    if het(x)=='HEM':
        t={'FE':'Fe','O':'OA','N':'N','C':'A' if a[1] in '1234H' else 'C'}[x[76:78].strip()]
    elif het(x)=='CYN':
        t={'N':'NA','C':'C'}[a]
    elif het(x)=='HOH':
        t='OA' # oxygen-only test of the ordered bridging water
    elif het(x)=='TRP':
        t='N' if a.startswith('N') else 'OA' if a.startswith('O') else 'C' if a in ('C','CA','CB') else 'A'
    else: raise ValueError(x)
    return 'ATOM  '+f'{n:5}'+x[11:54]+'  1.00  0.00    +0.000 '+t
def protein(p):
    lines=[x for x in Path('input',p+'.pdb').read_text().splitlines() if x.startswith(('ATOM  ','HETATM')) and x[21]=='A' and x[16] in ' A' and not(p=='6E46' and resi(x)==14)]
    pol=[x for x in lines if x.startswith('ATOM  ')]
    ref=''.join(Path('input/P14902.fasta').read_text().splitlines()[1:])
    assert len(ref)==403
    aa={resi(x):seq1(x[17:20]) for x in pol}
    diff=[ref[k-1]+str(k)+v for k,v in aa.items() if ref[k-1]!=v]
    print(p,len(aa),'observed human residues, substitutions',diff,'unobserved',sorted(set(range(1,404))-set(aa)))
    assert diff==(['K116A','K117A'] if p=='6E46' else [])
    stub=[13,61,141] if p=='5WMU' else []
    for k in stub:
        assert {atom(x) for x in pol if resi(x)==k}=={'N','C','O','CA','CB'}
    # Existing lysine atoms only. Use the matching backbone + C-beta template for
    # remote, truncated side chains, restore original names after PDBQT typing.
    pr=D/(p+'_A.pdb')
    pr.write_text('\n'.join(x[:17]+'ALA'+x[20:] if resi(x) in stub else x for x in pol)+'\n')
    qt=D/(p+'_protein.pdbqt')
    subprocess.run([shutil.which('mk_prepare_receptor.py'),'--read_pdb',str(pr),'-p',str(qt),'-n','A:346=HID'],check=True)
    pr.write_text('\n'.join(pol)+'\n')
    q=[x[:17]+'LYS'+x[20:] if resi(x) in stub else x for x in qt.read_text().splitlines()]
    assert len([x for x in q if x.split()[-1]!='HD'])==len(pol)
    assert {atom(x) for x in q if resi(x)==346 and x.split()[-1]=='HD'}=={'HD1','H'}
    qt.write_text('\n'.join(q)+'\n')
    base=pol+[x for x in lines if het(x)=='HEM']
    assert len(base)-len(pol)==43
    Path(D,p+'_holo.pdb').write_text('\n'.join(base)+'\nEND\n')
    return lines,q
def ligand(code,smi,key):
    m=Chem.AddHs(Chem.MolFromSmiles(smi))
    assert Chem.MolToInchiKey(m)==key
    print(code,rdMolDescriptors.CalcMolFormula(m),key)
    m.SetProp('_Name',code)
    ps=AllChem.ETKDGv3()
    ps.randomSeed=48789
    ids=AllChem.EmbedMultipleConfs(m,20,ps)
    energies=AllChem.MMFFOptimizeMoleculeConfs(m,mmffVariant='MMFF94s',maxIters=500)
    best=min((en,i) for i,(status,en) in enumerate(energies) if status==0)[1]
    m=Chem.Mol(m,False,best)
    m.GetConformer().SetId(0)
    Chem.MolToMolFile(m,str(D/(code+'.mol')))
    setup,=MoleculePreparation().prepare(m)
    out,ok,why=PDBQTWriterLegacy.write_string(setup,add_index_map=True)
    assert ok,why
    (D/(code+'.pdbqt')).write_text(out)
def prepare():
    ligand('IAld','O=Cc1c[nH]c2ccccc12','OLNJUISKUQQNIM-UHFFFAOYSA-N')
    ligand('Trp','[NH3+][C@@H](Cc1c[nH]c2ccccc12)C(=O)[O-]','QIVBCDIJIAJPQS-VIFPVBQESA-N')
    ligand('IDE','OCCc1c[nH]c2ccccc12','MBBOMCVGYCRMEA-UHFFFAOYSA-N')
    models={}
    for p in ('5WMU','6E46','5WMV'):
        lines,q=protein(p)
        native='ZCW' if p=='5WMV' else 'TRP'
        ref=[x for x in lines if het(x)==native]
        (D/(p+'_native.pdb')).write_text('\n'.join(ref)+'\nEND\n')
        center=np.mean([xyz(x) for x in ref],axis=0).round(4).tolist()
        for id_,aux in {'5WMU':[('Sa',[]),('Sa_CN',['CYN']),('Sa_W',['660']),('Sa_CNW',['CYN','660'])],
                        '6E46':[('Sa_6E46',[])],
                        '5WMV':[('Si',['TRP','CYN'])]}[p]:
            extras=[x for x in lines if het(x)=='HEM' or het(x) in aux or (het(x)=='HOH' and str(resi(x)) in aux)]
            assert sum(het(x)=='HEM' for x in extras)==43
            assert len(extras)==43+sum({'CYN':2,'660':1,'TRP':15}[v] for v in aux)
            r=q+[rigid(x,len(q)+i+1) for i,x in enumerate(extras)]
            (D/(id_+'.pdbqt')).write_text('\n'.join(r)+'\n')
            models[id_]=dict(pdb=p,chain='A',center=center,size=[18.,18.,18.],fixed_in_addition_to_HEM=aux,control='IDE' if p=='5WMV' else 'Trp')
            print(id_,center,aux)
    (D/'models.json').write_text(json.dumps(models,indent=2))
if __name__=='__main__':prepare()
