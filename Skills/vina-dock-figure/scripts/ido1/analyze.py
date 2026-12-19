"""Reconstruct PDBQT poses by Meeko's atom index map, no ligand superposition."""
from prepare import xyz,atom,het,resi
from dock import models,seeds,D
import csv,json
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from rdkit import Chem
from rdkit.Chem import rdMolTransforms
models.update(json.loads((D/'sensitivity_models.json').read_text()))
def rmsd(a,b):
    return float(np.sqrt(np.sum((a-b)**2,axis=1).mean()))
def write_csv(name,rows):
    with open(name,'w',newline='') as out:
        w=csv.DictWriter(out,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
def get_xyz(lines,m):
    pairs=[]
    for l in lines:
        if l.startswith('REMARK INDEX MAP'):
            pairs.extend(int(v) for v in l.split()[3:])
    idx=dict(zip(pairs[::2],pairs[1::2]))
    coords={int(x[6:11]):xyz(x) for x in lines if x.startswith('ATOM')}
    return np.array([coords[idx[i+1]] for i in range(m.GetNumAtoms())])
def reference(p,lig):
    names={'Trp':'N CA CB CG CD1 NE1 CE2 CZ2 CH2 CZ3 CE3 CD2 C O OXT',
           'IDE':'O1 C10 C9 C8 C7 N1 C6 C5 C4 C3 C2 C1'}
    ref={atom(x):xyz(x) for x in (D/(p+'_native.pdb')).read_text().splitlines() if x.startswith('HETATM')}
    return np.array([ref[n] for n in names[lig].split()])
def calc_control(pos,ref,lig):
    values=[rmsd(pos,ref)]
    if lig=='Trp': values.append(rmsd(pos,np.vstack([ref[:-2],ref[-1],ref[-2]])))
    return min(values)
def buildmol(m,coords,row):
    m=Chem.Mol(m)
    c=m.GetConformer()
    for i,point in enumerate(coords):c.SetAtomPosition(i,point)
    m.SetProp('_Name',f"{row['model']}_{row['ligand']}_{row['seed']}_rank{row['rank']}")
    for k,v in row.items():m.SetProp(k,str(v))
    return m
def save_sdf(name,ms):
    with Chem.SDWriter(str(name)) as w:
        for m in ms: w.write(m)
def contacts(site,lig,m):
    r=[x for x in (D/(site+'.pdbqt')).read_text().splitlines() if x.startswith('ATOM') and x.split()[-1]!='HD']
    coords=m.GetConformer().GetPositions()
    d=cdist(coords,list(map(xyz,r)))
    names='O1 C10 C3 C2 N1 C7a C7 C6 C5 C4 C3a'.split()
    assert len(names)==len(coords)
    rows=[]
    for i,j in zip(*np.where(d<=5)):
        x=r[j]
        rows.append(dict(ligand_atom=names[i],residue=x[17:20],chain=x[21],number=resi(x),atom=atom(x),distance_A=round(d[i,j],3)))
    rows.sort(key=lambda x:x['distance_A'])
    write_csv(D/(site+'_'+lig+'_contacts.csv'),rows)
    print('   ',site,lig,'closest',[(a['ligand_atom'],a['residue']+str(a['number'])+'.'+a['atom'],a['distance_A']) for a in rows[:7]])
def analyze():
    runs=[]
    totals=[]
    representatives={}
    output=D/'poses'
    output.mkdir(exist_ok=True)
    for site,info in models.items():
        p=info['pdb']
        for lig in ['IAld',info['control']]+(['planar0','planar180'] if site in ('Sa','Si') else []):
            m=Chem.MolFromMolFile(str(D/(lig+'.mol')))
            control=lig==info['control']
            ref=reference(p,lig) if control else None
            out=[]
            for seed in seeds:
                file=D/'runs'/f'{site}_{lig}_{seed}.pdbqt'
                for rank,pose in enumerate(file.read_text().strip().split('ENDMDL')[:-1],1):
                    lines=pose.strip().splitlines()
                    coords=get_xyz(lines,m)
                    score=float(lines[1].split()[3])
                    rms=round(calc_control(coords,ref,lig),4) if control else ''
                    row=dict(model=site,PDB=p,ligand=lig,seed=seed,rank=rank,score_kcal_mol=score,native_heavy_RMSD_A=rms)
                    mol=buildmol(m,coords,row)
                    row['O_C_C3_C2_deg']='' if control else round(rdMolTransforms.GetDihedralDeg(mol.GetConformer(),0,1,2,3),2)
                    runs.append(row)
                    out.append((row,mol,coords))
            tops=sorted([item for item in out if item[0]['rank']==1],key=lambda t:t[0]['score_kcal_mol'])
            assert len(tops)==len(seeds)
            rep,mol,coords=tops[len(tops)//2]
            delta=max(rmsd(t[2],coords) for t in tops)
            summary=dict(model=site,PDB=p,ligand=lig,n=len(tops),median_score=rep['score_kcal_mol'],
                        min_score=tops[0][0]['score_kcal_mol'],max_score=tops[-1][0]['score_kcal_mol'],
                        median_top1_native_RMSD_A=round(float(np.median([t[0]['native_heavy_RMSD_A'] for t in tops])),3) if control else '',
                        max_rmsd_to_representative_A=round(delta,3),rep_seed=rep['seed'],rep_torsion_deg=rep['O_C_C3_C2_deg'])
            print(summary)
            totals.append(summary)
            save_sdf(output/f'{site}_{lig}_representative.sdf',[mol])
            save_sdf(output/f'{site}_{lig}_ranked.sdf',[item[1] for item in out if item[0]['seed']==rep['seed']])
            if not control:
                contacts(site,lig,mol)
                representatives[site+'_'+lig]=coords
    for s in ['Sa','Si']:
        for l in ['planar0','planar180']:
            print(s,l,'indole ring shift (RMSD)',rmsd(representatives[s+'_IAld'][2:],representatives[s+'_'+l][2:]))
    write_csv(D/'all_poses.csv',runs)
    write_csv(D/'scores.csv',totals)
    write_csv(D/'top1.csv',[row for row in runs if row['rank']==1])
    assert len(totals)==18 and len(set((r['model'],r['ligand'],r['seed']) for r in runs))==90
if __name__=='__main__': analyze()
