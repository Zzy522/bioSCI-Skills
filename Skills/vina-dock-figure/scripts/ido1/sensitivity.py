"""Separate preorganized (planar aldehyde) test, and remove distal ligands in 5WMV."""
from dock import models,seeds,D,dock,ProcessPoolExecutor
from rdkit import Chem
from rdkit.Chem import rdMolTransforms, AllChem
from meeko import MoleculePreparation,PDBQTWriterLegacy
import json
models['Si_empty']=dict(models['Si'],fixed_in_addition_to_HEM=[])
if __name__=='__main__':
    (D/'Si_empty.pdbqt').write_text(''.join(x for x in (D/'Si.pdbqt').read_text().splitlines(True) if int(x[22:26])<500 or x[17:20]=='HEM'))
    (D/'sensitivity_models.json').write_text(json.dumps({'Si_empty':models['Si_empty']},indent=2))
    for angle in [0,180]:
        m=Chem.MolFromMolFile(str(D/'IAld.mol'),removeHs=False)
        rdMolTransforms.SetDihedralDeg(m.GetConformer(),0,1,2,3,float(angle))
        assert AllChem.MMFFOptimizeMolecule(m,mmffVariant='MMFF94s',maxIters=500)==0
        print(angle,rdMolTransforms.GetDihedralDeg(m.GetConformer(),0,1,2,3))
        l='planar'+str(angle)
        Chem.MolToMolFile(m,str(D/(l+'.mol')))
        setup,=MoleculePreparation(rigidify_bonds_smarts=['[CX3H1](=O)-[c]'],rigidify_bonds_indices=[(0,2)]).prepare(m)
        out,ok,msg=PDBQTWriterLegacy.write_string(setup,add_index_map=True)
        assert ok and 'TORSDOF 0' in out, msg
        (D/(l+'.pdbqt')).write_text(out)
    jobs=[(s,l,seed) for seed in seeds for s,l in [('Si_empty','IAld'),('Si_empty','IDE'),('Sa','planar0'),('Sa','planar180'),('Si','planar0'),('Si','planar180')]]
    with ProcessPoolExecutor(max_workers=4) as pool:
        list(pool.map(dock,jobs))
