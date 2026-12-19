from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json
from vina import Vina
D=Path('calc')
models=json.loads((D/'models.json').read_text())
seeds=[1103,2207,3301,4409,5501]
def dock(task):
    site,lig,seed=task
    info=models[site]
    v=Vina(sf_name='vina',cpu=2,seed=seed,verbosity=0)
    v.set_receptor(str(D/(site+'.pdbqt')))
    v.set_ligand_from_file(str(D/(lig+'.pdbqt')))
    v.compute_vina_maps(center=info['center'],box_size=info['size'],spacing=0.375)
    v.dock(exhaustiveness=24,n_poses=12,min_rmsd=1.0)
    txt=v.poses(n_poses=12,energy_range=6.0)
    (D/'runs'/f'{site}_{lig}_{seed}.pdbqt').write_text(txt)
    print(site,lig,seed,txt.splitlines()[1],flush=True)
if __name__=='__main__':
    (D/'runs').mkdir(exist_ok=True)
    tasks=[(s,l,seed) for seed in seeds for s,m in models.items() for l in ['IAld',m['control']]]
    with ProcessPoolExecutor(max_workers=6) as pool:
        list(pool.map(dock,tasks))
