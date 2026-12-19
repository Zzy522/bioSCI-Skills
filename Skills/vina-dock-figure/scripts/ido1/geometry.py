from pathlib import Path
from rdkit import Chem
import numpy as np
from scipy.spatial.transform import Rotation
def moldata(site):
    p='5WMU' if site=='Sa' else '5WMV'
    l=Chem.SDMolSupplier('calc/poses/'+site+'_IAld_representative.sdf')[0].GetConformer().GetPositions()
    allp=[x for x in Path('calc/'+p+'_holo.pdb').read_text().splitlines() if x.startswith(('ATOM','HETATM'))]
    lookup={(int(x[22:26]),x[12:16].strip()):np.array([float(x[i:i+8]) for i in [30,38,46]]) for x in allp}
    return l,lookup
def norm(v):return v/np.linalg.norm(v)
def frame(z,refx):
    z=norm(z)
    y=norm(np.cross(z,refx))
    x=np.cross(y,z)
    return np.array([x,y,z])
def turn(rot,x=0,y=0,z=0):
    return Rotation.from_euler('xyz',[x,y,z],degrees=True).as_matrix()@rot
def for_ring(l):
    n=np.linalg.svd(l[2:]-l[2:].mean(0))[-1][-1]
    return frame(n,l[7]-l[1])
def see(R,c,l,mp,rs):
    print('frame',R)
    print('lig',np.round((l-c)@R.T,1))
    for k in rs:
        print(k,' '.join('%s(%s)'%(n,' '.join(f'{i:.1f}' for i in R@(v-c))) for (r,n),v in mp.items() if r==k and (n in ['CA','CB','CG','CZ','O','CD1','CD2','OG1','N','FE','NH2','OH','CHA','CHB','CHC','CHD','CG1','CG2'])))
if __name__=='__main__':
    for site,rs in [('Sa',[126,130,163,234,262,264,379,501]),('Si',[170,174,207,214,270,339,342,343,501])]:
        l,mp=moldata(site)
        see(for_ring(l),l.mean(0),l,mp,rs)
        ca=np.array([v for (k,a),v in mp.items() if a=='CA'])
        mat=np.linalg.svd(ca-ca.mean(0))[-1]
        print('PCA',mat,np.linalg.det(mat),'extents',np.ptp(ca@mat.T,axis=0),'center',ca.mean(0),'lig offset',mat@(l.mean(0)-ca.mean(0)))
