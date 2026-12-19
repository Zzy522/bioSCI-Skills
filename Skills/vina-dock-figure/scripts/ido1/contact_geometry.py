"""Hydrogen geometry checks of selected polar distances for the median poses."""
from analyze import xyz,atom,resi,write_csv,D
import numpy as np
from rdkit import Chem
def angle(a,b,c):
    u,v=a-b,c-b
    return float(np.degrees(np.arccos(np.clip(np.dot(u,v)/np.linalg.norm(u)/np.linalg.norm(v),-1,1))))
def geometry():
    report=[]
    for site in ['Sa','Si']:
        rec={(resi(x),atom(x)):xyz(x) for x in (D/(site+'.pdbqt')).read_text().splitlines() if x.startswith('ATOM')}
        m=Chem.SDMolSupplier(str(D/'poses'/(site+'_IAld_representative.sdf')))[0]
        c=Chem.AddHs(m,addCoords=True)
        xyzs=c.GetConformer().GetPositions()
        nh=next(at.GetIdx() for at in c.GetAtomWithIdx(4).GetNeighbors() if at.GetAtomicNum()==1)
        def row(pair,d,h,a):
            report.append(dict(site=site,pair=pair,heavy_distance_A=round(np.linalg.norm(d-a),3),
                    H_acceptor_A=round(np.linalg.norm(h-a),3),D_H_A_degrees=round(angle(d,h,a),1)))
        if site=='Sa':
            row('Ala264 N-H to IAld O1',rec[264,'N'],rec[264,'H'],xyzs[0])
            row('IAld N1-H to Gly262 O',xyzs[4],xyzs[nh],rec[262,'O'])
            row('IAld N1-H to Thr379 OG1',xyzs[4],xyzs[nh],rec[379,'OG1'])
            print('Sa Fe-O-C angle',round(angle(rec[501,'FE'],xyzs[0],xyzs[1]),1))
        else:
            for (k,a),v in rec.items():
                if k==343 and a.startswith('H') and np.linalg.norm(v-rec[343,'NH2'])<1.2:
                    row('Arg343 NH2-'+a+' to IAld O1',rec[343,'NH2'],v,xyzs[0])
    write_csv(D/'polar_geometry.csv',report)
if __name__=='__main__':geometry()
