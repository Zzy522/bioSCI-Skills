"""Solvate a parameterized and boxed solute, neutralize, minimize and verify."""
from helpers import CASE, ROOT, Path, check, read, save, sha, verify
from gromacs import engine, invoke
from analysis import gro
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
import numpy as np
import shutil,re

def validate_em(out,z,ref,xyz):
    log=(out/'em.console').read_text(errors='replace')
    match=re.search(r'Maximum force\s*=\s*([0-9.+eE-]+)',log)
    check(match and float(match[1])<800,'Minimization did not reach the force criterion')
    book={}
    for j,i,r,a in z['protein']:
        if i>0:book.setdefault(i,{})[a]=j
    def stereo(x):
        ca=[];cb=[]
        for v in book.values():
            def det(center,order):
                return float(np.linalg.det([x[v[t]]-x[v[center]] for t in order]))
            if 'CB' in v:ca.append(det('CA',['N','C','CB']))
            if 'CG2' in v and ('OG1' in v or 'CD1' in v):
                cb.append(det('CB',['CA','OG1' if 'OG1' in v else 'CG1','CG2']))
        return np.array(ca),np.array(cb)
    ca,cb=stereo(xyz)
    olda,oldb=stereo(ref)
    bonds=set()
    active=False
    for line in (out/'md.top').read_text().splitlines():
        line=line.split(';')[0].strip()
        if line.startswith('['):active=line.replace(' ','')=='[bonds]'
        elif active and line:
            i,j=map(int,line.split()[:2])
            bonds.add(tuple(sorted((i-1,j-1))))
    check(len(bonds)==z['n_bonds'],'Need one explicit solute bond list')
    sel=np.asarray(z['heavy'])
    close=sorted((float(np.linalg.norm(xyz[i]-xyz[j])),int(i),int(j)) for a,b in cKDTree(xyz[sel]).query_pairs(2.5) for i,j in [(sel[a],sel[b])] if tuple(sorted((i,j))) not in bonds)
    prot=[j for j,*_ in z['protein']]
    outdata=dict(force=float(match[1]),worst_L=float(ca.min()),inverted_branch=int(np.sum(cb*oldb<=0)),
                 min_nonbond=close[0] if close else [2.5,None,None],min_prot_lig=float(cdist(xyz[z['ligand']],xyz[prot]).min()))
    for key in ('ligand','adp'):
        if z.get(key):
            ix=z[key]
            outdata[key+'_rms']=float(np.sqrt(np.mean(np.sum((xyz[ix]-ref[ix])**2,axis=1))))
    if z.get('mg') and z.get('adp'):
        outdata['mg_distances']=[float(cdist(xyz[z['mg']],xyz[ix]).min()) for ix in [z['adp'],prot]]
    save(out/'min_diagnostics.json',outdata)
    check(outdata['worst_L']>1 and np.all(olda*ca>0) and not outdata['inverted_branch'] and outdata['min_nonbond'][0]>1.65 and outdata['min_prot_lig']>2,'Review geometry after minimization')
    check(outdata['ligand_rms']<1.5 and outdata.get('adp_rms',0)<1.5 and all(1.7<d<2.6 for d in outdata.get('mg_distances',[])),'Review ligand or cofactor geometry after minimization')
    outdata['em_sha256']=sha(out/'em.gro')
    save(out/'mincheck.json',outdata)

def prepare(a,out):
    src=Path(a.input).resolve(strict=True)
    check(not out.is_relative_to(src),'Choose a separate destination')
    if src==CASE:verify()
    options=engine(a,out)
    for filename in ['index.json','start_solute.gro']:shutil.copyfile(src/filename,out/filename)
    for p in (src/'system').glob('*.itp'):shutil.copyfile(p,out/p.name)
    top=(src/'system/md.top').read_text()
    header,mols=top.split('[ molecules ]')
    mols='\n'.join(s for s in mols.splitlines() if not s.split() or s.split()[0] not in {'SOL','NA','CL'})
    (out/'md.top').write_text(header+'[ molecules ]'+mols+'\n')
    for f in ['ions.mdp','em.mdp']:shutil.copyfile(ROOT/'assets'/f,out/f)
    z=read(out/'index.json')
    ref,_=gro(out/'start_solute.gro')
    n=len(ref)
    check(z['n']==n and len(np.unique(z['heavy']))==len(z['heavy']),'Verify the force-field atom map')
    invoke(a,out,'solvate.log',['solvate','-cp','start_solute.gro','-cs','spc216.gro','-p','md.top','-o','solv.gro'])
    invoke(a,out,'ions.prep',['grompp','-f','ions.mdp','-c','solv.gro','-p','md.top','-o','ions.tpr','-po','ions.full.mdp'])
    invoke(a,out,'genion.log',['genion','-s','ions.tpr','-o','start.gro','-p','md.top','-pname','NA','-nname','CL','-neutral','-conc','0.15','-seed','3127'],'SOL\n')
    lines=(out/'start.gro').read_text().splitlines()
    total=int(lines[1])
    check(total>n and lines[2:2+n]==(out/'start_solute.gro').read_text().splitlines()[2:2+n],'Check solute order after ionization')
    with (out/'groups.ndx').open('w') as f:
        for label,b,e in [('System',1,total),('Solute',1,n),('Bath',n+1,total)]:
            print('[',label,']',file=f)
            for i in range(b,e+1,16):print(*range(i,min(i+16,e+1)),file=f)
    invoke(a,out,'em.prep',['grompp','-f','em.mdp','-c','start.gro','-r','start.gro','-p','md.top','-n','groups.ndx','-o','em.tpr','-po','em.full.mdp'])
    invoke(a,out,'em.console',['mdrun','-deffnm','em',*options])
    xyz,_=gro(out/'em.gro')
    validate_em(out,z,ref,xyz[:n])
