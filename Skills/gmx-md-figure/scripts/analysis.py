"""Read ordered XTC segments, audit overlaps and produce one summary per replica."""
import csv, re, shutil
from collections import Counter
import numpy as np
from scipy.spatial.distance import cdist
from helpers import Path, read, save, sha, verify, check, check_energy, xtc_file, write_csv, CASE

EPS=.0005

def gro(p):
    lines=Path(p).read_text().splitlines()
    n=int(lines[1])
    rows=lines[2:2+n]
    check(n>0 and len(rows)==n,'Invalid GRO')
    names=[(int(s[:5]),s[5:10].strip(),s[10:15].strip()) for s in rows]
    x=np.array([[float(s[i:i+8])*10 for i in (20,28,36)] for s in rows])
    check(np.isfinite(x).all(),'Invalid reference')
    return x,names

def make_index(path,ligand,out):
    x,names=gro(path)
    aa=set('ALA ARG ASN ASP ASH CYS CYX CYM GLU GLH GLN GLY HIS HIE HID HIP HSD HSE HSP ILE LEU LYS LYN MET PHE PRO SER THR TRP TYR VAL'.split())
    seen=set()
    protein,lig,ids=[],[],set()
    for j,(res,name,atom) in enumerate(names):
        if atom.lstrip('0123456789').startswith(('H','D')):continue
        if name in aa:
            check(res>0 and (res,atom) not in seen,'Non-unique protein IDs. Supply a curated index')
            seen.add((res,atom))
            protein.append([j,res,name,atom])
        elif name==ligand:
            lig.append(j)
            ids.add(res)
    check(protein and lig and len(ids)==1,'Use one unique ligand and standard protein residues')
    save(out/'index.json',dict(n=len(x),ligand=lig,protein=protein))
    shutil.copyfile(path,out/'reference.gro')
    save(out/'case.json',dict(name='Complex',reference='reference.gro',mapping='index.json',window_ps=[125,250],fit_A=8,contact_A=4,replicates=[dict(id='r1',segments=[dict(file='md.xtc',start=0,end=250,stride=2)])]))

def align(x,ref,fit):
    a=x[fit].mean(0)
    b=ref[fit].mean(0)
    u,_,v=np.linalg.svd((x[fit]-a).T@(ref[fit]-b))
    rot=u@np.diag([1,1,np.linalg.det(u@v)])@v
    return (x-a)@rot+b

def frames(root,rep,n,dt,q):
    last=None
    for seg in rep['segments']:
        p=root/seg['file']
        start,end,stride=[seg[k] for k in ('start','end','stride')]
        check(end>=start and stride>EPS*2,'Invalid time range')
        check(last is None or abs(start-last)<EPS or abs(start-last-stride)<EPS,'Gap or overlapping segments')
        count=0
        with xtc_file(p) as f:
            while True:
                xyz,times,steps,boxes=f.read(20)
                if not len(xyz):break
                check(xyz.shape[1:]==(n,3) and np.isfinite(xyz).all(),'XTC atom count / coordinates')
                check(boxes is not None and np.isfinite(boxes).all() and np.all(np.linalg.det(boxes)>0),'Check periodic boxes')
                for x,t,step,b in zip(xyz,times,steps,boxes):
                    expected=round(start+count*stride,7)
                    check(abs(float(t)-expected)<max(EPS,abs(expected)*1.3e-7) and expected<=end+EPS,'Unexpected XTC time or missing frame')
                    if dt is not None: check(abs(int(step)*dt-expected)<EPS,'Step/time mismatch')
                    if last is not None and abs(expected-last)<EPS:
                        delta=x-old
                        delta-=np.rint(delta@np.linalg.inv(b))@b
                        check(np.max(abs(delta))<.0011 and np.allclose(b,box,atol=1e-5),'Conflicting duplicate frame')
                        q['duplicates_removed']+=1
                    else:
                        yield expected,x.astype(float)*10,b.astype(float)*10
                    old=x.copy()
                    box=b.copy()
                    last=expected
                    count+=1
        check(count>0 and abs(last-end)<EPS,'Truncated segment')
        q['segments'].append(dict(file=p.name,sha256=sha(p),count=count,start_ps=start,end_ps=end,stride_ps=stride))

def uniform(rows):
    t=np.array([r['t_ps'] for r in rows])
    return len(t)>0 and (len(t)<3 or np.allclose(np.diff(t),t[1]-t[0],atol=EPS,rtol=0))

def validate_ids(ix,n):
    check(len(ix)>0 and len(set(ix))==len(ix) and all(type(j)==int and 0<=j<n for j in ix),'Invalid or duplicate atom IDs')

def analyze(path,out,aligned=False):
    path=Path(path).resolve()
    root=path.parent
    cfg=read(path)
    archive=cfg.get('archive',False)
    if archive:
        check(path==CASE/'case.json','For user data remove archive and table, provide your own XTC segments')
        verify()
    z=read(root/cfg['mapping'])
    ref,names=gro(root/cfg['reference'])
    n=len(ref)
    check(n==z['n'],'GRO / index count mismatch')
    meta=[r for r in z['protein'] if r[1]>0]
    ligand=z['ligand']
    validate_ids([j for j,_,_,_ in meta]+ligand,n)
    check(all(names[j][2]==atom for j,_,_,atom in meta),'Protein atom name or ordering mismatch')
    idx=np.array([j for j,*_ in meta])
    res=np.array([r for j,r,_,_ in meta])
    book={(r,a):j for j,r,_,a in meta}
    check(len(book)==len(idx),'Ambiguous residue IDs')
    labels={r:name for j,r,name,_ in meta}
    groups={'whole':ligand}
    for key in ('core','adp'):
        if z.get(key):
            validate_ids(z[key],n)
            groups[key]=z[key]
    check(set(z.get('core',[]))<=set(ligand),'Core must be in ligand')
    pairs=cfg.get('distances',{})
    for a,b in pairs.values():
        check(a and b,'Empty distance group')
        validate_ids(a+b,n)
    for c in cfg.get('chiral',[]):
        validate_ids(c,n)
        check(len(c)==4,'A chirality check requires center plus three neighbors')
    peptides=[(j,book[r+1,'N']) for (r,a),j in book.items() if a=='C' and (r+1,'N') in book and r not in cfg.get('break_after',[])]
    check(len(peptides)>0,'Check residue numbering')
    u,v=np.array(peptides).T
    fitA=cfg.get('fit_A',8.)
    cutoff=cfg.get('contact_A',4.)
    check(np.isfinite([fitA,cutoff]).all() and 0<cutoff<=fitA,'Require 0 < contact_A <= fit_A, both finite')
    d0=cdist(ref[idx],ref[ligand]).min(1)
    native=set(map(int,res[d0<cutoff]))
    near=set(map(int,res[d0<fitA]))
    fit=[j for j,r,_,a in meta if r in near and a in ('CA','C','O','N')]
    check(len(fit)>=12 and native,'Too few pocket atoms or no initial contacts')
    check(len(fit)==4*len(near),'Incomplete pocket backbone. Check N, CA, C and O for each fitted residue')
    groups['pocket']=fit
    ca=[book[r,'CA'] for r in sorted(near)]
    low,high=cfg['window_ps']
    check(low<high,'Bad summary window')
    ids=[r['id'] for r in cfg['replicates']]
    check(ids and len(ids)==len(set(ids)) and all(re.fullmatch('[A-Za-z0-9_-]{1,18}',k) for k in ids),'Use unique, short replicate IDs')
    qc=dict(mode='archive' if archive else 'user_xtc',config_sha256=sha(path),reference_sha256=sha(root/cfg['reference']),mapping_sha256=sha(root/cfg['mapping']),fit_atoms=fit,fit_residues=sorted(near),native_contacts=sorted(native),peptides=len(u),replicates={})
    summaries=[]
    charts={}
    residue_rows=[]
    windows=[]
    check(len(ids)<=6,'Use up to six replicas per figure')
    all_hash=set()
    window_times=None
    for rep in cfg['replicates']:
        rid=rep['id']
        q=qc['replicates'][rid]=dict(segments=[],duplicates_removed=0,pbc_frames=0)
        rows=[]
        pos=[]
        occ=Counter()
        check(rep['segments'] and all(seg['stride']>2*EPS and seg['end']>=seg['start'] for seg in rep['segments']),'Empty or invalid trajectory range')
        if aligned:
            size=sum(round((s['end']-s['start'])/s['stride'])+1 for s in rep['segments'])
            size-=sum(abs(b['start']-a['end'])<EPS for a,b in zip(rep['segments'],rep['segments'][1:]))
            xyz=np.lib.format.open_memmap(out/(rid+'.npy'),mode='w+',dtype='float32',shape=(size,n,3))
        for t,x,box in frames(root,rep,n,cfg.get('dt_ps'),q):
            shift=np.rint((x-ref)@np.linalg.inv(box))
            q['pbc_frames']+=int(shift.any())
            y=align(x-shift@box,ref,fit)
            bonds=np.linalg.norm(y[u]-y[v],axis=1)
            check(1<bonds.min() and bonds.max()<1.65,f'{rid} at {t} ps: verify PBC and peptide map')
            for c in cfg.get('chiral',[]):
                check(np.linalg.det(y[c[1:]]-y[c[0]])*np.linalg.det(ref[c[1:]]-ref[c[0]])>0,'Chirality inversion')
            d=cdist(y[idx],y[ligand]).min(1)
            hits=set(map(int,res[d<cutoff]))
            metrics={k:float(np.sqrt(np.sum((y[ix]-ref[ix])**2,axis=1).mean())) for k,ix in groups.items()}
            for k,(a,b) in pairs.items():
                check(k not in set(metrics)|{'t_ps','contacts','recall','closest','min_peptide','max_peptide'},'Reserved column')
                metrics[k]=float(cdist(y[a],y[b]).min())
            if aligned:xyz[len(rows)]=y
            rows.append(dict(t_ps=t,**metrics,contacts=len(hits),recall=len(hits&native)/len(native),closest=float(d.min()),min_peptide=float(bonds.min()),max_peptide=float(bonds.max())))
            if low<t<=high:
                occ.update(hits)
                pos.append(y[ca])
        if aligned:
            xyz.flush()
            del xyz
        check(rows and rows[0]['t_ps']<=low and rows[-1]['t_ps']>=high,'Window outside trajectory')
        check(all(s['sha256'] not in all_hash for s in q['segments']),'Same XTC counted as independent replicas')
        all_hash.update(s['sha256'] for s in q['segments'])
        selected=[r for r in rows if low<r['t_ps']<=high]
        check(len(pos)>=2 and uniform(selected),'Choose a window with uniform XTC spacing and at least two samples')
        grid=np.array([r['t_ps'] for r in selected])
        if window_times is None:window_times=grid
        check(len(grid)==len(window_times) and np.allclose(grid,window_times,rtol=0,atol=EPS),'Different sample times across replicas in the summary window')
        q.update(xtc_frames=len(rows),window_xtc=len(pos),peptide_range_A=[min(r['min_peptide'] for r in rows),max(r['max_peptide'] for r in rows)])
        write_csv(out/(rid+'_xtc.csv'),rows)
        motions=np.sqrt(np.var(np.asarray(pos),axis=0).sum(1))
        for r,m in zip(sorted(near),motions):
            residue_rows.append(dict(id=rid,residue=r,name=labels[r],native=int(r in native),frames=len(pos),occupancy=occ[r]/len(pos),ca_rmsf_A=float(m)))
        if archive:
            p=root/rep['table']
            with p.open() as f:
                table=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
            check([r['t_ps'] for r in table]==list(range(0,2001,2)) and np.isfinite([list(r.values()) for r in table]).all(),'Bad archive')
            errors={k:max(abs(table[int(r['t_ps']/2)][k]-r[k]) for r in rows) for k in [*groups,*pairs]}
            check(max(errors.values())<1e-5,'Mismatch between archive and XTC coordinates')
            q.update(archive_rows=len(table),max_abs_errors_A=errors,energy=[check_energy(p.parent/(key+'.xvg'),a,b,stage) for key,a,b,stage in [('nvt',0,50,'nvt'),('npt',0,100,'npt'),('md',0,250,'md'),('extension',250,2000,'archive_extension')]])
            for l,h in [(125,250),(250,500),(500,1000),(1000,1500),(1500,2000),(1000,2000)]:
                ss=[row for row in table if l<row['t_ps']<=h]
                windows.append(dict(id=rid,left_ps=l,right_ps=h,frames=len(ss),**{k:np.mean([row[k] for row in ss]) for k in [*groups,*pairs]}))
        else:
            check('table' not in rep,'User analysis expects XTC only')
            table=rows
        charts[rid]=(table,rows)
        sel=[r for r in table if low<r['t_ps']<=high]
        metrics={k:np.mean([r[k] for r in sel]) for k in [*groups,*pairs]}
        if archive:metrics['whole_xtc_only']=float(np.mean([r['whole'] for r in selected]))
        summaries.append(dict(id=rid,left_ps=low,right_ps=high,rmsd_frames=len(sel),**metrics,xtc_frames=len(pos),recall=np.mean([r['recall'] for r in selected]),closest=np.mean([r['closest'] for r in selected])))
        print(rid,len(rows),'XTC frames,',len(sel),'window RMSD samples',flush=True)
    check(len(set((s['rmsd_frames'],s['xtc_frames']) for s in summaries))==1,'Unequal sampling within summary window')
    if windows: write_csv(out/'windows.csv',windows)
    write_csv(out/'residues.csv',residue_rows)
    write_csv(out/'replicates.csv',summaries)
    stats={}
    for k in [*groups,*pairs,'recall','closest']+(['whole_xtc_only'] if archive else []):
        vals=[s[k] for s in summaries]
        stats[k]=dict(mean=float(np.mean(vals)),sd=float(np.std(vals,ddof=1)) if len(vals)>1 else None)
    save(out/'summary.json',dict(n=len(ids),window_ps=[low,high],stats=stats))
    save(out/'quality.json',qc)
    from figures import export
    export(cfg,charts,residue_rows,summaries,stats,out)
