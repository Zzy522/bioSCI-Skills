"""Link completed production jobs by provenance, then run the same XTC analysis."""
import os,shutil
from helpers import CASE,Path,check,read,save,sha
from analysis import analyze

def collect(a,out):
    base=Path(a.template).resolve()
    cfg=read(base)
    cfg.pop('archive',None)
    cfg.update(window_ps=a.window,replicates=[],dt_ps=.002)
    for field,name in [('mapping','index.json'),('reference','reference.gro')]:
        shutil.copyfile(base.parent/cfg[field],out/name)
        cfg[field]=name
    seeds=set()
    common=None
    for chain in a.chain:
        segments=[]
        parent=None
        for i,folder in enumerate(chain):
            src=Path(folder).resolve()
            job=read(src/'job.json')
            check(job['mode']=='production','Only full production-mode jobs can be collected')
            if i==0:
                check(job['completed']==['nvt','npt','md'],'Incomplete run')
                seed=job['seed']
                check(seed not in seeds,'Repeated seed')
                seeds.add(seed)
                fingerprints={k:v for k,v in job['files'].items() if not k.endswith('.mdp')}
                if common is None:common=fingerprints
                check(common==fingerprints,'Runs were prepared differently')
                qcname='md.qc.json'
                parent=job['md']
            else:
                check(job['parent']==parent and job['seed']==seed,'Wrong restart chain')
                qcname=job['last_qc']
                parent=job['ext']
            q=read(src/qcname)
            p=src/qcname.replace('.qc.json','.xtc')
            check(q['thermal_gate']=='pass' and sha(p)==q['xtc_sha256'],'Failed job or changed XTC')
            segments.append(dict(file=os.path.relpath(p,out),start=round(q['first_frame_ps']),end=round(q['last_frame_ps']),stride=2))
        cfg['replicates'].append(dict(id='r'+str(seed),segments=segments))
    save(out/'case.json',cfg)
    analyze(out/'case.json',out,a.aligned)
