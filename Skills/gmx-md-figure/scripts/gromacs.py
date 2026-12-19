"""One velocity replica per job. Only use with a compatible prepared topology."""
import os, re, subprocess, shutil
from helpers import CASE, Path, check, check_energy, save, sha, read, verify, xtc_file

def mdps(seed,smoke=False,production=250):
    check(1<=seed<=2147480647,'Choose a positive gen-seed up to 2147480647')
    check(production>=40 and production%2==0,'Use an even number of ps, at least 40')
    for i,(name,ps,restraint) in enumerate([('nvt',50,'HEAVY'),('npt',100,'BACKBONE'),('md',production,'ENDS')]):
        steps=100 if smoke else ps*500
        params=f"""integrator = md
dt = 0.002
nsteps = {steps}
define = -D{restraint}
cutoff-scheme = Verlet
nstlist = 50
coulombtype = PME
rcoulomb = 1
rvdw = 1
DispCorr = EnerPres
constraints = h-bonds
constraint-algorithm = lincs
lincs-order = 4
lincs-iter = 1
pbc = xyz
tcoupl = v-rescale
tc-grps = Solute Bath
tau-t = 1 1
ref-t = 300 300
ld-seed = {seed+1000*(i+1)}
nstxout = 0
nstvout = 0
nstfout = 0
nstlog = {50 if smoke else 2500}
nstenergy = {10 if smoke else 500}
nstcalcenergy = {10 if smoke else 100}
nstxout-compressed = {(50 if smoke else 1000) if i==2 else 0}
"""
        if i==2: params+='compressed-x-grps = Solute\ncompressed-x-precision = 1000\n'
        if i==0: params+=f'continuation = no\ngen-vel = yes\ngen-temp = 300\ngen-seed = {seed}\npcoupl = no\n'
        else: params+='continuation = yes\ngen-vel = no\npcoupl = C-rescale\npcoupltype = isotropic\ntau-p = 5\nref-p = 1.0\ncompressibility = 4.5e-5\nrefcoord-scaling = com\n'
        yield name,steps/500,params

def invoke(a,out,log,cmd,stdin=''):
    args=[a.gmx,*map(str,cmd)]
    with (out/'commands.txt').open('a',encoding='utf-8') as f: print(repr(args),repr(stdin),file=f)
    with (out/log).open('w') as f:
        result=subprocess.run(args,cwd=out,stdout=f,stderr=subprocess.STDOUT,input=stdin.encode(),env={**os.environ,'OMP_NUM_THREADS':str(a.threads)})
    if result.returncode: raise RuntimeError(f'GROMACS failed. See {out/log}')

def engine(a,out):
    check(a.threads>0,'threads must be positive')
    path=shutil.which(a.gmx)
    check(path,'GROMACS unavailable. Use --gmx /path/to/gmx')
    a.gmx=str(Path(path).resolve())
    invoke(a,out,'version.txt',['--version'])
    return ['-ntomp',a.threads,'-pin','off','-nb',a.device,'-pme',a.device,'-cpt',5]

def quality(a,out,prefix,stage,start,end,smoke):
    log=(out/(prefix+'.log')).read_text(errors='replace')
    check('Finished mdrun' in log and not re.search(r'LINCS WARNING|constraint error|non-finite|Fatal error|\bnan\b',log,re.I),'Inspect mdrun log: '+prefix)
    for ext in ['gro','edr']:
        check((out/f'{prefix}.{ext}').stat().st_size>0,'Missing output')
    select='Temperature\n'+('' if stage=='nvt' else 'Density\nPressure\n')+'0\n'
    invoke(a,out,prefix+'.energy',['energy','-f',prefix+'.edr','-o',prefix+'.xvg','-xvg','xmgrace'],select)
    qc=check_energy(out/(prefix+'.xvg'),start,end,stage,smoke)
    if stage in ('md','extension'):
        xtc=out/(prefix+'.xtc')
        invoke(a,out,prefix+'.check',['check','-f',xtc.name])
        import numpy as np
        times=[]
        with xtc_file(xtc) as f:
            while True:
                x,t,steps,box=f.read(16)
                if not len(x): break
                check(np.isfinite(x).all() and box is not None and np.all(np.linalg.det(box)>0),'Bad trajectory')
                times.extend(map(float,t))
        stride=.1 if smoke else 2.
        check(len(times)>0 and (abs(times[0]-start)<.0005 or (stage=='extension' and abs(times[0]-start-stride)<.0005)) and abs(times[-1]-end)<.0005 and np.allclose(np.diff(times),stride,atol=.0005,rtol=0),'Incomplete trajectory')
        qc.update(frames=len(times),first_frame_ps=times[0],last_frame_ps=times[-1],xtc_sha256=sha(xtc))
    save(out/(prefix+'.qc.json'),qc)
    return qc

def run(a,out):
    src=Path(a.system).resolve(strict=True)
    if src==CASE/'system': verify()
    check(not out.is_relative_to(src),'Output must be separate from inputs')
    files=['md.top','em.gro','groups.ndx','heavy.itp','backbone.itp','ends.itp']
    meta=read(src/'mincheck.json')
    if 'em_sha256' in meta:check(meta['em_sha256']==sha(src/'em.gro'),'Mismatch between minimized coordinates and QC record')
    check(0<=meta['force']<800 and meta['worst_L']>0 and meta['inverted_branch']==0 and meta['min_nonbond'][0]>1.65,'Review minimized system QC')
    for p in set(files+[p.name for p in src.glob('*.itp')]+['mincheck.json']):
        shutil.copyfile(src/p,out/p)
    text=(out/'md.top').read_text()
    for rest in ('HEAVY','BACKBONE','ENDS'):
        check(re.search(r'#ifdef\s+'+rest+r'\b',text) and rest.lower()+'.itp' in text,'Missing restraint '+rest)
    check(all('[ '+name+' ]' in (out/'groups.ndx').read_text() for name in ['Solute','Bath']),'Missing coupling groups')
    smoke=a.mode=='smoke'
    stages=list(mdps(a.seed,smoke,a.ps))
    for name,ps,params in stages: (out/(name+'.mdp')).write_text(params)
    info=dict(mode=a.mode,seed=a.seed,files={p.name:sha(p) for p in sorted(out.iterdir())},completed=[])
    save(out/'job.json',info)
    if a.mode=='plan':return
    options=engine(a,out)
    prev='em'
    for name,ps,_ in stages:
        cmd=['grompp','-f',name+'.mdp','-c',prev+'.gro','-r','em.gro','-n','groups.ndx','-p','md.top','-o',name+'.tpr','-po',name+'.full.mdp']
        if prev!='em':cmd.extend(['-t',prev+'.cpt'])
        invoke(a,out,name+'.prep',cmd)
        if a.mode=='preflight': return
        invoke(a,out,name+'.console',['mdrun','-deffnm',name,*options])
        check((out/(name+'.cpt')).stat().st_size>0,'No checkpoint')
        quality(a,out,name,name,0,ps,smoke)
        info['completed'].append(name)
        info[name]={ext:sha(out/f'{name}.{ext}') for ext in ('tpr','cpt')}
        save(out/'job.json',info)
        prev=name

def extend(a,out):
    src=Path(a.job).resolve(strict=True)
    job=read(src/'job.json')
    check(job['completed'][-1:] in (['md'],['ext']),'Only a completed production job can be extended')
    last=job['completed'][-1]
    smoke=job['mode']=='smoke'
    for ext in ['cpt','tpr']:
        file=src/f'{last}.{ext}'
        check(sha(file)==job[last][ext],'Restart file mismatch')
        shutil.copyfile(file,out/('previous.'+ext))
    options=engine(a,out)
    # Read only the header, never store the coordinate/velocity dump.
    proc=subprocess.Popen([a.gmx,'dump','-cp','previous.cpt'],cwd=out,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
    try: head=proc.stdout.read(2048).decode(errors='replace')
    finally:
        proc.stdout.close()
        proc.wait()
    start=float(re.search(r'^t\s*=\s*(\S+)',head,re.M)[1])
    stride=.1 if smoke else 2.
    check(abs(start-read(src/job['last_qc'] if 'last_qc' in job else src/'md.qc.json')['end_ps'])<.0005,'Checkpoint time mismatch')
    check(a.until>start and abs(a.until/stride-round(a.until/stride))<.0001 and (smoke or a.until-start>=42),'Use a later end on the output grid, at least 42 ps extra for production QC')
    invoke(a,out,'conversion.log',['convert-tpr','-s','previous.tpr','-o','ext.tpr','-until',a.until])
    invoke(a,out,'ext.console',['mdrun','-deffnm','ext','-s','ext.tpr','-cpi','previous.cpt','-noappend',*options])
    logs=list(out.glob('ext.part*.log'))
    check(len(logs)==1,'Inspect continuation part files')
    prefix=logs[0].stem
    quality(a,out,prefix,'extension',start,a.until,smoke)
    save(out/'job.json',dict(mode=job['mode'],seed=job['seed'],completed=['ext'],last_qc=prefix+'.qc.json',parent=job[last],ext={e:sha(out/('ext.'+e)) for e in ['tpr','cpt']}))
