"""Plain, relocatable inputs and checks. All times in ps and coordinates in Å."""
import csv, hashlib, json, math, os, re
from contextlib import contextmanager
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
CASE=ROOT/'assets'/'9ihn'

def check(condition,message):
    if not condition:
        raise ValueError(message)

def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8'))

def save(p,data):
    Path(p).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def sha(p):
    with Path(p).open('rb') as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(1048576),b''):
            h.update(block)
    return h.hexdigest()

def write_csv(p,rows):
    with Path(p).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)

def fresh(p):
    p=Path(p).resolve()
    check(not p.is_relative_to(ROOT),'Choose an output outside the installed skill')
    p.mkdir(parents=True,exist_ok=False)
    return p

def verify(example=CASE):
    files=read(example/'sha256.json')
    for name,h in files.items():
        check(sha(example/name)==h,'Archive checksum mismatch: '+name)
    return len(files)

@contextmanager
def xtc_file(path):
    # MDTraj's C XTC wrapper in some builds encodes the path as ASCII.
    # Our CLI is single-threaded. Use a basename within a scoped cwd.
    from mdtraj.formats import XTCTrajectoryFile
    import tempfile, shutil
    path=Path(path).resolve(strict=True)
    cwd=Path.cwd()
    try:
        if path.name.isascii():
            os.chdir(path.parent)
            with XTCTrajectoryFile(path.name,'r') as f: yield f
        else:
            with tempfile.TemporaryDirectory() as tmp:
                alt=Path(tmp)/'frames.xtc'
                try: os.link(path,alt)
                except OSError: shutil.copyfile(path,alt)
                os.chdir(tmp)
                try:
                    with XTCTrajectoryFile(alt.name,'r') as f: yield f
                finally: os.chdir(cwd)
    finally:
        os.chdir(cwd)

def check_energy(path,start,end,stage,smoke=False):
    lines=Path(path).read_text(encoding='utf-8').splitlines()
    labels=[s.split('"')[1] for s in lines if re.search(r'@\s+s\d+\s+legend "',s)]
    data=[[float(v) for v in s.split()] for s in lines if s.strip() and s.lstrip()[0] not in '@#']
    need=['Temperature']+([] if stage=='nvt' else ['Pressure','Density'])
    check(set(need)<=set(labels) and all(len(v)==len(labels)+1 and all(map(math.isfinite,v)) for v in data),'Invalid energy columns or values')
    check(len(data)>=2 and abs(data[0][0]-start)<.0005 and abs(data[-1][0]-end)<.0005,'Incomplete energy range')
    step=data[1][0]-start
    check(step>0 and all(abs(b[0]-a[0]-step)<.0005 for a,b in zip(data,data[1:])),'Irregular energy series')
    subset=[v for v in data if v[0]>1000] if stage=='archive_extension' else data[len(data)//2:]
    means={k:sum(v[1+labels.index(k)] for v in subset)/len(subset) for k in need}
    if not smoke:
        check(len(data)>40,'Too few energy samples for protocol QC')
        check(295<means['Temperature']<305 and 950<means.get('Density',1000)<1100,f'{stage} QC failed {means}')
    return dict(stage=stage,start_ps=start,end_ps=end,n=len(data),mean_from_ps=subset[0][0],means=means,thermal_gate='skipped for smoke' if smoke else 'pass')
