"""Offline behavioral tests. Uses only temporary outputs, no GROMACS integration."""
import sys
sys.dont_write_bytecode=True
import json,tempfile
from pathlib import Path
import numpy as np
from helpers import CASE,read,save,check
from analysis import analyze,align,frames,gro
from gromacs import mdps

def expect_error(fn,needle):
    try:fn()
    except ValueError as exc:
        if needle not in str(exc):raise
    else:raise RuntimeError('Missing validation: '+needle)

def main():
    with tempfile.TemporaryDirectory() as tmp:
        out=Path(tmp)/'示例回放'
        out.mkdir()
        analyze(CASE/'case.json',out)
        q=read(out/'quality.json')
        check(len(q['fit_atoms'])==240 and len(q['native_contacts'])==18,'Selection regression')
        for rid,rec in q['replicates'].items():
            check((rec['xtc_frames'],rec['archive_rows'],rec['window_xtc'])==(301,1001,100),'Sampling regression')
            check(max(rec['max_abs_errors_A'].values())<1e-5,'Coordinate regression')
        s=read(out/'summary.json')
        check(s['n']==3 and np.allclose([s['stats'][k][v] for k in ('whole','whole_xtc_only') for v in ('mean','sd')],[.86421637,.04632338,.87201727,.04059644],atol=1e-6),'Summary regression')
        for tag in ('Dynamics','Contacts'):
            check(read(out/(tag+'.audit.json'))['collisions']['verdict']=='PASS' and read(out/(tag+'.alignment.json'))['verdict']=='PASS','Figure QA failed')
        x,_=gro(CASE/'start_solute.gro')
        idx=read(CASE/'index.json')['ligand']
        y=x.copy()
        y[idx,0]+=2
        z=align(y+np.array([1.,0.,2.]),x,q['fit_atoms'])
        check(np.allclose(z,y,atol=1e-7),'Ligand displacement lost during alignment')
        config=read(CASE/'case.json')
        config.pop('archive')
        for k in ('reference','mapping'):config[k]=str(CASE/config[k])
        config['fit_A']=3.5
        save(out/'bad.json',config)
        expect_error(lambda:analyze(out/'bad.json',out),'contact_A')
        rep=config['replicates'][0]
        rep['segments'][0]['end']=252
        expect_error(lambda:list(frames(CASE,rep,len(x),.002,{'segments':[]})),'Truncated segment')
        check([p for _,p,_ in mdps(73121)]==[50,100,250],'Unexpected production protocol')
    print('PASS: archive, sampling, RMSD, fitting, figure QA, invalid radii and truncated segments')
if __name__=='__main__': main()
