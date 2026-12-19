#!/usr/bin/env python3
"""Portable CLI. Never modifies input trajectories, previous runs or the skill."""
import os,sys
sys.dont_write_bytecode=True
import argparse, importlib.metadata, shutil
from helpers import CASE, fresh, verify

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    subs=parser.add_subparsers(dest='cmd',required=True)
    for name in ('doctor','example','analyze','index','collect','prepare','run','extend'):
        sub=subs.add_parser(name)
        if name!='doctor': sub.add_argument('--out',required=True,help='New directory outside the skill')
        if name=='analyze':sub.add_argument('config')
        if name=='collect':
            sub.add_argument('--chain',nargs='+',action='append',required=True,help='One run directory followed by its extension directories, ordered')
            sub.add_argument('--template',default=str(CASE/'case.json'),help='Reference and mapping config for these jobs')
            sub.add_argument('--window',nargs=2,type=float,required=True,metavar=('LEFT','RIGHT'))
        if name in ('example','analyze','collect'):sub.add_argument('--aligned',action='store_true',help='Write aligned coordinate arrays (Å) for visualization')
        if name=='index':
            sub.add_argument('gro')
            sub.add_argument('--ligand',required=True,help='Unique ligand residue name')
        if name in ('doctor','prepare','run','extend'):sub.add_argument('--gmx',default='gmx')
        if name=='prepare':sub.add_argument('--input',default=str(CASE))
        if name in ('prepare','run','extend'):
            sub.add_argument('--device',choices=['cpu','gpu','auto'],default='cpu')
            sub.add_argument('--threads',type=int,default=4)
        if name=='run':
            sub.add_argument('--system',default=str(CASE/'system'))
            sub.add_argument('--seed',type=int,required=True)
            sub.add_argument('--ps',type=int,default=250)
            sub.add_argument('--mode',choices=['plan','preflight','smoke','production'],default='plan')
        if name=='extend':
            sub.add_argument('job')
            sub.add_argument('--until',type=float,required=True,help='Absolute production end time in ps')
    a=parser.parse_args()
    if a.cmd=='doctor':
        print('Python',sys.version.split()[0])
        for p in ['numpy','scipy','mdtraj','matplotlib','PyMuPDF','Pillow']:
            print(p,importlib.metadata.version(p))
        print('GROMACS:',shutil.which(a.gmx) or 'unavailable (optional for analysis)')
        print('Verified example files:',verify())
        return
    out=fresh(a.out)
    if a.cmd=='collect':
        from jobs import collect
        collect(a,out)
    elif a.cmd=='prepare':
        from prepare import prepare
        prepare(a,out)
    elif a.cmd in ('run','extend'):
        import gromacs
        getattr(gromacs,a.cmd)(a,out)
    else:
        import analysis
        if a.cmd=='index':analysis.make_index(a.gro,a.ligand,out)
        else:analysis.analyze(CASE/'case.json' if a.cmd=='example' else a.config,out,a.aligned)
    print(a.cmd,getattr(a,'mode',''),out)
if __name__=='__main__': main()
