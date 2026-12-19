"""Render the unchanged Sa structure including the cofactor from 5WMU A."""
import sys, json, csv
from pathlib import Path
import numpy as np
from pymol import cmd
from geometry import moldata,turn,for_ring,frame
from four_contacts import setup,context,NAMES
from heme_labels import annotations,inks
stem='IDO1_IAld_Sa_heme'
def reference():
    lines=Path('input/5WMU.pdb').read_text().splitlines()
    heme={int(x[6:11]):x[12:16].strip() for x in lines if x.startswith('HETATM') and x[17:26]=='HEM A 501'}
    edges=set()
    for s in lines:
        if s.startswith('CONECT'):
            a,*b=map(int,s[6:].split())
            if a in heme:
                edges.update(tuple(sorted((heme[a],heme[i]))) for i in b if i in heme)
    assert len(heme)==43 and len(edges)==50
    return edges
def bonds():
    m=cmd.get_model('Heme')
    return {tuple(sorted(m.atom[i].name for i in bond.index)) for bond in m.bond}
def restore():
    # Use deposited intramolecular connectivity for HEM only.
    src=reference()
    for a,b in sorted(src-bonds()):
        cmd.bond('Heme and name '+a,'Heme and name '+b,order=1)
    assert bonds()==src
def contact_table(l,mp):
    with open('calc/four_contacts.csv') as f: rows=list(csv.DictReader(f))
    d=np.linalg.norm(mp[501,'FE']-l[NAMES.index('O1')])
    rows.append(dict(chain='A',residue='Heme',protein_atom='FE',ligand='IAld',ligand_atom='O1',
                     distance_A=round(d,5),assignment='O...Fe distance'))
    with open('calc/heme_contacts.csv','w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    return rows
def camera(l,mp):
    R=turn(for_ring(l),-43,-2.6,-6)
    Z,span,aspect=35.,22.18226572,1.37
    c=l.mean(0)+R.T@np.array([-.50219675,-1.13747309,0.])
    fov=float(2*np.rad2deg(np.arctan(span/(2*aspect*Z))))
    cmd.set('field_of_view',fov)
    cmd.set('orthoscopic',0)
    cmd.set_view([*R.T.ravel().tolist(),0.,0.,-Z,*c.tolist(),Z-13,Z+16,-fov],animate=0)
    v=dict(view=list(cmd.get_view()),span=span,aspect=aspect)
    v['atoms']={str(k)+'.'+a:(R@(p-c)).tolist() for (k,a),p in mp.items() if k in (501,130,163,264,379)}
    v['lig']={n:(R@(p-c)).tolist() for n,p in zip(NAMES,l)}
    return v,R,c
def heme_scene(l,mp):
    # Rotate toward the porphyrin face, keeping IAld on the camera side.
    fe=mp[501,'FE']
    four=np.array([mp[501,k] for k in ('NA','NB','NC','ND')])
    normal=np.linalg.svd(four-four.mean(0))[-1][-1]
    direction=(l.mean(0)-fe)/np.linalg.norm(l.mean(0)-fe)
    if normal@direction<0: normal*=-1
    x=direction-normal*(direction@normal)
    R=turn(frame(normal,x),-21,38,-9)
    p=np.array([p for (k,a),p in mp.items() if k==501]+list(l))
    rot=(p-fe)@R.T
    c=fe+R.T@((rot.min(0)+rot.max(0))/2)
    span=max(np.ptp(rot[:,0])+4,1.37*(np.ptp(rot[:,1])+3))
    z=span/(2*1.37*np.tan(np.deg2rad(10)))
    cmd.set('orthoscopic',1)
    cmd.set_view([*R.T.ravel().tolist(),0.,0.,-z,*c.tolist(),z-12,z+16,20.],animate=0)
    cmd.disable('Labels')
    cmd.hide('everything','IDO1')
    cmd.disable('Contact_*')
    cmd.scene('03_Heme_face','store')
def build(width):
    l,mp=moldata('Sa')
    rows=contact_table(l,mp)
    over=setup(l,mp)
    restore()
    M=np.array(over['view'][:9]).reshape(3,3).T
    co=np.array(over['view'][12:15])
    over['selected']=[(M@(v-co)).tolist() for (n,k),v in mp.items() if n in (130,501,163,264,379)]
    cmd.set('stick_radius',.106,'Heme')
    cmd.set('sphere_scale',.345,'Heme and elem Fe')
    cmd.show('sticks','Heme')
    cmd.show('spheres','Heme and elem Fe')
    cmd.set_color('sea',[.13,.415,.415])
    cmd.distance('O_Fe_distance','Heme and elem Fe','IAld and name O1')
    cmd.hide('labels','O_Fe_distance')
    for key,value in [('color','sea'),('radius',.059),('length',.21),('gap',.19)]:
        cmd.set('dash_'+key,value,'O_Fe_distance')
    cmd.viewport(1096,800)
    zoom,R,c=camera(l,mp)
    context(l,mp,R,-2.)
    Path('qa/heme_camera.json').write_text(json.dumps(dict(zoom=zoom,over=over),indent=2))
    cmd.set('antialias',2)
    if width:cmd.png('figure/Sa_heme_render.png',width=width,height=round(width/1.37),dpi=600,ray=1,quiet=1)
    for k,s in inks.items():
        cmd.set_color('txt_'+k,[int(s[i:i+2],16)/255 for i in (0,2,4)])
    for k,(label,u,w,col) in enumerate(annotations(rows)):
        pos=c+R.T@(zoom['span']*np.array([u-.5,(.5-w)/zoom['aspect'],0]))
        cmd.pseudoatom('Labels',label=label.split()[0],name='L'+str(k),
                       pos=pos.tolist(),resn='LBL',resi=str(k+1),elem='X')
        cmd.set('label_color','txt_'+col,'Labels and resi '+str(k+1))
    cmd.hide('everything','Labels')
    cmd.show('labels','Labels')
    cmd.set('label_size',21,'Labels')
    cmd.set('label_bg_color','white','Labels')
    cmd.set('label_bg_transparency',.20,'Labels')
    cmd.deselect()
    cmd.scene('02_Heme_contacts','store')
    heme_scene(l,mp)
    cmd.scene('01_Overview','recall',animate=0)
    cmd.unset('cartoon_color','IDO1')
    cmd.set('cartoon_color','muted','Four_residues')
    cmd.set('cartoon_transparency',.12,'IDO1')
    front=np.array(over['view'][:9]).reshape(3,3).T
    near=[str(k) for (k,a),p in mp.items() if a=='CA' and
          np.linalg.norm((front@(p-l.mean(0)))[:2])<8.0 and (front@(p-l.mean(0)))[2]>0]
    cmd.set('cartoon_transparency',.76,'IDO1 and resi '+'+'.join(near))
    if width:cmd.png('figure/Sa_heme_overview.png',width=2128,height=1520,dpi=600,ray=1,quiet=1)
    cmd.scene('02_Heme_contacts','recall',animate=0)
    cmd.set('session_version',2.5)
    cmd.save(stem+'.pse')
if __name__=='__main__':build(int(sys.argv[1]) if len(sys.argv)>1 else 2192)
