"""Show the four named human IDO1 residues against the unmodified IAld pose."""
import csv,json,sys
from pathlib import Path
import numpy as np
from pymol import cmd
from render import prepare,color_elem,setcam,moldata,for_ring,turn,NAMES
from contact_labels import annotations, inks
F=Path('figure')
QA=Path('qa')
base='IDO1_IAld_Sa_contacts'
colors={'skyline':'2872B8','ochre':'B67B12','violet':'9154B3','muted':'C8CBE6','warm':'E87A5E','fresh':'39B854','darkgreen':'196C3B'}
# residues paired with the closest heavy atom of IAld. Atom names follow the PSE
contacts=[
    (379,'Thr379','OG1','C2','ochre','C...O contact'),
    (163,'Phe163','CE2','C6','violet','Hydrophobic contact'),
    (130,'Val130','CG2','C5','violet','Hydrophobic contact'),
    (264,'Ala264','N','O1','blue','Putative H-bond')]
def check(l,mp):
    rows=[]
    for r,res,at,lig,shade,kind in contacts:
        rr=[(float(np.linalg.norm(v-l[i])),a,n) for (k,a),v in mp.items() if k==r for i,n in enumerate(NAMES)]
        d,a,n=min(rr)
        assert (a,n)==(at,lig),(a,n)
        rows.append(dict(chain='A',residue=res,protein_atom=a,ligand='IAld',ligand_atom=n,distance_A=round(d,4),assignment=kind))
    with open('calc/four_contacts.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    return rows
def view(l,mp,angles,span,offset,aspect):
    R=turn(for_ring(l),*angles)
    c=l.mean(0)+R.T@np.array([*offset,0])
    v=setcam(R,c,span,aspect,13.,16.)
    cmd.set('orthoscopic',1)
    v['view']=list(cmd.get_view())
    v['lig']={n:(R@(p-c)).tolist() for n,p in zip(NAMES,l)}
    v['atoms']={str(k)+'.'+a:(R@(v-c)).tolist() for (k,a),v in mp.items() if k in {130,163,264,379,501}}
    return v,R,c
def setup(l,mp):
    over=prepare('Sa','5WMU',l,mp)
    for k,s in colors.items():cmd.set_color(k,[int(s[i:i+2],16)/255 for i in (0,2,4)])
    cmd.show('sticks','IDO1 and chain A and resi 130+163+264+379')
    cmd.color('coral','IDO1 and chain A and resi 130+163+264+379')
    color_elem('IDO1 and chain A and resi 130+163+264+379')
    cmd.set('cartoon_color','ribbon','IDO1')
    cmd.scene('01_Overview','store')
    cmd.delete('Contact_atoms')
    cmd.hide('everything','all')
    cmd.color('muted','IDO1')
    cmd.select('Four_residues','IDO1 and chain A and resi 130+163+264+379')
    cmd.disable('Four_residues')
    cmd.color('warm','Four_residues')
    cmd.color('fresh','IAld')
    color_elem('Four_residues or IAld')
    cmd.unset('stick_color','Four_residues')
    cmd.show('sticks','IAld or Four_residues')
    cmd.set('stick_radius',.133,'IDO1')
    cmd.set('stick_radius',.185,'IAld')
    cmd.set('stick_ball',1,'IDO1')
    cmd.set('stick_ball_ratio',1.38,'IDO1')
    cmd.set('stick_ball_ratio',1.31,'IAld')
    cmd.set('valence_size',.090,'IAld')
    cmd.set('stick_valence_scale',1.1,'IAld')
    cmd.set('stick_quality',28)
    cmd.set('sphere_quality',4)
    cmd.show('spheres','Four_residues or IAld')
    cmd.set('sphere_scale',.131,'Four_residues')
    cmd.set('sphere_scale',.174,'IAld')
    cmd.set('sphere_scale',.150,'Four_residues and elem O+N')
    cmd.set('sphere_scale',.194,'IAld and elem O+N')
    cmd.set('ambient',.44)
    cmd.set('specular',.29)
    cmd.set('shininess',46)
    cmd.set('cartoon_color',-1,'IDO1')
    cmd.set('cartoon_color','muted','Four_residues')
    cmd.set('cartoon_transparency',.62,'IDO1')
    cmd.set('dash_radius',.048)
    cmd.set('dash_gap',.28)
    cmd.set('dash_length',.32)
    cmd.set('dash_round_ends',1)
    for r,res,at,lig,col,kind in contacts:
        o='Contact_'+res
        sel1='IDO1 and resi %s and name %s'%(r,at)
        sel2='IAld and name '+lig
        assert cmd.count_atoms(sel1)==cmd.count_atoms(sel2)==1
        cmd.distance(o,sel1,sel2)
        cmd.set('dash_color','skyline' if col=='blue' else col,o)
        if r==379:
            cmd.set('dash_length',.07,o)
            cmd.set('dash_gap',.20,o)
        if r==264:
            cmd.set('dash_length',.39,o)
            cmd.set('dash_gap',.35,o)
        cmd.hide('labels',o)
    cmd.deselect()
    return over
def context(l,mp,R,cutoff=-2):
    cmd.hide('cartoon','all')
    if cutoff<-100:return
    behind=[str(k) for (k,a),v in mp.items() if a=='CA' and (R@(v-l.mean(0)))[2]<cutoff]
    cmd.show('cartoon','IDO1 and resi '+'+'.join(behind))
def render_contacts(width=2192):
    l,mp=moldata('Sa')
    rows=check(l,mp)
    over=setup(l,mp)
    cmd.viewport(1096,800)
    v,R,c=view(l,mp,(3,54,29),19.703066552,(1.5603167,-.44057283),1.37)
    context(l,mp,R,-3.8)
    (QA/'four_camera.json').write_text(json.dumps(dict(zoom=v,over=over),indent=2))
    if width:
        cmd.set('antialias',2 if width>1200 else 1)
        cmd.png('figure/Sa_contacts_render.png',width=width,height=round(width/v['aspect']),dpi=600,ray=1,quiet=1)
    # Pseudoatoms hold only the annotation text. Measurements have their own objects.
    for k,s in inks.items():
        cmd.set_color('txt_'+k,[int(s[i:i+2],16)/255 for i in (0,2,4)])
    for k,(label,u,w,col) in enumerate(annotations(rows)):
        pos=c+R.T@(v['span']*np.array([u-.5,(.5-w)/v['aspect'],0]))
        cmd.pseudoatom('Labels',label=label.split()[0],name='L'+str(k),
                       pos=pos.tolist(),resn='LBL',resi=str(k+1),elem='X')
        cmd.set('label_color','txt_'+col,'Labels and resi '+str(k+1))
    cmd.hide('everything','Labels')
    cmd.show('labels','Labels')
    cmd.set('label_size',23,'Labels')
    cmd.set('label_bg_color','white','Labels')
    cmd.set('label_bg_transparency',.16,'Labels')
    cmd.deselect()
    cmd.scene('02_Contacts','store')
    cmd.disable('Labels')
    view(l,mp,(-49,50,3),19.35223,(.783888,-1.14352),1.37)
    context(l,mp,turn(for_ring(l),-49,50,3),-1.)
    cmd.scene('03_Alternate','store')
    cmd.scene('02_Contacts','recall',animate=0)
    # PyMOL stores atom colors per scene. Set shared cartoon settings for both views.
    cmd.unset('cartoon_color','IDO1')
    cmd.set('cartoon_color','muted','Four_residues')
    cmd.set('cartoon_transparency',.12,'IDO1')
    front=np.array(over['view'][:9]).reshape(3,3).T
    near=[str(k) for (k,a),p in mp.items() if a=='CA' and
          np.linalg.norm((front@(p-l.mean(0)))[:2])<8.0 and (front@(p-l.mean(0)))[2]>0]
    cmd.set('cartoon_transparency',.76,'IDO1 and resi '+'+'.join(near))
    cmd.set('session_version',2.5)
    cmd.save(base+'.pse')
if __name__=='__main__':
    render_contacts(int(sys.argv[1]) if len(sys.argv)>1 else 2192)
