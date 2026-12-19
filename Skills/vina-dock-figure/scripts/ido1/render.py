"""PyMOL ray tracing, scene construction and camera geometry. Run in project root."""
import sys, json, csv
from annotations import labels
from pathlib import Path
import numpy as np
from geometry import moldata, turn, for_ring
from pymol import cmd
D=Path('calc')
F=Path('figure')
T=Path('qa')
F.mkdir(exist_ok=True)
COLORS=dict(ribbon='8889C9',mist='D1D0EC',coral='DD6250',emerald='41BA54',copper='C39551',metal='CC7731',oxygen='E52D33',nitrogen='335ECB',gold='D49818',slate='4F6882',ink='253246',lightcarbon='9FADBC',sulfur='E3B434')
NAMES='O1 C10 C3 C2 N1 C7A C7 C6 C5 C4 C3A'.split()
def selection(site):
    if site=='Sa':
        return '(resi 130+163+379 and (sidechain or name CA)) or (resi 264 and name CA+CB+N+C+O)'
    return '(resi 170+174+270+342+343 and (sidechain or name CA))'
def color_elem(sel):
    for elem,color in [('O','oxygen'),('N','nitrogen'),('S','sulfur'),('Fe','metal')]:
        cmd.color(color,f'({sel}) and elem {elem}')
def setcam(R,c,span,aspect,near,far):
    z=span/(2*aspect*np.tan(np.deg2rad(10)))
    view=[*R.T.ravel().tolist(),0.,0.,-z,*c.tolist(),z-near,z+far,-20.]
    cmd.set_view(view,animate=0)
    # coordinates below use x to the right, y up and physical dimensions in angstroms
    return dict(view=view,span=span,aspect=aspect)
def camera_over(site,l,mp):
    a=np.array([v for (k,name),v in mp.items() if name=='CA'])
    R=np.linalg.svd(a-a.mean(0))[-1]
    if R[0,0]<0: R[0]*=-1
    if R[1,0]<0: R[1]*=-1
    R[2]=np.cross(R[0],R[1])
    R=turn(R,165,0,-4) if site=='Sa' else turn(R,150,-28,-5)
    pt=a@R.T
    cent=(pt.max(0)+pt.min(0))/2
    c=R.T@cent
    span=max(np.ptp(pt[:,0])+7,(np.ptp(pt[:,1])+7)*1.40)
    info=setcam(R,c,span,1.40,50,50)
    info['lig']=((l-c)@R.T).tolist()
    return info
def camera_zoom(site,l,mp):
    if site=='Sa':
        R=turn(for_ring(l),-42,-9,-4)
        span=21.2
        offset=[-0.1,-.7,0.]
    else:
        R=turn(for_ring(l),53,29,4)
        span=21.2
        offset=[0,1.2,0.]
    c=l.mean(0)+R.T@offset
    view=setcam(R,c,span,1.52,11.,14.)
    view['lig']=((l-c)@R.T).tolist()
    view['atoms']={str(k)+'.'+a:(R@(v-c)).tolist() for (k,a),v in mp.items() if k in [126,130,163,234,262,264,379,170,174,207,214,270,339,342,343,501]}
    return view
def shot(site,kind,aspect,width):
    if not width:return
    n='figure/'+site+'_'+kind+'.png'
    cmd.png(n,width=width,height=round(width/aspect),dpi=600,ray=1,quiet=1)
def prepare(site,p,l,mp):
    cmd.reinitialize()
    cmd.viewport(1064,700)
    for k,s in COLORS.items():cmd.set_color(k,[int(s[i:i+2],16)/255 for i in (0,2,4)])
    cmd.bg_color('white')
    for name,val in dict(orthoscopic=0,field_of_view=20,ray_shadows=0,depth_cue=0,ray_opaque_background=1,
        ray_trace_mode=0,antialias=2,ray_trace_fog=0,specular=.26,shininess=38,ambient=.46,direct=.48,
        reflect=.52,cartoon_fancy_helices=1,cartoon_flat_sheets=1,cartoon_highlight_color=-1,
        cartoon_smooth_loops=1,cartoon_sampling=14,cartoon_loop_radius=.24,cartoon_rect_width=.28,
        stick_quality=24,stick_radius=.162,sphere_quality=3,stick_ball=0,stick_valence_scale=1.12,
        valence=0,ray_transparency_shadows=0,auto_zoom=0,auto_show_lines=0,
        dash_width=3.2,dash_radius=.045,dash_gap=.20,dash_length=.17,dash_round_ends=1,
        label_size=17,label_font_id=7,label_color='ink',label_outline_color='white',float_labels=1,
        label_distance_digits=2,scene_buttons=1,scene_animation_duration=0,max_threads=8).items():
        cmd.set(name,val)
    cmd.load('calc/'+p+'_holo.pdb','IDO1')
    cmd.extract('Heme','IDO1 and resn HEM')
    cmd.load('calc/poses/'+site+'_IAld_representative.sdf','IAld')
    cmd.alter('IAld','name=names[index-1];resn="IAL";resi="701";q=1.0;chain="L";hetatm=1',space={'names':NAMES})
    cmd.sort('IAld')
    cmd.hide('everything','all')
    cmd.color('emerald','IAld')
    cmd.color('copper','Heme')
    color_elem('Heme or IAld')
    cmd.set('stick_radius',.24,'IAld')
    cmd.set('stick_radius',.135,'Heme')
    cmd.set('sphere_scale',.34,'Heme and elem Fe')
    cmd.set('valence',1,'IAld')
    cmd.set('valence_size',.105,'IAld')
    cmd.set('stick_ball',1,'IAld')
    cmd.set('stick_ball_ratio',1.14,'IAld')
    if site=='Si':
        orig=Path('input/5WMV.pdb').read_text().splitlines()
        aux='\n'.join(x for x in orig if x.startswith('HETATM') and x[21]=='A' and x[17:20] in ['TRP','CYN'])
        cmd.read_pdbstr(aux+'\nEND\n','Distal_Trp_CN')
        cmd.color('lightcarbon','Distal_Trp_CN')
        color_elem('Distal_Trp_CN')
        cmd.show('sticks','Distal_Trp_CN')
        cmd.disable('Distal_Trp_CN')
    cmd.select('Contact_atoms','IDO1 and ('+selection(site)+')')
    cmd.disable('Contact_atoms')
    cmd.select('Within_4A','byres (IDO1 within 4.0 of IAld)')
    cmd.disable('Within_4A')
    cmd.set('stick_color','coral','Contact_atoms and elem C')
    for el,col in [('N','nitrogen'),('O','oxygen')]:
        cmd.set('stick_color',col,'Contact_atoms and elem '+el)
    cmd.show('sticks','Contact_atoms or Heme or IAld')
    cmd.show('spheres','Heme and elem Fe')
    cmd.show('cartoon','IDO1')
    cmd.color('ribbon','IDO1')
    cmd.color('coral','Contact_atoms')
    color_elem('Contact_atoms')
    cmd.set('cartoon_transparency',.04,'IDO1')
    cmd.set('cartoon_color','ribbon','Contact_atoms')
    # Transparent front segments in the overview keep the small molecule visible.
    over=camera_over(site,l,mp)
    R=np.array(over['view'][:9]).reshape((3,3)).T
    near=[str(k) for (k,a),v in mp.items() if a=='CA' and np.linalg.norm((R@(v-l.mean(0)))[:2])<8.0 and (R@(v-l.mean(0)))[2]>0]
    cmd.set('cartoon_transparency',.76,'IDO1 and resi ' + '+'.join(near))
    return over
def render(site,width):
    p='5WMU' if site=='Sa' else '5WMV'
    l,mp=moldata(site)
    over=prepare(site,p,l,mp)
    cmd.set('cartoon_color','ribbon','IDO1')
    cmd.scene('01_Overview','store')
    shot(site,'overview',1.4,width)
    cmd.color('mist','IDO1')
    cmd.color('coral','Contact_atoms')
    color_elem('Contact_atoms')
    zoom=camera_zoom(site,l,mp)
    R=np.array(zoom['view'][:9]).reshape((3,3)).T
    nearer=[str(k) for (k,a),v in mp.items() if a=='CA' and (R@(v-l.mean(0)))[2]>1.4]
    cmd.hide('cartoon','IDO1 and resi ' + '+'.join(nearer))
    cmd.set('cartoon_transparency',.35,'IDO1')
    cmd.set('cartoon_color','mist','IDO1')
    cmd.set('cartoon_color','mist','Contact_atoms')
    if site=='Sa':
        pairs=[('O_Ala264','IDO1 and resi 264 and name N','gold'),('O_Fe','Heme and elem Fe','slate')]
    else:
        pairs=[('O_Arg343','IDO1 and resi 343 and name NH2','gold')]
    for name,sel,color in pairs:
        assert cmd.count_atoms(sel)==1 and cmd.count_atoms('IAld and name O1')==1
        cmd.distance(name,'IAld and name O1',sel)
        cmd.set('dash_color',color,name)
        cmd.hide('labels',name)
    shot(site,'pocket',1.52,width)
    (T/(site+'_cameras.json')).write_text(json.dumps(dict(over=over,zoom=zoom),indent=2))
    # The vector annotations in the final artwork use the same camera transform.
    cmd.set('cartoon_transparency',.12,'IDO1')
    cmd.set('cartoon_color',-1,'IDO1')
    cmd.set('cartoon_color','ribbon','Contact_atoms')
    cmd.set('cartoon_transparency',.76,'IDO1 and resi ' + '+'.join([str(k) for (k,a),v in mp.items() if a=='CA' and np.linalg.norm((np.array(over['view'][:9]).reshape(3,3).T@(v-l.mean(0)))[:2])<8 and (np.array(over['view'][:9]).reshape(3,3).T@(v-l.mean(0)))[2]>0]))
    # 3D annotation anchors only, not part of the PDB molecular model.
    for k,(label,u,v,style,key) in enumerate(labels[site]):
        if style in ('gold','slate'): label=label.split()[0]
        offset=zoom['span']*np.array([u-.5,(.5-v)/zoom['aspect'],0])
        pos=np.array(zoom['view'][12:15])+R.T@offset
        cmd.pseudoatom('Labels',label=label,name='L'+str(k),pos=pos.tolist(),resn='LBL',resi=str(k+1),elem='X')
    cmd.hide('everything','Labels')
    cmd.show('labels','Labels')
    cmd.set('label_size',21,'Labels')
    for name,sel,color in pairs:
        cmd.hide('labels',name)
    cmd.set('label_color','ink','Labels')
    cmd.set('label_bg_color','white','Labels')
    cmd.set('label_bg_transparency',.18,'Labels')
    cmd.deselect()
    cmd.scene('02_Pocket','store')
    cmd.set('session_version',2.5)
    cmd.set("pdb_conect_all",0)
    cmd.set('pdb_conect_nodup',1)
    cmd.save('IDO1_IAld_'+site+'.pse')
    cmd.save('IDO1_IAld_'+site+'.pdb','IDO1 or Heme or IAld'+(' or Distal_Trp_CN' if site=='Si' else ''))
    file=Path('IDO1_IAld_'+site+'.pdb')
    header=['REMARK 900 PREDICTED POSE ONLY. HUMAN IDO1 P14902. TEMPLATE '+p+' CHAIN A.',
            'REMARK 900 IAL L 701 IS INDOLE-3-CARBOXALDEHYDE, CAS 487-89-8.',
            'REMARK 900 SEE SDF FOR LIGAND BOND ORDERS. USE PSE FOR VIEWS.']
    file.write_text('\n'.join(header)+'\n'+file.read_text())
if __name__=='__main__':
    for s in sys.argv[2:] or ['Sa','Si']:render(s,int(sys.argv[1]))
