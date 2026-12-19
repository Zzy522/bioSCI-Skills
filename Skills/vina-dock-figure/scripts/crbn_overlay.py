"""CRBN / Y70 case only. Keep both ligands in the unmodified receptor frame."""
from pathlib import Path
import sys, json
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from project import read_one, check
import numpy as np
from PIL import Image
from pymol import cmd
from scipy.spatial.distance import cdist,pdist
from scipy.spatial.transform import Rotation
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import pymupdf
from xml.etree import ElementTree
sys.path.insert(0,str(Path(__file__).resolve().parent/'ido1'))
from sci_style import RC,save_figure
F=Path('figure')
Q=Path('qa')
def compare(pose_file):
    global X, Y, rmsd
    crystal = read_one(Path("input/native.sdf"))
    pose = read_one(pose_file)
    for mol in (crystal, pose):
        Chem.AssignStereochemistryFrom3D(mol)
        check(Chem.MolToInchiKey(mol) == "UVSMNLNDYGZFPF-QMMMGPOBSA-N",
              "Expected (S)-pomalidomide for both structures")
    maps = pose.GetSubstructMatches(crystal, uniquify=False, useChirality=True)
    check(len(maps) == 1 and len(maps[0]) == 20, "Ambiguous heavy-atom mapping")
    X = crystal.GetConformer().GetPositions()
    Y = pose.GetConformer().GetPositions()[list(maps[0])]
    rmsd = float(np.sqrt(np.mean(np.sum((X-Y)**2, axis=1))))
    check(abs(rmsd - rdMolAlign.CalcRMS(pose, crystal)) < 1e-6, "Check heavy-atom RMSD")
    load()
    compose()
    record = dict(heavy_atoms=len(X), fitted=False, rmsd_A=rmsd,
                  crystal_to_pose_zero_based=maps[0], pose=str(pose_file))
    (Q/"overlay.json").write_text(json.dumps(record, indent=2))
    return rmsd


def normalize(x):return x/np.linalg.norm(x)
def frame():
    # Put the long axis along x and show both rings. This is strictly a camera rotation.
    p=(X+Y)/2
    a=np.linalg.svd(p-p.mean(0))[2][0]
    if a[1]<0:a=-a
    normal=np.linalg.svd(p[:6]-p[:6].mean(0))[2][-1]
    b=normalize(np.cross(normal,a))
    front=np.vstack([a,b,np.cross(a,b)])
    def merit(R):
        t=p@R[:2].T
        foreshortening=np.clip(1.15-pdist(t),0,None).sum()
        area=np.linalg.norm((Y-X)@R[:2].T,axis=1)
        return area.mean()-.2*foreshortening-.01*np.ptp(t[:,1])
    return max((Rotation.from_euler('xyz',[x,y,0],degrees=True).as_matrix()@front
                for x in np.arange(-65,66,3) for y in np.arange(-20,21,4)),key=merit)
def verify_coords():
    for name,co in [('Ligand',Y),('Crystal_8OIZ',X)]:
        v=cmd.get_coords(name)
        assert v.shape==(20,3) and np.max(cdist(v,co).min(1))<.0001
        assert len(cmd.get_bonds(name))==22
def load():
    cmd.reinitialize()
    cmd.load('complex.pse')
    cmd.scene('02_Pocket','recall',animate=0)
    cmd.load('input/native.sdf','Crystal_8OIZ')
    cmd.disable('Labels')
    cmd.disable('Distance_*')
    cmd.set_color('crystalGold',[.95,.58,.11])
    cmd.set_color('dockBlue',[.055,.40,.67])
    cmd.hide('everything','Crystal_8OIZ')
    cmd.show('sticks','Crystal_8OIZ')
    cmd.color('crystalGold','Crystal_8OIZ')
    cmd.color('dockBlue','Ligand')
    cmd.hide('spheres','Ligand')
    cmd.set('stick_radius',.11,'Crystal_8OIZ')
    cmd.set('stick_radius',.105,'Ligand')
    cmd.set('valence',0,'Crystal_8OIZ')
    cmd.set('cartoon_transparency',.55,'Receptor and not Neighbors')
    cmd.scene('03_Crystal_overlay','store')
    cmd.disable('Ligand')
    cmd.scene('04_Crystal_only','store')
    cmd.enable('Ligand')
    cmd.disable('Receptor')
    cmd.hide('everything','Ligand or Crystal_8OIZ')
    cmd.show('sticks','Ligand or Crystal_8OIZ')
    cmd.show('spheres','Ligand or Crystal_8OIZ')
    cmd.set('sphere_scale',.087,'Ligand or Crystal_8OIZ')
    cmd.set('stick_radius',.082,'Ligand or Crystal_8OIZ')
    cmd.set('valence',0,'Ligand')
    cmd.set('stick_quality',32)
    cmd.set('sphere_quality',4)
    cmd.set('ambient',.48)
    cmd.set('antialias',2)
    cmd.set('field_of_view',20.)
    cmd.set('orthoscopic',1)
    cmd.viewport(1160,640)
    R=frame()
    p=np.vstack([X,Y])@R.T
    wh=np.ptp(p,axis=0)
    c=R.T@((p.min(0)+p.max(0))/2)
    aspect=1160/640
    width=max(wh[0]+1.05,aspect*(wh[1]+1.0))
    z=width/(2*aspect*np.tan(np.deg2rad(10)))
    cmd.set_view([*R.T.ravel().tolist(),0.,0.,-z,*c.tolist(),z-9,z+9,20.],animate=0)
    cmd.scene('05_Ligands','store')
    verify_coords()
    cmd.png('qa/overlay_render.png',width=2320,height=1280,dpi=600,ray=1,quiet=1)
    cmd.scene('03_Crystal_overlay','recall',animate=0)
    cmd.set('cartoon_transparency',.17,'Receptor')
    cmd.set('valence',1,'Ligand')
    cmd.set('sphere_scale',.18,'Ligand')
    cmd.set('stick_radius',.15,'Ligand')
    cmd.set('session_version',2.5)
    cmd.save('CRBN_S_POM_compare.pse')
    cmd.reinitialize()
    cmd.load('CRBN_S_POM_compare.pse')
    assert len(cmd.get_scene_list())==5
    for k,s in enumerate(cmd.get_scene_list()):
        cmd.scene(s,'recall',animate=0)
        vis=cmd.get_names('objects',enabled_only=1)
        print(s,vis)
        verify_coords()
        assert ('Receptor' in vis)==(k!=4)
        assert ('Ligand' in vis)==(k!=3)
        assert ('Crystal_8OIZ' in vis)==(k>=2)
        assert ('Labels' in vis)==(k==1)
        assert cmd.count_atoms('Receptor and elem Zn')==1
        assert cmd.count_atoms('Receptor and name SG and neighbor (elem Zn)')==4
    print('RMSD direct',rmsd)
def compose():
    width_mm=89.
    height=63.
    with mpl.rc_context({**RC,'svg.fonttype':'none','pdf.fonttype':42,'font.family':'sans-serif',
                         'font.sans-serif':['Arial','Helvetica','DejaVu Sans']}):
        fig=plt.figure(figsize=(width_mm/25.4,height/25.4),dpi=300)
        ax=fig.add_axes([1/width_mm,1/height,1-2/width_mm,1-2/height])
        ax.set_axis_off()
        ax.imshow(np.asarray(Image.open('qa/overlay_render.png').convert('RGB')),
                  extent=(2.5,86.5,7+84*640/1160,7),interpolation='none',origin='upper')
        ax.set(xlim=(1,width_mm-1),ylim=(height-1,1),aspect='equal')
        for x,col,txt in [(10.5,'#1366A7','Docked S-POM'),(48,'#DE861C','8OIZ crystal')]:
            ax.plot([x,x+4.1],[4.7,4.7],lw=2.6,solid_capstyle='round',color=col)
            ax.text(x+5.9,4.7,txt,ha='left',va='center',fontsize=8.0,weight='bold',color='#253247')
        ax.text(44.5,57.2,f'Heavy-atom RMSD  {rmsd:.2f} Å',fontsize=9.1,ha='center',va='center',color='#253247')
        save_figure(fig,F/'Crystal_overlay')
        plt.close(fig)
    with pymupdf.open('figure/Crystal_overlay.pdf') as pdf:
        print(pdf[0].get_text())
        assert all(len(pdf.extract_font(font[0])[-1])>0 for font in pdf[0].get_fonts())
        assert f'{rmsd:.2f} Å' in pdf[0].get_text()
        pdf[0].get_pixmap(dpi=300).save('qa/Crystal_overlay_proof.png')
    xml=ElementTree.parse(F/'Crystal_overlay.svg')
    assert len(xml.findall('.//{http://www.w3.org/2000/svg}text'))>=3
