"""Compose human IDO1, heme and IAld contacts with editable labels in a single panel."""
import csv, json, sys
from pathlib import Path
import numpy as np
from PIL import Image
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from sci_style import RC, save_figure
from heme_labels import annotations, inks
from matplotlib.lines import Line2D
F=Path('figure')
def project(X,view):
    pt=np.array(X)
    d=-view['view'][11]
    magnification=d/(d-pt[...,2:3]) if view['view'][-1]<0 else 1.
    return .5+pt[...,:2]*magnification*np.array([1,-view['aspect']])/view['span']
def compose(panel=False):
    site="Sa"
    cams=json.loads(Path('qa/heme_camera.json').read_text())
    over,zoom=cams['over'],cams['zoom']
    rows=list(csv.DictReader(open('calc/scores.csv')))
    val=float(next(r['median_score'] for r in rows if r['model']==site and r['ligand']=='IAld'))
    width_mm=89.0
    W=width_mm
    width=84.
    top=1.1
    inset=61.3 if panel else 1.35
    left=(W-width)/2
    height=width/zoom['aspect']
    H=inset+height+15.7
    with mpl.rc_context({**RC,'image.composite_image':False, 'font.family':'sans-serif',
                         'font.sans-serif':['Arial','Helvetica','DejaVu Sans'],
                         'svg.fonttype':'none','pdf.fonttype':42}):
        fig=plt.figure(figsize=(W/25.4,H/25.4),dpi=300)
        ax=fig.add_axes([1/W,1/H,1-2/W,1-2/H])
        ax.set_axis_off()
        def put_image(s,x,y,w,h):
            a=np.asarray(Image.open(F/(site+'_'+s+'.png')).convert('RGB'))
            ax.imshow(a,extent=(x,x+w,y+h,y),origin='upper',interpolation='none',zorder=0)
        if panel:put_image('heme_overview',1.15,top,86.7,86.7/over['aspect'])
        put_image('heme_render',left,inset,width,height)
        ax.set_xlim(1,W-1)
        ax.set_ylim(H-1,1)
        ax.set_aspect('equal')
        def stroke(a,b,ink='#4E5368',lw=.54,ls='solid',order=3):
            ax.plot([a[0],b[0]],[a[1],b[1]],lw=lw,color=ink,linestyle=ls,solid_capstyle='round',zorder=order)
        if panel:
            ax.text(2.1,2.2,'M',ha='left',va='top',fontsize=13.8,fontweight='bold',color='#141824')
            # Enclose all displayed pocket atoms, including the heme substituents.
            pocket=project(over['selected']+over['lig'],over)
            scene=np.array([1.15,top])+np.array([86.7,86.7/over['aspect']])*pocket
            x,y=scene.min(axis=0)-1.45
            bw,bh=np.ptp(scene,axis=0)+2.9
            dash=(0,(3.6,3.1))
            for a,b in [((x,y+bh),(left,inset)),((x+bw,y+bh),(left+width,inset))]:
                stroke(a,b,'#FFFFFF',1.65,'solid',1)
                stroke(a,b,'#50586C',.58,dash,2)
            for edge,lw in [('#FFFFFF',1.3),('#374357',.54)]:
                ax.add_patch(Rectangle((x,y),bw,bh,fill=False,lw=lw,edgecolor=edge,zorder=3))
            ax.add_patch(Rectangle((left,inset),width,height,fill=False,lw=.57,ls=(0,(3.2,2.7)),edgecolor='#4D576A',zorder=3))
        with open('calc/heme_contacts.csv') as h:
            contacts=list(csv.DictReader(h))
        for label,u,v,col in annotations(contacts):
            name=col in ('protein','ligand','cofactor','metal')
            size=(8.5 if col=='ligand' else 7.75) if name else 6.95
            ax.text(left+u*width,inset+v*height,label,ha='center',va='center',
                    color='#'+inks[col],fontsize=size,weight='bold' if name else 'normal',zorder=5,
                    bbox=dict(facecolor='white',edgecolor='none',alpha=.85,pad=.48))
        y=inset+height
        styles=[('Putative H-bond','#2872B8',(3.5,2.5)),('Hydrophobic contact','#9154B3',(2.5,2.3)),('C···O','#B67B12',(.60,2.0)),('O···Fe','#216A6A',(1.6,1.75))]
        samples=[Line2D([],[],label=name,color=col,lw=1.18,linestyle=(0,dashes),dash_capstyle='round') for name,col,dashes in styles]
        ax.legend(handles=samples,loc='center',bbox_to_anchor=(W/2,y+4.55),
                  bbox_transform=ax.transData,ncol=4,frameon=False,fontsize=6.5,
                  columnspacing=1.0,handlelength=1.55,handletextpad=.46,borderpad=0.)
        ax.text(W/2,y+10.8,'Affinity: '+f'{val:.2f}'.replace('-','−')+' kcal/mol',
                ha='center',va='center',fontsize=9.5,color='#202633',zorder=5)
        prefix=F/('Panel_M_heme' if panel else 'IDO1_IAld_Sa_heme')
        save_figure(fig,prefix)
        plt.close(fig)
if __name__=='__main__':
    compose()
    compose(True)
