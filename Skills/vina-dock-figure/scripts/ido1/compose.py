"""Combine two PyMOL renders with editable labels in a single panel."""
import csv, json, sys
from pathlib import Path
import numpy as np
from PIL import Image
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from sci_style import RC, save_figure
from annotations import labels
F=Path('figure')
def project(X,view):
    pt=np.array(X)
    d=-view['view'][11]
    magnification=d/(d-pt[...,2:3]) if view['view'][-1]<0 else 1.
    return .5+pt[...,:2]*magnification*np.array([1,-view['aspect']])/view['span']
def compose(site,panel=False):
    cams=json.loads(Path(f'qa/{site}_cameras.json').read_text())
    over,zoom=cams['over'],cams['zoom']
    rows=list(csv.DictReader(open('calc/scores.csv')))
    val=float(next(r['median_score'] for r in rows if r['model']==site and r['ligand']=='IAld'))
    clr=dict(res='#273345',heme='#87521E',gold='#915D08',slate='#364F69',lig='#137331')
    width_mm=89.0
    W=width_mm
    H=126.
    width=84.
    top=1.1
    inset=61.3
    left=(W-width)/2
    height=width/zoom['aspect']
    with mpl.rc_context({**RC,'image.composite_image':False, 'font.family':'sans-serif',
                         'font.sans-serif':['Arial','Helvetica','DejaVu Sans'],
                         'svg.fonttype':'none','pdf.fonttype':42}):
        fig=plt.figure(figsize=(W/25.4,H/25.4),dpi=300)
        ax=fig.add_axes([1/W,1/H,1-2/W,1-2/H])
        ax.set_axis_off()
        def put_image(s,x,y,w,h):
            a=np.asarray(Image.open(F/(site+'_'+s+'.png')).convert('RGB'))
            ax.imshow(a,extent=(x,x+w,y+h,y),origin='upper',interpolation='none',zorder=0)
        put_image('overview',1.15,top,86.7,86.7/over['aspect'])
        put_image('pocket',left,inset,width,height)
        ax.set_xlim(1,W-1)
        ax.set_ylim(H-1,1)
        ax.set_aspect('equal')
        def stroke(a,b,ink='#4E5368',lw=.54,ls='solid',order=3):
            ax.plot([a[0],b[0]],[a[1],b[1]],lw=lw,color=ink,linestyle=ls,solid_capstyle='round',zorder=order)
        if panel:ax.text(2.1,2.2,'M',ha='left',va='top',fontsize=13.8,fontweight='bold',color='#141824')
        center=np.array([1.15,top])+np.array([86.7,86.7/over['aspect']])*project(over['lig'],over).mean(0)
        bw,bh=16.6,13.4
        x,y=center-np.array([bw,bh])/2
        dash=(0,(3.6,3.1))
        for a,b in [((x,y+bh),(left,inset)),((x+bw,y+bh),(left+width,inset))]:
            stroke(a,b,'#FFFFFF',1.65,'solid',1)
            stroke(a,b,'#50586C',.58,dash,2)
        for edge,lw in [('#FFFFFF',1.3),('#374357',.54)]:
            ax.add_patch(Rectangle((x,y),bw,bh,fill=False,lw=lw,edgecolor=edge,zorder=3))
        ax.add_patch(Rectangle((left,inset),width,height,fill=False,lw=.57,ls=(0,(3.2,2.7)),edgecolor='#4D576A',zorder=3))
        for name,u,v,style,key in labels[site]:
            pt=np.array([left+u*width,inset+v*height])
            dist=style in ('gold','slate')
            size=6.9 if dist else (8.6 if style=='lig' else 7.5)
            if key:
                coord=zoom['lig'][int(key.split('.')[1])] if key.startswith('lig.') else zoom['atoms'][key]
                target=np.array([left,inset])+np.array([width,height])*project(coord,zoom)
                vec=target-pt
                dist_mm=np.linalg.norm(vec)
                direct=vec/dist_mm
                start=min(1.06*len(name)/abs(direct[0]),1.85/abs(direct[1]))
                if dist_mm>start+2.2:
                    a,b=pt+(start+.91)*direct,target-1.00*direct
                    stroke(a,b,'white',1.25)
                    stroke(a,b,clr[style],.45)
            ax.text(*pt,name,ha='center',va='center',color=clr[style],fontsize=size,
                weight='bold' if style=='lig' else 'normal',zorder=5,
                bbox=dict(facecolor='white',edgecolor='none',alpha=.85,pad=.55))
        score_label = 'Affinity: ' if site == 'Sa' else 'Vina score   '
        ax.text(W/2,121.2,score_label+f'{val:.2f}'.replace('-','−')+' kcal/mol',
                ha='center',va='center',fontsize=9.5,color='#202633',zorder=5)
        prefix=F/('Panel_M' if panel else 'IDO1_IAld_'+site)
        save_figure(fig,prefix)
        plt.close(fig)
if __name__=='__main__':
    for site in sys.argv[1:] or ['Sa','Si']:
        compose(site,False)
        if site=='Sa':compose(site,True)
