"""One distance style in two presentation views of the original 5WMU Sa pose."""
from pathlib import Path
import csv,sys
from pymol import cmd
from heme_labels import names, annotations as heme_annotations, inks as original_inks
INK='2D608D'
inks={**original_inks,'distance':INK}
STEM='IDO1_IAld_Sa_distances'
CONTACTS='02_Heme_contacts'
SHORT='04_Three_distances'
with open('calc/heme_contacts.csv') as f:
    rows=list(csv.DictReader(f))
def obj(row):
    if row['residue']=='Heme':return 'O_Fe_distance'
    return 'Contact_'+row['residue']
def omitted(row):
    return row['residue'] in ('Heme','Thr379')
def annotations(short=False):
    displayed=[r for r in rows if not short or not omitted(r)]
    for label,x,y,color in heme_annotations(displayed):
        yield label,x,y,'distance' if label.endswith(' Å') else color
def render(width):
    cmd.reinitialize()
    cmd.viewport(1096,800)
    cmd.load('IDO1_IAld_Sa_heme.pse')
    cmd.scene(CONTACTS,'recall',animate=0)
    cmd.set_color('distance_blue',[int(INK[i:i+2],16)/255 for i in (0,2,4)])
    for i,row in enumerate(rows,len(names)+1):
        label=f'Labels and resi {i}'
        assert cmd.count_atoms(label)==1
        cmd.set('label_color','distance_blue',label)
        for key,value in [('color','distance_blue'),('radius',.055),('length',.24),('gap',.22)]:
            cmd.set('dash_'+key,value,obj(row))
    cmd.scene(CONTACTS,'store')
    for short in (False,True):
        if short:
            for i,row in enumerate(rows,len(names)+1):
                if omitted(row):
                    cmd.disable(obj(row))
                    cmd.hide('labels',f'Labels and resi {i}')
            cmd.scene(SHORT,'store')
        if width:
            cmd.disable('Labels')
            # Match the pale protein backdrop used in the original heme artwork.
            cmd.set('cartoon_transparency',.62,'IDO1')
            cmd.set('antialias',2)
            suffix='_three' if short else ''
            cmd.png('figure/Sa_distances'+suffix+'_render.png',width=width,height=round(width/1.37),dpi=600,ray=1,quiet=1)
            cmd.set('cartoon_transparency',.12,'IDO1')
            cmd.enable('Labels')
    cmd.scene(CONTACTS,'recall',animate=0)
    cmd.set('session_version',2.5)
    cmd.save(STEM+'.pse')
if __name__=='__main__':render(int(sys.argv[1]) if len(sys.argv)>1 else 2192)
