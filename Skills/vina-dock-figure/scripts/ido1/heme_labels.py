"""Shared positions for the figure and the interactive PyMOL pocket view."""
from contact_labels import shades,inks as old
inks={**old,'cofactor':'865016','metal':'A44C0C','separation':'216263'}
# Positions in the 685 by 500 camera proof, measured from the upper left.
names={'Heme':(77,150),'Fe':(96,238),'Thr379':(314,24),'Phe163':(574,150),
       'Ala264':(376,360),'Val130':(506,418),'IAld':(365,293)}
def annotations(rows):
    for key,(x,y) in names.items():
        yield key,x/685,y/500,{'Heme':'cofactor','Fe':'metal','IAld':'ligand'}.get(key,'protein')
    for row in rows:
        heme=row['residue']=='Heme'
        x,y=names['Fe' if heme else row['residue']]
        yield f"{float(row['distance_A']):.2f} Å",x/685,(y+23)/500,'separation' if heme else shades[row['assignment']]
