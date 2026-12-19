"""Artwork positions relative to the top left of the 685 x 500 proof."""
names={'Thr379':(104,123),'Phe163':(508,116),'Val130':(479,406),'Ala264':(95,371),'IAld':(273,116)}
distances={'Thr379':(155,180),'Phe163':(359,167),'Val130':(358,311),'Ala264':(170,302)}
shades={'C...O contact':'ochre','Hydrophobic contact':'violet','Putative H-bond':'blue'}
inks={'blue':'1C5C9A','ochre':'905A00','violet':'753A96','ligand':'176C35','protein':'253246'}
def annotations(rows):
    for name,(x,y) in names.items():
        yield name,x/685,y/500,'ligand' if name=='IAld' else 'protein'
    for row in rows:
        x,y=distances[row['residue']]
        yield f"{float(row['distance_A']):.2f} Å",x/685,y/500,shades[row['assignment']]
