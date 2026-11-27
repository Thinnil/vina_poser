import subprocess

def pdbt2mol2(pdb_file):
    mol2_file = pdb_file.replace('.pdb', '.mol2')
    subprocess.run(['obabel', '-ipdb', pdb_file, '-omol2', '-O', mol2_file])
    return mol2_file