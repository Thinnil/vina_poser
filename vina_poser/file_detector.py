import os

class FileDetector:
    def detect_files(self):
        receptor_files = [f for f in os.listdir('.') if f.endswith('.pdb') or f.endswith('.pdbqt')]
        ligand_files = [f for f in os.listdir('.') if f.endswith('.sdf') or f.endswith('.smi') or f.endswith('.mol2')]
        return receptor_files, ligand_files