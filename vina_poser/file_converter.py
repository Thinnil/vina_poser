import subprocess

class FileConverter:
    def convert_ligands(self, ligand_files):
        converted_files = []
        for ligand_file in ligand_files:
            if ligand_file.endswith('.sdf'):
                converted_file = ligand_file.replace('.sdf', '.pdbqt')
                subprocess.run(['obabel', '-isdf', ligand_file, '-opdbqt', '-O', converted_file])
                converted_files.append(converted_file)
            elif ligand_file.endswith('.smi'):
                converted_file = ligand_file.replace('.smi', '.pdbqt')
                subprocess.run(['obabel', '-ismi', ligand_file, '-opdbqt', '-O', converted_file])
                converted_files.append(converted_file)
            elif ligand_file.endswith('.mol2'):
                converted_file = ligand_file.replace('.mol2', '.pdbqt')
                subprocess.run(['obabel', '-imol2', ligand_file, '-opdbqt', '-O', converted_file])
                converted_files.append(converted_file)
        return converted_files