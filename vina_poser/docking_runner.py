import subprocess

class DockingParameters:
    def __init__(self, exhaustiveness, num_modes, energy_range, threads):
        self.exhaustiveness = exhaustiveness
        self.num_modes = num_modes
        self.energy_range = energy_range
        self.threads = threads

class PoseData:
    def __init__(self, poses):
        self.poses = poses

class DockingRunner:
    def run_docking(self, receptor_file, ligand_files, docking_parameters):
        poses = []
        for ligand_file in ligand_files:
            output_file = ligand_file.replace('.pdbqt', '_out.pdbqt')
            subprocess.run(['vina', '--receptor', receptor_file, '--ligand', ligand_file, '--out', output_file, '--log', 'docking.log', '--exhaustiveness', str(docking_parameters.exhaustiveness), '--num_modes', str(docking_parameters.num_modes), '--energy_range', str(docking_parameters.energy_range), '--cpu', str(docking_parameters.threads)])
            with open(output_file, 'r') as f:
                lines = f.readlines()
                for line in lines:
                    if 'REMARK' in line:
                        poses.append(line.strip())
        return PoseData(poses)