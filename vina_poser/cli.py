import sys
from .environment_checker import EnvironmentChecker
from .updater import Updater
from .file_detector import FileDetector
from .file_converter import FileConverter
from .docking_runner import DockingRunner, DockingParameters
from .pose_analyzer import PoseAnalyzer
from .methodology_logger import MethodologyLogger, MethodologyLog

class CLI:
    def run(self):
        environment_checker = EnvironmentChecker()
        updater = Updater()
        file_detector = FileDetector()
        file_converter = FileConverter()
        docking_runner = DockingRunner()
        pose_analyzer = PoseAnalyzer()
        methodology_logger = MethodologyLogger()

        if len(sys.argv) > 1:
            if sys.argv[1] == 'update':
                updater.update_self()
                return
            elif sys.argv[1] == 'check':
                environment_info = environment_checker.check_dependencies()
                print(environment_info.tools)
                return

        receptor_files, ligand_files = file_detector.detect_files()
        if not receptor_files or not ligand_files:
            print('No receptor or ligand files found.')
            return

        converted_ligand_files = file_converter.convert_ligands(ligand_files)

        docking_parameters = DockingParameters(exhaustiveness=8, num_modes=10, energy_range=1.0, threads=4)
        pose_data = docking_runner.run_docking(receptor_files[0], converted_ligand_files, docking_parameters)
        pose_data = pose_analyzer.analyze_poses(pose_data)

        methodology_log = MethodologyLog(f'Receptor: {receptor_files[0]}\nLigands: {ligand_files}\nDocking Parameters: {docking_parameters.__dict__}\n')
        methodology_logger.log_methodology(methodology_log)

        print('Docking and pose analysis completed.')


def run():
    CLI().run()


if __name__ == '__main__':
    run()
