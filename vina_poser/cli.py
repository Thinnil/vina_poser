import os
import sys
from .environment_checker import EnvironmentChecker
from .updater import Updater
from .file_detector import FileDetector
from .file_converter import FileConverter
from .docking_runner import (
    DockingRunner,
    DockingParameters,
    compute_residue_center,
    compute_nearest_residue_center,
    compute_blind_box,
)
from .pose_analyzer import PoseAnalyzer
from .methodology_logger import MethodologyLogger, MethodologyLog
from .geometry_classifier import classify_and_select_poses, organize_ligand_files


class CLI:
    """Command-line interface and interactive menu for vina_poser."""

    def __init__(self, input_func=input):
        self.input_func = input_func
        self.environment_checker = EnvironmentChecker()
        self.updater = Updater()
        self.file_detector = FileDetector()
        self.file_converter = FileConverter()
        self.docking_runner = DockingRunner()
        self.pose_analyzer = PoseAnalyzer()
        self.methodology_logger = MethodologyLogger()

    def run(self, argv=None):
        """Entry point for CLI arguments or interactive menu."""
        args = sys.argv[1:] if argv is None else argv
        if args:
            cmd = args[0].lower()
            if cmd == 'check':
                self._run_check(interactive=False)
                return
            elif cmd == 'update':
                self._run_update()
                return
            else:
                print('Unknown command: {0}'.format(args[0]))
                print('Usage: vina_poser [check|update]')
                return

        self._interactive_menu()

    def _interactive_menu(self):
        """Display the interactive menu loop."""
        while True:
            print('\n=== vina_poser Menu ===')
            print('1) Check / install dependencies')
            print('2) Run Docking Screening')
            print('3) Analyze & Select Best Poses')
            print('4) Update vina_poser from GitHub')
            print('5) Exit')

            choice = self.input_func('Select an option [1-5]: ').strip()
            if choice == '1':
                self._run_check(interactive=True)
            elif choice == '2':
                self._run_docking_screening()
            elif choice == '3':
                self._run_pose_analysis()
            elif choice == '4':
                self._run_update()
            elif choice == '5':
                print('Exiting vina_poser.')
                break
            else:
                print('Invalid selection. Please choose 1-5.')

    def _run_check(self, interactive=False):
        env_info = self.environment_checker.check_dependencies()
        self.environment_checker.print_status_table(env_info)
        if interactive:
            env_info = self.environment_checker.prompt_and_install_missing(
                env_info, input_func=self.input_func
            )
        self.methodology_logger.log_methodology(
            MethodologyLog('Action: Dependency Check\nResults: {0}'.format(env_info.tools))
        )

    def _run_update(self):
        ok, msg = self.updater.update_self()
        self.methodology_logger.log_methodology(
            MethodologyLog('Action: Self-Update\nSuccess: {0}\nDetails: {1}'.format(ok, msg))
        )

    def _run_docking_screening(self):
        receptor_files, all_ligands = self.file_detector.detect_files('.')
        if not receptor_files:
            print('No receptor files (.pdb, .pdbqt) found in current directory.')
            return

        print('Detected receptor files:')
        for idx, rf in enumerate(receptor_files, 1):
            print('  {0}) {1}'.format(idx, rf))
        rec_choice = self.input_func('Select receptor [1]: ').strip()
        rec_idx = int(rec_choice) - 1 if rec_choice.isdigit() else 0
        if rec_idx < 0 or rec_idx >= len(receptor_files):
            rec_idx = 0
        raw_receptor = receptor_files[rec_idx]

        raw_lower = os.path.basename(raw_receptor).lower()
        ligand_files = [f for f in all_ligands if os.path.basename(f).lower() != raw_lower]
        if not ligand_files:
            print('No ligand files (.sdf, .smi, .mol2, .pdbqt) found in current directory.')
            return

        print('Detected ligand files: {0}'.format(', '.join(ligand_files)))

        receptor_pdbqt = self.file_converter.convert_receptor(raw_receptor)
        converted_ligands = self.file_converter.convert_ligands(ligand_files)
        if not converted_ligands:
            print('No ligands could be converted for docking.')
            return

        print('\nSelect Grid Box Mode:')
        print('  1) Nearest residue / residue center')
        print('  2) Explicit coordinates')
        print('  3) Blind docking')
        box_mode = self.input_func('Grid box mode [3]: ').strip() or '3'

        cx, cy, cz = 0.0, 0.0, 0.0
        sx, sy, sz = 20.0, 20.0, 20.0

        if box_mode == '1':
            sub = self.input_func(
                'Specify (a) residue number or (b) nearest to x,y,z? [a/b]: '
            ).strip().lower()
            if sub == 'b':
                rx = float(self.input_func('Reference X: ').strip())
                ry = float(self.input_func('Reference Y: ').strip())
                rz = float(self.input_func('Reference Z: ').strip())
                cx, cy, cz, label = compute_nearest_residue_center(receptor_pdbqt, rx, ry, rz)
                print(
                    'Nearest residue: {0} -> center=({1:.2f}, {2:.2f}, {3:.2f})'.format(
                        label, cx, cy, cz
                    )
                )
            else:
                res_seq = self.input_func('Residue number: ').strip()
                chain_id = self.input_func('Chain ID (optional): ').strip() or None
                cx, cy, cz = compute_residue_center(receptor_pdbqt, res_seq, chain_id=chain_id)
                print('Residue center: ({0:.2f}, {1:.2f}, {2:.2f})'.format(cx, cy, cz))
            sx = float(self.input_func('Box size X [20.0]: ').strip() or '20.0')
            sy = float(self.input_func('Box size Y [20.0]: ').strip() or '20.0')
            sz = float(self.input_func('Box size Z [20.0]: ').strip() or '20.0')
        elif box_mode == '2':
            cx = float(self.input_func('Center X: ').strip())
            cy = float(self.input_func('Center Y: ').strip())
            cz = float(self.input_func('Center Z: ').strip())
            sx = float(self.input_func('Size X [20.0]: ').strip() or '20.0')
            sy = float(self.input_func('Size Y [20.0]: ').strip() or '20.0')
            sz = float(self.input_func('Size Z [20.0]: ').strip() or '20.0')
        else:
            padding = float(
                self.input_func('Blind docking padding (Angstroms) [4.0]: ').strip() or '4.0'
            )
            cx, cy, cz, sx, sy, sz = compute_blind_box(receptor_pdbqt, padding=padding)
            print(
                'Blind box center=({0:.2f}, {1:.2f}, {2:.2f}), '
                'size=({3:.2f}, {4:.2f}, {5:.2f})'.format(cx, cy, cz, sx, sy, sz)
            )

        exhaustiveness = int(self.input_func('Exhaustiveness [8]: ').strip() or '8')
        num_modes = int(self.input_func('Number of modes [10]: ').strip() or '10')
        energy_range = float(self.input_func('Energy range [3.0]: ').strip() or '3.0')
        threads = int(self.input_func('CPU threads [4]: ').strip() or '4')

        params = DockingParameters(
            exhaustiveness=exhaustiveness,
            num_modes=num_modes,
            energy_range=energy_range,
            threads=threads,
            center_x=cx,
            center_y=cy,
            center_z=cz,
            size_x=sx,
            size_y=sy,
            size_z=sz,
        )

        pose_data = self.docking_runner.run_docking(receptor_pdbqt, converted_ligands, params)
        self.methodology_logger.log_methodology(
            MethodologyLog(
                'Action: Docking Screening\nReceptor: {0}\nLigands: {1}\nParameters: {2}'.format(
                    receptor_pdbqt, converted_ligands, params.__dict__
                )
            )
        )
        print('Docking completed. Output files: {0}'.format(', '.join(pose_data.output_files)))

    def _run_pose_analysis(self):
        output_files = self.file_detector.detect_output_files('.')
        if not output_files:
            print('No docking output files (*_out.pdbqt) found in current directory.')
            return

        print('Detected docking output files: {0}'.format(', '.join(output_files)))
        rx = float(self.input_func('Reference X [0.0]: ').strip() or '0.0')
        ry = float(self.input_func('Reference Y [0.0]: ').strip() or '0.0')
        rz = float(self.input_func('Reference Z [0.0]: ').strip() or '0.0')
        output_csv = (
            self.input_func('Output CSV filename [pose_analysis.csv]: ').strip()
            or 'pose_analysis.csv'
        )
        base_dir = os.path.abspath('.')
        target_csv = os.path.abspath(os.path.join(base_dir, output_csv))
        if os.path.commonpath([base_dir, target_csv]) != base_dir:
            print('Invalid output CSV path: must stay within the current working directory.')
            return

        result = self.pose_analyzer.analyze_files(
            output_files,
            ref_point=(rx, ry, rz),
            output_csv=target_csv,
        )
        print(
            'Distance & score analysis complete: {0} poses written to {1}.'.format(
                len(result.poses), output_csv
            )
        )

        geom_res = classify_and_select_poses(output_files, base_dir='poses')
        if geom_res:
            print(
                'Topological classification complete: {0} poses -> {1}, '
                '{2} best cluster poses -> {3} (copied to {4}).'.format(
                    geom_res['num_classified'],
                    geom_res['pose_class_csv'],
                    geom_res['num_best_poses'],
                    geom_res['best_poses_csv'],
                    geom_res['best_poses_dir'],
                )
            )
        else:
            print(
                'Topological MOL2 classification skipped '
                '(no MOL2 poses generated; ensure obabel is available).'
            )

        org_choice = (
            self.input_func('Organize ligand files into per-ligand directories? [Y/n]: ')
            .strip()
            .lower()
        )
        moved = {}
        if org_choice in ('', 'y', 'yes'):
            moved = organize_ligand_files('.')
            print('Organized files into {0} ligand directories.'.format(len(moved)))

        self.methodology_logger.log_methodology(
            MethodologyLog(
                'Action: Pose Analysis & Topological Classification\n'
                'Files: {0}\nReference: ({1}, {2}, {3})\nCSV: {4}\n'
                'Geometry Outputs: {5}\nOrganized Ligands: {6}'.format(
                    output_files, rx, ry, rz, output_csv, geom_res, sorted(moved.keys())
                )
            )
        )


def run():
    CLI().run()


if __name__ == '__main__':
    run()
