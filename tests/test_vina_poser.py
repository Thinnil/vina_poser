import os
import shutil
import tempfile
import unittest
from unittest import mock

from vina_poser.cli import CLI
from vina_poser.docking_runner import (
    DockingParameters,
    DockingRunner,
    compute_blind_box,
    compute_nearest_residue_center,
    compute_residue_center,
)
from vina_poser.environment_checker import EnvironmentChecker
from vina_poser.file_converter import FileConverter
from vina_poser.file_detector import FileDetector
from vina_poser.methodology_logger import MethodologyLog, MethodologyLogger
from vina_poser.pose_analyzer import PoseAnalyzer, classify_pose, euclidean_distance
from vina_poser.updater import Updater


SAMPLE_PDB = (
    'ATOM      1  CA  ALA A  10       1.000   2.000   3.000  1.00 10.00           C\n'
    'ATOM      2  CB  ALA A  10       3.000   4.000   5.000  1.00 10.00           C\n'
    'ATOM      3  CA  GLY A  20      10.000  12.000  14.000  1.00 10.00           C\n'
    'END\n'
)

SAMPLE_OUT_PDBQT = (
    'MODEL 1\n'
    'REMARK VINA RESULT:    -8.5      0.000      0.000\n'
    'ATOM      1  C1  LIG     1       3.000   4.000   0.000  0.00  0.00    +0.000 C\n'
    'ENDMDL\n'
    'MODEL 2\n'
    'REMARK VINA RESULT:    -5.5      1.200      2.100\n'
    'ATOM      1  C1  LIG     1       0.000   0.000   0.000  0.00  0.00    +0.000 C\n'
    'ENDMDL\n'
    'MODEL 3\n'
    'REMARK VINA RESULT:    -4.0      2.500      3.000\n'
    'ATOM      1  C1  LIG     1      10.000   0.000   0.000  0.00  0.00    +0.000 C\n'
    'ENDMDL\n'
)


class TestEnvironmentChecker(unittest.TestCase):
    def test_missing_binaries_do_not_crash(self):
        checker = EnvironmentChecker()
        with mock.patch.object(checker, '_find_executable', return_value=None):
            info = checker.check_dependencies()
        self.assertFalse(info.tools['autodock_vina'])
        self.assertFalse(info.tools['openbabel'])
        self.assertFalse(info.tools['nvidia_smi'])
        self.assertFalse(info.tools['git'])
        table = info.format_table()
        self.assertIn('autodock_vina', table)
        self.assertIn('MISSING', table)

    def test_install_python_package_user_uses_user_flag(self):
        checker = EnvironmentChecker()
        with mock.patch('vina_poser.environment_checker.subprocess.run') as mock_run:
            mock_run.return_value = mock.Mock(stdout='Successfully installed', stderr='')
            ok, _ = checker.install_python_package_user('pandas')
        self.assertTrue(ok)
        called_cmd = mock_run.call_args[0][0]
        self.assertIn('--user', called_cmd)
        self.assertIn('pandas', called_cmd)


class TestFileDetector(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmpdir)

    def test_case_insensitive_detection_and_exclusions(self):
        names = ['rec.PDB', 'rec2.pdbqt', 'lig1.SDF', 'lig2.smi', 'lig3.MOL2', 'lig1_out.pdbqt']
        for name in names:
            with open(os.path.join(self.tmpdir, name), 'w') as f:
                f.write('test\n')

        detector = FileDetector()
        receptors, ligands = detector.detect_files(self.tmpdir, exclude_receptors=['rec2.pdbqt'])
        self.assertEqual(receptors, ['rec.PDB', 'rec2.pdbqt'])
        self.assertEqual(ligands, ['lig1.SDF', 'lig2.smi', 'lig3.MOL2'])

        outputs = detector.detect_output_files(self.tmpdir)
        self.assertEqual(outputs, ['lig1_out.pdbqt'])

        sub_dir = os.path.join(self.tmpdir, 'lig2')
        os.makedirs(sub_dir)
        with open(os.path.join(sub_dir, 'lig2_out.pdbqt'), 'w') as f:
            f.write('MODEL 1\n')
        self.assertEqual(
            detector.detect_output_files(self.tmpdir),
            ['lig1_out.pdbqt', os.path.join('lig2', 'lig2_out.pdbqt')],
        )

    def test_deduplicates_converted_ligands_and_receptors(self):
        names = ['rec.pdb', 'rec.pdbqt', 'PJ-1.smi', 'PJ-1.pdbqt', 'PJ-2.smi', 'PJ-3.smi', 'PJ-3.pdbqt']
        for name in names:
            with open(os.path.join(self.tmpdir, name), 'w') as f:
                if name == 'PJ-1.pdbqt':
                    f.write('ATOM      1  C1  LIG     1       0.000   0.000   0.000\n')
                else:
                    f.write('TORSDOF 0\n')

        detector = FileDetector()
        receptors, ligands = detector.detect_files(self.tmpdir, exclude_receptors=['rec.pdbqt'])
        self.assertEqual(receptors, ['rec.pdb', 'rec.pdbqt'])
        self.assertEqual(ligands, ['PJ-1.pdbqt', 'PJ-2.smi', 'PJ-3.smi'])


class TestFileConverter(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmpdir)

    def test_convert_receptor_and_ligands(self):
        rec_pdb = os.path.join(self.tmpdir, 'receptor.PDB')
        lig_smi = os.path.join(self.tmpdir, 'lig.smi')
        lig_pdbqt = os.path.join(self.tmpdir, 'already.pdbqt')
        for p in (rec_pdb, lig_smi, lig_pdbqt):
            with open(p, 'w') as f:
                f.write('data\n')

        def fake_run(cmd, **kwargs):
            out_idx = cmd.index('-O') + 1
            with open(cmd[out_idx], 'w') as f:
                f.write('ATOM      1  C1  LIG     1       0.000   0.000   0.000\n')
            return mock.Mock(stdout='', stderr='')

        converter = FileConverter()
        with mock.patch(
            'vina_poser.file_converter.subprocess.run', side_effect=fake_run
        ) as mock_run:
            rec_out = converter.convert_receptor(rec_pdb)
            lig_outs = converter.convert_ligands([lig_smi, lig_pdbqt])

        self.assertTrue(rec_out.endswith('receptor.pdbqt'))
        self.assertEqual(len(lig_outs), 2)
        self.assertTrue(lig_outs[0].endswith('lig.pdbqt'))
        self.assertEqual(lig_outs[1], lig_pdbqt)

        rec_cmd = mock_run.call_args_list[0][0][0]
        self.assertIn('-xr', rec_cmd)
        smi_cmd = mock_run.call_args_list[1][0][0]
        self.assertIn('--gen3d', smi_cmd)


class TestDockingRunner(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.mkdtemp()
        self.rec_path = os.path.join(self.tmpdir, 'rec.pdbqt')
        with open(self.rec_path, 'w') as f:
            f.write(SAMPLE_PDB)

    def tearDown(self):
        shutil.rmtree(self.tmpdir)

    def test_grid_box_modes(self):
        cx, cy, cz = compute_residue_center(self.rec_path, 10, chain_id='A')
        self.assertAlmostEqual(cx, 2.0)
        self.assertAlmostEqual(cy, 3.0)
        self.assertAlmostEqual(cz, 4.0)

        nx, ny, nz, label = compute_nearest_residue_center(self.rec_path, 9.5, 11.5, 13.5)
        self.assertAlmostEqual(nx, 10.0)
        self.assertAlmostEqual(ny, 12.0)
        self.assertAlmostEqual(nz, 14.0)
        self.assertIn('GLY', label)

        bx, by, bz, sx, sy, sz = compute_blind_box(self.rec_path, padding=4.0)
        self.assertAlmostEqual(bx, 5.5)
        self.assertAlmostEqual(by, 7.0)
        self.assertAlmostEqual(bz, 8.5)
        self.assertAlmostEqual(sx, 13.0)
        self.assertAlmostEqual(sy, 14.0)
        self.assertAlmostEqual(sz, 15.0)

    def test_run_docking_no_log_flag_and_writes_log(self):
        lig_path = os.path.join(self.tmpdir, 'lig.pdbqt')
        with open(lig_path, 'w') as f:
            f.write('ATOM\n')
        log_path = os.path.join(self.tmpdir, 'docking.log')

        def fake_vina(cmd, **kwargs):
            self.assertNotIn('--log', cmd)
            out_idx = cmd.index('--out') + 1
            with open(cmd[out_idx], 'w') as f:
                f.write(SAMPLE_OUT_PDBQT)
            return mock.Mock(stdout='Vina completed\n', stderr='')

        runner = DockingRunner()
        params = DockingParameters(exhaustiveness=4, num_modes=3, energy_range=2.0, threads=2)
        with mock.patch('vina_poser.docking_runner.subprocess.run', side_effect=fake_vina):
            pose_data = runner.run_docking(self.rec_path, [lig_path], params, log_file=log_path)

        self.assertEqual(len(pose_data.output_files), 1)
        self.assertTrue(os.path.isfile(log_path))
        with open(log_path, 'r') as f:
            self.assertIn('Vina completed', f.read())


class TestPoseAnalyzer(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.mkdtemp()
        self.out_pdbqt = os.path.join(self.tmpdir, 'lig_out.pdbqt')
        with open(self.out_pdbqt, 'w') as f:
            f.write(SAMPLE_OUT_PDBQT)

    def tearDown(self):
        shutil.rmtree(self.tmpdir)

    def test_euclidean_distance_and_classification_and_csv(self):
        self.assertAlmostEqual(euclidean_distance((0, 0, 0), (3, 4, 0)), 5.0)
        self.assertEqual(classify_pose(-8.5), 'High')
        self.assertEqual(classify_pose(-5.5), 'Moderate')
        self.assertEqual(classify_pose(-4.0), 'Low')

        csv_path = os.path.join(self.tmpdir, 'pose_analysis.csv')
        analyzer = PoseAnalyzer()
        result = analyzer.analyze_files(
            [self.out_pdbqt], ref_point=(0.0, 0.0, 0.0), output_csv=csv_path
        )

        self.assertEqual(len(result.poses), 3)
        self.assertEqual(result.poses[0]['Score'], -8.5)
        self.assertAlmostEqual(result.poses[0]['Distance'], 5.0)
        self.assertEqual(result.poses[0]['Classification'], 'High')
        self.assertTrue(os.path.isfile(csv_path))


class TestMethodologyLoggerAndUpdater(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmpdir)

    def test_methodology_header_written_once(self):
        log_path = os.path.join(self.tmpdir, 'methodology.md')
        logger = MethodologyLogger(log_file=log_path)
        logger.log_methodology(MethodologyLog('Step 1'))
        logger.log_methodology(MethodologyLog('Step 2'))
        with open(log_path, 'r') as f:
            content = f.read()
        self.assertEqual(content.count('# Methodology Log'), 1)
        self.assertIn('Step 1', content)
        self.assertIn('Step 2', content)

    def test_updater_missing_git_does_not_crash(self):
        updater = Updater()
        with mock.patch('vina_poser.updater.subprocess.run', side_effect=FileNotFoundError()):
            ok, msg = updater.update_self(self.tmpdir)
        self.assertFalse(ok)
        self.assertIn('git', msg.lower())


class TestCLI(unittest.TestCase):
    def test_cli_check_runs_cleanly(self):
        tmpdir = tempfile.mkdtemp()
        try:
            cli = CLI()
            cli.methodology_logger = MethodologyLogger(os.path.join(tmpdir, 'methodology.md'))
            with mock.patch.object(cli.environment_checker, '_find_executable', return_value=None):
                cli.run(['check'])
            self.assertTrue(os.path.isfile(os.path.join(tmpdir, 'methodology.md')))
        finally:
            shutil.rmtree(tmpdir)

    def test_convert_receptor_strips_root_tags(self):
        from vina_poser.file_converter import FileConverter
        tmpdir = tempfile.mkdtemp()
        try:
            rec_pdbqt = os.path.join(tmpdir, 'rec.pdbqt')
            with open(rec_pdbqt, 'w') as f:
                f.write('ROOT\nATOM      1  N   ALA A   1       1.0   2.0   3.0\nENDROOT\nTORSDOF 0\n')
            out = FileConverter().convert_receptor(rec_pdbqt)
            with open(out, 'r') as f:
                content = f.read()
            self.assertNotIn('ROOT', content)
            self.assertNotIn('TORSDOF', content)
            self.assertIn('ATOM', content)
        finally:
            shutil.rmtree(tmpdir)


class TestGeometryClassifierAndOrganizer(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmpdir)

    def test_topological_classification_and_organize(self):
        from vina_poser.geometry_classifier import classify_and_select_poses, organize_ligand_files

        mol2_dir = os.path.join(self.tmpdir, 'poses', 'poses_mol2')
        os.makedirs(mol2_dir)
        out_pdbqt = os.path.join(self.tmpdir, 'ligA_out.pdbqt')
        with open(out_pdbqt, 'w') as f:
            f.write(SAMPLE_OUT_PDBQT)

        with open(os.path.join(self.tmpdir, 'ligA.smi'), 'w') as f:
            f.write('CCC ligA\n')

        mol2_pose1 = (
            '@<TRIPOS>MOLECULE\nligA\n4 3 0 0 0\nSMALL\nGASTEIGER\n\n'
            '@<TRIPOS>ATOM\n'
            '1 C1 0.0 0.0 0.0 C.3 1 LIG 0.0\n'
            '2 C2 1.5 0.0 0.0 C.3 1 LIG 0.0\n'
            '3 C3 3.0 0.0 0.0 C.3 1 LIG 0.0\n'
            '4 C4 4.5 0.0 0.0 C.3 1 LIG 0.0\n'
            '@<TRIPOS>BOND\n1 1 2 1\n2 2 3 1\n3 3 4 1\n'
        )
        mol2_pose2 = (
            '@<TRIPOS>MOLECULE\nligA\n4 3 0 0 0\nSMALL\nGASTEIGER\n\n'
            '@<TRIPOS>ATOM\n'
            '1 C1 4.5 0.0 0.0 C.3 1 LIG 0.0\n'
            '2 C2 3.0 0.0 0.0 C.3 1 LIG 0.0\n'
            '3 C3 1.5 0.0 0.0 C.3 1 LIG 0.0\n'
            '4 C4 0.0 0.0 0.0 C.3 1 LIG 0.0\n'
            '@<TRIPOS>BOND\n1 1 2 1\n2 2 3 1\n3 3 4 1\n'
        )
        with open(os.path.join(mol2_dir, 'ligA_pose_1.mol2'), 'w') as f:
            f.write(mol2_pose1)
        with open(os.path.join(mol2_dir, 'ligA_pose_2.mol2'), 'w') as f:
            f.write(mol2_pose2)

        with mock.patch('vina_poser.geometry_classifier.split_pdbqt_to_mol2', return_value=[]):
            res = classify_and_select_poses([out_pdbqt], base_dir=os.path.join(self.tmpdir, 'poses'))

        self.assertIsNotNone(res)
        self.assertEqual(res['num_classified'], 2)
        self.assertEqual(res['num_best_poses'], 2)
        self.assertTrue(os.path.isfile(res['pose_class_csv']))
        self.assertTrue(os.path.isfile(res['best_poses_csv']))
        self.assertTrue(os.path.isfile(os.path.join(res['best_poses_dir'], 'ligA_NS.mol2')))
        self.assertTrue(os.path.isfile(os.path.join(res['best_poses_dir'], 'ligA_FS.mol2')))

        moved = organize_ligand_files(self.tmpdir)
        self.assertIn('ligA', moved)
        self.assertTrue(os.path.isfile(os.path.join(self.tmpdir, 'ligA', 'ligA.smi')))
        self.assertTrue(os.path.isfile(os.path.join(self.tmpdir, 'ligA', 'ligA_out.pdbqt')))


if __name__ == '__main__':
    unittest.main()
