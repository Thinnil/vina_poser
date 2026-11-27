import os
import subprocess


class FileConverter:
    """Converts receptor and ligand files to PDBQT format using Open Babel."""

    def convert_receptor(self, receptor_file):
        """Convert a .pdb receptor to .pdbqt (with -xr), or pass through .pdbqt."""
        base, ext = os.path.splitext(receptor_file)
        ext_lower = ext.lower()

        if ext_lower == '.pdbqt':
            if not os.path.isfile(receptor_file):
                raise FileNotFoundError('Receptor file not found: {0}'.format(receptor_file))
            self._sanitize_rigid_receptor_pdbqt(receptor_file)
            return receptor_file

        if ext_lower != '.pdb':
            raise ValueError('Unsupported receptor format: {0}'.format(receptor_file))

        output_file = base + '.pdbqt'
        cmd = ['obabel', '-ipdb', receptor_file, '-opdbqt', '-O', output_file, '-xr']
        self._run_obabel(cmd, output_file)
        self._sanitize_rigid_receptor_pdbqt(output_file)
        return output_file

    def convert_ligands(self, ligand_files):
        """Convert ligand files (.sdf, .smi, .mol2) to .pdbqt, passing through .pdbqt."""
        converted_files = []
        format_map = {
            '.sdf': ['-isdf'],
            '.smi': ['-ismi'],
            '.mol2': ['-imol2'],
        }

        for ligand_file in ligand_files:
            base, ext = os.path.splitext(ligand_file)
            ext_lower = ext.lower()

            if ext_lower == '.pdbqt':
                if not os.path.isfile(ligand_file):
                    raise FileNotFoundError('Ligand file not found: {0}'.format(ligand_file))
                converted_files.append(ligand_file)
                continue

            if ext_lower not in format_map:
                continue

            output_file = base + '.pdbqt'
            cmd = ['obabel'] + format_map[ext_lower] + [ligand_file, '-opdbqt', '-O', output_file]
            if ext_lower == '.smi':
                cmd.append('--gen3d')

            self._run_obabel(cmd, output_file)
            converted_files.append(output_file)

        return converted_files

    def _run_obabel(self, cmd, output_file):
        """Execute obabel command safely and verify the output file exists."""
        try:
            subprocess.run(
                cmd,
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
        except FileNotFoundError as exc:
            raise RuntimeError(
                'Open Babel (obabel) executable not found. Please install Open Babel.'
            ) from exc
        except subprocess.CalledProcessError as exc:
            err_msg = (exc.stderr or exc.stdout or str(exc)).strip()
            raise RuntimeError(
                'Open Babel conversion failed for {0}: {1}'.format(output_file, err_msg)
            ) from exc

        if not os.path.isfile(output_file) or os.path.getsize(output_file) == 0:
            raise RuntimeError(
                'Open Babel did not produce expected output file: {0}'.format(output_file)
            )

    @staticmethod
    def _sanitize_rigid_receptor_pdbqt(pdbqt_file):
        """Remove ligand-only torsion/root tags invalid for rigid Vina receptors."""
        forbidden_prefixes = ('ROOT', 'ENDROOT', 'BRANCH', 'ENDBRANCH', 'TORSDOF')
        with open(pdbqt_file, 'r') as f:
            lines = f.readlines()
        cleaned = [
            line for line in lines
            if not line.lstrip().startswith(forbidden_prefixes)
        ]
        if len(cleaned) != len(lines):
            with open(pdbqt_file, 'w') as f:
                f.writelines(cleaned)
