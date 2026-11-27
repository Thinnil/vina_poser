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
            if ext_lower == '.smi':
                self._convert_smiles_to_pdbqt(ligand_file, output_file)
            else:
                cmd = (
                    ['obabel']
                    + format_map[ext_lower]
                    + [ligand_file, '-opdbqt', '-O', output_file]
                )
                self._run_obabel(cmd, output_file)

            if not self._pdbqt_has_atoms(output_file):
                raise RuntimeError(
                    'Converted ligand {0} contains no ATOM/HETATM records.'.format(output_file)
                )
            converted_files.append(output_file)

        return converted_files

    def _convert_smiles_to_pdbqt(self, smi_file, output_file):
        """Convert SMILES to 3D PDBQT, preferring RDKit 3D embedding + obabel."""
        if self._try_rdkit_smi_to_sdf_to_pdbqt(smi_file, output_file):
            return
        cmd = ['obabel', '-ismi', smi_file, '-opdbqt', '-O', output_file, '--gen3d', '-h']
        self._run_obabel(cmd, output_file)

    def _try_rdkit_smi_to_sdf_to_pdbqt(self, smi_file, output_file):
        """Generate a 3D SDF with RDKit and convert to PDBQT with obabel."""
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem
        except ImportError:
            return False

        with open(smi_file, 'r') as f:
            first_line = ''
            for line in f:
                stripped = line.strip()
                if stripped:
                    first_line = stripped
                    break
        if not first_line:
            raise RuntimeError('SMILES file is empty: {0}'.format(smi_file))

        parts = first_line.split()
        smiles = parts[0]
        mol_name = parts[1] if len(parts) > 1 else os.path.splitext(os.path.basename(smi_file))[0]

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise RuntimeError('Invalid SMILES in {0}: {1}'.format(smi_file, smiles))

        mol = Chem.AddHs(mol)
        status = AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        if status != 0:
            status = AllChem.EmbedMolecule(mol, AllChem.ETKDG())
        if status != 0:
            return False
        try:
            AllChem.MMFFOptimizeMolecule(mol)
        except Exception:
            pass
        mol.SetProp('_Name', mol_name)

        tmp_sdf = os.path.splitext(output_file)[0] + '_tmp3d.sdf'
        try:
            writer = Chem.SDWriter(tmp_sdf)
            writer.write(mol)
            writer.close()
            cmd = ['obabel', '-isdf', tmp_sdf, '-opdbqt', '-O', output_file]
            self._run_obabel(cmd, output_file)
            return self._pdbqt_has_atoms(output_file)
        finally:
            if os.path.isfile(tmp_sdf):
                os.remove(tmp_sdf)

    @staticmethod
    def _pdbqt_has_atoms(pdbqt_file):
        """Return True if pdbqt_file contains at least one ATOM or HETATM line."""
        if not os.path.isfile(pdbqt_file):
            return False
        with open(pdbqt_file, 'r') as f:
            for line in f:
                if line.startswith(('ATOM  ', 'HETATM')):
                    return True
        return False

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
