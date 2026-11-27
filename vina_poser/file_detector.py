import os


class FileDetector:
    """Detects receptor, ligand, and docking output files in a directory."""

    RECEPTOR_EXTENSIONS = ('.pdb', '.pdbqt')
    LIGAND_EXTENSIONS = ('.sdf', '.smi', '.mol2', '.pdbqt')

    def detect_files(self, directory='.', exclude_receptors=None):
        """Return (receptor_files, ligand_files) found in directory.

        Detection is case-insensitive on extensions.
        Docking outputs (*_out.pdbqt) are excluded from both receptors and ligands.
        Any files listed in exclude_receptors are excluded from ligand_files.
        """
        if not os.path.isdir(directory):
            return [], []

        excluded = set()
        if exclude_receptors:
            for item in exclude_receptors:
                excluded.add(os.path.basename(item).lower())

        pdb_stems = set()
        ligand_source_stems = set()
        candidates = []

        with os.scandir(directory) as entries:
            for entry in entries:
                if not entry.is_file():
                    continue

                name = entry.name
                lower_name = name.lower()
                if lower_name.endswith('_out.pdbqt'):
                    continue

                stem, ext = os.path.splitext(lower_name)
                if ext == '.pdb':
                    pdb_stems.add(stem)
                elif ext in ('.sdf', '.smi', '.mol2'):
                    ligand_source_stems.add(stem)

                candidates.append((name, lower_name, stem, ext))

        receptor_files = []
        ligand_by_stem = {}
        priority = {'.pdbqt': 0, '.mol2': 1, '.sdf': 2, '.smi': 3}

        for name, lower_name, stem, ext in candidates:
            if ext in self.RECEPTOR_EXTENSIONS:
                # Skip .pdbqt files that are converted ligands (matching .smi/.sdf/.mol2)
                if not (ext == '.pdbqt' and stem in ligand_source_stems):
                    receptor_files.append(name)

            if ext in self.LIGAND_EXTENSIONS and lower_name not in excluded:
                # Skip .pdbqt files that are converted receptors (matching .pdb)
                if ext == '.pdbqt' and stem in pdb_stems:
                    continue
                # Skip broken/empty .pdbqt files that contain no ATOM/HETATM records
                if ext == '.pdbqt' and not self._pdbqt_has_atoms(os.path.join(directory, name)):
                    continue
                prev = ligand_by_stem.get(stem)
                if prev is None or priority.get(ext, 99) < priority.get(prev[1], 99):
                    ligand_by_stem[stem] = (name, ext)

        ligand_files = [pair[0] for pair in ligand_by_stem.values()]
        receptor_files.sort()
        ligand_files.sort()
        return receptor_files, ligand_files

    def detect_output_files(self, directory='.'):
        """Return sorted list of docking output files (*_out.pdbqt) in directory or ligand subdirs."""
        if not os.path.isdir(directory):
            return []

        outputs = []
        with os.scandir(directory) as entries:
            for entry in entries:
                if entry.is_file() and entry.name.lower().endswith('_out.pdbqt'):
                    outputs.append(entry.name)
                elif entry.is_dir() and entry.name != 'poses':
                    try:
                        with os.scandir(entry.path) as sub_entries:
                            for sub in sub_entries:
                                if sub.is_file() and sub.name.lower().endswith('_out.pdbqt'):
                                    outputs.append(os.path.join(entry.name, sub.name))
                    except OSError:
                        pass
        outputs.sort()
        return outputs

    @staticmethod
    def _pdbqt_has_atoms(pdbqt_path):
        """Return True if a PDBQT file contains at least one ATOM or HETATM line."""
        try:
            with open(pdbqt_path, 'r') as f:
                for line in f:
                    if line.startswith(('ATOM  ', 'HETATM')):
                        return True
        except OSError:
            return False
        return False
