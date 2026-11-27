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

        receptor_files = []
        ligand_files = []

        with os.scandir(directory) as entries:
            for entry in entries:
                if not entry.is_file():
                    continue

                name = entry.name
                lower_name = name.lower()
                if lower_name.endswith('_out.pdbqt'):
                    continue

                _, ext = os.path.splitext(lower_name)
                if ext in self.RECEPTOR_EXTENSIONS:
                    receptor_files.append(name)
                if ext in self.LIGAND_EXTENSIONS and lower_name not in excluded:
                    ligand_files.append(name)

        receptor_files.sort()
        ligand_files.sort()
        return receptor_files, ligand_files

    def detect_output_files(self, directory='.'):
        """Return sorted list of docking output files (*_out.pdbqt) in directory."""
        if not os.path.isdir(directory):
            return []

        outputs = []
        with os.scandir(directory) as entries:
            for entry in entries:
                if entry.is_file() and entry.name.lower().endswith('_out.pdbqt'):
                    outputs.append(entry.name)
        outputs.sort()
        return outputs
