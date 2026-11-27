import os
import subprocess


class DockingParameters:
    """Parameters for an AutoDock Vina docking run."""

    def __init__(
        self,
        exhaustiveness=8,
        num_modes=10,
        energy_range=3.0,
        threads=4,
        center_x=0.0,
        center_y=0.0,
        center_z=0.0,
        size_x=20.0,
        size_y=20.0,
        size_z=20.0,
    ):
        self.exhaustiveness = exhaustiveness
        self.num_modes = num_modes
        self.energy_range = energy_range
        self.threads = threads
        self.center_x = center_x
        self.center_y = center_y
        self.center_z = center_z
        self.size_x = size_x
        self.size_y = size_y
        self.size_z = size_z


class PoseData:
    """Container for docking output files and raw pose records."""

    def __init__(self, poses, output_files=None):
        self.poses = poses
        self.output_files = output_files or []


def _iter_pdb_atoms(filepath):
    """Yield (res_name, chain_id, res_seq, x, y, z) tuples from a PDB/PDBQT file."""
    with open(filepath, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            if line.startswith('ATOM  ') or line.startswith('HETATM'):
                try:
                    x = float(line[30:38].strip())
                    y = float(line[38:46].strip())
                    z = float(line[46:54].strip())
                except ValueError:
                    parts = line.split()
                    if len(parts) < 8:
                        continue
                    try:
                        x = float(parts[-6])
                        y = float(parts[-5])
                        z = float(parts[-4])
                    except ValueError:
                        continue

                res_name = line[17:20].strip() if len(line) >= 20 else ''
                chain_id = line[21:22].strip() if len(line) >= 22 else ''
                res_seq = line[22:26].strip() if len(line) >= 26 else ''
                yield res_name, chain_id, res_seq, x, y, z


def parse_pdb_atoms(filepath):
    """Parse ATOM/HETATM records from a PDB or PDBQT file."""
    return [
        {
            'res_name': res_name,
            'chain_id': chain_id,
            'res_seq': res_seq,
            'x': x,
            'y': y,
            'z': z,
        }
        for res_name, chain_id, res_seq, x, y, z in _iter_pdb_atoms(filepath)
    ]


def compute_residue_center(receptor_file, res_seq, chain_id=None, res_name=None):
    """Compute geometric center (x, y, z) of a specific residue in receptor_file."""
    target_seq = str(res_seq).strip()
    target_chain = str(chain_id).strip() if chain_id is not None else None
    target_res = str(res_name).strip().upper() if res_name is not None else None

    sx = sy = sz = 0.0
    count = 0
    for r_name, c_id, r_seq, x, y, z in _iter_pdb_atoms(receptor_file):
        if r_seq != target_seq:
            continue
        if target_chain is not None and c_id != target_chain:
            continue
        if target_res is not None and r_name.upper() != target_res:
            continue
        sx += x
        sy += y
        sz += z
        count += 1

    if count == 0:
        raise ValueError(
            'Residue {0} not found in {1}'.format(res_seq, receptor_file)
        )

    return sx / count, sy / count, sz / count


def compute_nearest_residue_center(receptor_file, ref_x, ref_y, ref_z):
    """Find the residue nearest to (ref_x, ref_y, ref_z) and return its center and label."""
    atoms = list(_iter_pdb_atoms(receptor_file))
    if not atoms:
        raise ValueError('No ATOM/HETATM coordinates found in {0}'.format(receptor_file))

    best_atom = None
    best_dist_sq = None
    for atom in atoms:
        dx = atom[3] - ref_x
        dy = atom[4] - ref_y
        dz = atom[5] - ref_z
        d_sq = dx * dx + dy * dy + dz * dz
        if best_dist_sq is None or d_sq < best_dist_sq:
            best_dist_sq = d_sq
            best_atom = atom

    res_name, chain_id, res_seq, _, _, _ = best_atom
    target_chain = chain_id if chain_id else None
    target_res = res_name.upper() if res_name else None

    sx = sy = sz = 0.0
    count = 0
    for r_name, c_id, r_seq, x, y, z in atoms:
        if r_seq != res_seq:
            continue
        if target_chain is not None and c_id != target_chain:
            continue
        if target_res is not None and r_name.upper() != target_res:
            continue
        sx += x
        sy += y
        sz += z
        count += 1

    cx, cy, cz = sx / count, sy / count, sz / count
    label = '{0}:{1}:{2}'.format(chain_id or '-', res_name or 'RES', res_seq)
    return cx, cy, cz, label


def compute_blind_box(receptor_file, padding=4.0):
    """Compute a bounding grid box covering the entire receptor plus padding."""
    min_x = max_x = min_y = max_y = min_z = max_z = None
    for _, _, _, x, y, z in _iter_pdb_atoms(receptor_file):
        if min_x is None:
            min_x = max_x = x
            min_y = max_y = y
            min_z = max_z = z
        else:
            if x < min_x:
                min_x = x
            elif x > max_x:
                max_x = x
            if y < min_y:
                min_y = y
            elif y > max_y:
                max_y = y
            if z < min_z:
                min_z = z
            elif z > max_z:
                max_z = z

    if min_x is None:
        raise ValueError('No ATOM/HETATM coordinates found in {0}'.format(receptor_file))

    cx = (min_x + max_x) / 2.0
    cy = (min_y + max_y) / 2.0
    cz = (min_z + max_z) / 2.0

    sx = max((max_x - min_x) + padding, 1.0)
    sy = max((max_y - min_y) + padding, 1.0)
    sz = max((max_z - min_z) + padding, 1.0)

    return cx, cy, cz, sx, sy, sz


class DockingRunner:
    """Executes AutoDock Vina docking runs and captures logs in Python."""

    def run_docking(self, receptor_file, ligand_files, docking_parameters, log_file='docking.log'):
        """Run AutoDock Vina for each ligand and return PoseData with output files."""
        output_files = []
        poses = []
        if not ligand_files:
            return PoseData(poses, output_files=output_files)

        shared_args = [
            '--center_x', str(docking_parameters.center_x),
            '--center_y', str(docking_parameters.center_y),
            '--center_z', str(docking_parameters.center_z),
            '--size_x', str(docking_parameters.size_x),
            '--size_y', str(docking_parameters.size_y),
            '--size_z', str(docking_parameters.size_z),
            '--exhaustiveness', str(docking_parameters.exhaustiveness),
            '--num_modes', str(docking_parameters.num_modes),
            '--energy_range', str(docking_parameters.energy_range),
            '--cpu', str(docking_parameters.threads),
        ]

        with open(log_file, 'a', encoding='utf-8') as log_fh:
            for ligand_file in ligand_files:
                base, _ = os.path.splitext(ligand_file)
                output_file = base + '_out.pdbqt'

                cmd = [
                    'vina',
                    '--receptor', receptor_file,
                    '--ligand', ligand_file,
                    '--out', output_file,
                ] + shared_args

                try:
                    proc = subprocess.run(
                        cmd,
                        check=True,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.PIPE,
                        universal_newlines=True,
                    )
                except FileNotFoundError as exc:
                    raise RuntimeError(
                        'AutoDock Vina (vina) executable not found. Please install Vina.'
                    ) from exc
                except subprocess.CalledProcessError as exc:
                    self._write_log_entry(log_fh, ligand_file, exc.stdout or '', exc.stderr or '')
                    err = (exc.stderr or exc.stdout or str(exc)).strip()
                    raise RuntimeError(
                        'AutoDock Vina failed for {0}: {1}'.format(ligand_file, err)
                    ) from exc

                self._write_log_entry(log_fh, ligand_file, proc.stdout or '', proc.stderr or '')

                if not os.path.isfile(output_file):
                    raise RuntimeError(
                        'AutoDock Vina did not produce expected output file: {0}'.format(output_file)
                    )

                output_files.append(output_file)
                with open(output_file, 'r', encoding='utf-8', errors='replace') as f:
                    for line in f:
                        if 'REMARK VINA RESULT:' in line:
                            poses.append(line.strip())

        return PoseData(poses, output_files=output_files)

    def _write_log(self, log_file, ligand_file, stdout_text, stderr_text):
        """Write captured Vina stdout/stderr to log_file (Vina 1.2+ has no --log)."""
        with open(log_file, 'a', encoding='utf-8') as f:
            self._write_log_entry(f, ligand_file, stdout_text, stderr_text)

    @staticmethod
    def _write_log_entry(log_fh, ligand_file, stdout_text, stderr_text):
        """Write a single Vina run's stdout/stderr to an already-open log file handle."""
        log_fh.write('=== Vina run for {0} ===\n'.format(ligand_file))
        if stdout_text:
            log_fh.write(stdout_text)
            if not stdout_text.endswith('\n'):
                log_fh.write('\n')
        if stderr_text:
            log_fh.write('[stderr]\n')
            log_fh.write(stderr_text)
            if not stderr_text.endswith('\n'):
                log_fh.write('\n')
