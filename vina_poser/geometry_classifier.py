from collections import deque
import csv
import math
import os
import re
import shutil
import subprocess

BRANCH_THRESHOLD = 3


def sub_vec(v1, v2):
    return (v1[0] - v2[0], v1[1] - v2[1], v1[2] - v2[2])


def add_vec(v1, v2):
    return (v1[0] + v2[0], v1[1] + v2[1], v1[2] + v2[2])


def mul_vec(v, s):
    return (v[0] * s, v[1] * s, v[2] * s)


def dot_product(v1, v2):
    return v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2]


def magnitude(v):
    return math.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)


def project_point_on_line(point, line_start, line_end):
    line_vec = sub_vec(line_end, line_start)
    point_vec = sub_vec(point, line_start)
    line_len_sq = dot_product(line_vec, line_vec)
    if line_len_sq == 0:
        return line_start
    t = dot_product(point_vec, line_vec) / line_len_sq
    return add_vec(line_start, mul_vec(line_vec, t))


def get_perpendicular_vector(point, line_start, line_end):
    proj = project_point_on_line(point, line_start, line_end)
    return sub_vec(point, proj)


def calculate_angle(v1, v2):
    dot = dot_product(v1, v2)
    m1 = magnitude(v1)
    m2 = magnitude(v2)
    if m1 == 0 or m2 == 0:
        return 0.0
    val = dot / (m1 * m2)
    val = max(min(val, 1.0), -1.0)
    return math.degrees(math.acos(val))


def get_mean_vector(vectors):
    if not vectors:
        return (0.0, 0.0, 0.0)
    sx = sum(v[0] for v in vectors)
    sy = sum(v[1] for v in vectors)
    sz = sum(v[2] for v in vectors)
    n = len(vectors)
    return (sx / n, sy / n, sz / n)


def parse_mol2_data(filepath):
    """Parse atoms, atom names, file IDs, and bond adjacency list from a MOL2 file."""
    atoms = []
    atom_infos = []
    real_ids = []
    adj_list = {}
    id_to_idx = {}
    section = None

    with open(filepath, 'r', encoding='utf-8', errors='replace') as f:
        for raw in f:
            line = raw.strip()
            if line.startswith('@<TRIPOS>'):
                section = line
                continue
            if section == '@<TRIPOS>ATOM':
                parts = line.split()
                if len(parts) >= 5:
                    try:
                        file_id = parts[0]
                        name = parts[1]
                        x, y, z = float(parts[2]), float(parts[3]), float(parts[4])
                    except ValueError:
                        continue
                    idx = len(atoms)
                    atoms.append((x, y, z))
                    atom_infos.append(name)
                    real_ids.append(file_id)
                    id_to_idx[file_id] = idx
                    adj_list[idx] = []
            elif section == '@<TRIPOS>BOND':
                parts = line.split()
                if len(parts) >= 3:
                    origin_id = parts[1]
                    target_id = parts[2]
                    if origin_id in id_to_idx and target_id in id_to_idx:
                        u = id_to_idx[origin_id]
                        v = id_to_idx[target_id]
                        adj_list[u].append(v)
                        adj_list[v].append(u)

    return atoms, atom_infos, real_ids, adj_list


def bfs_distance_map(start_node, adj_list, num_atoms):
    distances = [-1] * num_atoms
    distances[start_node] = 0
    queue = deque([start_node])
    while queue:
        u = queue.popleft()
        for v in adj_list[u]:
            if distances[v] == -1:
                distances[v] = distances[u] + 1
                queue.append(v)
    return distances


def find_topological_spine(adj_list, atom_infos):
    num_atoms = len(atom_infos)
    heavy_indices = [i for i, name in enumerate(atom_infos) if not name.upper().startswith('H')]
    if not heavy_indices:
        return 0, 0

    start_node = heavy_indices[0]
    dists = bfs_distance_map(start_node, adj_list, num_atoms)
    max_d = -1
    u = start_node
    for idx in heavy_indices:
        if dists[idx] > max_d:
            max_d, u = dists[idx], idx

    dists_u = bfs_distance_map(u, adj_list, num_atoms)
    max_d_final = -1
    v = u
    for idx in heavy_indices:
        if dists_u[idx] > max_d_final:
            max_d_final, v = dists_u[idx], idx
    return u, v


def find_topological_wing_symmetric(adj_list, atom_infos, idx_a, idx_b):
    num_atoms = len(atom_infos)
    dist_from_a = bfs_distance_map(idx_a, adj_list, num_atoms)
    dist_from_b = bfs_distance_map(idx_b, adj_list, num_atoms)

    if dist_from_a[idx_b] == -1:
        return idx_a, 0
    spine_length = dist_from_a[idx_b]

    backbone_nodes = []
    for i in range(num_atoms):
        if dist_from_a[i] != -1 and dist_from_b[i] != -1:
            if dist_from_a[i] + dist_from_b[i] == spine_length:
                backbone_nodes.append(i)

    branch_distances = [-1] * num_atoms
    queue = deque()
    for node in backbone_nodes:
        branch_distances[node] = 0
        queue.append(node)

    heavy_set = set(i for i, name in enumerate(atom_infos) if not name.upper().startswith('H'))
    max_branch_depth = 0
    idx_c = backbone_nodes[0] if backbone_nodes else idx_a
    while queue:
        u = queue.popleft()
        if u in heavy_set and branch_distances[u] > max_branch_depth:
            max_branch_depth = branch_distances[u]
            idx_c = u
        for v in adj_list[u]:
            if branch_distances[v] == -1:
                branch_distances[v] = branch_distances[u] + 1
                queue.append(v)
    return idx_c, max_branch_depth


def split_pdbqt_to_mol2(output_files, mol2_dir):
    """Split *_out.pdbqt files into per-pose MOL2 files inside mol2_dir."""
    os.makedirs(mol2_dir, exist_ok=True)
    generated = []
    for pdbqt_path in output_files:
        base = os.path.basename(pdbqt_path)
        lig_name = re.sub(r'_out\.pdbqt$', '', base, flags=re.IGNORECASE)
        out_pattern = os.path.join(mol2_dir, '{0}_pose_.mol2'.format(lig_name))
        cmd = ['obabel', '-ipdbqt', pdbqt_path, '-omol2', '-O', out_pattern, '-m']
        try:
            subprocess.run(
                cmd,
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
        except (FileNotFoundError, OSError, subprocess.CalledProcessError):
            continue

        prefix = '{0}_pose_'.format(lig_name)
        for entry in sorted(os.listdir(mol2_dir)):
            if entry.startswith(prefix) and entry.lower().endswith('.mol2'):
                generated.append(os.path.join(mol2_dir, entry))
    return generated


def _ligand_name_from_mol2(filename):
    base = os.path.splitext(filename)[0]
    if '_pose' in base:
        return base.split('_pose')[0]
    return base


def _pose_number_from_mol2(filename):
    match = re.search(r'_pose_?(\d+)', os.path.splitext(filename)[0])
    return int(match.group(1)) if match else 1


def _extract_scores_by_ligand(output_files):
    """Return {ligand_name: {model_num: score}} from *_out.pdbqt files."""
    scores = {}
    score_re = re.compile(r'REMARK VINA RESULT:\s+([-\d\.]+)')
    for path in output_files:
        base = os.path.basename(path)
        lig_name = re.sub(r'_out\.pdbqt$', '', base, flags=re.IGNORECASE)
        lig_scores = {}
        model_num = 1
        with open(path, 'r', encoding='utf-8', errors='replace') as f:
            for line in f:
                stripped = line.strip()
                if stripped.startswith('MODEL'):
                    parts = stripped.split()
                    if len(parts) > 1:
                        try:
                            model_num = int(parts[1])
                        except ValueError:
                            pass
                elif 'REMARK VINA RESULT:' in stripped:
                    m = score_re.search(stripped)
                    if m:
                        try:
                            lig_scores[model_num] = float(m.group(1))
                        except ValueError:
                            pass
                    model_num += 1
        scores[lig_name] = lig_scores
    return scores


def classify_and_select_poses(output_files, base_dir='poses', branch_threshold=BRANCH_THRESHOLD):
    """Run topological Spine/Wing classification and select best poses per orientation cluster.

    Generates:
      - <base_dir>/pose_class.csv
      - <base_dir>/geom_summary.csv
      - <base_dir>/geom_definition.txt
      - <base_dir>/best_poses.csv
    """
    mol2_dir = os.path.join(base_dir, 'poses_mol2')
    best_poses_dir = os.path.join(base_dir, 'best_poses')
    os.makedirs(mol2_dir, exist_ok=True)
    os.makedirs(best_poses_dir, exist_ok=True)
    split_pdbqt_to_mol2(output_files, mol2_dir)

    mol2_files = sorted(
        os.path.join(mol2_dir, f)
        for f in os.listdir(mol2_dir)
        if f.lower().endswith('.mol2')
    )
    if not mol2_files:
        return None

    scores_map = _extract_scores_by_ligand(output_files)
    ligand_groups = {}
    for fpath in mol2_files:
        lig = _ligand_name_from_mol2(os.path.basename(fpath))
        ligand_groups.setdefault(lig, []).append(fpath)

    class_rows = []
    summary_rows = []
    geom_lines = []
    best_rows = []

    for lig_name, file_list in sorted(ligand_groups.items()):
        file_list.sort(key=lambda p: _pose_number_from_mol2(os.path.basename(p)))
        ref_file = file_list[0]
        atoms_ref, infos, ids, adj_list = parse_mol2_data(ref_file)
        if not adj_list:
            continue

        idx_a, idx_b = find_topological_spine(adj_list, infos)
        idx_c, branch_depth = find_topological_wing_symmetric(adj_list, infos, idx_a, idx_b)
        is_propeller = branch_depth > branch_threshold
        geom_type = 'Propeller' if is_propeller else 'Rod'

        lig_scores = scores_map.get(lig_name, {})
        best_vina = min(lig_scores.values()) if lig_scores else None
        best_vina_str = '{0:.1f}'.format(best_vina) if best_vina is not None else 'N/A'

        summary_rows.append({
            'Ligand': lig_name,
            'Geometry_Type': geom_type,
            'Best_Vina_Score': best_vina_str,
        })

        geom_lines.append(
            'Ligand: {0}\n'
            '  Type: {1} (Max Branch Depth: {2} bonds)\n'
            '  Best Score: {3} kcal/mol\n'
            '  Spine Atoms: {4}({5}) <-> {6}({7})\n'
            '  Wing Atom:   {8}({9})\n'
            '--------------------------------------------------\n'.format(
                lig_name,
                geom_type,
                branch_depth,
                best_vina_str,
                infos[idx_a],
                ids[idx_a],
                infos[idx_b],
                ids[idx_b],
                infos[idx_c],
                ids[idx_c],
            )
        )

        ref_spine_vec = sub_vec(atoms_ref[idx_b], atoms_ref[idx_a])
        ref_wing_vec = (0.0, 0.0, 0.0)
        if is_propeller:
            ref_wing_vec = get_perpendicular_vector(
                atoms_ref[idx_c], atoms_ref[idx_a], atoms_ref[idx_b]
            )

        clusters = {}
        for fpath in file_list:
            atoms_curr, _, _, _ = parse_mol2_data(fpath)
            if len(atoms_curr) <= max(idx_a, idx_b, idx_c):
                continue

            curr_spine = sub_vec(atoms_curr[idx_b], atoms_curr[idx_a])
            spine_dot = dot_product(curr_spine, ref_spine_vec)
            spine_cat = 'nat_sense' if spine_dot >= 0 else 'flip_sense'

            wing_cat = 'N/A'
            wing_dot = 0.0
            curr_wing = (0.0, 0.0, 0.0)
            if is_propeller:
                curr_wing = get_perpendicular_vector(
                    atoms_curr[idx_c], atoms_curr[idx_a], atoms_curr[idx_b]
                )
                wing_dot = dot_product(curr_wing, ref_wing_vec)
                wing_cat = 'Heads' if wing_dot >= 0 else 'Tails'

            pose_num = _pose_number_from_mol2(os.path.basename(fpath))
            vina_score = lig_scores.get(pose_num)
            class_rows.append({
                'Filename': os.path.basename(fpath),
                'Ligand': lig_name,
                'Geometry_Type': geom_type,
                'Spine_Category': spine_cat,
                'Wing_Category': wing_cat,
                'Spine_Dot': '{0:.4f}'.format(spine_dot),
                'Wing_Dot': '{0:.4f}'.format(wing_dot),
                'Vina_Score': '{0:.2f}'.format(vina_score) if vina_score is not None else 'N/A',
            })

            cat_key = spine_cat if geom_type == 'Rod' else '{0}_{1}'.format(spine_cat, wing_cat)
            clusters.setdefault(cat_key, []).append({
                'file': fpath,
                's_cat': spine_cat,
                'w_cat': wing_cat,
                'v_spine': curr_spine,
                'v_wing': curr_wing,
                'vina_score': vina_score,
            })

        for _, pose_vectors in sorted(clusters.items()):
            mean_spine = get_mean_vector([p['v_spine'] for p in pose_vectors])
            mean_wing = get_mean_vector([p['v_wing'] for p in pose_vectors])
            best_angle = 9999.0
            best_item = None
            for p in pose_vectors:
                dev_spine = calculate_angle(p['v_spine'], mean_spine)
                dev_wing = calculate_angle(p['v_wing'], mean_wing) if is_propeller else 0.0
                if (dev_spine + dev_wing) < best_angle:
                    best_angle = dev_spine + dev_wing
                    best_item = p
            if best_item is not None:
                sense_tag = 'NS' if best_item['s_cat'] == 'nat_sense' else 'FS'
                if is_propeller and best_item['w_cat'] != 'N/A':
                    exported_name = '{0}_{1}_{2}.mol2'.format(
                        lig_name, sense_tag, best_item['w_cat']
                    )
                else:
                    exported_name = '{0}_{1}.mol2'.format(lig_name, sense_tag)
                exported_path = os.path.join(best_poses_dir, exported_name)
                shutil.copy2(best_item['file'], exported_path)

                best_rows.append({
                    'Ligand': lig_name,
                    'Spine_Category': best_item['s_cat'],
                    'Wing_Category': best_item['w_cat'],
                    'Best_File': os.path.basename(best_item['file']),
                    'Exported_File': exported_name,
                    'Angular_Deviation': '{0:.4f}'.format(best_angle),
                    'Vina_Score': (
                        '{0:.2f}'.format(best_item['vina_score'])
                        if best_item['vina_score'] is not None
                        else 'N/A'
                    ),
                    'Original_Path': best_item['file'],
                    'Exported_Path': exported_path,
                })

    pose_class_csv = os.path.join(base_dir, 'pose_class.csv')
    geom_summary_csv = os.path.join(base_dir, 'geom_summary.csv')
    geom_log_path = os.path.join(base_dir, 'geom_definition.txt')
    best_poses_csv = os.path.join(base_dir, 'best_poses.csv')

    _write_csv(
        pose_class_csv,
        ['Filename', 'Ligand', 'Geometry_Type', 'Spine_Category',
         'Wing_Category', 'Spine_Dot', 'Wing_Dot', 'Vina_Score'],
        class_rows,
    )
    _write_csv(geom_summary_csv, ['Ligand', 'Geometry_Type', 'Best_Vina_Score'], summary_rows)
    with open(geom_log_path, 'w') as f:
        f.writelines(geom_lines)
    _write_csv(
        best_poses_csv,
        ['Ligand', 'Spine_Category', 'Wing_Category', 'Best_File',
         'Exported_File', 'Angular_Deviation', 'Vina_Score',
         'Original_Path', 'Exported_Path'],
        best_rows,
    )

    return {
        'pose_class_csv': pose_class_csv,
        'geom_summary_csv': geom_summary_csv,
        'geom_definition': geom_log_path,
        'best_poses_csv': best_poses_csv,
        'best_poses_dir': best_poses_dir,
        'num_classified': len(class_rows),
        'num_best_poses': len(best_rows),
    }


def _write_csv(path, fieldnames, rows):
    with open(path, 'w', newline='') as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def organize_ligand_files(directory='.', ligand_names=None):
    """Organize each ligand's files into a dedicated subdirectory <directory>/<ligand_name>/."""
    if ligand_names is None:
        ligand_names = set()
        for entry in os.listdir(directory):
            if entry.lower().endswith('_out.pdbqt'):
                ligand_names.add(re.sub(r'_out\.pdbqt$', '', entry, flags=re.IGNORECASE))

    moved = {}
    ligand_exts = ('.smi', '.sdf', '.mol2', '.pdbqt')
    for lig in sorted(ligand_names):
        lig_dir = os.path.join(directory, lig)
        os.makedirs(lig_dir, exist_ok=True)
        moved[lig] = []
        for entry in sorted(os.listdir(directory)):
            src = os.path.join(directory, entry)
            if not os.path.isfile(src):
                continue
            lower = entry.lower()
            is_lig_file = (
                lower == '{0}_out.pdbqt'.format(lig.lower())
                or any(lower == '{0}{1}'.format(lig.lower(), ext) for ext in ligand_exts)
            )
            if is_lig_file:
                dst = os.path.join(lig_dir, entry)
                shutil.move(src, dst)
                moved[lig].append(dst)
    return moved
