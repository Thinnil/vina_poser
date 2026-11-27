import math
import os
import pandas as pd


class PoseData:
    """Container for analyzed pose records."""

    def __init__(self, poses, dataframe=None):
        self.poses = poses
        self.dataframe = dataframe


def euclidean_distance(point_a, point_b):
    """Compute 3D Euclidean distance between two (x, y, z) points."""
    return math.sqrt(
        (point_a[0] - point_b[0]) ** 2
        + (point_a[1] - point_b[1]) ** 2
        + (point_a[2] - point_b[2]) ** 2
    )


def classify_pose(score, distance=None, high_cutoff=-7.0, moderate_cutoff=-5.0, max_distance=None):
    """Classify a Vina docking pose by binding affinity (kcal/mol) and optional distance.

    More negative Vina scores indicate stronger binding:
      - High: score <= high_cutoff (and distance <= max_distance if provided)
      - Moderate: high_cutoff < score <= moderate_cutoff
      - Low: score > moderate_cutoff (or distance > max_distance if provided)
    """
    if max_distance is not None and distance is not None and distance > max_distance:
        return 'Low'
    if score <= high_cutoff:
        return 'High'
    if score <= moderate_cutoff:
        return 'Moderate'
    return 'Low'


def parse_pdbqt_poses(pdbqt_file, ref_point=(0.0, 0.0, 0.0)):
    """Parse MODEL/ENDMDL blocks, REMARK VINA RESULT scores, and ATOM/HETATM coords."""
    if not os.path.isfile(pdbqt_file):
        raise FileNotFoundError('Docking output file not found: {0}'.format(pdbqt_file))

    basename = os.path.basename(pdbqt_file)
    models = []
    current_model_num = None
    current_score = None
    sum_x = sum_y = sum_z = 0.0
    atom_count = 0
    in_model = False

    def _finalize_model(model_num, score, sx, sy, sz, count):
        if score is None and count == 0:
            return None
        if count > 0:
            dist = euclidean_distance((sx / count, sy / count, sz / count), ref_point)
        else:
            dist = 0.0
        m_num = model_num if model_num is not None else 1
        return {
            'File': basename,
            'Model': m_num,
            'Pose': '{0}_model_{1}'.format(basename, m_num),
            'Score': float(score) if score is not None else 0.0,
            'Distance': round(dist, 4),
        }

    with open(pdbqt_file, 'r', encoding='utf-8', errors='replace') as f:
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
                sum_x += x
                sum_y += y
                sum_z += z
                atom_count += 1
                continue

            stripped = line.strip()
            if stripped.startswith('MODEL'):
                in_model = True
                parts = stripped.split()
                try:
                    current_model_num = int(parts[1]) if len(parts) > 1 else len(models) + 1
                except ValueError:
                    current_model_num = len(models) + 1
                current_score = None
                sum_x = sum_y = sum_z = 0.0
                atom_count = 0
            elif stripped.startswith('ENDMDL'):
                record = _finalize_model(
                    current_model_num, current_score, sum_x, sum_y, sum_z, atom_count
                )
                if record is not None:
                    models.append(record)
                in_model = False
                current_model_num = None
                current_score = None
                sum_x = sum_y = sum_z = 0.0
                atom_count = 0
            elif stripped.startswith('REMARK VINA RESULT:'):
                after = stripped.split('REMARK VINA RESULT:', 1)[1].strip()
                parts = after.split()
                if parts:
                    try:
                        current_score = float(parts[0])
                    except ValueError:
                        pass

    if in_model or current_score is not None or atom_count > 0:
        record = _finalize_model(
            current_model_num or 1, current_score, sum_x, sum_y, sum_z, atom_count
        )
        if record is not None:
            models.append(record)

    return models


def _classify_dataframe(df, high_cutoff, moderate_cutoff, max_distance):
    """Vectorized classification of pose scores and distances."""
    scores = df['Score']
    cond_high = scores <= high_cutoff
    cond_mod = (~cond_high) & (scores <= moderate_cutoff)
    if max_distance is not None:
        within_dist = df['Distance'].isna() | (df['Distance'] <= max_distance)
        cond_high = cond_high & within_dist
        cond_mod = cond_mod & within_dist
    result = pd.Series('Low', index=df.index, dtype=object)
    result.loc[cond_mod] = 'Moderate'
    result.loc[cond_high] = 'High'
    return result


class PoseAnalyzer:
    """Analyzes docking poses, computes Euclidean distances, classifies, and exports CSV."""

    def _finalize_dataframe(self, df, output_csv, high_cutoff, moderate_cutoff, max_distance):
        """Classify, sort, optionally export CSV, and return PoseData."""
        if not df.empty:
            df['Score'] = df['Score'].astype(float)
            df['Distance'] = df['Distance'].astype(float)
            df['Classification'] = _classify_dataframe(
                df, high_cutoff, moderate_cutoff, max_distance
            )
            df = df.sort_values(
                by=['Score', 'Distance'], ascending=[True, True]
            ).reset_index(drop=True)

        if output_csv:
            df.to_csv(output_csv, index=False)

        return PoseData(df.to_dict(orient='records'), dataframe=df)

    def analyze_files(
        self,
        output_files,
        ref_point=(0.0, 0.0, 0.0),
        output_csv='pose_analysis.csv',
        high_cutoff=-7.0,
        moderate_cutoff=-5.0,
        max_distance=None,
    ):
        """Parse *_out.pdbqt files, compute distances/classifications, sort, and export CSV."""
        all_records = []
        for path in output_files:
            all_records.extend(parse_pdbqt_poses(path, ref_point=ref_point))

        if not all_records:
            df = pd.DataFrame(
                columns=['File', 'Model', 'Pose', 'Score', 'Distance', 'Classification']
            )
        else:
            df = pd.DataFrame(all_records)

        return self._finalize_dataframe(df, output_csv, high_cutoff, moderate_cutoff, max_distance)

    def analyze_poses(
        self,
        pose_data,
        ref_point=(0.0, 0.0, 0.0),
        output_csv=None,
        high_cutoff=-7.0,
        moderate_cutoff=-5.0,
        max_distance=None,
    ):
        """Analyze poses from PoseData (output_files or raw pose records)."""
        output_files = getattr(pose_data, 'output_files', None)
        if output_files:
            return self.analyze_files(
                output_files,
                ref_point=ref_point,
                output_csv=output_csv,
                high_cutoff=high_cutoff,
                moderate_cutoff=moderate_cutoff,
                max_distance=max_distance,
            )

        raw_poses = getattr(pose_data, 'poses', pose_data)
        if not raw_poses:
            df = pd.DataFrame(columns=['Pose', 'Score', 'Distance', 'Classification'])
        else:
            df = pd.DataFrame(raw_poses, columns=['Pose', 'Score', 'Distance'])

        return self._finalize_dataframe(df, output_csv, high_cutoff, moderate_cutoff, max_distance)
