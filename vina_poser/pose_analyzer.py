import pandas as pd

class PoseData:
    def __init__(self, poses):
        self.poses = poses

class PoseAnalyzer:
    def analyze_poses(self, pose_data):
        poses = pose_data.poses
        pose_data = []
        for pose in poses:
            if 'REMARK' in pose:
                pose_data.append(pose.split())
        df = pd.DataFrame(pose_data, columns=['Pose', 'Score', 'Distance'])
        df['Score'] = df['Score'].astype(float)
        df['Distance'] = df['Distance'].astype(float)
        df = df.sort_values(by=['Score', 'Distance'], ascending=[False, True])
        return PoseData(df.to_dict(orient='records'))