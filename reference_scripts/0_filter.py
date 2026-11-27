import pandas as pd

def filter_poses(poses):
    df = pd.DataFrame(poses, columns=['Pose', 'Score', 'Distance'])
    df['Score'] = df['Score'].astype(float)
    df['Distance'] = df['Distance'].astype(float)
    df = df.sort_values(by=['Score', 'Distance'], ascending=[False, True])
    return df.to_dict(orient='records')