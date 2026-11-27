import pandas as pd

def classify_poses(poses):
    df = pd.DataFrame(poses, columns=['Pose', 'Score', 'Distance'])
    df['Score'] = df['Score'].astype(float)
    df['Distance'] = df['Distance'].astype(float)
    df['Classification'] = df['Score'].apply(lambda x: 'High' if x > 0.5 else 'Low')
    return df.to_dict(orient='records')