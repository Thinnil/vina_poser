import subprocess
import os

class Updater:
    def update_self(self):
        current_dir = os.path.dirname(os.path.abspath(__file__))
        repo_url = 'https://github.com/Thinnil/vina_poser.git'
        subprocess.run(['git', '-C', current_dir, 'pull', repo_url])