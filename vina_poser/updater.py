import os
import subprocess


class Updater:
    """Updates vina_poser from its git repository."""

    def update_self(self, repo_path=None):
        """Locate the git repository root and pull updates safely."""
        start_dir = repo_path or os.path.dirname(os.path.abspath(__file__))

        try:
            top_proc = subprocess.run(
                ['git', '-C', start_dir, 'rev-parse', '--show-toplevel'],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
            repo_root = top_proc.stdout.strip()
        except FileNotFoundError:
            msg = 'git executable not found. Please install git to update vina_poser.'
            print(msg)
            return False, msg
        except subprocess.CalledProcessError as exc:
            err = (exc.stderr or exc.stdout or str(exc)).strip()
            msg = 'Not a git repository or unable to locate repo root: {0}'.format(err)
            print(msg)
            return False, msg

        try:
            pull_proc = subprocess.run(
                ['git', '-C', repo_root, 'pull'],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
            out = (pull_proc.stdout or 'Already up to date.').strip()
            print(out)
            return True, out
        except (FileNotFoundError, OSError, subprocess.CalledProcessError) as exc:
            err = getattr(exc, 'stderr', None) or str(exc)
            msg = 'Failed to update vina_poser: {0}'.format(err.strip())
            print(msg)
            return False, msg
