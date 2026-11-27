import subprocess
import sys

class EnvironmentInfo:
    def __init__(self, tools):
        self.tools = tools

class EnvironmentChecker:
    def check_dependencies(self):
        tools = {
            'autodock_vina': self._check_autodock_vina(),
            'openbabel': self._check_openbabel(),
            'rdkit': self._check_rdkit()
        }
        return EnvironmentInfo(tools)

    def _check_autodock_vina(self):
        try:
            subprocess.run(['vina', '--version'], check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            return True
        except subprocess.CalledProcessError:
            return False

    def _check_openbabel(self):
        try:
            subprocess.run(['obabel', '--version'], check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            return True
        except subprocess.CalledProcessError:
            return False

    def _check_rdkit(self):
        try:
            import rdkit
            return True
        except ImportError:
            return False