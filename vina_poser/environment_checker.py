import os
import re
import shutil
import subprocess
import sys


class EnvironmentInfo:
    """Holds dependency check results for vina_poser."""

    def __init__(self, tools, details=None):
        self.tools = tools
        self.details = details or {}

    def format_table(self):
        """Return a formatted status table of all checked dependencies."""
        lines = [
            '+------------------+------------+------------------------------------------+',
            '| Dependency       | Status     | Details / Path                           |',
            '+------------------+------------+------------------------------------------+',
        ]
        for name, available in self.tools.items():
            status = 'OK' if available else 'MISSING'
            info = self.details.get(name, {})
            detail_str = info.get('detail', '')
            if len(detail_str) > 40:
                detail_str = detail_str[:37] + '...'
            lines.append('| {0:<16} | {1:<10} | {2:<40} |'.format(name, status, detail_str))
        lines.append('+------------------+------------+------------------------------------------+')
        return '\n'.join(lines)


class EnvironmentChecker:
    """Checks required and optional tools and Python packages in user-space."""

    _PANDAS_SPEC = 'pandas==1.1.5' if sys.version_info < (3, 7) else 'pandas==2.3.3'

    USER_BIN_DIRS = [
        os.path.expanduser('~/.local/bin'),
        os.path.expanduser('~/bin'),
        os.path.dirname(sys.executable),
    ]

    INSTALL_INSTRUCTIONS = {
        'autodock_vina': (
            'Install AutoDock Vina in user-space (no sudo): '
            'conda install -c conda-forge autodock-vina=1.2.5, or download the '
            'binary from https://github.com/ccsb-scripps/AutoDock-Vina/releases '
            'and place it in ~/.local/bin/vina'
        ),
        'openbabel': (
            'Install Open Babel in user-space (no sudo): '
            'conda install -c conda-forge openbabel=3.1.1'
        ),
        'nvidia_smi': (
            'NVIDIA GPU driver / nvidia-smi not detected (optional, CPU docking still works).'
        ),
        'git': (
            'Install git via your package manager or conda: '
            'conda install -c conda-forge git=2.47.1'
        ),
        'rdkit': (
            'Install via pip in user-space: {0} -m pip install --user rdkit==2024.9.6'.format(
                sys.executable
            )
        ),
        'pandas': (
            'Install via pip in user-space: {0} -m pip install --user {1}'.format(
                sys.executable, _PANDAS_SPEC
            )
        ),
    }

    def check_dependencies(self):
        """Check all external binaries and Python dependencies safely."""
        checks = [
            ('autodock_vina', self._check_binary('vina', ['--version'])),
            ('openbabel', self._check_binary('obabel', ['-V'])),
            (
                'nvidia_smi',
                self._check_binary(
                    'nvidia-smi', ['--query-gpu=name', '--format=csv,noheader']
                ),
            ),
            ('git', self._check_binary('git', ['--version'])),
            ('rdkit', self._check_python_package('rdkit')),
            ('pandas', self._check_python_package('pandas')),
        ]
        tools = {}
        details = {}
        for name, (ok, detail) in checks:
            tools[name] = ok
            details[name] = {'available': ok, 'detail': detail}
        return EnvironmentInfo(tools, details)

    def print_status_table(self, env_info=None):
        """Print the formatted dependency status table."""
        if env_info is None:
            env_info = self.check_dependencies()
        print(env_info.format_table())
        return env_info

    def get_missing_instructions(self, env_info):
        """Return a dict of installation instructions for missing dependencies."""
        missing = {}
        for name, available in env_info.tools.items():
            if not available:
                missing[name] = self.INSTALL_INSTRUCTIONS.get(
                    name, 'Please install {0} in user-space.'.format(name)
                )
        return missing

    def install_python_package_user(self, package_name):
        """Install a Python package into user-space via pip --user (no sudo)."""
        if not re.match(r'^[A-Za-z0-9][A-Za-z0-9_.\-]*(==[A-Za-z0-9_.\-]+)?$', str(package_name)):
            return False, 'Invalid package specification: {0}'.format(package_name)
        cmd = [sys.executable, '-m', 'pip', 'install', '--user', package_name]
        try:
            proc = subprocess.run(
                cmd,
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
            return True, proc.stdout.strip()
        except (FileNotFoundError, OSError, subprocess.CalledProcessError) as exc:
            return False, str(exc)

    def prompt_and_install_missing(self, env_info=None, input_func=input):
        """Interactively offer user-space installation for missing dependencies."""
        if env_info is None:
            env_info = self.check_dependencies()
        missing = self.get_missing_instructions(env_info)
        if not missing:
            print('All dependencies are available.')
            return env_info

        pip_packages = {'pandas': self._PANDAS_SPEC, 'rdkit': 'rdkit==2024.9.6'}
        for name, instruction in missing.items():
            print('\n[MISSING] {0}: {1}'.format(name, instruction))
            if name in pip_packages:
                ans = input_func(
                    'Attempt user-space pip install for {0}? [y/N]: '.format(name)
                ).strip().lower()
                if ans in ('y', 'yes'):
                    ok, msg = self.install_python_package_user(pip_packages[name])
                    if ok:
                        print('Successfully installed {0}.'.format(name))
                    else:
                        print('Failed to install {0}: {1}'.format(name, msg))
        return self.check_dependencies()

    def _find_executable(self, binary_name):
        """Locate binary using PATH and common user-space bin directories."""
        found = shutil.which(binary_name)
        if found:
            return found

        extensions = ['']
        if os.name == 'nt' and not binary_name.lower().endswith('.exe'):
            extensions.append('.exe')

        for directory in self.USER_BIN_DIRS:
            if not directory or not os.path.isdir(directory):
                continue
            for ext in extensions:
                candidate = os.path.join(directory, binary_name + ext)
                if os.path.isfile(candidate) and os.access(candidate, os.X_OK):
                    return candidate
        return None

    def _check_binary(self, binary_name, version_args):
        """Safely check if an external binary is present and runnable."""
        exe_path = self._find_executable(binary_name)
        if not exe_path:
            return False, 'Not found in PATH or ~/.local/bin'

        try:
            proc = subprocess.run(
                [exe_path] + list(version_args),
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
            output = (proc.stdout or proc.stderr or '').strip().splitlines()
            first_line = output[0] if output else exe_path
            return True, first_line
        except (FileNotFoundError, OSError, subprocess.CalledProcessError) as exc:
            return False, 'Error: {0}'.format(exc)

    def _check_python_package(self, module_name):
        """Safely check if a Python package is importable."""
        try:
            mod = __import__(module_name)
            version = getattr(mod, '__version__', 'installed')
            return True, 'version {0}'.format(version)
        except ImportError:
            return False, 'Not installed'
