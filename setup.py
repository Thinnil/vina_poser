from setuptools import setup, find_packages

setup(
    name='vina_poser',
    version='0.1.0',
    description=(
        'Automated molecular docking screening with AutoDock Vina '
        'and pose selection/analysis'
    ),
    packages=find_packages(),
    python_requires='>=3.6',
    entry_points={
        'console_scripts': [
            'vina_poser=vina_poser.cli:run',
        ],
    },
    install_requires=[
        'pandas==1.1.5; python_version < "3.7"',
        'pandas==2.3.3; python_version >= "3.7"',
    ],
)
