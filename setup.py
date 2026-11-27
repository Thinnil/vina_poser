from setuptools import setup, find_packages

setup(
    name='vina_poser',
    version='0.1.0',
    packages=find_packages(),
    entry_points={
        'console_scripts': [
            'vina_poser=vina_poser.cli:run',
        ],
    },
    install_requires=[
        'pandas',
        'subprocess32'
    ],
)