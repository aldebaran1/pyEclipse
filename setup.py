#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on April 26 2021

@author: Sebastijan Mrak <smrak@bu.edu>
"""

from setuptools import find_packages, setup


setup(name='pyEclipse',
      description='Software framework for computation of solar eclipses on the Earth.',
      author='Sebastijan Mrak',
      url='https://github.com/aldebaran1/pyEclipse.git',
      install_requires=['numpy', 'scipy', 'pyEphem', 'futures3', 'sunpy', 'zeep', 'lxml', 'drms', 'wget'],
      package_dir={'': 'src'},
      packages=find_packages(where='src'),
      package_data={'pyFISM': ['cfg/*.yml', 'config/*.config', 'input/*', 'bin/*.py']},
      extras_require={'fism2': ['netCDF4', 'PyYAML', 'xarray']},
      entry_points={'console_scripts': ['fism-for-eclipse=pyFISM.cli:main']}
)