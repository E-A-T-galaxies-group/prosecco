# Sphinx configuration for the PROSECCO documentation
import os
import sys

# make prosecco importable: prosecco.py at the repository root (or in src/)
sys.path.insert(0, os.path.abspath('..'))
sys.path.insert(0, os.path.abspath('../src'))

project = 'PROSECCO'
author = 'Rafael S. de Souza, Nicholas Schweder-Souza and Pedro dos Santos-Lopes'
copyright = '2026, ' + author

extensions = [
    'sphinx.ext.autodoc',        # API reference from the docstrings
    'sphinx.ext.napoleon',       # numpy-style docstrings
    'sphinx.ext.viewcode',       # links to the source code
    'myst_parser',               # Markdown pages (the README)
]

# the scientific dependencies are not needed to build the docs: they are replaced by
# placeholders, so the build is fast and does not fail if one of them cannot be installed
autodoc_mock_imports = ['numpy', 'pandas', 'sklearn', 'scipy', 'matplotlib',
                        'pymatchit', 'umap', 'missforest']

autodoc_member_order = 'bysource'
napoleon_numpy_docstring = True
napoleon_google_docstring = False

source_suffix = {'.rst': 'restructuredtext', '.md': 'markdown'}
myst_heading_anchors = 3

html_theme = 'sphinx_rtd_theme'
html_title = 'PROSECCO'
