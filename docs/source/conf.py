# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'SCRIMP'
copyright = '2015-2026 ISAE-SUPAERO'
author = 'Giuseppe Ferraro, Michel Fournié, Ghislain Haine'
release = '1.3.2'
version = '1.3.2'

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

import sys, os
sys.path.append(os.path.dirname(__file__))
sys.path.append('..')
sys.path.append(os.path.join('..','..'))
sys.path.append(os.path.join('..','scrimp'))
sys.path.append(os.path.join('..','scrimp','utils'))
sys.path.append(os.path.join('..','scrimp','examples'))

import sphinx_rtd_theme

extensions = [
    'sphinx.ext.duration',
    'sphinx.ext.doctest',
    'sphinx.ext.autodoc',
    'sphinx.ext.mathjax',
    'sphinx_rtd_theme',
]

templates_path = ['_templates']
exclude_patterns = []

autodoc_mock_imports = [
    'gmsh',
    'getfem',
    'matplotlib',
    'numpy',
    'scipy',
    'petsc4py',
    'slepc4py',  # Avoid loading the native SLEPc extension in Sphinx autodoc.
    'mpi4py',  # Documentation-only build must not load a native MPI library.
]

# -- External type hints and LaTeX Unicode -------------------------------

# GetFEM is deliberately mocked for Sphinx autobuild; its native Model
# class has no local Sphinx Python domain inventory to cross-reference.
# Ignore only that external type, not missing SCRIMP API references.
nitpick_ignore = [
    ('py:class', 'getfem.Model'),
]

# The public documentation includes verbatim Python source that uses
# typographically correct Unicode math signs in Matplotlib labels.
# pdfLaTeX/inputenc does not always map these inside Pygments code
# listings. Supply TeX equivalents without editing user examples,
# the physical model or any rendered figure labels.
# TeX Live 2026 changed array/colortbl's handling of \\everycr. The
# Sphinx 8.x table-coloring default can recursively expand \\everycr at
# \\sphinxmidrule and fail with "TeX capacity exceeded" on otherwise valid
# tables. Use Sphinx's documented booktabs table style consistently for
# HTML-independent PDF builds, without editing scientific evidence tables.
# See https://github.com/sphinx-doc/sphinx/issues/14465 (fixed upstream in
# Sphinx 9.1.1; this project currently qualifies Sphinx >=7,<9).
latex_table_style = ['booktabs']

latex_elements = {
    'preamble': r'''
\DeclareUnicodeCharacter{2212}{\ensuremath{-}}
\DeclareUnicodeCharacter{00B2}{\textsuperscript{2}}
\DeclareUnicodeCharacter{00B7}{\ensuremath{\cdot}}
\DeclareUnicodeCharacter{222B}{\ensuremath{\int}}
\DeclareUnicodeCharacter{0394}{\ensuremath{\Delta}}
\DeclareUnicodeCharacter{03B8}{\ensuremath{\theta}}
\DeclareUnicodeCharacter{03C1}{\ensuremath{\rho}}
\DeclareUnicodeCharacter{03C4}{\ensuremath{\tau}}
\DeclareUnicodeCharacter{03C9}{\ensuremath{\omega}}
\DeclareUnicodeCharacter{2260}{\ensuremath{\neq}}
\DeclareUnicodeCharacter{2265}{\ensuremath{\geq}}
\DeclareUnicodeCharacter{2013}{--}
\DeclareUnicodeCharacter{2014}{---}
''',
}

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_rtd_theme'
html_favicon = 'Logo-ico.png'
html_logo = 'Logo.png'
html_theme_options = {
    'logo_only': False,
    'collapse_navigation': False,
    'navigation_depth': 4,
}

