# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------


# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
from datetime import datetime
from pathlib import Path
import sys

from intersphinx_registry import get_intersphinx_mapping

import pylimer_tools_cpp

# Add examples directory to sys.path for Sphinx-Gallery helper modules
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "examples"))

# -- Project information -----------------------------------------------------

project = "pylimer-tools"
copyright = "2021-" + datetime.now().strftime("%Y") + ", Tim Bernhard"
author = "Tim Bernhard"

# The full version, including alpha/beta/rc tags
version = pylimer_tools_cpp.__version__


# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
    "sphinx_automodapi.automodapi",
    "sphinx_copybutton",
    "sphinx_gallery.gen_gallery",
    "sphinx_paramlinks",
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.githubpages",
    "sphinx.ext.intersphinx",
    "sphinx.ext.mathjax",
    "sphinx.ext.napoleon",
    "sphinx.ext.todo",
    "sphinx.ext.viewcode",
    "sphinxext.opengraph",
    "sphinx_click",
    "sphinxcontrib.bibtex",
    "sphinx_llm.txt",
]

bibtex_bibfiles = ["references.bib"]

# Enable nitpicky mode to warn about missing references
nitpicky = True

nitpick_ignore = [
    ("py:class", "pybind11_builtins.pybind11_object"),
    ("py:class", "pd.DataFrame"),
    ("py:class", "pd.Series"),
    ("py:class", "pandas.core.frame.DataFrame"),
    ("py:class", "UnitRegistry"),
    ("py:obj", "pd.DataFrame"),
    ("py:obj", "pd.Series"),
    ("py:obj", "UnitRegistry"),
    # type aliases and type variables, which have no documented target
    ("py:class", "PathLike"),
    ("py:class", "pylimer_tools.utils.data_utility.T"),
    ("py:class", "pylimer_tools.utils.data_utility.DataFrameLike"),
    # polars is an optional dependency without an intersphinx inventory entry
    ("py:class", "pl.DataFrame"),
    ("py:class", "pl.Series"),
]

nitpick_ignore_regex = [
    (r"py:.*", r"numpy\..*"),
    (r"py:.*", r"pybind11_builtins\..*"),
]

# Configuration for specific extensions
# napoleon settings
napoleon_google_docstring = True
napoleon_numpy_docstring = True
napoleon_include_init_with_doc = False
napoleon_include_private_with_doc = False
napoleon_include_special_with_doc = True
napoleon_use_admonition_for_examples = False
napoleon_use_admonition_for_notes = False
napoleon_use_admonition_for_references = False
napoleon_use_ivar = False
napoleon_use_param = True
napoleon_use_rtype = True
napoleon_preprocess_types = False
napoleon_type_aliases = None
napoleon_attr_annotations = True

# sphinx-llm settings
llms_txt_description = (
    "pylimer-tools is a Python and C++ toolkit for simulating, analyzing, and "
    "handling bead-spring polymer networks and LAMMPS molecular dynamics output "
    "(Monte Carlo network generation, DPD simulations with slip-springs, "
    "implicit Rouse and Brownian dynamics, Maximum Entropy Homogenization / Force Balance, "
    "normal mode analysis, and topological resistance distance & network structure analysis)."
)
llms_txt_full_build = True
llms_txt_exclude = ["*sg_execution_times*"]

# opengraph settings
ogp_site_url = "https://genietim.github.io/pylimer-tools"
ogp_custom_meta_tags = (
    '<meta name="apple-mobile-web-app-title" content="pylimer-tools" />',
)

# sphinx-gallery settings
sphinx_gallery_conf = {
    "examples_dirs": "../examples",  # path to your example scripts
    "gallery_dirs": "auto_examples",  # path to where to save gallery generated output
    "show_signature": True,
    "backreferences_dir": "gen_modules/backreferences",
    "doc_module": ("pylimer_tools_cpp", "pylimer_tools"),
    "ignore_pattern": r"(^|[/\\])_.*\.py$",
}

intersphinx_mapping = get_intersphinx_mapping(
    packages={
        "matplotlib",
        "numpy",
        "pandas",
        "python",
        "scipy",
    },
)

# Add manual intersphinx mapping for pint
intersphinx_mapping["pint"] = ("https://pint.readthedocs.io/en/stable/", None)

# To avoid showing methods and attributes of classes multiple times.
numpydoc_show_class_members = False

# Enable autosummary
autosummary_generate = True
autoclass_content = "both"

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

source_suffix = {".rst": "restructuredtext", ".md": "restructuredtext"}

# The master toctree document.
master_doc = "index"

# Mathjax options
mathjax_path = "https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js"
# mathjax3_config = {
#     "tex": {
#         # "inlineMath": [['$', '$'], ['\\(', '\\)']]
#     },
#     "extensions": ["jsMath2jax.js"],
#     "jax": ["input/TeX"],
# }
# mathjax_options = {"async": "async"}

# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = "furo"

# Theme-specific options
html_theme_options = {
    "sidebar_hide_name": False,
    "navigation_with_keys": True,
    "top_of_page_buttons": ["view", "edit"],
    "source_repository": "https://github.com/GenieTim/pylimer-tools",
    "source_branch": "main",
    "source_directory": "docs/",
    # "secondary_sidebar_items": ["page-toc", "sg_download_links", "sg_launcher_links"],  # Disabled - not supported in this Furo version
}

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ["_static"]

# Custom CSS files
html_css_files = [
    "css/custom.css",
]

# The name for this set of Sphinx documents.
html_title = f"{project}"  # " v{version}"

# A shorter title for the navigation bar.
html_short_title = f"{project}"

# The name of an image file (relative to this directory) to place at the top
# of the sidebar.
# html_logo = None

# The name of an image file (within the static path) to use as favicon of the
# docs.  This file should be a Windows icon file (.ico) being 16x16 or 32x32
# pixels large.
html_favicon = "_static/favicon/favicon.svg"

# If false, no module index is generated.
html_domain_indices = True

# If false, no index is generated.
html_use_index = True

# If true, the index is split into individual pages for each letter.
html_split_index = False

# If true, links to the reST sources are added to the pages.
html_show_sourcelink = True

# If true, "Created using Sphinx" is shown in the HTML footer. Default is True.
html_show_sphinx = True

# If true, "(C) Copyright ..." is shown in the HTML footer. Default is True.
html_show_copyright = True

# -- Options for LaTeX output ---------------------------------------------

latex_elements = {
    # The paper size ('letterpaper' or 'a4paper').
    # 'papersize': 'letterpaper',
    # The font size ('10pt', '11pt' or '12pt').
    # 'pointsize': '10pt',
    # Additional stuff for the LaTeX preamble.
    # 'preamble': '',
    # Latex figure (float) alignment
    # 'figure_align': 'htbp',
}

# Grouping the document tree into LaTeX files. List of tuples
# (source start file, target name, title,
#  author, documentclass [howto, manual, or own class]).
# latex_documents = [
#     (
#         master_doc,
#         "python_example.tex",
#         "python_example Documentation",
#         "Sylvain Corlay",
#         "manual",
#     ),
# ]

# The name of an image file (relative to this directory) to place at the top of
# the title page.
# latex_logo = None

# For "manual" documents, if this is true, then toplevel headings are parts,
# not chapters.
# latex_use_parts = False

# If true, show page references after internal links.
# latex_show_pagerefs = False

# If true, show URL addresses after external links.
# latex_show_urls = False

# Documents to append as an appendix to all manuals.
# latex_appendices = []

# If false, no module index is generated.
# latex_domain_indices = True


def _add_relative_favicon_links(app, pagename, templatename, context, doctree):
    """Inject page-relative favicon and web manifest links for subpath hosting."""
    pathto = context.get("pathto")
    if pathto is None:
        return
    links = (
        f'<link rel="icon" type="image/png" href="{pathto("_static/favicon/favicon-96x96.png", 1)}" sizes="96x96" />',
        f'<link rel="shortcut icon" href="{pathto("_static/favicon/favicon.ico", 1)}" />',
        f'<link rel="apple-touch-icon" sizes="180x180" href="{pathto("_static/favicon/apple-touch-icon.png", 1)}" />',
        f'<link rel="manifest" href="{pathto("_static/favicon/site.webmanifest", 1)}" />',
    )
    existing = context.get("metatags", "")
    context["metatags"] = existing + "\n".join(links)


def setup(app):
    app.connect("html-page-context", _add_relative_favicon_links)
