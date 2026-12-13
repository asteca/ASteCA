import tomllib

from sphinx.pycode import ModuleAnalyzer

# -- Project information -----------------------------------------------------
project = "ASteCA"
copyright = "2024-2026, Gabriel I Perren"
author = "Gabriel I Perren"

# 'pyproject.toml' is one dir up
with open("../pyproject.toml", "rb") as f:
    data = tomllib.load(f)
__version__ = data["project"]["version"]
if "-dev" in __version__:
    # Remove "-dev"
    __version__ = __version__.replace("-dev", "")
    # Decrement patch version by 1
    major, minor, patch = map(int, __version__.split("."))
    if patch > 0:
        patch -= 1
    else:
        patch = 9
        if minor > 0:
            minor -= 1
        else:
            minor = 9
            if major > 0:
                major -= 1
            else:
                raise ValueError("Cannot decrement version below 0.0.0")
    __version__ = f"{major}.{minor}.{patch}"

version = __version__

rst_epilog = """.. |ProjectVersion| replace:: **{versionnum}**""".format(
    versionnum=version,
)


# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration
extensions = [
    "sphinx.ext.githubpages",
    "myst_nb",
    "IPython.sphinxext.ipython_console_highlighting",
    "sphinx.ext.mathjax",
    "sphinx_inline_tabs",
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
]

# MyST: render '$...$' and '$$...$$' as math in the notebooks and Markdown files
myst_enable_extensions = ["dollarmath", "amsmath"]

# autosummary: one page per class, generated into 'build/api' from the
# '_templates/autosummary/class.rst' template
templates_path = ["_templates"]
# Methods listed first, in this order, on a class page (the rest follow alphabetically)
autosummary_context = {
    "method_order": {
        "Cluster": [
            "get_center",
            "get_nmembers",
            "membership_probabilities",
            "select_members",
            "to_csv",
        ],
        "Sampler": ["run", "summary", "posterior"],
        "Synthetic": [
            "calibrate",
            "generate",
            "cluster_properties",
            "get_isochrone",
            "cmd_overlap",
        ],
    }
}


# autodoc shows the signatures of '@overload' stubs instead of the implementation's
# (e.g. three for 'Synthetic.generate'). Hide asteca's stubs from autodoc so each
# method shows its single implementation signature; type checkers still see them.
_analyze = ModuleAnalyzer.analyze


def _analyze_no_overloads(self: ModuleAnalyzer) -> None:
    _analyze(self)
    if self.modname.split(".")[0] == "asteca":
        self.overloads = {}


ModuleAnalyzer.analyze = _analyze_no_overloads

# https://myst-nb.readthedocs.io/en/v0.12.2/use/execute.html
# nb_execution_mode = "auto"
nb_execution_mode = "off"
# nb_execution_excludepatterns = ["*membership"]
# nb_execution_timeout = -1

# Ignore the output of local builds into 'docs/build/' (otherwise their copies of the
# notebooks produce duplicate labels). 'build/api' is not excluded: it holds the
# 'autosummary' pages. Deprecated notebooks, kept in the repository but not built:
# paramfit_pocomc
exclude_patterns = [
    "build/html",
    "build/doctrees",
    "build/jupyter_execute",
    "contents/notebooks/paramfit_pocomc.ipynb",
]


# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = "sphinx_book_theme"
html_favicon = "_static/favicon.ico"
html_title = "[ ASteCA ]"
html_theme_options = {
    "repository_url": "https://github.com/asteca/ASteCA",
    "use_repository_button": True,
    "use_issues_button": True,
    "path_to_docs": "docs",
    "use_edit_page_button": True,
    "use_fullscreen_button": False,
    "show_toc_level": 2,
    "navigation_with_keys": False,
    "repository_branch": "main",
    "launch_buttons": {
        "colab_url": "https://colab.research.google.com",
        "binderhub_url": "https://mybinder.org",
        "notebook_interface": "classic",
    },
}

# Hide parent class name in right sidebar TOC for methods
toc_object_entries_show_parents = "hide"

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_js_files = [
    "umami.js",
    # Click-to-zoom for images (https://github.com/francoischalifour/medium-zoom)
    "https://cdn.jsdelivr.net/npm/medium-zoom@1.1.0/dist/medium-zoom.min.js",
    "zoom.js",
]
