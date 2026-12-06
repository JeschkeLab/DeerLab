## Building the documentation

The DeerLab documentation is written in reStructuredText (RST) and built with [Sphinx](https://www.sphinx-doc.org/). The sources are in `docsrc/source`, and the HTML output goes to the `docs/` folder at the top level of the repository.

### Requirements

1. Install [Python](https://www.python.org/).

2. From the top-level directory of the repository, install DeerLab from source together with Sphinx and the extensions listed in the `docs` dependency group of `pyproject.toml` (requires pip 25.1 or newer):

        python -m pip install --upgrade pip
        python -m pip install -e . --group docs

3. Install a LaTeX distribution such as [TeX Live](https://tug.org/texlive/) or [MiKTeX](https://miktex.org/). Equations are rendered with `latex` and converted to images with `dvipng` on Windows or [dvisvgm](https://dvisvgm.de/) on other systems. Make sure these tools are on your `PATH`.

### Building

Run all commands from the top-level directory of the repository. They are the same on Linux, macOS and Windows, and match the commands used in CI.

Build the HTML documentation (incremental: only changed pages are rebuilt):

    sphinx-build -b html docsrc/source docs

Rebuild everything from scratch:

    sphinx-build -E -b html docsrc/source docs

Skip running the example gallery, which can take a long time:

    sphinx-build -b html docsrc/source docs -D plot_gallery=0

If the `sphinx-build` command is not found, use `python -m sphinx` instead, with the same arguments.

Open `docs/index.html` in a browser to view the result.
