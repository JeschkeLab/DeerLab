## Compiling the documentation

The DeerLab documentation/website is written in reStructuredText (RST) format and built using [Sphinx](https://www.sphinx-doc.org/). In order to compile the source files of the documentation, several packages and programs are required. This is a summary of the steps to be taken before being able to compile the documentation.

### Installing required packages

In order to compile the documentation the following steps must be followed:

1) Install and setup [Python](https://www.python.org/)

2) From the top-level directory of the repository, install DeerLab from source together with Sphinx and the Sphinx extensions listed in the `docs` dependency group of `pyproject.toml` (requires pip 25.1 or newer)

        python -m pip install -e . --group docs

3) Install a LaTeX distribution such as [TeX Live](https://tug.org/texlive/) or [MiKTeX](https://miktex.org/). The equations are rendered with `latex` and then converted to images with `dvipng` on Windows or [dvisvgm](https://dvisvgm.de/) on other systems; make sure these tools are installed and on your `PATH`.

### Running the Sphinx builder

The HTML output is written to the `docs/` folder at the top level of the repository.

On Windows, call the `make.bat` script:

        # To compile using the cached data
        .\docsrc\make.bat
        # To compile from scratch
        .\docsrc\make.bat clean 

On Linux and macOS, run the following from the `docsrc/` directory:

        # To compile using the cached data
        python -m sphinx -d ./cache -b html ./source ../docs
        # To compile from scratch
        python -m sphinx -E -b html ./source ../docs

Running `make html` from `docsrc/` also works, but writes the output to `docsrc/build/html` instead.

To skip running the examples with the Sphinx Gallery extension (can take very long on a first build), use the option `-D plot_gallery=0`, e.g.

        python -m sphinx -E -b html ./source ../docs -D plot_gallery=0
