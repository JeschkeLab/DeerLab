# DeerLab

[![https://jeschkelab.github.io/DeerLab/](https://img.shields.io/pypi/v/deerlab)](https://pypi.org/project/DeerLab/)
[![Website](https://img.shields.io/website?down_message=offline&label=Documentation&up_message=online&url=https%3A%2F%2Fjeschkelab.github.io%2FDeerLab%2Findex.html)](https://jeschkelab.github.io/DeerLab/)
[![PyPI - Python Version](https://img.shields.io/pypi/pyversions/deerlab)](https://www.python.org/downloads/)
![PyPI - Downloads](https://img.shields.io/pypi/dm/deerlab?color=brightgreen)
[![DOI](https://img.shields.io/badge/DOI-10.5194%2Fmr--1--209--2020-blue)](https://doi.org/10.5194/mr-1-209-2020)

## About

DeerLab is a comprehensive free scientific software package for Python focused on modeling, penalized least-squares regression, and uncertainty quantification. 
It provides highly specialized on the analysis of dipolar EPR (electron paramagnetic resonance) spectroscopy data. Dipolar EPR spectroscopy techniques include DEER (double electron-electron resonance), RIDME (relaxation-induced dipolar modulation enhancement), and others. 

The documentation can be found [here](https://jeschkelab.github.io/DeerLab/index.html).

The early versions of DeerLab (up to version 0.9.2) are written in MATLAB. The old MATLAB codebase is archived and can be found [here](https://github.com/JeschkeLab/DeerLab-Matlab).

A graphical user interface (GUI) for processing DEER data using DeerLab is now available as a separate package called [DeerAnalysis](https://github.com/JeschkeLab/DeerAnalysis).

## Installation

DeerLab runs on Windows, macOS and Linux and requires **Python 3.10 to 3.14**. We recommend installing it into a [virtual environment](https://docs.python.org/3/library/venv.html).

### Installing DeerLab

Install the latest release from [PyPI](https://pypi.org/project/DeerLab/). All required dependencies are installed automatically.

    python -m pip install deerlab

To upgrade an existing installation to the latest release:

    python -m pip install --upgrade deerlab

More details on installing and updating DeerLab are in the [installation guide](https://jeschkelab.github.io/DeerLab/installation.html).

### Installing for development

To work on DeerLab itself, clone the repository and install it in editable mode, so that changes to the source code take effect without reinstalling. The `--group test` option also installs the tools needed to run the test suite. Dependency groups require pip 25.1 or newer, so upgrade pip first:

    git clone https://github.com/JeschkeLab/DeerLab.git
    cd DeerLab
    python -m pip install --upgrade pip
    python -m pip install -e . --group test

Then run the test suite from the top-level directory of the repository:

    pytest

See the [contributing guide](https://jeschkelab.github.io/DeerLab/contributing.html) for the development workflow.

### Installing for building the documentation

The documentation is built with [Sphinx](https://www.sphinx-doc.org/). From the top-level directory of a clone (see above), install DeerLab together with Sphinx and its extensions:

    python -m pip install --upgrade pip
    python -m pip install -e . --group docs

The equations in the documentation are rendered with LaTeX, so you also need a LaTeX distribution such as [TeX Live](https://tug.org/texlive/) or [MiKTeX](https://miktex.org/), which provide the `latex`, `dvipng` and `dvisvgm` tools that Sphinx uses.

Then build the HTML documentation into the `docs` folder:

    sphinx-build -b html docsrc/source docs

Building the example gallery runs all examples and can take a long time. To skip it, add `-D plot_gallery=0`. More details are in [docsrc/README.md](https://github.com/JeschkeLab/DeerLab/blob/main/docsrc/README.md).

## Citing DeerLab

When you use DeerLab in your work, please cite the following publication:

 **DeerLab: a comprehensive software package for analyzing dipolar electron paramagnetic resonance spectroscopy data** <br>
 Luis Fábregas Ibáñez, Gunnar Jeschke, Stefan Stoll <br>
 Magn. Reson., 1, 209–224, 2020 <br>
 <a href="https://doi.org/10.5194/mr-1-209-2020"> doi.org/10.5194/mr-1-209-2020</a>

Here is the citation in bibtex format:

```tex
@article{FabregasIbanez2020_DeerLab,
  title = {{DeerLab}: a comprehensive software package for analyzing dipolar electron paramagnetic resonance spectroscopy data},
  author = {Fábregas Ibáñez, Luis and Jeschke, Gunnar and Stoll, Stefan},
  journal = {Magnetic Resonance},
  year = {2020},
  volume = {1},
  number = {2},
  pages = {209--224},
  doi = {10.5194/mr-1-209-2020}
}
```

## License

DeerLab is licensed under the [MIT License](https://github.com/JeschkeLab/DeerLab/blob/main/LICENSE).

Copyright © 2019-2026: Luis Fábregas Ibáñez, Stefan Stoll, Hugo Karas, Gunnar Jeschke, and [other contributors](https://github.com/JeschkeLab/DeerLab/contributors).
