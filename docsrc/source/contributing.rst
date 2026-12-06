.. _contributing:

Contributing
=========================================

First of all, thanks for considering contributing to DeerLab! New features that satisfy the needs of dipolar EPR
spectroscopy are most welcome. You can either `open an issue <https://github.com/JeschkeLab/DeerLab/issues/new>`_
on GitHub to discuss your idea first, or if you have working code, submit a pull request (PR).

Guidelines
------------------------------------------
When developing new DeerLab code, please make sure to follow these guidelines to ensure a smooth development of DeerLab. While these guidelines are not strictly controlled in the automated workflows used to check PRs, if not fulfilled the PR can be denied by a reviewer.

General
    - Changes to the numerical or mathematical structure must be scientifically justified.
    - Keep the physical model readable in the code. Keep equations, physical parameters and units explicit, and cite the reference or equation they come from.
    - Code must be written in Python. Avoid interfacing different programming languages.
    - All mathematical operations must be performed with the NumPy/SciPy package(s). Do not use the Pandas framework.
    - Avoid introducing new classes unless necessary. Build on the existing ``Model``, ``Parameter`` and ``FitResult`` objects where possible.
    - Avoid introducing new dependencies to DeerLab (e.g. in the form of new Python packages).
    - When using third-party open-source software, make sure it is compatible with DeerLab's MIT license.

Testing
    - New features must be accompanied by unit tests in the ``test/`` folder. Changes to existing functionality must pass the existing tests.
    - Use ``assert`` statements as the logical unit of the tests.
    - Add comments to tests to describe the functionality being tested.
    - When testing against reference values, justify or provide their origin.
    - Tests based on simulated data must be deterministic, e.g. by fixing the noise seed with ``whitegaussnoise(..., seed=...)``.

Documentation
    - Make sure the code is fully documented and commented, especially parts of the code that might be difficult to understand for beginners.
    - Keep comments and docstrings brief and clear. Say what the code does and why.
    - Public functions use `numpydoc <https://numpydoc.readthedocs.io/en/latest/format.html>`_ docstrings, from which the API reference is built. Keep them accurate when changing a signature.
    - Add user-facing changes to the :ref:`release notes <changelog>` (``docsrc/source/changelog.rst``).

Authorship
    - AI tools may help write code, tests and documentation, but every PR must be opened by an identifiable human author who is responsible for its content.
    - The author must review, understand and be able to defend every change, including the physics and numerics behind it.
    - Commits and PRs must not carry AI attribution (e.g. ``Co-Authored-By:`` trailers for AI tools).


Development workflow
------------------------------------------

Here is how to set up DeerLab in a development environment and the basic workflow for developers.

1. Fork this repo, then clone your fork locally.

2. (Optional) Create a new Python virtual environment and activate it.

3. Change to the directory of your clone. All commands are run in the top level directory where the ``pyproject.toml`` file is located.

4. Install DeerLab in editable (development) mode together with the test dependencies. Dependency groups require pip 25.1 or newer, so upgrade pip first::

    python -m pip install --upgrade pip
    python -m pip install -e . --group test

5. Run the test suite with ``pytest`` to check that the fresh installation is working correctly::

    pytest

6. Start developing.

7. Before proposing new changes, run ``pytest`` again to make sure your functionality passes the original tests (and the new ones you have added).

8. Benchmark your branch against ``main`` and include the before/after timings in the PR description. The script fails if any mean time regresses by more than 10%; explain any regression in the PR::

    python benchmarks/compare.py

9. Push your changes to your forked repository and open a new PR on GitHub. Your changes will be automatically
   tested again, and if all tests pass then it will require the approval of DeerLab's core development team to finally merge
   your contribution into the source code.

Contributors
-------------

This is a list of GitHub users that have contributed to DeerLab, ordered by number of commits.

..  ghcontributors:: JeschkeLab/DeerLab
