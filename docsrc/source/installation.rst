.. _installation:

Installation
=========================

Requirements
------------

To install DeerLab, first install Python on your computer. Python can be downloaded from the `official Python distribution <https://www.python.org/>`_. There are
many online tutorials to guide you through the installation and setup (see `here <https://realpython.com/installing-python/>`_ for example). Make sure you install
a Python version compatible with DeerLab, i.e. **Python 3.10** to **3.14**.

.. rubric:: Windows systems

For Windows systems it is important to ensure that the **Install launcher for all users (recommended)** and the **Add Python 3.x to PATH** checkboxes at the bottom are checked. To test if Python has been successfully installed, open a terminal window and run the command::

	python

which should display the installed Python version and launch the Python command line. To exit, use the ``exit()`` command or close the console.

Installing DeerLab
---------------------

Installing from PyPI
*********************

A pre-built distribution can be installed using `pip <https://pip.pypa.io/en/stable/installation/>`_.

First, it is important to ensure that ``pip`` is up-to-date. From a terminal (preferably with administrative privileges) use the following command::

		python -m pip install --upgrade pip

Next, install DeerLab, its dependencies and all optional solvers via::

		python -m pip install "deerlab[all-solvers]"

This is the recommended installation. If it fails, for example because one of the optional solvers is not available for your Python version or operating system, install DeerLab without them::

		python -m pip install deerlab

DeerLab then works fully, with the solver that comes with SciPy (see :ref:`optional_solvers`).

DeerLab installs the following packages:

* `matplotlib <https://matplotlib.org/>`_ - A comprehensive library for creating data visualizations with Python
* `numpy <https://numpy.org/>`_ -   The fundamental package for scientific computing with Python 
* `scipy <https://scipy.org/>`_ - Fundamental library for scientific computing
* `joblib <https://joblib.readthedocs.io/en/latest/>`_ - Lightweight pipelining and parallelization library
* `tqdm <https://github.com/tqdm/tqdm>`_ - A lightweight package for smart progress meters
* `dill <https://github.com/uqfoundation/dill>`_ - An extension of Python's pickle module for serializing and de-serializing Python objects
* `numexpr <https://github.com/pydata/numexpr>`_ - A fast numerical expression evaluator for NumPy
* `h5py <https://www.h5py.org/>`_ - A Python interface to the HDF5 binary data format
* `threadpoolctl <https://github.com/joblib/threadpoolctl>`_ - Control of the thread pools of BLAS libraries

.. _optional_solvers:

Optional solvers
*****************

Most fits in DeerLab solve many non-negative least-squares problems, for example to find the distance distribution. SciPy, which DeerLab always installs, provides an exact solver for them, used by default. Other solver packages are optional. They can make fits faster on some computers, and they let you check a result with a different solver. Each one is installed with a group (a pip "extra"):

==================  =====================================================  ==================================
Group               Installs                                               Solver (``nnlsSolver=``)
==================  =====================================================  ==================================
``all-solvers``     all of the packages below (recommended)                —
``daqp``            `daqp <https://github.com/darnstrom/daqp>`_             ``'daqp'``, the fastest solver
``qp``              `quadprog <https://pypi.org/project/quadprog/>`_        ``'qp'``
``cvxopt``          `cvxopt <https://cvxopt.org/index.html>`_               ``'cvx'``, the previous default
==================  =====================================================  ==================================

Install a single group the same way as ``all-solvers``, for example::

		python -m pip install "deerlab[daqp]"

The quotes stop some terminals (e.g. zsh on macOS) from interpreting the square brackets. A solver is chosen with the ``nnlsSolver`` argument of :ref:`fit` or :ref:`snlls`, for example ``dl.fit(model, Vexp, nnlsSolver='daqp')``. Selecting a solver whose package is not installed raises an error that says which package to install. How to choose a solver is explained in the :ref:`fitting guide <fitting_guide_solvers>`.

Importing DeerLab
------------------

As a Python package, DeerLab must be imported before using it. For this, use the ``import`` statement: ::

    import deerlab as dl

This makes DeerLab functions accessible via the abbreviated name ``dl``. For example, the function ``fit`` can be called via ``dl.fit``. We recommend to use ``dl`` as the standard import abbreviation for DeerLab.



Updating to the latest release 
--------------------------------
To upgrade an existing DeerLab installation to the latest released version, use the following command from a terminal:: 

		python -m pip install --upgrade deerlab

Other installations 
-------------------

Installing specific versions
*****************************

Any DeerLab version released after v0.10.0 can be installed via ``pip`` using the following command matching the x.y.z to the desired version::

		python -m pip install deerlab==x.y.z
        

Installing from source
*****************************

If you wish to contribute to DeerLab or like to get the latest updates as they come, install DeerLab from ``git``. If ``git`` is not installed on your system, you can download and install it from the `official Git distribution <https://git-scm.com/>`_.
To download (clone) the repository, execute the following from the command line::

		git clone https://github.com/JeschkeLab/DeerLab.git
		
To update to the latest version, go to the local directory where DeerLab has been downloaded and execute::
		
		git pull origin main 

Now, from the top-level directory of the repository (where the ``pyproject.toml`` file is located), install DeerLab and the optional solvers with ``pip``::

		python -m pip install ".[all-solvers]"

In order to install DeerLab but be able to edit the code or update frequently without having to re-install the package, install it in editable mode instead::

		python -m pip install -e ".[all-solvers]"

Any changes made to the source code will then take immediate effect.

To also install the tools needed to run the test suite (``pytest``) or to build the documentation (Sphinx and its extensions), add the corresponding dependency group. Dependency groups require ``pip`` 25.1 or newer, so upgrade ``pip`` first::

		python -m pip install --upgrade pip
		python -m pip install -e . --group test
		python -m pip install -e . --group docs


Linking against BLAS libraries
*******************************

The installed numerical computing packages (numpy, scipy and, if installed, cvxopt) are automatically linked against different BLAS libraries depending on the OS:

* Linux and Windows: OpenBLAS
* Mac: BLAS/LAPACK from the Accelerate framework

Installation failed 
--------------------

Under certain circumstances the installation using some of the methods described above may fail due to specific technical reasons. 
This is a selection of some of the known issues that may arise during installation of DeerLab along with instructions to solve them. 


.. rubric:: Known Issue #1: DLL load failed

On a **Windows** computer, if you are trying to run a DeerLab function, you might get the following message:

.. code-block:: text

    ImportError: DLL load failed: The specified module could not be found.

This issue can occur when a specific Python package is not installed properly, for example due to firewall restrictions,
user rights, or internet connection issues during the DeerLab installation.

To fix it, uninstall the affected package and reinstall it:

.. code-block:: text

    python -m pip uninstall <package_name>
    python -m pip install <package_name>
