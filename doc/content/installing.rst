.. _installing:

Installing
==========   
    
**PyCATHY** is a **Python wrapper for CATHY** :cite:p:`Camporese2010` (V1) easing the process for mesh creation, forward hydrological modeling, and output visualization of CATHY simulations.


.. hint:: On all platforms, we recommend to install pyCATHY via the conda package manager contained in the Anaconda distribution. For details on how to install Anaconda, we refer to: (https://docs.anaconda.com/anaconda/install/). 


.. note:: pyCATHY now runs **natively on Windows**: neither WSL nor a virtual machine is needed any more. The
   Fortran compiler is installed by conda, on Windows as on Linux and macOS.


Install pyCATHY
---------------

To avoid conflicts with other packages, we recommend to install pyCATHY in a separate environment. Here we call
this environment pyCATHY, but you can give it any name. It has to be created only once.

.. tab-set::

    .. tab-item:: Windows

        Open the **Miniforge Prompt** or the **Anaconda Prompt** and type:

        .. code:: bash

            conda create --name pyCATHY python=3.10
            conda activate pyCATHY
            conda install -c conda-forge git gfortran_win-64
            pip install git+https://github.com/BenjMy/pycathy_wrapper

        Install ``gfortran_win-64`` and not ``fortran-compiler``: on Windows the latter is *flang*, which cannot
        compile the CATHY preprocessor.

        .. note:: Preprocessor and processor runs are tested automatically on Windows. **Data assimilation has not
           been tested on Windows yet.** If you try it with ``parallel=True``, put the code of your script under
           ``if __name__ == "__main__":``, as Python requires on Windows for parallel processes.

    .. tab-item:: Linux and macOS

        Open a terminal and type:

        .. code:: bash

            conda create --name pyCATHY python=3.10
            conda activate pyCATHY
            conda install -c conda-forge git fortran-compiler
            pip install git+https://github.com/BenjMy/pycathy_wrapper

        This is tested automatically on Linux and on Intel Macs, not yet on Apple Silicon.

        To use the compiler of your system instead of the conda one, replace ``fortran-compiler`` by, for example:

        .. code:: bash

            sudo apt-get install gfortran     # Ubuntu
            sudo dnf install gcc-gfortran     # Fedora

.. important:: Install from GitHub as shown above. The versions currently on PyPI do not include the Windows
   support and the conda compiler lookup yet.

.. hint:: pyCATHY fetches the CATHY Fortran sources (internet connection needed when a project is created) and
   compiles them: CATHY does not have to be installed separately. BLAS and LAPACK are not needed either.

To work with Spyder or JupyterLab (https://jupyterlab.readthedocs.io), install it in the same environment::

    conda install -c conda-forge spyder
    conda install -c conda-forge jupyterlab

To modify pyCATHY itself, install it from a clone::

    git clone https://github.com/BenjMy/pycathy_wrapper
    cd pycathy_wrapper
    pip install -e .


Check your installation
-----------------------

Save this script as ``check_install.py`` (:download:`download <check_install.py>`):

.. literalinclude:: check_install.py
   :language: python

and run it in the pyCATHY environment::

    conda activate pyCATHY
    python check_install.py

It compiles CATHY, runs one hour of its default example in a new folder ``pycathy_check`` and ends with
``pyCATHY is correctly installed``. You can then download and run any example of the gallery.


Fortran compiler and build options
----------------------------------

pyCATHY looks for the compiler in this order: ``$PYCATHY_FC``, ``$FC``, the compiler of the active
conda environment, then ``gfortran`` / ``flang`` on the ``PATH``. If you get *No Fortran compiler found*, check that
the pyCATHY environment is activated.

The compiled CATHY executables are cached: CATHY is compiled again only when the Fortran sources, ``CATHY.H``, the
compiler or the flags change, not when you change input files such as the vegetation parameters.

These environment variables change the defaults:

- ``PYCATHY_FC``: path of the Fortran compiler
- ``PYCATHY_CACHE``: folder of the cached executables
- ``PYCATHY_FFLAGS``: compiler flags, replacing the default ones
- ``PYCATHY_BLAS=system``: link the BLAS/LAPACK libraries of the system instead of the built-in routines


Optional libraries
------------------

- Data assimilation (EnKF and SIR algorithms): `pyDA <https://github.com/hickmank/pyda>`__
- ERT data assimilation: `pyGIMLI <https://github.com/gimli-org/gimli>`__ or `ResIPy <https://gitlab.com/hkex/resipy>`__
