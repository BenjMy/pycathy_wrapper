.. _change_log:

Change log
==========

Version 0.1.2
-------------
*NOT yet released*


Enhancements made:

* ``update_soil`` warns if ``IVGHU = 0`` and ``HUPSIA`` is between -1 and 0: CATHY versions from December 2026 then use the van Genuchten curves with air entry
* ``read_hgatmsf`` documents the meaning of ``RET. FLUX``, which changes sign in the CATHY versions from September 2025

Documentation:

* New instruction to install Fortran and the algebra libraries BLAS and LAPACK on Fedora (see `#PR19 <https://github.com/BenjMy/pycathy_wrapper/pull/19>`__)
* pyCATHY now runs natively on Windows (no WSL or virtual machine): new installation instructions, see :ref:`installing`

This release contains contributions from:

* Luca Peruzzo (@Peruz)
* Francesca Zanetti 

Version 0.1.1
-------------

*Released on: Oct 13, 2021*

Fixes:

- None

Enhancements made:

- the wrapper is able to reproduce Weill et al example, online (on google colab) in a reproducible manner.
- a single class CATHY is handling the interaction between core CATHY Fortran compiler and the wrapper + a class to plot the results
- first test on a rhizotron experiment (closed geometry with flat surface)

Docs:

- None

This release contains contributions from:

* Benjamin Mary (@BenjMy)

