.. _api:

API reference
=============

Every page below groups the functions by task. It starts with a short example to copy, and
each function has its own page with its parameters and the gallery examples that use it.

.. grid:: 1 2 2 2
    :gutter: 3

    .. grid-item-card:: Build and run a model
        :link: api_cathy
        :link-type: ref

        The ``CATHY`` class: create a project, change the inputs, run the model, show the results.

    .. grid-item-card:: Read input and output files
        :link: api_files
        :link-type: ref

        Load the CATHY files and sensor data as dataframes and arrays.

    .. grid-item-card:: Mesh, layers and maps
        :link: api_mesh
        :link-type: ref

        Soil layers and zones, properties on the mesh, transfer to other grids.

    .. grid-item-card:: Plotting
        :link: api_plotting
        :link-type: ref

        Hydrographs, 2D maps and 3D views of the inputs and outputs.

    .. grid-item-card:: Data assimilation
        :link: api_da
        :link-type: ref

        Perturb the parameters, prepare the observations, update the ensemble.

    .. grid-item-card:: ERT and petrophysics
        :link: api_ert
        :link-type: ref

        Archie's law, retention curves, electrical resistivity surveys.

    .. grid-item-card:: Sensitivity analysis
        :link: api_sensitivity
        :link-type: ref

        Rank the parameters with the Morris method (SALib).

    .. grid-item-card:: Water balance
        :link: api_water_balance
        :link-type: ref

        Evapotranspiration, storage, drainage and lateral flow per surface node, day or week.

    .. grid-item-card:: Utilities
        :link: api_utils
        :link-type: ref

        Units, dates, light runs and Fortran compiler.

.. toctree::
   :hidden:

   cathy
   files
   mesh
   plotting
   data_assimilation
   ert_petro
   sensitivity
   water_balance
   utils
