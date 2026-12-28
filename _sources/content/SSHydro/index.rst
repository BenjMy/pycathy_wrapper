:orphan:

Surface subsurface hydrological model
-------------------------------------




.. raw:: html

  <div id='sg-tag-list' class='sphx-glr-tag-list'></div>


.. raw:: html

    <div class="sphx-glr-thumbnails">

.. thumbnail-parent-div-open

.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="This is the test case that comes with CATHY: a hillslope of 10 x 10 m from Weill et al. (2011), &quot;Coupling water flow and solute transport into a physically-based surface-subsurface hydrological model&quot;, https://doi.org/10.1016/j.advwatres.2010.10.001. It shows the usual steps with pyCATHY: set the inputs, run the model, plot the results.">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_1_pyCATHY_weilletal_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_1_pyCATHY_weilletal`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">First run: rain on a hillslope</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="Weill, S., et al. « Coupling Water Flow and Solute Transport into a Physically-Based Surface–Subsurface Hydrological Model ».  Advances in Water Resources, vol. 34, no 1, janvier 2011, p. 128‑36. DOI.org (Crossref),  https://doi.org/10.1016/j.advwatres.2010.10.001.">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_2_pyCATHY_inputs_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_2_pyCATHY_inputs`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Input plots</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="pyCATHY builds the 3D mesh from a digital elevation model (DEM) and a list of layers. This example changes both, checks every mesh, and ends with the question that matters: how many layers does an infiltration run need?">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_3_meshing_from_weill_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_3_meshing_from_weill`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Changing the mesh: layers, resolution, extent and coordinates</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="A zone is a part of the map with its own soil. This example cuts the hillslope into four zones, gives each one its own conductivity, and shows what it changes when it rains.">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_3a_create_soil_withzones_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_3a_create_soil_withzones`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Soil zones</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="A clay layer can stop the rain before it reaches the water table. A clay layer with a gap, or a clay lens, sends it elsewhere. This example builds four soils with SoilModel and gives them the same rain:">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_3b_soil_layers_recharge_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_3b_soil_layers_recharge`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Soil layering changes the recharge</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="The atmospheric boundary condition can have one value per surface node. In this example, the rain only falls on the upper half of the hillslope.">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_3c_spatial_atmbc_from_weill_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_3c_spatial_atmbc_from_weill`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Rain that changes over the map</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="A real catchment is not a rectangle. The cells outside of it have the value -9999 in the DEM, and CATHY builds no mesh there. The atmospheric boundary condition then needs one value per node that exists.">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_3d_spatial_atmbc_from_weill_withnonodes_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_3d_spatial_atmbc_from_weill_withnonodes`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Evaporation on a catchment with no-data cells</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="This example reads the DEM of a small catchment from a raster file, builds the mesh, and runs a rainy day on it. rioxarray reads most raster formats, such as GeoTIFF or the .adf files used here.">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_3f_meshing_from_subCatchment_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_3f_meshing_from_subCatchment`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Mesh of a real catchment, from a raster file</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="Electrical resistivity tomography (ERT) gives detailed sections along a few lines. Electromagnetic induction (EM) covers the whole field quickly, with less detail in depth. This example turns both into a 3D soil for CATHY, and asks which survey is good enough to predict the recharge.">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_3g_soil3d_from_ERT_EM_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_3g_soil3d_from_ERT_EM`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">3D soil from ERT lines and an EM grid</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="The same storm falls on the same hillslope, first with a sand and then with a silt loam. How much water enters the soil, and how much runs off?">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_3g_soil_from_texture_rosetta_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_3g_soil_from_texture_rosetta`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">One storm on two soils, from their texture</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="GemPy builds a 3D geological model from a few contacts between units. This example turns such a model into a soil for CATHY with from_gempy: GemPy gives the unit at the centre of every CATHY cell, so nothing is interpolated twice.">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_3h_soil3d_from_GemPy_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_3h_soil3d_from_GemPy`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">3D soil from boreholes, with GemPy</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="This example reads the two main outputs, the saturation (``sw``) and the pressure head (``psi``), and follows them in time at two points of the mesh.">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_4_pyCATHY_outputs_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_4_pyCATHY_outputs`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Plot the results, part 1: saturation and pressure head</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="This example plots the outputs that describe the whole hillslope in time: the flow at the outlet, the exchange with the atmosphere, the seepage and the recharge.">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_4b_pyCATHY_outputs_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_4b_pyCATHY_outputs`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Plot the results, part 2: flows and recharge</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="The water table is the depth where the pressure head is zero. This example computes it at every surface node from the pressure head, and draws its map.">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_4b_waterTable_from_weill_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_4b_waterTable_from_weill`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Map the water table</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="Water can enter or leave the model through its sides and its bottom. This example runs the same rain on a flat plot with two boundary conditions:">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_5a_infiltration_withBC_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_5a_infiltration_withBC`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Boundary conditions: closed box, and water from below</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="CATHY does not use Archie&#x27;s law. Its parameters matter when a resistivity survey is used to feed the model: they turn the resistivity into a saturation, and the saturation is where the simulation starts.">

.. only:: html

  .. image:: /content/SSHydro/images/thumb/sphx_glr_plot_6_archie_recharge_thumb.png
    :alt:

  :doc:`/content/SSHydro/plot_6_archie_recharge`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Archie's parameters change the recharge</div>
    </div>


.. thumbnail-parent-div-close

.. raw:: html

    </div>


.. toctree::
   :hidden:

   /content/SSHydro/plot_1_pyCATHY_weilletal
   /content/SSHydro/plot_2_pyCATHY_inputs
   /content/SSHydro/plot_3_meshing_from_weill
   /content/SSHydro/plot_3a_create_soil_withzones
   /content/SSHydro/plot_3b_soil_layers_recharge
   /content/SSHydro/plot_3c_spatial_atmbc_from_weill
   /content/SSHydro/plot_3d_spatial_atmbc_from_weill_withnonodes
   /content/SSHydro/plot_3f_meshing_from_subCatchment
   /content/SSHydro/plot_3g_soil3d_from_ERT_EM
   /content/SSHydro/plot_3g_soil_from_texture_rosetta
   /content/SSHydro/plot_3h_soil3d_from_GemPy
   /content/SSHydro/plot_4_pyCATHY_outputs
   /content/SSHydro/plot_4b_pyCATHY_outputs
   /content/SSHydro/plot_4b_waterTable_from_weill
   /content/SSHydro/plot_5a_infiltration_withBC
   /content/SSHydro/plot_6_archie_recharge



.. only:: html

 .. rst-class:: sphx-glr-signature

    `Gallery generated by Sphinx-Gallery <https://sphinx-gallery.github.io>`_
