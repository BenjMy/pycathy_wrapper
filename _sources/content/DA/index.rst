:orphan:

Data Assimilation
-----------------

Refs: 
- Gatel, L., C. Lauvernet, N. Carluer, S. Weill, and C. Paniconi. 2019. Sobol Global Sensitivity Analysis of a Coupled Surface/Subsurface Water Flow and Reactive Solute Transfer Model on a Real Hillslope. Water 12(1): 121. doi: 10.3390/w12010121. :cite:p:`gatel2019sobol`







.. raw:: html

  <div id='sg-tag-list' class='sphx-glr-tag-list'></div>


.. raw:: html

    <div class="sphx-glr-thumbnails">

.. thumbnail-parent-div-open

.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="This notebook demonstrates how to create an ensemble of models with varying initial conditions for different soil layers. By introducing randomness into the initial conditions, we can better simulate the natural variability in soil properties and improve the robustness of data assimilation (DA) processes.">

.. only:: html

  .. image:: /content/DA/images/thumb/sphx_glr_plot_1_DA_NoUni_ic_thumb.png
    :alt:

  :doc:`/content/DA/plot_1_DA_NoUni_ic`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">DA with Random Initial Conditions on Soil Layers</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="This notebook illustrates how to create, read, and prepare parameter perturbation scenarios (using placeholders or suggested values) for Data Assimilation (DA) in pyCATHY.">

.. only:: html

  .. image:: /content/DA/images/thumb/sphx_glr_plot_1a_perturbate_thumb.png
    :alt:

  :doc:`/content/DA/plot_1a_perturbate`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Creating and Managing Parameter Perturbation Scenarios for Data Assimilation</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="The notebook illustrate how to read SMC sensors dataset to be prepare for DA">

.. only:: html

  .. image:: /content/DA/images/thumb/sphx_glr_plot_2_prepare_SMC_obs4DA_thumb.png
    :alt:

  :doc:`/content/DA/plot_2_prepare_SMC_obs4DA`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Read SMC sensors observations to assimilate</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="The notebook illustrate how to read SMC sensors dataset to be prepare for DA">

.. only:: html

  .. image:: /content/DA/images/thumb/sphx_glr_plot_3_run_sequentialDA_SMC_thumb.png
    :alt:

  :doc:`/content/DA/plot_3_run_sequentialDA_SMC`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Assimilate SMC sensors observations</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="The notebook illustrate how to read EM sensors dataset to be prepare for DA">

.. only:: html

  .. image:: /content/DA/images/thumb/sphx_glr_plot_4_EM_DA_thumb.png
    :alt:

  :doc:`/content/DA/plot_4_EM_DA`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Read EM dataset observations & assimilate</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="The notebook illustrates how to read an EM sensors dataset to prepare it for DA.">

.. only:: html

  .. image:: /content/DA/images/thumb/sphx_glr_plot_5_covariances_thumb.png
    :alt:

  :doc:`/content/DA/plot_5_covariances`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Observations covariances, Localisation matrix</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="Ensemble Smoother with Multiple Data Assimilation (ES-MDA, Emerick &amp; Reynolds, 2013) on a toy forward model, without running CATHY. It shows the pieces you also use on a CATHY ensemble (``DA.run_DA_esmda``): the alpha schedule, the forward-model callable, the result object and the diagnostic plots.">

.. only:: html

  .. image:: /content/DA/images/thumb/sphx_glr_plot_6_ESMDA_synthetic_thumb.png
    :alt:

  :doc:`/content/DA/plot_6_ESMDA_synthetic`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">ES-MDA on a synthetic problem</div>
    </div>


.. raw:: html

    <div class="sphx-glr-thumbcontainer" tooltip="Before running a Data Assimilation it is often necessary to evaluate the sensitivity of the model parameters with respect to a given scenario. Here we use the Weil et al dataset and generate 24 trajectories varying PERMX and POROS (hydraulic conductivity and porosity of the soil).">

.. only:: html

  .. image:: /content/DA/images/thumb/sphx_glr_plot_Weilletal_sensitivityAnalysis_thumb.png
    :alt:

  :doc:`/content/DA/plot_Weilletal_sensitivityAnalysis`

.. raw:: html

      <div class="sphx-glr-thumbnail-title">Sensitivity analysis</div>
    </div>


.. thumbnail-parent-div-close

.. raw:: html

    </div>


.. toctree::
   :hidden:

   /content/DA/plot_1_DA_NoUni_ic
   /content/DA/plot_1a_perturbate
   /content/DA/plot_2_prepare_SMC_obs4DA
   /content/DA/plot_3_run_sequentialDA_SMC
   /content/DA/plot_4_EM_DA
   /content/DA/plot_5_covariances
   /content/DA/plot_6_ESMDA_synthetic
   /content/DA/plot_Weilletal_sensitivityAnalysis



.. only:: html

 .. rst-class:: sphx-glr-signature

    `Gallery generated by Sphinx-Gallery <https://sphinx-gallery.github.io>`_
