"""Model shared by ``plot_2_prepare_SMC_obs4DA.py`` and ``plot_3_run_sequentialDA_SMC.py``: a flat plot of loam.

Lengths in m and times in s, unless the name says otherwise.
"""
import numpy as np

DAY = 86400.0
DEPTHS = np.r_[0, 0.02, 0.05, 0.1, 0.2, np.arange(0.3, 1.0, 0.1), 1.2, 1.4, 1.7, 2.0]  # of the nodes; 15 layers

# --- soil: loam of Carsel and Parrish (1988), except the conductivity -------------------------------------------------
POROSITY = 0.43
KS_TRUE = 6e-6                                            # m/s
PSI_TRUE = -1.5                                           # initial pressure head (m)

# --- forcing: two rainy days, then evaporation -------------------------------------------------------------------------
RAIN = np.array([15, 0, 0, 20, 0, 0, 0, 0])               # mm/day
EVAPORATION = 3.0                                         # mm/day
TIMES = [float(day * DAY) for day in range(len(RAIN) + 1)]

# --- sensors: the first three are assimilated, the last one is only used to check ---------------------------------------
SENSOR_DEPTHS = [0.1, 0.3, 0.6, 1.0]
SENSOR_ERROR = 0.01                                       # m3/m3


def build(simu, ks, psi):
    """Write the CATHY inputs of the plot in ``simu``, with the conductivity ``ks`` and the initial pressure head
    ``psi``, both uniform."""
    n_layers, base = len(DEPTHS) - 1, DEPTHS[-1]
    dem = np.full((5, 5), 1e-3)
    dem[-1, -1] = 0.99e-3                                 # the lowest cell, for the outlet
    simu.update_prepo_inputs(DEM=dem, delta_x=1, delta_y=1, nstr=n_layers, base=base,
                             zratio=(np.diff(DEPTHS) / base).tolist())
    simu.update_veg_map(1)
    simu.update_zone(np.ones(dem.shape))
    simu.update_soil(SPP_map={"PERMX": ks, "PERMY": ks, "PERMZ": ks, "ELSTOR": 1e-5, "POROS": POROSITY,
                              "VGNCELL": 1.56, "VGRMCCELL": 0.078, "VGPSATCELL": 1 / 3.6})
    simu.create_mesh_vtk()
    simu.update_ic(INDP=0, IPOND=0, pressure_head_ini=psi)
    flux = (np.r_[RAIN, RAIN[-1]] - EVAPORATION) / 1000 / DAY
    simu.update_atmbc(HSPATM=1, IETO=1, time=TIMES, netValue=flux.tolist())
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=TIMES, no_flow=True)
    simu.update_parm(TIMPRTi=TIMES[1:], TMAX=TIMES[-1], VTKF=0, DTMIN=1e-2, DELTAT=10, DTMAX=3600)


def sensor_nodes(simu):
    """Mesh node of every sensor, in the middle of the plot."""
    nodes = np.asarray(simu.grid3d["mesh3d_nodes"])
    n_surface = int(simu.grid3d["nnod"])
    column = np.argmin(np.hypot(*(nodes[:n_surface, :2] - 2.0).T))
    levels = [np.argmin(np.abs(DEPTHS - depth)) for depth in SENSOR_DEPTHS]
    return [int(column + level * n_surface) for level in levels]
