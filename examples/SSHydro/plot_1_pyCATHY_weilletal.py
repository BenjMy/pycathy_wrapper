"""
First run: rain on a hillslope
==============================

This is the test case that comes with CATHY: a hillslope of 10 x 10 m from Weill et al. (2011),
"Coupling water flow and solute transport into a physically-based surface-subsurface hydrological
model", https://doi.org/10.1016/j.advwatres.2010.10.001. It shows the usual steps with pyCATHY: set the
inputs, run the model, plot the results.

**Reference:** the water balance. All the rain must end up in the soil or at the outlet.

*Estimated time to run the example: 1 min*
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyvista as pv

from pyCATHY import cathy_tools
from pyCATHY.plotters import cathy_plots as cplt

#%%
# Create the project
# ------------------
# A new project downloads the Fortran sources of CATHY and the input files of the hillslope.

simu = cathy_tools.CATHY(dirName="./", prj_name="weill_exemple")
simu.run_preprocessor()
simu.create_mesh_vtk()

#%%
# Set the inputs
# --------------
# It rains 20 mm per hour during 200 minutes, and the run goes on for 100 minutes after the rain. No
# water crosses the sides and the bottom.

RAIN, T_RAIN, T_END = 5.5e-6, 12e3, 18e3  # m/s, s, s

times = [0, T_RAIN, T_END]
simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[RAIN, 0, 0])
for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
    update_bc(time=times, no_flow=True)
output_times = np.arange(1, 11) * 1800
simu.update_parm(TIMPRTi=list(output_times), VTKF=2)

#%%
# Run the model
# -------------

simu.run_processor(IPRT1=2, DTMIN=1e-2, DTMAX=1e2, DELTAT=5, TRAFLAG=0)

#%%
# Show the pressure head
# ----------------------
# ``timeStep`` is the number of the output time.

vtk = os.path.join(simu.workdir, simu.project_name, "vtk/")
pl = pv.Plotter()
cplt.show_vtk(unit="pressure", timeStep=6, path=vtk, ax=pl)
pl.show()

#%%
# ``show_vtk_TL`` makes an animation of all the times.

cplt.show_vtk_TL(unit="pressure", notebook=False, path=vtk, show=False, x_units="days",
                 clim=[0.55, 0.70], savefig=True)

#%%
# Where does the rain go?
# -----------------------
# The rain is known. The other two terms are computed from two different outputs:
#
# - the water stored in the soil, from the saturation at the nodes, the porosity and the volume of
#   the mesh elements;
# - the water that left, from the flow at the outlet (``hgraph``).

saturation = simu.read_outputs("sw")[0]
porosity = float(simu.read_inputs("soil")[0]["POROS"].iloc[0])
mesh = simu.mesh_pv_attributes
volume = np.abs(mesh.compute_cell_sizes()["Volume"])
tetrahedra = mesh.cells.reshape(-1, 5)[:, 1:]
stored = porosity * saturation.to_numpy()[:, tetrahedra].mean(axis=2) @ volume  # m3

outlet = simu.read_outputs("hgraph")
time_step = np.diff(outlet["time"], prepend=0)
left = np.cumsum(outlet["streamflow"] * time_step)  # m3

AREA = 100  # m2
t = saturation.index.to_numpy()
balance = pd.DataFrame({
    "rain": 1000 * RAIN * np.minimum(t, T_RAIN),
    "gained by the soil": 1000 * (stored - stored[0]) / AREA,
    "left at the outlet": 1000 * np.interp(t, outlet["time"], left) / AREA,
}, index=pd.Index(t / 3600, name="time (h)"))
missing = balance["rain"] - balance["gained by the soil"] - balance["left at the outlet"]
print("Water balance (mm)")
print(balance.assign(missing=missing).round(2).to_string())

fig, ax = plt.subplots()
ax.stackplot(balance.index, balance["gained by the soil"], balance["left at the outlet"],
             labels=["gained by the soil", "left at the outlet"])
ax.plot(balance.index, balance["rain"], "k--", label="rain")
ax.set(xlabel="time (h)", ylabel="water (mm)")
ax.legend(loc="upper left")
plt.show()

#%%
# The soil is already full of water at the start, so almost all the rain runs off. After the rain, the
# soil drains to the outlet. The balance misses about 1 mm: this water is still on the surface.
#
# Checks
# ------
# The run must reach its end, and at most 2 % of the rain may be missing.

assert np.isclose(simu.read_outputs("mbeconv")["TIME"].iloc[-1], T_END), "the run stopped early"
assert abs(missing.iloc[-1]) < 0.02 * balance["rain"].iloc[-1]
