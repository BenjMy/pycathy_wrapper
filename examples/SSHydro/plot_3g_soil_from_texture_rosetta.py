"""
Soil parameters from the texture (Rosetta)
==========================================

CATHY needs the hydraulic properties of the soil, but often only its texture is known. This example
goes from the texture to a CATHY run:

1. predict the van Genuchten parameters with the Rosetta model
   (:func:`~pyCATHY.petro.predict_unsat_soil_hydr_param`);
2. compare them with the reference values of Carsel and Parrish (1988);
3. use them in CATHY (:meth:`~pyCATHY.cathy_tools.CATHY.update_soil`), and check that the saturation
   computed by CATHY follows the predicted retention curve.

**References**

- Rosetta version 3: Zhang and Schaap (2017), https://doi.org/10.1016/j.jhydrol.2017.01.004
- Carsel and Parrish (1988), https://doi.org/10.1029/WR024i005p00755

The reference is the retention curve: the comparison uses the water content.

*Estimated time to run the example: 1 min*
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pyCATHY import cathy_tools, petro

#%%
# Predict the parameters
# ----------------------
# The texture is given as sand, silt and clay, in %, and must sum to 100. If you know the bulk density
# (g/cm3), add it as a fourth value: the prediction is better.

soil = petro.predict_unsat_soil_hydr_param([[20, 65, 15]])  # a silt loam
for name, value in soil.items():
    print(f"{name:10s} {value:.3g}")

#%%
# The names and units are those of the ``soil`` file of CATHY. ``VGPSATCELL`` is 1/alpha, in metres:
# about the height above the water table where the soil starts to dry.
#
# Compare with a reference
# ------------------------
# These are two independent estimates, and they are not expected to be equal:
#
# - Rosetta is a model: it predicts the parameters of one exact texture;
# - Carsel and Parrish is a table: one mean value per texture class, the same for every silt loam.
#
# To compare them, we choose one typical soil in each class. The choice of these percentages is ours,
# and it explains part of the differences.

textures = {  # class: (code in Carsel_Parrish_1988, [sand, silt, clay])
    "sand": ("S", [92, 5, 3]),
    "silt loam": ("SIL", [20, 65, 15]),
    "clay loam": ("CL", [32, 34, 34]),
    "clay": ("C", [22, 20, 58]),
}
rosetta = {name: petro.predict_unsat_soil_hydr_param([ssc]) for name, (_, ssc) in textures.items()}
reference = {name: petro.Carsel_Parrish_1988(code)[2] for name, (code, _) in textures.items()}

columns = ["POROS", "VGRMCCELL", "VGNCELL", "VGPSATCELL", "PERMX"]
table = pd.concat(
    {"Rosetta": pd.DataFrame(rosetta).T[columns], "Carsel and Parrish": pd.DataFrame(reference).T[columns]}
).swaplevel().sort_index(level=0, sort_remaining=False)
units = {"POROS": "POROS (-)", "VGRMCCELL": "VGRMCCELL (-)", "VGNCELL": "VGNCELL (-)",
         "VGPSATCELL": "VGPSATCELL (m)", "PERMX": "PERMX (m/s)"}
print(table.astype(float).rename(columns=units).to_string(float_format="{:.3g}".format))

#%%
# The retention curves show what these numbers mean: the water content left in the soil when it dries,
# from left (wet) to right (dry). A curve that drops later is a soil that keeps its water longer.


def water_content(psi, parameters):
    """Van Genuchten water content (-) at the pressure head psi (m)."""
    p, n = parameters, parameters["VGNCELL"]
    saturation = (1 + (np.maximum(-psi, 0) / p["VGPSATCELL"]) ** n) ** (1 / n - 1)
    return p["VGRMCCELL"] + (p["POROS"] - p["VGRMCCELL"]) * saturation


suction = np.logspace(-2, 3, 200)  # m
fig, axs = plt.subplots(1, 4, figsize=(13, 3.8), sharex=True, sharey=True, layout="constrained")
for ax, name in zip(axs, textures):
    ax.semilogx(suction, water_content(-suction, rosetta[name]), label="Rosetta")
    ax.semilogx(suction, water_content(-suction, reference[name]), "--", label="Carsel and Parrish")
    ax.set_title(name)
axs[0].set_ylabel("water content (-)")
axs[0].legend()
fig.suptitle("Two estimates of the same soil: water left when the soil dries")
fig.supxlabel("suction (m)")
plt.show()

#%%
# The gap between the two lines comes mostly from ``VGPSATCELL``. For the silt loam it is 2.87 m with
# Rosetta and 0.5 m with Carsel and Parrish: at a suction of 1 m, the water content is 0.41 or 0.33.
# The comparison does not tell which one is right for a given site. It shows how uncertain the
# parameters are when only the texture is known: measure or calibrate them when the result depends
# on them.
#
# Use the parameters in CATHY
# ---------------------------
# We write one value per property in the whole soil, for the silt loam, and do the same with the
# reference values. The hillslope starts with a water table 2 m below the surface and receives 20 mm of
# rain in one day, followed by four dry days.

DAY = 86400
RAIN, T_END = 0.020 / DAY, 5 * DAY  # m/s, s


def run(parameters, prj_name):
    simu = cathy_tools.CATHY(dirName="./", prj_name=prj_name)
    simu.run_preprocessor()
    simu.create_mesh_vtk()

    simu.update_veg_map()
    SPP_map = simu.set_SOIL_defaults(SPP_map_default=True)
    for name, value in parameters.items():
        SPP_map[name] = value
    simu.update_soil(SPP_map=SPP_map)

    times = [0, DAY, T_END]
    simu.update_ic(INDP=4, WTPOSITION=2)
    simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[RAIN, 0, 0])
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=times, no_flow=True)
    simu.update_parm(TIMPRTi=[DAY, 3 * DAY, T_END], VTKF=0, DELTAT=60, DTMAX=3600)
    simu.run_processor(IPRT1=2, TRAFLAG=0)
    return simu


# Carsel and Parrish do not give the specific storage: we use the same one
runs = {
    "Rosetta": (rosetta["silt loam"], "silt_loam_rosetta"),
    "Carsel and Parrish": ({**reference["silt loam"], "ELSTOR": soil["ELSTOR"]}, "silt_loam_reference"),
}
simus = {name: run(parameters, prj_name) for name, (parameters, prj_name) in runs.items()}

#%%
# The ``soil`` file now holds the predicted values:

print(simus["Rosetta"].read_inputs("soil", MAXVEG=simus["Rosetta"].MAXVEG)[0].head(3))

#%%
# The next figure does not compare the two estimates: it checks that CATHY uses each of them correctly.
# The lines are the retention curves given to CATHY, and each point is a node of the mesh at the end of
# the run. The points must fall on the line of the same colour.

fig, ax = plt.subplots(figsize=(8.5, 4), layout="constrained")
error = {}
for name, simu in simus.items():
    parameters = runs[name][0]
    psi = simu.read_outputs("psi").iloc[-1].to_numpy()
    saturation = simu.read_outputs("sw")[0].iloc[-1].to_numpy()
    computed = saturation * parameters["POROS"]
    error[name] = np.abs(computed - water_content(psi, parameters)).max()
    curve = np.linspace(psi.min(), 0, 200)
    line, = ax.plot(-curve, water_content(curve, parameters), label=f"{name}: curve")
    dry = psi < 0
    ax.plot(-psi[dry][::50], computed[dry][::50], "o", ms=4, color=line.get_color(), label=f"{name}: CATHY")
ax.set(xlabel="suction (m)", ylabel="water content (-)", title="Check: CATHY (points) follows the curve it was given (lines)")
ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
plt.show()

#%%
# Checks
# ------
# The runs must reach their end, and the water content computed by CATHY must follow the retention
# curve: the largest difference must stay below 0.001 (-).

print("Largest difference in water content (-):", {name: f"{e:.1e}" for name, e in error.items()})
for name, simu in simus.items():
    assert np.isclose(simu.read_outputs("mbeconv")["TIME"].iloc[-1], T_END), f"{name}: the run stopped early"
    assert error[name] < 1e-3, f"{name}: CATHY does not follow the retention curve"
