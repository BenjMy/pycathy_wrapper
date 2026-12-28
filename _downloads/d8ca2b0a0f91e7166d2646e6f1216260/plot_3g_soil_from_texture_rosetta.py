"""
One storm on two soils, from their texture
==========================================

The same storm falls on the same hillslope, first with a sand and then with a silt loam. How much
water enters the soil, and how much runs off?

Often only the texture of the soil is known. The hydraulic properties that CATHY needs are predicted
here from the texture, with the Rosetta model
(:func:`~pyCATHY.petro.predict_unsat_soil_hydr_param`). The two runs then compare the runoff at the
outlet, the water stored in the soil, the water table and the soil moisture.

The reference is the water balance: the rain must be found in the soil or at the outlet. The predicted
properties are also compared with the values of Carsel and Parrish (1988).

- Rosetta version 3: Zhang and Schaap (2017), https://doi.org/10.1016/j.jhydrol.2017.01.004
- Carsel and Parrish (1988), https://doi.org/10.1029/WR024i005p00755
- Hillslope: Weill et al. (2011), https://doi.org/10.1016/j.advwatres.2010.10.001

*Estimated time to run the example: 2 min*
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid

from pyCATHY import cathy_tools, petro

#%%
# From the texture to the properties
# ----------------------------------
# The texture is given as sand, silt and clay, in %, and must sum to 100. If you know the bulk density
# (g/cm3), add it as a fourth value: the prediction is better.

textures = {"sand": [92, 5, 3], "silt loam": [20, 65, 15]}
soils = {name: petro.predict_unsat_soil_hydr_param([texture]) for name, texture in textures.items()}

#%%
# The names and units are those of the ``soil`` file of CATHY. Two properties matter most here:
#
# - ``PERMX`` is the saturated conductivity: how fast the water can enter the soil. We also print it in
#   mm/h, to compare it with the rain;
# - ``VGPSATCELL`` is 1/alpha: about the height above the water table where the soil starts to dry.
#
# Carsel and Parrish give one mean value for all the soils of a class, while Rosetta predicts the values
# of one texture. They are not expected to be equal, but they must rank the two soils in the same way.

classes = {"sand": "S", "silt loam": "SIL"}  # codes in Carsel_Parrish_1988
reference = {name: petro.Carsel_Parrish_1988(code)[2] for name, code in classes.items()}


def describe(parameters):
    return {"porosity (-)": parameters["POROS"], "1/alpha (m)": parameters["VGPSATCELL"],
            "n (-)": parameters["VGNCELL"], "Ks (mm/h)": parameters["PERMX"] * 1000 * 3600}


properties = pd.DataFrame({
    (name, source): describe(values[name])
    for name in textures for source, values in {"Rosetta": soils, "Carsel and Parrish": reference}.items()
}).T.astype(float)
print(properties.round(2))

#%%
# The same storm on the two soils
# -------------------------------
# The rain is 20 mm/h during 6 hours, followed by 30 dry hours. It is less than the conductivity of the
# sand, but more than the one of the silt loam. The water table starts 2 m below the surface. The water
# can only leave through the surface, at the outlet.

HOUR = 3600
RAIN, T_RAIN, T_END = 0.020 / HOUR, 6 * HOUR, 36 * HOUR  # m/s, s, s
MIDDLE = 221  # surface node in the middle of the hillslope


def run(name):
    simu = cathy_tools.CATHY(dirName="./", prj_name="storm_on_" + name.replace(" ", "_"))
    simu.run_preprocessor()
    simu.create_mesh_vtk()

    simu.update_veg_map()
    SPP_map = simu.set_SOIL_defaults(SPP_map_default=True)
    for parameter, value in soils[name].items():
        SPP_map[parameter] = value  # the same value in the whole soil
    simu.update_soil(SPP_map=SPP_map)

    times = [0, T_RAIN, T_END]
    simu.update_ic(INDP=4, WTPOSITION=2)
    simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[RAIN, 0, 0])
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=times, no_flow=True)
    simu.update_parm(
        TIMPRTi=[3 * HOUR, T_RAIN, 12 * HOUR, T_END], NUMVP=1, NODVP=[MIDDLE],
        VTKF=0, DELTAT=10, DTMIN=1e-2, DTMAX=600,
    )
    simu.run_processor(IPRT1=2, TRAFLAG=0)
    return simu


simus = {name: run(name) for name in textures}

#%%
# Runoff, storage and water table
# -------------------------------
# Volumes are divided by the area of the hillslope, to compare them with the rain in mm.

AREA = 100  # m2
surface = simus["sand"].read_outputs("xyz")["z"].iloc[MIDDLE - 1]

fig, axs = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
balance = {}
for name, color in {"sand": "tab:orange", "silt loam": "tab:blue"}.items():
    simu = simus[name]
    flow = simu.read_outputs("hgraph")  # m3/s
    storage = simu.read_outputs("mbeconv")
    water_table = simu.read_outputs("wtdepth")  # elevation (m)
    depth = surface - water_table["water table elevation (m)"]

    axs[0].plot(flow["time"] / HOUR, flow["streamflow"] / AREA * 1000 * HOUR, color=color, label=name)
    axs[1].plot(storage["TIME"] / HOUR, storage["CUM.DSTORE"] / AREA * 1000, color=color, label=name)
    axs[2].plot(water_table["time (s)"] / HOUR, depth, color=color, label=name)
    balance[name] = {
        "rain (mm)": RAIN * T_RAIN * 1000,
        "stored in the soil (mm)": storage["CUM.DSTORE"].iloc[-1] / AREA * 1000,
        "runoff at the outlet (mm)": trapezoid(flow["streamflow"], flow["time"]) / AREA * 1000,
        "highest runoff (mm/h)": flow["streamflow"].max() / AREA * 1000 * HOUR,
        "water table at the end (m deep)": depth.iloc[-1],
    }

for ax in axs:
    ax.axvspan(0, T_RAIN / HOUR, color="0.9", zorder=0, label="rain")
    ax.set_xlabel("time (h)")
axs[0].axhline(RAIN * 1000 * HOUR, color="0.4", ls=":", label="rain rate")
axs[0].set(title="Runoff at the outlet", ylabel="mm/h")
axs[1].axhline(RAIN * T_RAIN * 1000, color="0.4", ls=":", label="total rain")
axs[1].set(title="Water added to the soil", ylabel="mm")
axs[2].set(title="Water table, middle of the hillslope", ylabel="depth (m)")
axs[2].invert_yaxis()
axs[0].legend()
axs[1].legend(loc="center right")
plt.show()

balance = pd.DataFrame(balance)
print(balance.round(1))

#%%
# - The **sand** takes all the rain. There is no runoff, and the water reaches the water table slowly:
#   the soil above keeps draining after the storm.
# - The **silt loam** was already wet above the water table, so it has little room left, and it lets the
#   water in more slowly than it falls. It fills up during the storm, and then all the rain runs off.
#
# Soil moisture
# -------------
# The water content is the saturation times the porosity. The profiles are in the middle of the
# hillslope, at the start, during the storm, at its end and after the dry period.

fig, axs = plt.subplots(1, 2, figsize=(9, 4.5), sharex=True, sharey=True, layout="constrained")
misfit = {}
for ax, (name, simu) in zip(axs, simus.items()):
    parameters = soils[name]
    xyz = simu.read_outputs("xyz")
    column = np.arange(MIDDLE - 1, len(xyz), simu.DEM.size + sum(simu.DEM.shape) + 1)  # one node per level
    level_depth = surface - xyz["z"].to_numpy()[column]
    content = simu.read_outputs("sw")[0] * parameters["POROS"]
    labels = ["start", "3 h (rain)", "6 h (end of the rain)", "12 h", "36 h"]
    for i, (color, label) in enumerate(zip(plt.cm.viridis_r(np.linspace(0.1, 1, len(labels))), labels)):
        ax.plot(content.iloc[i, column], level_depth, color=color, label=label)
    ax.set(title=name, xlabel="water content (-)")

    # for the checks: water content expected from the pressure head (van Genuchten)
    psi = np.minimum(simu.read_outputs("psi").iloc[-1].to_numpy(), 0)
    n, residual = parameters["VGNCELL"], parameters["VGRMCCELL"]
    effective = (1 + (-psi / parameters["VGPSATCELL"]) ** n) ** (1 / n - 1)
    expected = residual + (parameters["POROS"] - residual) * effective
    misfit[name] = np.abs(content.iloc[-1].to_numpy() - expected).max()
axs[0].set_ylabel("depth (m)")
axs[0].invert_yaxis()
axs[0].legend()
plt.show()

#%%
# In the sand, a wet front moves down and the top dries again after the storm. The silt loam stays
# close to saturation everywhere: it holds its water by capillarity.
#
# Checks
# ------
# The runs must reach their end. The rain must be found in the soil or at the outlet, to within 2 % of
# the rain. Only the silt loam must give runoff. The water content must follow the retention curve
# given to CATHY, to within 0.001 (-).

error = 100 * (balance.loc["stored in the soil (mm)"] + balance.loc["runoff at the outlet (mm)"]
               - balance.loc["rain (mm)"]) / balance.loc["rain (mm)"]
print("Water balance error (%):", error.round(2).to_dict())
print("Largest difference with the retention curve (-):", {name: f"{m:.1e}" for name, m in misfit.items()})

for name, simu in simus.items():
    assert np.isclose(simu.read_outputs("mbeconv")["TIME"].iloc[-1], T_END), f"{name}: the run stopped early"
    assert abs(error[name]) < 2, f"{name}: water is lost or created"
    assert misfit[name] < 1e-3, f"{name}: CATHY does not follow the retention curve"
runoff = balance.loc["runoff at the outlet (mm)"]
assert runoff["sand"] < 1 and runoff["silt loam"] > 30, "only the silt loam must give runoff"
ranking = properties["Ks (mm/h)"].unstack()
assert (ranking.loc["sand"] > ranking.loc["silt loam"]).all(), "the sand must be the more permeable soil"
