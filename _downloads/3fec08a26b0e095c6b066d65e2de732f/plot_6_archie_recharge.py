"""
Archie's parameters change the recharge
=======================================

CATHY does not use Archie's law. Its parameters matter when a resistivity survey is used to feed the
model: they turn the resistivity into a saturation, and the saturation is where the simulation starts.

This example does that with a survey whose answer is known:

1. a soil with a known saturation gives the resistivity that a perfect survey would measure;
2. the resistivity is converted back to a saturation, with the right Archie parameters and with others;
3. each saturation is the initial state of a CATHY run, with the same rain.

Only the Archie parameters differ between the runs. The reference is the run that starts from the
known saturation. The comparison uses the water stored in the soil, and the recharge: the water gained
below 1.7 m.

*Estimated time to run the example: 1 min*
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pyCATHY import cathy_tools
from pyCATHY.ERT.archie import values_per_soil_row
from pyCATHY.petro import Archie_resistivity, Archie_rho2sat
from pyCATHY.soil3d import SoilModel

#%%
# The soil
# --------
# A layer of cemented sand lies between 0.8 and 1.6 m in a loose sand. It is ten times less permeable.
# Both have the same porosity and the same retention curve, so that a saturation gives the same
# pressure head in both.

DAY = 86400
RAIN, T_RAIN, T_END = 2.5e-7, 8 * DAY, 20 * DAY  # m/s, s, s
NSTR, DEPTH = 15, 3.0

POROSITY = 0.41
VG_N, VG_RESIDUAL, VG_LENGTH = 1.6, 0.05, 0.3  # n (-), residual water content (-), 1/alpha (m)
retention = dict(ELSTOR=1e-5, POROS=POROSITY, VGNCELL=VG_N, VGRMCCELL=VG_RESIDUAL, VGPSATCELL=VG_LENGTH)
properties = {"sand": dict(Ks=5e-5, **retention), "cemented": dict(Ks=5e-6, **retention)}


def build(name):
    """Project with its grid and its soil: a nearly flat field of 6 m x 6 m, 3 m deep."""
    simu = cathy_tools.CATHY(dirName="./", prj_name=name)
    slope = np.linspace(0.06, 0, 6)
    simu.update_prepo_inputs(DEM=10 + slope[None, :] + slope[:, None], delta_x=1, delta_y=1,
                             nstr=NSTR, zratio=[1 / NSTR] * NSTR, base=DEPTH)
    simu.create_mesh_vtk()
    soil = SoilModel(simu, background="sand").add_layer("cemented", top=0.8, bottom=1.6)
    simu.update_soil(soil=soil.set_properties(properties))
    return simu, soil


#%%
# Saturation and pressure head are linked by the retention curve of van Genuchten.


def to_saturation(head):
    effective = (1 + (np.abs(head) / VG_LENGTH) ** VG_N) ** (1 / VG_N - 1)
    residual = VG_RESIDUAL / POROSITY
    return residual + (1 - residual) * effective


def to_pressure_head(saturation):
    residual = VG_RESIDUAL / POROSITY
    effective = np.clip((saturation - residual) / (1 - residual), 1e-3, 1)
    return -VG_LENGTH * (effective ** (VG_N / (1 - VG_N)) - 1) ** (1 / VG_N)


#%%
# The survey
# ----------
# The soil starts in equilibrium with a water table 4 m deep, below the model. Archie's law gives its
# resistivity. The cementation exponent ``m`` has one value per soil unit, matched by name.
# :meth:`~pyCATHY.cathy_tools.CATHY.map_prop_2mesh_markers` puts the values on the mesh nodes.

simu, soil = build("archie_survey")
depth = np.repeat(np.linspace(0, DEPTH, NSTR + 1), 7 * 7)  # of each node, level by level
known_saturation = to_saturation(depth - 4.0)


def on_nodes(value):
    """Value of each mesh node, from one number or from ``{soil unit: value}``."""
    if not isinstance(value, dict):
        return value
    rows = values_per_soil_row(value, soil, simu.zone)
    return np.array(simu.map_prop_2mesh_markers("m_Archie", list(rows))[1])


right = dict(rFluid=20.0, a=1.0, m={"sand": 1.5, "cemented": 2.2}, n=2.0)
resistivity = Archie_resistivity(known_saturation, porosity=POROSITY,
                                 **{name: on_nodes(value) for name, value in right.items()})
print(f"Resistivity between {resistivity.min():.0f} and {resistivity.max():.0f} ohm.m")

#%%
# From the resistivity to the saturation
# --------------------------------------
# The same resistivity is read with five sets of parameters. Each wrong set changes one parameter:
#
# - **m of the sand everywhere**: the cemented layer is not seen as a different soil;
# - **a = 0.8** instead of 1;
# - **water resistivity 30 % too high**: 26 instead of 20 ohm.m;
# - **n = 1.7** instead of 2.

cases = {
    "right parameters": right,
    "m of the sand everywhere": {**right, "m": 1.5},
    "a = 0.8": {**right, "a": 0.8},
    "water resistivity +30 %": {**right, "rFluid": 26.0},
    "n = 1.7": {**right, "n": 1.7},
}
start = {"known saturation": known_saturation}
for case, parameters in cases.items():
    start[case] = Archie_rho2sat(resistivity, porosity=POROSITY,
                                 **{name: on_nodes(value) for name, value in parameters.items()})

#%%
# One CATHY run per initial state
# -------------------------------
# It rains 22 mm per day for 8 days, then stays dry for 12 days. Nothing leaves through the sides and
# the bottom.


def run(number, saturation):
    simu, _ = build(f"archie_run_{number}")
    simu.update_ic(INDP=1, IPOND=0, pressure_head_ini=to_pressure_head(saturation))
    times = [0, T_RAIN, T_END]
    simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[RAIN, 0, 0])
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=times, no_flow=True)
    simu.update_parm(TIMPRTi=[T_RAIN, 10 * DAY, T_END], VTKF=0, DELTAT=60, DTMAX=7200)
    simu.run_processor(IPRT1=2, TRAFLAG=0)
    saturation, _ = simu.read_outputs("sw")
    return saturation.to_numpy().reshape(len(saturation), NSTR + 1, 7, 7)


saturation = {case: run(number, values) for number, (case, values) in enumerate(start.items())}

#%%
# Stored water and recharge
# -------------------------
# The saturation, times the porosity and the thickness around each node, is a depth of water.

level_depth = np.linspace(0, DEPTH, NSTR + 1)
thickness = np.full(NSTR + 1, DEPTH / NSTR)
thickness[[0, -1]] /= 2


def field_mean(nodes):
    """Mean over the field: the nodes of the border stand for smaller areas."""
    weight = np.ones(7)
    weight[[0, -1]] = 0.5
    return np.einsum("...ij,i,j->...", nodes, weight, weight) / weight.sum() ** 2


profile = {case: field_mean(values) for case, values in saturation.items()}  # (time, level)
water = {case: 1000 * POROSITY * thickness * values for case, values in profile.items()}  # mm
deep = level_depth > 1.7

table = pd.DataFrame({
    "stored at the start (mm)": {case: w[0].sum() for case, w in water.items()},
    "stored after 20 days (mm)": {case: w[-1].sum() for case, w in water.items()},
    "recharge (mm)": {case: (w[-1] - w[0])[deep].sum() for case, w in water.items()},
})
reference = table.loc["known saturation"]
table["recharge error (%)"] = 100 * (table["recharge (mm)"] / reference["recharge (mm)"] - 1)
print(f"Rain: {1000 * RAIN * T_RAIN:.0f} mm")
print(table.round(1).to_string())

#%%
# The right parameters give back the reference. The others start the model with too little or too much
# water, and the error grows on the way down: an error of 7 to 15 % on the stored water becomes an
# error of 50 to 90 % on the recharge. A soil that starts too dry keeps more of the rain in its
# upper part, and lets less through, because an unsaturated soil conducts less water when it is dry.
#
# Using the ``m`` of the sand everywhere only changes the cemented layer, but the recharge has to go
# through this layer.

fig, axs = plt.subplots(1, 3, figsize=(12, 4.5), layout="constrained")
colors = dict(zip(table.index, ["black", "tab:green", "tab:red", "tab:orange", "tab:blue", "tab:purple"]))
for case, values in profile.items():
    style = dict(color=colors[case], lw=4, alpha=0.3) if case == "known saturation" else dict(color=colors[case])
    axs[0].plot(values[0], level_depth, label=case, **style)
    axs[1].plot(values[-1], level_depth, **style)
for ax, title in zip(axs, ["saturation at the start", "saturation after 20 days"]):
    ax.axhspan(0.8, 1.6, color="0.9", zorder=0)
    ax.set(title=title, xlabel="saturation (-)", ylim=(DEPTH, 0))
axs[0].set_ylabel("depth (m), cemented layer in grey")
bars = axs[2].barh(table.index, table["recharge (mm)"], color=[colors[case] for case in table.index])
axs[2].bar_label(bars, fmt="%.1f", padding=3)
axs[2].axvline(reference["recharge (mm)"], color="black", ls=":")
axs[2].set_xlim(0, 1.2 * table["recharge (mm)"].max())
axs[2].invert_yaxis()
axs[2].set(title="recharge below 1.7 m", xlabel="water (mm)")
fig.legend(*axs[0].get_legend_handles_labels(), loc="outside lower center", ncols=3, frameon=False)
plt.show()

#%%
# Checks
# ------
# The right parameters must give back the known saturation and its recharge, every run must store the
# rain, and a drier start must give less recharge.

assert np.allclose(start["right parameters"], known_saturation), "Archie's law is not inverted"
assert abs(table.loc["right parameters", "recharge error (%)"]) < 1, "the reference is not found again"
gain = table["stored after 20 days (mm)"] - table["stored at the start (mm)"]
assert np.allclose(gain, 1000 * RAIN * T_RAIN, rtol=0.02), "the rain is not all stored"
drier = table["stored at the start (mm)"] < reference["stored at the start (mm)"] - 1
wrong = table.index[2:]
assert (drier[wrong] == (table["recharge error (%)"][wrong] < 0)).all(), "a drier start gives more recharge"
print("All checks passed")
