"""
Spin-up: start from a settled initial condition
===============================================

The initial state of a catchment is rarely known. A guessed water table gives a wrong storage, and the
model then spends months or years correcting it. These corrections look like hydrological results: a
hillslope that fills or drains for no other reason than the guess.

A **spin-up** (or warm-up) removes them. The model first repeats a typical year until its storage no
longer changes from one year to the next. The final state becomes the initial condition of the period
of interest.

This example simulates one dry year on a small hillslope, with and without spin-up, from two guesses:
a water table 0.5 m deep and a water table 2.9 m deep.

*Estimated time to run the example: 2 min*
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pyCATHY import cathy_tools
from pyCATHY.importers import cathy_outputs as out_CT

#%%
# The forcing
# -----------
# The net flux at the surface is the rain minus the potential evapotranspiration, one value per month
# of 30 days. The typical year, used for the spin-up, has a wet winter and a dry summer. The year of
# interest has the same summer but 40 % less water in the wet months.

DAY = 86400
MONTH = 30 * DAY
typical_year = np.array([2.5, 2, 1.5, 0.5, -0.5, -1, -1.5, -1.5, -0.5, 0.5, 1.5, 2])  # mm/day
dry_year = np.where(typical_year > 0, 0.6 * typical_year, typical_year)

print(f"Net input: {30 * typical_year.sum():.0f} mm in the typical year, "
      f"{30 * dry_year.sum():.0f} mm in the dry year")

#%%
# The hillslope
# -------------
# It measures 10 m x 10 m, with a slope of 6 % in both directions and 3 m of loam on an impermeable
# base. It is covered by plants, with the default root depth of 1 m. Water leaves through the roots, or
# as runoff where the soil is saturated.
#
# ``PMIN`` is the lowest pressure head allowed at the surface. Its default value (-5 m) is for bare
# soil: under plants that dry the soil further, CATHY would hold the surface at -5 m by adding water.
# A very low value switches it off.

NSTR, DEPTH = 12, 3.0
POROSITY = 0.43
loam = dict(PERMX=5e-6, PERMY=5e-6, PERMZ=5e-6, ELSTOR=1e-5, POROS=POROSITY,
            VGNCELL=1.56, VGRMCCELL=0.078, VGPSATCELL=0.28)


def run(name, monthly_flux, **initial_condition):
    """One CATHY run over the months of ``monthly_flux`` (mm/day), with one output per month."""
    simu = cathy_tools.CATHY(dirName="./", prj_name=f"spinup_{name}")
    slope = np.linspace(0.6, 0, 10)
    simu.update_prepo_inputs(DEM=10 + slope[None, :] + slope[:, None], delta_x=1, delta_y=1,
                             nstr=NSTR, zratio=[1 / NSTR] * NSTR, base=DEPTH)
    simu.create_mesh_vtk()
    simu.update_soil(SPP_map=dict(loam), PMIN=-1e35)

    times = [month * MONTH for month in range(len(monthly_flux) + 1)]
    simu.update_ic(**initial_condition)
    simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[*(monthly_flux / 1000 / DAY), 0])
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=[0, times[-1]], no_flow=True)
    simu.update_parm(TIMPRTi=times[1:], VTKF=0, DELTAT=600, DTMAX=2 * DAY)
    simu.run_processor(IPRT1=2, TRAFLAG=0)

    end = simu.read_outputs("mbeconv")["TIME"].iloc[-1]
    assert np.isclose(end, times[-1]), f"{name}: the run stopped early"
    return simu


#%%
# Two quantities describe the state of the hillslope: the water it stores and the depth of its water
# table. Both come from the values at the nodes, averaged over the hillslope.

level_depth = np.linspace(0, DEPTH, NSTR + 1)
thickness = np.full(NSTR + 1, DEPTH / NSTR)
thickness[[0, -1]] /= 2


def slope_mean(values):
    """Mean over the hillslope of (time, level, node) values: border nodes stand for smaller areas."""
    maps = values.reshape(*values.shape[:-1], 11, 11)
    cells = maps[..., 1:, :] + maps[..., :-1, :]
    return (cells[..., 1:] + cells[..., :-1]).mean(axis=(-1, -2)) / 4


def saturation_profile(simu):
    """Mean saturation, shape (time, level)."""
    saturation, _ = simu.read_outputs("sw")
    return slope_mean(saturation.to_numpy().reshape(-1, NSTR + 1, 121))


def storage(simu):
    """Water stored in the soil (mm)."""
    return 1000 * POROSITY * saturation_profile(simu) @ thickness


def water_table_depth(simu):
    """Mean depth of the water table (m), from the pressure head at the base of the soil."""
    head = simu.read_outputs("psi").to_numpy().reshape(-1, NSTR + 1, 121)
    return DEPTH - slope_mean(head[:, [-1]])[:, 0]


#%%
# The file ``hgatmsf`` gives the fluxes at the surface (m³/s). ``OVL. FLUX`` is the rain that runs off,
# plus the water that comes out of the saturated soil. The uptake by the roots is not in this file:
# the evapotranspiration is the rest of the water balance.

AREA = 100  # m²


def water_budget(simu):
    """Runoff, evapotranspiration and change in storage over the run (mm)."""
    flux = out_CT.read_hgatmsf(os.path.join(simu.workdir, simu.project_name, "output/hgatmsf"))
    to_mm = 1000 / AREA * flux["DELTAT"]
    rain = (flux["POT. FLUX"].clip(lower=0) * to_mm).sum()
    runoff = (flux["OVL. FLUX"] * to_mm).sum()
    change = storage(simu)[-1] - storage(simu)[0]
    return {"runoff": runoff, "evapotranspiration": rain - runoff - change, "storage change": change}


#%%
# Spin-up
# -------
# The typical year is repeated four times, from each of the two guesses.

N_YEARS = 4
guesses = {"shallow": 0.5, "deep": 2.9}  # depth of the water table (m)
colors = {"shallow": "#2a78d6", "deep": "#eb6834"}

spinup = {
    guess: run(f"{guess}_typical", np.tile(typical_year, N_YEARS), INDP=4, WTPOSITION=depth)
    for guess, depth in guesses.items()
}

fig, ax = plt.subplots(figsize=(9, 4), layout="constrained")
for guess, simu in spinup.items():
    ax.plot(np.arange(12 * N_YEARS + 1) / 12, storage(simu), color=colors[guess], lw=2,
            label=f"water table at {guesses[guess]} m")
ax.set(xlabel="years of spin-up", ylabel="water stored (mm)", xticks=range(N_YEARS + 1),
       title="The two guesses end in the same yearly cycle")
ax.grid(alpha=0.3)
ax.legend(title="initial guess", frameon=False)
plt.show()

#%%
# When is it long enough?
# -----------------------
# The spin-up is finished when the storage at the end of a year equals the storage one year before.
# The tolerance used here is 1 mm.

TOLERANCE = 1  # mm
yearly_change = pd.DataFrame(
    {guess: np.diff(storage(simu)[::12]) for guess, simu in spinup.items()},
    index=pd.RangeIndex(1, N_YEARS + 1, name="year"),
)
print("Change in storage during each year of spin-up (mm)")
print(yearly_change.round(1))

#%%
# The deep guess needs longer: the hillslope only gains what the winter brings and the summer leaves.
# A good guess therefore saves computing time, but both guesses lead to the same state.
#
# The year of interest
# --------------------
# The pressure heads at the end of the spin-up are the initial condition of the dry year
# (``INDP=1``: one value per node). For comparison, the dry year also starts directly from the two
# guesses.

dry = {}
for guess, depth in guesses.items():
    final_head = spinup[guess].read_outputs("psi").iloc[-1].to_numpy()
    dry[guess, "with spin-up"] = run(f"{guess}_dry_after", dry_year, INDP=1, pressure_head_ini=final_head)
    dry[guess, "without spin-up"] = run(f"{guess}_dry_direct", dry_year, INDP=4, WTPOSITION=depth)

fig, axs = plt.subplots(2, 2, figsize=(10, 6.5), sharex=True, sharey="row", layout="constrained")
months = np.arange(13)
for column, start in enumerate(["without spin-up", "with spin-up"]):
    for guess, style in {"shallow": "-", "deep": "--"}.items():
        simu = dry[guess, start]
        line = dict(color=colors[guess], ls=style, lw=2, label=f"water table at {guesses[guess]} m")
        axs[0, column].plot(months, storage(simu), **line)
        axs[1, column].plot(months, water_table_depth(simu), **line)
    axs[0, column].set_title(start)
    axs[1, column].set(xlabel="month of the dry year", xticks=range(0, 13, 2))
axs[0, 0].set_ylabel("water stored (mm)")
axs[1, 0].set_ylabel("water table depth (m)")
axs[1, 0].invert_yaxis()
for ax in axs.flat:
    ax.grid(alpha=0.3)
axs[0, 0].legend(title="initial guess", frameon=False)
plt.show()

#%%
# The soil moisture at the end of the summer shows the same. Without spin-up, the profile depends on
# the guess. With spin-up, it depends on the forcing and the soil only.

SUMMER_END = 9  # months
fig, axs = plt.subplots(1, 2, figsize=(8, 4.5), sharex=True, sharey=True, layout="constrained")
for ax, start in zip(axs, ["without spin-up", "with spin-up"]):
    for guess, style in {"shallow": "-", "deep": "--"}.items():
        ax.plot(POROSITY * saturation_profile(dry[guess, start])[SUMMER_END], level_depth,
                color=colors[guess], ls=style, lw=2, label=f"water table at {guesses[guess]} m")
    ax.set(title=start, xlabel="water content (-)")
    ax.grid(alpha=0.3)
axs[0].set_ylabel("depth (m)")
axs[0].invert_yaxis()
axs[0].legend(title="initial guess", frameon=False, loc="lower left")
fig.suptitle("End of the summer")
plt.show()

#%%
# What the guess does to the results
# ----------------------------------

budget = pd.DataFrame({
    f"{guesses[guess]} m, {start}": water_budget(dry[guess, start])
    for start in ("without spin-up", "with spin-up") for guess in guesses
}).T
print(f"Water budget of the dry year (mm), for {30 * dry_year[dry_year > 0].sum():.0f} mm of rain")
print(budget.round(0))

fig, axs = plt.subplots(1, 3, figsize=(10, 3.2), sharey=True, layout="constrained")
for ax, (term, values) in zip(axs, budget.items()):
    bars = ax.barh(budget.index, values, color=[colors["shallow"], colors["deep"]] * 2, height=0.6)
    ax.bar_label(bars, fmt="%.0f", padding=3)
    ax.axvline(0, color="0.3", lw=0.8)
    ax.margins(x=0.2)
    ax.set(title=term, xlabel="mm")
axs[0].invert_yaxis()
plt.show()

#%%
# The same dry year gives no runoff at all with the deep guess, and too much with the shallow one:
#
# - from the **deep** guess, the soil stores the winter rain and the plants lack water in summer. The
#   storage increases although the year is dry;
# - from the **shallow** guess, the hillslope starts too wet and sheds the excess as runoff;
# - **after the spin-up**, both guesses give the same budget. The dry year lowers the storage.
#
# For a real catchment, repeat measured years rather than an average one, and keep several of them if
# the years differ a lot. With a thick unsaturated zone or a deep aquifer, the spin-up can take decades:
# a first guess close to the measured water table then matters.
#
# Checks
# ------
# The spin-up must have settled, and a restart must begin with the state that the spin-up ended with.
# After a spin-up, the two guesses must give the same dry year.

assert (yearly_change.iloc[-1].abs() < TOLERANCE).all(), "the spin-up is too short"
for guess, simu in spinup.items():
    restart = saturation_profile(dry[guess, "with spin-up"])[0]
    assert np.allclose(restart, saturation_profile(simu)[-1], atol=2e-3), "wrong restart"
gap = {
    start: np.abs(storage(dry["shallow", start]) - storage(dry["deep", start])).max()
    for start in ("with spin-up", "without spin-up")
}
print("Largest difference between the two guesses (mm):", {k: round(float(v), 1) for k, v in gap.items()})
assert gap["with spin-up"] < 2 * TOLERANCE
assert gap["without spin-up"] > 100
# The plants cannot use more water than the potential evapotranspiration.
potential = -30 * dry_year[dry_year < 0].sum()
assert (budget["evapotranspiration"] < 1.01 * potential).all()
