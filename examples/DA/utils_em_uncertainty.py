"""Uncertain soil, water, Archie law, forcing and instrument for the plot of ``utils_grass_trees.py``.

A source of uncertainty is drawn from the same statistics for the true plot and for the members of the ensemble, with
different random numbers: the members know how uneven the plot is, not where.
"""
import os
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

import utils_grass_trees as plot
from pyCATHY.DA import cathy_DA
from pyCATHY.importers import cathy_inputs

SOURCES = ("soil", "water", "archie", "forcing", "instrument")
N_LAYERS, N_CELLS = len(plot.NODE_DEPTHS) - 1, plot.N_PIXELS**2

# --- statistics ------------------------------------------------------------------------------------------------------
CORRELATION = (10.0, 0.5)                                 # correlation lengths, horizontal and vertical (m)
PLOT_SHARE = 0.3                                          # share of the soil variance that is common to the whole plot
SD_LN_KS, SD_LN_PSI_S, SD_LN_N1, SD_POROSITY = 1.0, 0.3, 0.15, 0.03  # ln Ks, ln 1/alpha, ln (n - 1), porosity
KS_PSI_S = -0.6                                           # correlation: a more permeable soil drains at a lower suction
SD_LN_HEAD = 0.4                                          # uneven part of the starting head, ln
SD_ARCHIE = {"rFluid_Archie": 0.75, "n_Archie": 0.15}     # 15 % of the water resistivity; exponent
SD_RAIN, SD_ET = 0.10, 0.15                               # relative
SD_GAIN, SD_OFFSET = 0.05, 1.0                            # of a coil, the same in every survey: relative, and mS/m


def _correlation(points, length):
    points = np.asarray(points, dtype=float).reshape(len(points), -1)
    return np.exp(-np.linalg.norm(points[:, None] - points[None], axis=-1) / length)


def random_field(xy, depth, rng):
    """Standard normal field (depth, position) with an exponential correlation over ``CORRELATION``."""
    root = [np.linalg.cholesky(_correlation(p, length) + 1e-9 * np.eye(len(p)))
            for p, length in ((depth, CORRELATION[1]), (xy, CORRELATION[0]))]
    return root[0] @ rng.standard_normal((len(depth), len(xy))) @ root[1].T


def _raster(n):
    """Positions of ``n`` x ``n`` points, row by row, as CATHY numbers the pixels and the surface nodes."""
    x, y = np.meshgrid(np.arange(n) * plot.PIXEL, -np.arange(n) * plot.PIXEL)
    return np.column_stack([x.ravel(), y.ravel()])


def soil_table(rng=None):
    """Soil properties per (zone, layer): the loam of the plot, or a heterogeneous soil around it."""
    index = pd.MultiIndex.from_product([range(1, N_CELLS + 1), range(1, N_LAYERS + 1)], names=["zone", "layer"])
    table = pd.DataFrame({k: v[0] for k, v in plot.SOIL.items()}, index=index, dtype=float)
    if rng is None:
        return table
    depth = (plot.NODE_DEPTHS[1:] + plot.NODE_DEPTHS[:-1]) / 2

    def normal():
        uneven = random_field(_raster(plot.N_PIXELS), depth, rng).T.ravel()   # zone by zone
        return np.sqrt(PLOT_SHARE) * rng.standard_normal() + np.sqrt(1 - PLOT_SHARE) * uneven

    ks, own, n1, porosity = (normal() for _ in range(4))
    table[["PERMX", "PERMY", "PERMZ"]] *= np.exp(SD_LN_KS * ks)[:, None]
    table["VGPSATCELL"] *= np.exp(SD_LN_PSI_S * (KS_PSI_S * ks + np.sqrt(1 - KS_PSI_S**2) * own))
    table["VGNCELL"] = 1 + (table["VGNCELL"] - 1) * np.exp(SD_LN_N1 * n1)
    table["POROS"] = np.clip(table["POROS"] + SD_POROSITY * porosity, 0.30, 0.55)
    return table


@dataclass
class Draw:
    """One realisation of the uncertain sources; a source left out keeps the value of the reference plot."""

    soil: pd.DataFrame = None
    head: np.ndarray = None                               # factor on the starting head of every node
    archie: dict = field(default_factory=dict)
    rain: float = 1.0
    et: float = 1.0
    gain: np.ndarray = None                               # per coil
    offset: np.ndarray = None


def draw(sources, n_coils, *seed):
    """Realisation of ``sources``. A source has its own random numbers, so it does not depend on the others."""
    rng = {s: np.random.default_rng([SOURCES.index(s), *seed]) for s in sources}
    d = Draw(gain=np.ones(n_coils), offset=np.zeros(n_coils))
    if "soil" in rng:
        d.soil = soil_table(rng["soil"])
    if "water" in rng:
        d.head = np.exp(SD_LN_HEAD * random_field(_raster(plot.N_PIXELS + 1), plot.NODE_DEPTHS, rng["water"])).ravel()
    if "archie" in rng:
        d.archie = {k: plot.ARCHIE[k][0] + sd * rng["archie"].standard_normal() for k, sd in SD_ARCHIE.items()}
    if "forcing" in rng:
        d.rain, d.et = np.maximum(1 + np.array([SD_RAIN, SD_ET]) * rng["forcing"].standard_normal(2), 0.3)
    if "instrument" in rng:
        d.gain = 1 + SD_GAIN * rng["instrument"].standard_normal(n_coils)
        d.offset = SD_OFFSET * rng["instrument"].standard_normal(n_coils)
    return d


def data_covariance(eca, noise):
    """Covariance of a survey (rows, coils) flattened row by row: independent noise (%), plus the gain and the offset of
    each coil, which all the positions of the survey share."""
    n_rows, n_coils = eca.shape
    d = eca.ravel()
    same_coil = np.kron(np.ones((n_rows, n_rows)), np.eye(n_coils))
    return np.diag((noise / 100 * d) ** 2) + same_coil * (SD_GAIN**2 * np.outer(d, d) + SD_OFFSET**2)


def model_error_covariance(log_eca, shrink=0.1):
    """Covariance of ln ECa between the uncertain realisations of a survey: array (realisation, datum).

    With fewer realisations than data the sample covariance is noisy: a share ``shrink`` of it is kept on the diagonal
    only.
    """
    sample = np.cov(log_eca, rowvar=False)
    return (1 - shrink) * sample + shrink * np.diag(np.diag(sample))


class UncertainPlot(cathy_DA.DA):
    """DA in which every member has its own soil, uneven starting water and forcing (``members``: list of `Draw`)."""

    members = ()
    _inputs_written = False
    smoother = False

    def _update_ic_member(self, cycle_nb, dict_parm_pert, ens_nb, key, shellprint_update):
        if not self.members or self.members[ens_nb].head is None:
            return super()._update_ic_member(cycle_nb, dict_parm_pert, ens_nb, key, shellprint_update)
        if cycle_nb == 0:
            head = dict_parm_pert[key]["ini_perturbation"][ens_nb] * self.members[ens_nb].head
            self.update_ic(INDP=1, IPOND=0, pressure_head_ini=head, filename=os.path.join(os.getcwd(), "input", "ic"),
                           backup=False, shellprint_update=shellprint_update)

    def _run_ensemble_hydrological_model(self, *args, **kwargs):
        for j, member in enumerate(self.members):
            folder = os.path.join(self.workdir, self.project_name, f"DA_Ensemble/cathy_{j + 1}", "input")
            # the soil stays in the file of the member, which the update of the root depths reads and keeps
            if member.soil is not None and not self._inputs_written:
                _, feddes = cathy_inputs.read_soil(os.path.join(folder, "soil"), self.dem_parameters,
                                                   self.cathyH["MAXVEG"])
                self.update_soil(SPP_map=member.soil, FP_map=feddes, filename=os.path.join(folder, "soil"),
                                 backup=False, shellprint_update=False)
            # a filter writes the forcing of every window anew, the smoother runs the whole period each time
            if (member.rain, member.et) != (1.0, 1.0) and not (self.smoother and self._inputs_written):
                self._write_forcing(os.path.join(folder, "atmbc"), member)
        self._inputs_written = True
        return super()._run_ensemble_hydrological_model(*args, **kwargs)

    def _write_forcing(self, path, member):
        times, flux = plot.net_flux(member.rain, member.et)
        if not self.smoother:
            i = self.count_atmbc_cycle
            times, flux = [0.0, times[i + 1] - times[i]], flux[i:i + 2]
        with open(path, "w") as f:
            f.write("0\t1\tHSPATM\tIETO\n")
            for t, values in zip(times, flux):
                f.write(f"{t:.0f}\ttime\n")
                np.savetxt(f, values, fmt="%.3e")
