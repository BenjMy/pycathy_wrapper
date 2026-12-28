"""'unit' control: one value per unit of a 3D soil, over all its zones and layers."""
import re

import numpy as np
import pandas as pd
import pytest

from pyCATHY.DA import perturbate
from pyCATHY.DA.param_tables import _assign_soil_value
from pyCATHY.DA.scenario import validate_scenario
from pyCATHY.soil3d import SoilModel
from pyCATHY.tests.test_soil3d import CLAY, SAND, make_simu, rebuilt

NENS = 6


@pytest.fixture
def soil():
    soil = SoilModel(make_simu(), background="sand")
    soil.set_unit("clay", np.random.default_rng(0).random(soil.shape) > 0.6)
    return soil.set_properties({"sand": SAND, "clay": CLAY})


def scenario(soil, **changes):
    nom = [2e-5, 2e-9]
    return {
        "per_name": ["Ks"], "per_type": [["None", "None"]], "per_nom": [nom], "per_mean": [nom],
        "per_sigma": [[0.5, 0.5]], "sampling_type": ["lognormal"], "transf_type": ["log"],
        "pert_control_name": ["unit"], "unit_layers": soil.unit_layers(),
        "listUpdateParm": ["St. var.", "Ks0", "Ks1"], **changes,
    }


def soil_file_table(soil):
    """Soil table with layers from 0, as read back from the soil file."""
    zone, table = soil.to_cathy()
    table.index = table.index.set_levels(table.index.levels[1] - 1, level="layer")
    return zone, table


def test_every_cell_of_a_unit_gets_its_value(soil):
    zone, table = soil_file_table(soil)
    groups = list(soil.unit_layers().values())
    cols = ["PERMX", "PERMY", "PERMZ"]
    table[cols] = np.nan
    for k, value in enumerate([1e-4, 1e-8]):
        _assign_soil_value(table, "unit", k, cols, value, layer_groups=groups)
    table.index = table.index.set_levels(table.index.levels[1] + 1, level="layer")
    assert np.array_equal(rebuilt(zone, table, "PERMZ"), np.where(soil.mask("clay"), 1e-8, 1e-4))


def test_perturbation_has_one_entry_per_unit(soil):
    zone, table = soil_file_table(soil)

    class Sim:
        dem_parameters = {"base": 2.5}
        soil = soil_dict = dict(PCWLT=[-150.0], OMGC=[1.0], PZ=[1.0])

        def read_inputs(self, key, **kw):
            feddes = pd.DataFrame({"ZROOT": [0.4]}, index=pd.Index([1]))
            return {"soil": (table, feddes), "zone": (zone, {}),
                    "root_map": (np.ones(zone.shape), {})}[key]

    entries = [e for e in perturbate.perturbate(Sim(), scenario(soil), NENS)
               if re.match(r"Ks\d$", e["type_parm"])]
    assert [e["type_parm"] for e in entries] == ["Ks0", "Ks1"]
    assert all(e["layer_groups"] == list(soil.unit_layers().values()) for e in entries)
    out = perturbate.perturbate_parm({}, entries[1], "Ks1", entries[1]["mean"], entries[1]["sd"], "None",
                                     "lognormal", ensemble_size=NENS, nlayers=entries[1]["nlayers"])
    values = out["Ks1"]["ini_perturbation"]
    assert values.shape == (NENS,) and (values < 1e-6).all()


def test_validator(soil):
    zone, _ = soil.to_cathy()

    def errors(**changes):
        return validate_scenario(scenario(soil, **changes), nlayers=5, zone_raster=zone,
                                 raise_on_error=False)[0]

    assert not errors()
    assert any("unit_layers" in e for e in errors(unit_layers=None))
    assert any("does not match" in e for e in errors(unit_layers={"sand": [[1, [0]]], "clay": [[1, [1]]]}))
    assert any("several units" in e for e in errors(unit_layers={"sand": [[1, [0]]], "clay": [[1, [0]]]}))
    assert any("only supported" in e for e in errors(per_name=["porosity"]))
