"""Prior sampling of perturbate_parm (DA_ERT_improvement_plan P01-P05).

P01 uniform in the scalar path, P02 ``sampling_type`` honoured with bounds, P03 lognormal checks,
P04 Archie bounds and exact names, P05 exact-name dispatch.
"""
import importlib.util
import pathlib

import numpy as np
import pytest

from pyCATHY.DA import perturbate
from pyCATHY.DA.scenario import validate_scenario

_spec = importlib.util.spec_from_file_location(
    "examples_helpers", pathlib.Path(__file__).with_name("test_scenario_examples.py"))
H = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(H)

N = 4000


def _draw(type_parm, mean, sd, sampling_type, clip_min=None, clip_max=None, nens=N, **extra):
    parm = {"type_parm": type_parm, "nominal": mean, "mean": mean, "sd": sd,
            "per_type": None, "clip_min": clip_min, "clip_max": clip_max, **extra}
    out = perturbate.perturbate_parm({}, parm=parm, type_parm=type_parm, mean=mean, sd=sd,
                                     sampling_type=sampling_type, ensemble_size=nens, per_type=None,
                                     savefig=False)
    return np.asarray(out[type_parm]["ini_perturbation"], dtype=float)


# ---- P01: uniform in the scalar path -------------------------------------------------------
@pytest.mark.parametrize("name, mean, sd, bounds", [
    ("ic", -1.0, 0.3, (-1.4, -0.6)),
    ("Ks", 1e-4, 2e-5, (8e-5, 1.2e-4)),
    ("thetar_VG", 0.1, 0.05, (0.05, 0.15)),
])
def test_uniform_scalar_fills_the_bounds(name, mean, sd, bounds):
    np.random.seed(0)
    x = _draw(name, mean, sd, "uniform", *bounds)
    assert np.all(x >= bounds[0]) and np.all(x <= bounds[1])
    span = bounds[1] - bounds[0]
    # mean +/- sqrt(3) sd is wider than the bounds: the uniform law covers the whole bounded range
    assert x.min() - bounds[0] < 0.01 * span and bounds[1] - x.max() < 0.01 * span


def test_uniform_without_bounds_has_the_requested_mean_and_sd():
    np.random.seed(1)
    x = _draw("Ks", 1.0, 0.2, "uniform")
    assert abs(x.mean() - 1.0) < 0.02 and abs(x.std() - 0.2) < 0.02


# ---- P02: sampling_type honoured with and without bounds ------------------------------------
@pytest.mark.parametrize("name, mean, sd, bounds", [
    ("Ks", 1e-4, 0.5, (5e-5, 2e-4)),       # generic family
    ("ZROOT", 0.5, 0.3, (0.2, 1.0)),
    ("porosity", 0.4, 0.2, (0.3, 0.5)),
    ("PCREF", 2.0, 0.3, (1.5, 3.0)),
])
@pytest.mark.parametrize("law", ["normal", "lognormal", "uniform"])
def test_every_law_stays_inside_the_bounds(name, mean, sd, bounds, law):
    np.random.seed(2)
    # the normal sd must be in physical units, the lognormal sd is the std of ln(x)
    sd_ = sd * mean if law == "normal" else sd
    x = _draw(name, mean, sd_, law, *bounds)
    assert np.all(x >= bounds[0]) and np.all(x <= bounds[1])
    assert np.all(np.isfinite(x))


def test_bounded_lognormal_is_not_a_truncated_normal():
    """With bounds the law used to be a truncated normal whatever sampling_type said."""
    np.random.seed(3)
    x = _draw("Ks", 1.0, 0.5, "lognormal", 0.1, 10.0)
    logs = np.log(x)
    assert abs(np.median(x) - 1.0) < 0.05          # median = mean (center "median")
    assert abs(logs.std() - 0.5) < 0.03            # sd = std of ln(x)
    assert np.mean(x) > np.median(x)               # right-skewed, unlike a normal


def test_normal_draws_are_unchanged_for_the_same_seed():
    """'normal' keeps the exact draws of the old code: np.random.normal / truncnorm."""
    np.random.seed(4)
    x = _draw("Ks", 2.0, 0.1, "normal")
    np.random.seed(4)
    assert np.array_equal(x, np.random.normal(2.0, 0.1, N))
    np.random.seed(5)
    y = _draw("ic", -1.0, 0.2, "normal", -1.3, -0.8)
    np.random.seed(5)
    assert np.array_equal(y, perturbate.sampling_dist_trunc(-1.3, -0.8, N, loc=-1.0, scale=0.2))


def test_porosity_honours_per_bounds():
    """The scalar porosity branch used [0, 1] whatever the scenario bounds were."""
    np.random.seed(6)
    x = _draw("porosity", 0.4, 0.2, "normal", 0.35, 0.45)
    assert x.min() >= 0.35 and x.max() <= 0.45
    x = _draw("porosity", 0.4, 0.5, "normal")      # no scenario bounds: still the physical [0, 1]
    assert x.min() >= 0 and x.max() <= 1


@pytest.mark.parametrize("law", ["uniform", "lognormal", "normal"])
def test_layers_honour_the_law(law):
    np.random.seed(7)
    out = perturbate.perturbate_parm_by_layers("Ks0", 2000, 3, mean=1.0, sd=0.3, nominal=1.0,
                                               clip_min=0.5, clip_max=1.5, sampling_type=law)
    assert out.shape == (3, 2000)
    assert out.min() >= 0.5 and out.max() <= 1.5
    if law == "uniform":
        assert abs(out.mean() - 1.0) < 0.02 and abs(out.std() - 0.3) < 0.02


def test_scenario_sampling_type_reaches_every_entry():
    sc = H._scenario("porosity", "zone", [0.4, 0.3], [0.05, 0.05], ["porosity0"])
    sc["sampling_type"] = [["uniform", "uniform"]]
    entries = perturbate.perturbate(H.Sim(), sc, 8)
    assert entries and all(e["sampling_type"] == "uniform" for e in entries)


def test_scenario_without_sampling_type_keeps_normal_for_zroot():
    sc = H._scenario("ZROOT", None, [0.4, 0.6, 0.8], [0.05] * 3, ["ZROOT0"])
    del sc["sampling_type"]
    sc["per_type"] = ["None"]
    entries = perturbate.perturbate(H.Sim(), sc, 8)
    assert entries and all(e["sampling_type"] == "normal" for e in entries)


# ---- P03: lognormal -------------------------------------------------------------------------
@pytest.mark.parametrize("bounds", [(None, None), (-5.0, -0.1)])
def test_lognormal_with_a_negative_mean_raises(bounds):
    with pytest.raises(ValueError, match="mean > 0"):
        _draw("ic", -1.0, 0.2, "lognormal", *bounds)


def test_lognormal_mean_center_recovers_the_mean():
    np.random.seed(8)
    x = _draw("Ks", 2.0, 0.4, "lognormal", lognormal_center="mean", nens=40000)
    assert abs(x.mean() / 2.0 - 1) < 0.02


def test_validator_rejects_lognormal_with_negative_mean():
    sc = H._scenario("ic", None, -1.0, 0.2, ["St. var."])
    sc["sampling_type"] = ["lognormal"]
    errors, _ = validate_scenario(sc, raise_on_error=False)
    assert any("per_mean > 0" in e for e in errors)


# ---- P04: Archie -----------------------------------------------------------------------------
def test_archie_uses_the_scenario_bounds():
    np.random.seed(9)
    x = _draw("a_Archie", 0.5, 0.5, "normal", 0.1, 1.0)
    assert x.min() >= 0.1 and x.max() <= 1.0


def test_archie_defaults_apply_without_bounds_and_law_is_honoured():
    np.random.seed(10)
    x = _draw("m_Archie", 2.0, 1.0, "normal")
    assert x.min() >= 1.3 and x.max() <= 3.0
    u = _draw("n_Archie", 2.0, 0.2, "uniform")
    assert abs(u.std() - 0.2) < 0.02


def test_archie_layered_names_dispatch():
    assert perturbate.parameter_family("a_Archie2") == "archie"
    assert perturbate.parameter_family("rFluid_Archie") == "archie"


# ---- P05: exact-name dispatch -----------------------------------------------------------------
@pytest.mark.parametrize("name", ["s", "icx", "Ks_x", "VG", "Archie", "xporosity", "atmbcX"])
def test_unknown_names_raise(name):
    with pytest.raises(ValueError, match="unknown parameter"):
        _draw(name, 1.0, 0.1, "normal")


@pytest.mark.parametrize("name, family", [("ic", "ic"), ("ic3", "ic"), ("Ks0", "generic"), ("zroot1", "zroot"),
                                          ("ZROOT", "zroot"), ("n_VG2", "vg"), ("porosity1", "porosity"),
                                          ("atmbc0", "atmbc"), ("WTPOSITION", "generic"), ("PCREF0", "generic")])
def test_known_names_dispatch(name, family):
    assert perturbate.parameter_family(name) == family


def test_unknown_sampling_type_raises():
    with pytest.raises(ValueError, match="sampling_type"):
        _draw("Ks", 1.0, 0.1, "gamma")
