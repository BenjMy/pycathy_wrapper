"""A layered ic must set the prior state at cycle 0 only: at later cycles the analysed
pressure head (written just before by _update_states_from_analysis) must survive."""
import numpy as np
from pyCATHY.DA.cathy_DA import DA


def stub():
    d = DA.__new__(DA)
    d.project_name = "p"
    d.calls = []
    d.mapped = []
    d.map_prop_2mesh_markers = lambda name, values, **k: d.mapped.append(values)
    d.update_ic = lambda **k: d.calls.append(k)
    return d


def draws(layer):
    """Entry of one layer: 4 members around -layer. The *_withLayers array repeats this law over all layers."""
    values = -float(layer) - 0.1 * np.arange(4)
    return {"pert_control_name": "layers", "ini_perturbation": values,
            f"ini_ic{layer}_withLayers": np.tile(values, (3, 1))}


ENTRY = {f"ic{layer}": draws(layer) for layer in range(3)}


def test_cycle0_applies_prior_layers():
    d = stub()
    d._update_ic_member(0, ENTRY, 1, "ic0", False)
    assert len(d.calls) == 1


def test_later_cycles_do_not_overwrite_the_analysed_state(capsys):
    d = stub()
    d._update_ic_member(2, ENTRY, 1, "ic0", False)
    assert d.calls == []
    assert "[DA-PARAM]" in capsys.readouterr().out


def test_every_layer_keeps_its_own_distribution():
    """The last layer written used to give its mean and sd to all the layers."""
    d = stub()
    for key in ENTRY:
        d._update_ic_member(0, ENTRY, 1, key, False)
    for values in d.mapped:
        np.testing.assert_allclose(values, [-0.1, -1.1, -2.1])
