"""Water balance per surface node, on a small box with a known answer."""
import numpy as np
import pytest

from pyCATHY import water_balance as wb

NX, NY, DX = 3, 2, 2.0
DEPTHS = np.array([0, 0.1, 0.3, 0.6, 1.0])
KS, POROSITY = 1e-6, 0.4


def box():
    """Nodes and tetrahedra of a box, numbered as in CATHY: layer by layer from the surface."""
    x, y = np.meshgrid(np.arange(NX + 1) * DX, np.arange(NY + 1) * DX)
    surface = np.c_[x.ravel(), y.ravel()]
    n = len(surface)
    nodes = np.vstack([np.c_[surface, np.full(n, 5.0 - d)] for d in DEPTHS])
    tetra = []
    for k in range(len(DEPTHS) - 1):
        for j in range(NY):
            for i in range(NX):
                a = j * (NX + 1) + i
                b, c, d = a + 1, a + NX + 1, a + NX + 2
                for t in ((a, b, d), (a, c, d)):
                    u, v = [q + k * n for q in t], [q + (k + 1) * n for q in t]
                    tetra += [[*u, v[0]], [u[1], u[2], v[0], v[1]], [u[2], v[0], v[1], v[2]]]
    return nodes, np.array(tetra), n


NODES, TETRA, N = box()
SOIL = {"K": np.full((len(TETRA), 3), KS), **{k: np.full(len(NODES), v) for k, v in (
    ("porosity", POROSITY), ("n", 1.6), ("psi_s", 0.3), ("elstor", 0.0))}}
DAY = 86400.0


def balance(psi, saturation, sink=0.0, rain=(0.0,), etp=(0.0,), steps=None, **kwargs):
    """Balance of one day, from the states at its start and end."""
    steps = [(DAY * (k + 1) / 24, DAY / 24) for k in range(24)] if steps is None else steps
    times = np.arange(len(rain)) * DAY / len(rain)
    options = dict(root_depth=0.35, irrigation=0.0) | kwargs
    return wb.balance_terms([0, DAY], psi, saturation, np.broadcast_to(sink, (2, N)), steps, times, rain, etp,
                            nodes=NODES, tetra=TETRA, n_surface=N, soil=SOIL, **options)


def uniform(value):
    return np.full((2, len(NODES)), value)


def test_volumes_and_areas_fill_the_box():
    assert wb.node_volumes(NODES, TETRA).sum() == pytest.approx(NX * NY * DX ** 2 * DEPTHS[-1])
    area = wb.surface_areas(NODES, TETRA, N)
    assert area.sum() == pytest.approx(NX * NY * DX ** 2)
    assert np.allclose(np.bincount(np.arange(len(NODES)) % N, wb.node_volumes(NODES, TETRA)), area * DEPTHS[-1])


def test_no_flow_at_hydrostatic_equilibrium():
    psi = np.tile(-1.0 + NODES[:, 2].max() - NODES[:, 2], (2, 1))
    ds = balance(psi, uniform(0.5))
    assert np.abs(ds.drainage).max() < 1e-9 and np.abs(ds.lateral).max() < 1e-9


@pytest.mark.parametrize("root_depth", [0.05, 0.35, 0.6])
def test_drainage_under_unit_gradient_is_the_conductivity(root_depth):
    ds = balance(uniform(-0.5), uniform(0.5), root_depth=root_depth)
    se = (1 + (0.5 / 0.3) ** 1.6) ** -(1 - 1 / 1.6)
    k = KS * np.sqrt(se) * (1 - (1 - se ** (1 / (1 - 1 / 1.6))) ** (1 - 1 / 1.6)) ** 2
    assert np.allclose(ds.drainage, k * DAY * 1000) and np.abs(ds.lateral).max() < 1e-9


def test_lateral_flow_goes_to_the_dry_side_and_conserves_water():
    psi = np.tile(-0.5 - NODES[:, 0], (2, 1)) + NODES[:, 2].max() - NODES[:, 2]
    ds = balance(psi, uniform(0.5)).isel(time=0)
    assert (ds.lateral[ds.x == 0] > 0).all() and (ds.lateral[ds.x == NX * DX] < 0).all()
    assert float((ds.lateral * ds.area).sum()) == pytest.approx(0, abs=1e-9)
    assert np.allclose(ds.lateral, ds.lateral_root + ds.lateral_below)


def test_water_taken_by_the_roots_closes_the_balance():
    etp, met = 5e-3 / DAY, 0.6                                    # the soil gives 60 % of the demand
    psi = np.tile(-1.0 + NODES[:, 2].max() - NODES[:, 2], (2, 1))
    sw = uniform(0.5)
    sw[1] -= met * 5e-3 / DEPTHS[-1] / POROSITY                   # the same loss at every depth
    ds = balance(psi, sw, sink=etp * met, etp=[etp]).isel(time=0)
    assert np.allclose(ds.et, 3.0) and np.allclose(ds.et_demand, 5.0) and np.allclose(ds.et_not_reported, 0)
    assert np.allclose(ds.closure, 0) and np.allclose(ds.storage_root + ds.storage_below, -3.0)


def test_et_during_rain_is_added_back():
    """12 h of rain above the demand, then 12 h of uptake: CATHY reports the second half only."""
    etp, rain = 4e-3 / DAY, [20e-3 / DAY, 0]
    ds = balance(uniform(-1.0), uniform(0.5), sink=np.array([[0.0] * N, [etp] * N]), rain=rain, etp=[etp, etp])
    assert np.allclose(ds.rain, 10) and np.allclose(ds.et, 4) and np.allclose(ds.et_not_reported, 2)


def test_irrigated_nodes_only():
    irrigation = np.zeros((1, N))
    irrigation[:, :3] = 8e-3 / DAY
    ds = balance(uniform(-1.0), uniform(0.5), rain=[2e-3 / DAY], irrigation=irrigation).isel(time=0)
    assert np.allclose(ds.irrigation[:3], 8) and np.allclose(ds.irrigation[3:], 0) and np.allclose(ds.rain, 2)


def test_a_step_takes_the_forcing_of_its_end():
    """CATHY gives a whole solver step the forcing at its end, also when the step started before a change."""
    steps = [(0.4 * DAY, 0.4 * DAY), (0.6 * DAY, 0.2 * DAY), (DAY, 0.4 * DAY)]
    ds = balance(uniform(-1.0), uniform(0.5), rain=[10e-3 / DAY, 0], etp=[0, 0], steps=steps)
    assert np.allclose(ds.rain, 4)


def test_root_transfer_is_not_et():
    ds = balance(uniform(-1.0), uniform(0.5), sink=1e-3 / DAY)
    assert np.allclose(ds.root_transfer, 1) and np.allclose(ds.et, 0)


def test_periods_and_groups():
    ds = balance(uniform(-1.0), uniform(0.5), rain=[2e-3 / DAY], etp=[1e-3 / DAY])
    for period in ("D", "W", "all", 0.5):
        assert np.allclose(wb.sum_periods(ds, period).rain.sum("period"), 2)
    with pytest.raises(ValueError, match="period"):
        wb.sum_periods(ds, "month")
    table = wb.mean_by_group(wb.sum_periods(ds, "all"), ["a"] * 4 + [None] * (N - 4))
    assert list(table.index) == [("a", 0.0)] and table.rain.iloc[0] == pytest.approx(2)


def test_wrong_forcing_is_refused():
    with pytest.raises(ValueError, match="rain"):
        balance(uniform(-1.0), uniform(0.5), rain=[-1.0])
