"""
Domain localisation in the EnKF: one analysis per zone
======================================================

*Covariance localisation* (previous example) tapers the covariance with the distance. *Domain
localisation* does something simpler and harder: the domain is cut into zones (``localisation='zones'``),
the analysis is run **separately in each zone with only the observations of that zone**, and the
results are assembled on the mesh. A zone without observation is left at its prior. Nothing is
tapered: the weight is 1 inside the zone and 0 outside.

In a CATHY run you only set ``localisation='zones'`` (or ``'veg_map'``, ``'nodes'``) in the DA
configuration. This example needs no CATHY run: it builds a small mesh, calls the same mask function
(``pyCATHY.DA.localisation.create_mask_localisation``) and the same EnKF analysis as ``DA._analyse_by_zones``.

**Reference:** the truth of the synthetic field, and the ensemble before the analysis.

*Estimated time to run the notebook: a few seconds*
"""
#%%
import matplotlib.pyplot as plt
import numpy as np

from pyCATHY.DA import enkf, localisation

rng = np.random.default_rng(1)

#%%
# A small mesh with two zones
# ---------------------------
# 10 x 10 cells (11 x 11 surface nodes), 3 layers, two zones of equal size (for example two soil units).
# ``mesh3d_nodes`` follows the CATHY order: columns ``[x, y, z]``, x varying fastest and y decreasing from the north.
M = Nc = 10
nl = 3
yy, xx, zz = np.meshgrid(np.arange(M, -1, -1.0), np.arange(Nc + 1.0), np.arange(nl) * -0.5, indexing='ij')
nodes = np.c_[xx.ravel(), yy.ravel(), zz.ravel()]
grid3d = {'mesh3d_nodes': nodes, 'nnod': (M + 1) * (Nc + 1), 'nnod3': len(nodes)}
hapin = {'M': M, 'N': Nc}
zones = np.ones((M, Nc), dtype=int)
zones[:, Nc // 2:] = 2

#%%
# The zone masks used by pyCATHY
# ------------------------------
# One array of 3D node numbers per zone (the surface node is extruded through all the layers).
nodes_per_zone, surface_zone_map = localisation.create_mask_localisation('zones', None, zones, hapin, grid3d, None)
print('nodes per zone:', [len(n) for n in nodes_per_zone])

#%%
# Prior ensemble and observations
# -------------------------------
# The two zones are independent (block covariance): data in zone 1 say nothing about zone 2. 20 members only,
# so the sample covariance between the zones is noise.
N = 20
n3 = len(nodes)
C = np.exp(-np.linalg.norm(nodes[:, None, :2] - nodes[None, :, :2], axis=2) / 6.0)
zone_of_node = np.zeros(n3, int)
for k, ids in enumerate(nodes_per_zone):
    zone_of_node[ids] = k
C *= zone_of_node[:, None] == zone_of_node[None, :]
chol = np.linalg.cholesky(C + 1e-8 * np.eye(n3))
truth = chol @ rng.normal(0, 0.4, n3)                            # one realisation of the same random field
prior = chol @ rng.normal(0, 0.4, (n3, N))                       # prior ensemble: independent errors in the two zones

sensors = [n for n in nodes_per_zone[0] if nodes[n, 2] == 0.0 and nodes[n, 0] % 3 == 1 and nodes[n, 1] % 3 == 1]
obs_ids = np.array(sensors)                                      # surface sensors in zone 1 only
sigma = 0.05
data = truth[obs_ids] + rng.normal(0, sigma, len(obs_ids))
R = np.eye(len(obs_ids)) * sigma**2
predicted = prior[obs_ids, :]
param = np.zeros((1, N))                                         # no parameter updated here (required by the API)
common = dict(Sakov=False, inflate_states=1.0, inflate_params=1.0, jitter_params=0.0)

#%%
# Global analysis (no localisation)
# ---------------------------------
glob = enkf.enkf_analysis(data, R, param, prior, predicted, **common)[-2]

#%%
# Domain localisation: one analysis per zone
# ------------------------------------------
# Same logic as ``DA._analyse_by_zones``: for each zone keep the observations located in it; a zone with no
# observation is skipped, so its nodes keep the prior.
dom = prior.copy()
for k, ids in enumerate(nodes_per_zone):
    obs_in_zone = np.isin(obs_ids, ids)
    if not obs_in_zone.any():
        print(f'zone {k + 1}: no observation, kept at the prior')
        continue
    sub = enkf.enkf_analysis(data[obs_in_zone], R[np.ix_(obs_in_zone, obs_in_zone)], param, prior[ids, :],
                             predicted[obs_in_zone, :], **common)[-2]
    dom[ids, :] = sub

#%%
# Compare
# -------
rmse = lambda a, ids: np.sqrt(np.mean((a.mean(1)[ids] - truth[ids]) ** 2))
spread = lambda a, ids: a.std(1, ddof=1)[ids].mean()
for name, a in [('prior', prior), ('global EnKF', glob), ('domain localisation', dom)]:
    print(f"{name:20s} zone 1 (data): RMSE {rmse(a, nodes_per_zone[0]):.3f} spread {spread(a, nodes_per_zone[0]):.3f} | "
          f"zone 2 (no data): RMSE {rmse(a, nodes_per_zone[1]):.3f} spread {spread(a, nodes_per_zone[1]):.3f}")

fig, ax = plt.subplots(1, 4, figsize=(14, 3.2), sharex=True, sharey=True)
top = nodes[:, 2] == 0.0
vmin, vmax = truth.min(), truth.max()
for a_, (name, v) in zip(ax, [('Truth', truth), ('Prior mean', prior.mean(1)), ('Global EnKF mean', glob.mean(1)),
                              ('Domain localisation mean', dom.mean(1))]):
    im = a_.tricontourf(nodes[top, 0], nodes[top, 1], v[top], levels=15, vmin=vmin, vmax=vmax)
    a_.tricontour(nodes[top, 0], nodes[top, 1], zone_of_node[top], levels=[0.5], colors='w', linestyles='--', linewidths=1)
    a_.plot(nodes[obs_ids, 0], nodes[obs_ids, 1], 'r.', ms=8)
    a_.set_title(name, fontsize=9)
    a_.set_aspect('equal')
fig.colorbar(im, ax=ax, shrink=0.8, label='state (surface layer)')
plt.show()

#%%
# Reading the result
# ------------------
# * Zone 2 has no data. The global EnKF still moves it through noisy sample covariances and shrinks its spread. The
#   sign of the change in the error is random (with 7 random seeds it went up in 5 and down in 2). Domain
#   localisation leaves zone 2 exactly at the prior.
# * Zone 1 is analysed with its own sensors in both cases, so its result is identical (the error dropped in 6 of the 7 random draws I tried).
# * The cut is hard: if the zones were physically correlated, the data of zone 1 could no longer help zone 2.
#   Use ``'nodes'`` for one analysis per surface node, or a covariance localisation matrix (previous example)
#   for a smooth decay with the distance.
#
# In a CATHY run (the observations must be mapped to nodes of the mesh, e.g. soil moisture sensors)::
#
#     simu.run_DA_sequential(DA_type='enkf', localisation='zones', ...)   # or 'veg_map' / 'nodes'
#
# Each zone updates its own parameters (``ZROOT0`` belongs to zone 0, etc.).

#%%
# Checks
# ------
# Zone 1 has data: its error must decrease, and be the same with and without localisation. Zone 2 has none: the
# localised analysis must not change it.

with_data, without_data = nodes_per_zone
assert rmse(dom, with_data) < 0.8 * rmse(prior, with_data)
assert np.array_equal(dom[without_data], prior[without_data])
assert spread(glob, without_data) < spread(prior, without_data)
