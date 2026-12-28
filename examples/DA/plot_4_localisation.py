"""
Covariance localisation in the EnKF: with and without
=====================================================

With a small ensemble, the sample covariance between a state and a distant observation is noise.
An EnKF without localisation uses this noise to update states that the data cannot constrain: they
move by a random amount and their spread collapses. Localisation multiplies the state-observation
covariance by a distance-dependent weight (Gaspari-Cohn) that vanishes beyond ``2 L``.

This example needs no CATHY run: a 1D field of 100 nodes, 10 members, 6 observations in the left
half only. It calls the same analysis functions that ``DA.run_DA_sequential`` uses.

**Reference:** the truth of the synthetic field, and the spread of the ensemble before the analysis.

*Estimated time to run the notebook: a few seconds*
"""
#%%
import matplotlib.pyplot as plt
import numpy as np

from pyCATHY.DA import enkf
from pyCATHY.DA.localisation import build_localization_matrix

rng = np.random.default_rng(3)
n_nodes, N, n_obs, corr_len = 100, 10, 6, 8.0
x = np.linspace(0, 100, n_nodes)

#%%
# Truth, prior ensemble and observations
# --------------------------------------
# Smooth truth; prior members = a biased mean plus correlated noise (exponential covariance).
truth = np.sin(2 * np.pi * x / 60)
C = np.exp(-np.abs(x[:, None] - x[None, :]) / corr_len)
prior = 0.5 + np.linalg.cholesky(C + 1e-8 * np.eye(n_nodes)) @ rng.normal(0, 0.5, (n_nodes, N))
obs_idx = np.linspace(5, 45, n_obs).astype(int)            # data in the left half only
sigma = 0.05
data = truth[obs_idx] + rng.normal(0, sigma, n_obs)
R = np.eye(n_obs) * sigma**2
predicted = prior[obs_idx, :]                               # H x: observation operator = pick the node
param = np.zeros((1, N))                                    # no parameter updated here (required by the API)

#%%
# Analysis without localisation
# -----------------------------
common = dict(Sakov=False, inflate_states=1.0, inflate_params=1.0, jitter_params=0.0)
plain = enkf.enkf_analysis(data, R, param, prior, predicted, **common)[-2]

#%%
# Analysis with localisation
# --------------------------
# ``L`` has shape (n_state, n_obs). ``build_localization_matrix`` gives Gaspari-Cohn weights from the
# coordinates of the observations and of the nodes (here 1D: one column). Weights are zero beyond 2 L.
L = build_localization_matrix(x[obs_idx][:, None], x[:, None], 10.0)
loc = enkf.enkf_analysis_localized_with_inflation(data, R, prior, param, predicted, L=L, **common)[-2]

#%%
# Compare
# -------
obs_zone, far = x <= 55, x > 70
rmse = lambda a, m: np.sqrt(np.mean((a.mean(1)[m] - truth[m]) ** 2))
spread = lambda a, m: a.std(1, ddof=1)[m].mean()
for name, a in [('prior', prior), ('EnKF, no localisation', plain), ('EnKF, localised', loc)]:
    print(f"{name:24s} RMSE near data {rmse(a, obs_zone):.3f} | RMSE far {rmse(a, far):.3f} | spread far {spread(a, far):.3f}")

fig, ax = plt.subplots(1, 3, figsize=(12, 3.2), sharey=True)
for a_, (name, ens) in zip(ax, [('Prior', prior), ('No localisation', plain), ('Localised (L = 10 m)', loc)]):
    a_.plot(x, ens, color='C0', alpha=0.3, lw=0.8)
    a_.plot(x, ens.mean(1), 'C0', lw=2, label='ensemble mean')
    a_.plot(x, truth, 'k--', label='truth')
    a_.plot(x[obs_idx], data, 'r.', ms=9, label='data')
    a_.axvspan(70, 100, color='grey', alpha=0.12)
    a_.set_title(name)
    a_.set_xlabel('x (m)')
ax[0].legend(fontsize=7)
plt.tight_layout()

plt.show()

#%%
# In a CATHY run
# --------------
# Give one weight matrix per DA cycle to the ``DA`` object and choose the localised filter::
#
#     simu = DA(dirName='.', prj_name='my_project')
#     simu.localisationMatrix = [build_localization_matrix(obs_xyz, node_xyz, L=10.0)  # one (n_nodes, n_obs) per cycle
#                                for obs_xyz in obs_positions_per_cycle]
#     simu.run_DA_sequential(DA_type='enkf_analysis_localized_with_inflation', dict_obs=dict_obs,
#                            list_parm2update=list_parm2update, dict_parm_pert=dict_parm_pert,
#                            list_assimilated_obs=list_assimilated_obs)
#
# Without ``simu.localisationMatrix`` (the default) no localisation is applied. The weights must follow the order of
# the observations of each cycle. ``L`` is half of the support: nothing is updated beyond ``2 L``.

#%%
# Checks
# ------
# Near the data, both filters must reduce the error. Far from them, there is nothing to learn: the localised filter
# must leave the ensemble as it was, while the plain one loses a part of the spread.

for ens in (plain, loc):
    assert rmse(ens, obs_zone) < 0.7 * rmse(prior, obs_zone)
assert np.allclose(loc[far], prior[far])
assert spread(plain, far) < 0.9 * spread(prior, far)
