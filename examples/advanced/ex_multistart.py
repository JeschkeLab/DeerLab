# %%
"""
Multi-start fitting of a multi-Gaussian distance distribution
=============================================================

How to use multi-start fitting to avoid local minima, and how to read its results.

A fit of a parametric model starts from one set of start values (``par0``) and finds the nearest minimum of
the least-squares objective. With several Gaussian components, that minimum is not always the best one: a
component can end up outside the distance range or merged with another one. With ``multistart``, the fit is
run from several start points and the best fit is returned. The first start point is always ``par0``, so a
multi-start fit is never worse than a single fit.
"""

import numpy as np
import matplotlib.pyplot as plt
from copy import deepcopy
import deerlab as dl

# %%
# Simulated data
# --------------
# A 4-pulse DEER signal of a distance distribution with three Gaussian components at 2.5, 3.5 and 4.8 nm. The
# data are simulated with two dipolar pathways: the main one (refocusing at ``tau1``) and a weak one (2% of the
# echo, refocusing at ``tau1+tau2``). They are fitted with the main pathway only, as is often done.

tau1, tau2 = 0.5, 5.0                   # Inter-pulse delays, μs
t = np.arange(0.1, tau2 + tau1, 0.016)  # Dipolar evolution time, μs
r = np.linspace(1.5, 7, 200)            # Distance axis, nm

Pmodel = deepcopy(dl.dd_gauss3)
truth = dict(mean1=2.5, std1=0.15, mean2=3.5, std2=0.2, mean3=4.8, std3=0.25, amp1=0.3, amp2=0.4, amp3=0.3)
Vsim = dl.dipolarmodel(t, r, Pmodel=Pmodel, experiment=dl.ex_4pdeer(tau1, tau2, pathways=[1, 4]))
Vexp = Vsim(lam1=0.4, lam4=0.02, reftime1=tau1, reftime4=tau1 + tau2, conc=150, **truth) + dl.whitegaussnoise(t, 0.01, seed=0)

# Model fitted to the data: the main pathway only
Vmodel = dl.dipolarmodel(t, r, Pmodel=Pmodel, experiment=dl.ex_4pdeer(tau1, tau2, pathways=[1]))

# %%
# Single fit and multi-start fit
# ------------------------------
# For dipolar models, ``multistart=10`` varies the start values of the distance distribution parameters (here
# the means and widths of the Gaussians) over their bounds. The means are only sampled within the distance
# axis ``r``. The experiment and background parameters (``reftime``, ``mod``, ``conc``) start from ``par0``.

single = dl.fit(Vmodel, Vexp)
multi = dl.fit(Vmodel, Vexp, multistart=10)

print(f"Single fit:      reduced chi2 = {single.stats['chi2red']:.3f}, means = {single.mean1:.2f}, {single.mean2:.2f}, {single.mean3:.2f} nm")
print(f"Multi-start fit: reduced chi2 = {multi.stats['chi2red']:.3f}, means = {multi.mean1:.2f}, {multi.mean2:.2f}, {multi.mean3:.2f} nm")

# %%
# The single fit pushes one Gaussian outside the distance axis and describes the data with the other two.
# The multi-start fit finds all three components.
#
# Nothing more is needed to use the result: ``multi`` is the best fit. To check how the runs went, print
# ``multi.multistart``. It shows one row per distinct minimum, with the number of runs that reached it and its
# cost. Runs with the same cost count as one minimum, even if they differ in the parameters of a component with
# zero amplitude or in the order of the components.

print(multi.multistart)

# %%
# If several minima have almost the same cost, the data cannot distinguish them. Their parameters are in
# ``multi.multistart.basins``, and the fitted parameters of every run in ``multi.multistart.nonlin``.
#
# Other options:
#
# * ``multistart={'starts': 10, 'parameters': ['mean1', 'mean2', 'mean3']}`` varies only the named parameters.
# * ``multistart={'grids': {'mean1': [2, 3, 4]}}`` starts from given values instead of random ones.
# * ``cores=4`` runs the starts in parallel; ``seed`` changes the random start points.
#
# Multi-start cannot be combined with ``bootstrap``. Run the multi-start fit first, then bootstrap from its
# solution: ``dl.fit(Vmodel, Vexp, par0=multi.multistart.nonlin[multi.multistart.best], bootstrap=100)``.

# %%
# Plot the fits
# -------------

fig, axs = plt.subplots(2, 1, figsize=[6, 7])
violet, grey = '#4550e6', '#909090'

axs[0].plot(t, Vexp, '.', color='grey', label='Data')
axs[0].plot(t, single.model, color=grey, linewidth=2, label='Single fit')
axs[0].plot(t, multi.model, color=violet, linewidth=2, label='Multi-start fit')
axs[0].set_xlabel('$t$ (μs)')
axs[0].set_ylabel('$V(t)$ (arb.u.)')
axs[0].legend(frameon=False)

for fit, color, label in [(single, grey, 'Single fit'), (multi, violet, 'Multi-start fit')]:
    P = fit.evaluate(Pmodel, r)
    axs[1].plot(r, P/np.trapezoid(P, r), color=color, linewidth=2, label=label)
Ptrue = Pmodel(r, **truth)
axs[1].plot(r, Ptrue/np.trapezoid(Ptrue, r), 'k--', linewidth=1, label='Truth')
axs[1].set_xlabel('$r$ (nm)')
axs[1].set_ylabel('$P(r)$ (nm$^{-1}$)')
axs[1].legend(frameon=False)
plt.tight_layout()
plt.show()
