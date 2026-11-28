"""Publication artwork from the recorded numerical outputs; no new simulation."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
figdir = root / 'figures'
plt.rcParams.update({'font.size': 9, 'legend.fontsize': 8, 'legend.framealpha': 1.,
                     'pdf.fonttype': 42, 'ps.fonttype': 42,
                     'axes.spines.top': False, 'axes.spines.right': False})

def data(name):
    return np.genfromtxt(root / 'results' / name, delimiter=',', names=True)

def finish(fig, number):
    for ax in fig.axes:
        ax.grid(color='0.9', linewidth=.5)
    for ext in ('pdf', 'eps'):
        fig.savefig(figdir / f'Fig{number}.{ext}')
    plt.close(fig)

d = data('root_boundaries.csv')
x = d['theta']
S = np.sqrt(17)/4
a, b = 4., 1.
tr = 2*(S*(a+b)+2*np.sqrt(a*b*((a-b)**2+S*S)))/(S*(a-b)**2)
tau = tr*S/2
tc = 4/S*tau/(1+np.sqrt(1+tau*tau))
ts = 4/S*(S+np.sqrt(S*S+(a+b)**2))/(a+b)
fig, ax = plt.subplots(1, 2, figsize=(6.1, 3.4), layout='constrained')
ax[0].plot(x, d['resolvent_euclidean_min_eig'], '-', label='Euclidean radial margin')
ax[0].plot(x, d['resolvent_weighted_min_eig'], '-.', label='Weighted radial margin')
ax[0].plot(x, d['resolvent_min_real_eig'], '--', label='Smallest real eigenvalue')
ax[0].axvline(tr, color='0.4', ls=':', label='Euclidean boundary')
ax[1].plot(x, d['cayley_euclidean_min_eig'], '-', label='Euclidean radial margin')
ax[1].plot(x, d['cayley_min_real_eig'], '--', label='Smallest real eigenvalue')
ax[1].axvline(tc, color='0.4', ls=':', label='Euclidean boundary')
ax[1].axvline(ts, color='darkred', ls='-.', label='Stability boundary')
for i, panel in enumerate(ax):
    panel.axhline(0, color='black', lw=.6)
    panel.set(xlabel='Transform strength')
    panel.text(.12, .96, f'({chr(97+i)})', transform=panel.transAxes, va='top')
    panel.legend(loc='lower left')
ax[0].set_ylabel('Root-linearization diagnostic')
finish(fig, 1)

d = data('root_saturation.csv')
fig, ax = plt.subplots(figsize=(6.1, 3.1), layout='constrained')
ax.plot(d['theta'], d['sampled_minimum_radial_ratio'], '-', label='Sampled minimum radial ratio')
ax.plot(d['theta'], d['proved_lower_bound'], '--', label='Proved lower bound')
ax.axvline(2*(5+4*np.sqrt(10))/9, color='0.4', ls=':', label='Root-saturated threshold')
ax.set(xlabel='Transform strength', ylabel='Radial ratio')
ax.legend()
finish(fig, 2)

d = data('finite_window.csv')
fig, ax = plt.subplots(1, 2, figsize=(6.1, 3.3), layout='constrained')
ax[0].semilogx(d['theta'], d['eta_lower'], '-', label='Admissible lower endpoint')
ax[0].semilogx(d['theta'], d['eta_upper'], '--', label='Upper endpoint')
ax[0].axhline(1, color='0.4', ls=':')
ax[0].set_ylabel('Normalized block ratio')
ax[1].semilogx(d['theta'], d['full_root_width_times_sqrt_theta'], '-', label='Full root width, $W_P$')
ax[1].semilogx(d['theta'], d['admissible_width_times_sqrt_theta'], ':', label='Admissible width, $W_A$')
ax[1].axhline(2*np.sqrt(8), color='0.4', ls='--', label='Asymptotic limit')
ax[1].set_ylabel('Scaled width')
for i, panel in enumerate(ax):
    panel.set_xlabel('Maximum strength')
    panel.text(.12, .96, f'({chr(97+i)})', transform=panel.transAxes, va='top')
    panel.legend(loc='upper right')
finish(fig, 3)

d = data('euler_schedules.csv')
fig, ax = plt.subplots(figsize=(6.1, 3.2), layout='constrained')
for name, style, label in zip(d.dtype.names[1:], ('-', '--', '-.', ':'),
                              ('Fixed 0', 'Fixed 8', 'Switch 0/80', 'Growing square root')):
    ax.semilogy(d['iteration'], d[name], style, label=label)
ax.set(xlabel='Iteration', ylabel='Quadratic energy')
ax.legend()
finish(fig, 4)
print('Prepared Fig1–Fig4 as vector PDF and EPS, Matplotlib', matplotlib.__version__)

