"""Generate expanded figures from recorded outputs without new simulations."""
from pathlib import Path
import csv,shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1];FIG=ROOT/'figures';FIG.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':9,'legend.fontsize':8,'pdf.fonttype':42,'ps.fonttype':42,'legend.framealpha':1.,'axes.spines.top':False,'axes.spines.right':False})
def rows(name):return list(csv.DictReader((ROOT/'results'/name).open()))
def finish(fig,n):
    for ax in fig.axes:ax.grid(color='.9',linewidth=.5)
    for ext in ['pdf','eps']:
        path=FIG/f'Fig{n}.{ext}';fig.savefig(path);shutil.copyfile(path,ROOT/'source'/path.name)
    plt.close(fig)
accuracy=rows('kernel_v53_accuracy.csv');timing=rows('kernel_v53_timings.csv')
styles={'exact_rational':('Exact rational','o-'),'scaled_binary64':('Scaled binary64','s--'),'dense_binary64':('Dense binary64','^-.')}
fig,axes=plt.subplots(1,2,figsize=(6.3,3.35),layout='constrained')
for method,(label,style) in styles.items():
    panel=[r for r in accuracy if r['method']==method and 120<=int(r['case'])<=123]
    axes[0].loglog([float(r['theta']) for r in panel],[float(r['relative_norm_error']) for r in panel],style,label=label,markersize=4)
    panel=[r for r in timing if r['method']==method and float(r['theta'])==1e16]
    axes[1].loglog([int(r['p']) for r in panel],[float(r['median_ms']) for r in panel],style,label=label,markersize=4)
axes[0].set(xlabel='Strength',ylabel='Relative vector-norm error');axes[0].legend(loc='upper left')
axes[1].set(xlabel='Transverse dimension p',ylabel='Median call time (ms)');axes[1].legend(loc='upper left')
finish(fig,5)
traces=rows('euler_v53_traces.csv')
fig,axes=plt.subplots(1,2,figsize=(6.3,3.3),layout='constrained')
for ax,config,title in zip(axes,['anisotropy4','anisotropy16'],['Eigenvalues (1, 4)','Eigenvalues (1, 16)']):
    for name,style in [('zero','-'),('eight','--'),('switching','-.'),('growing',':')]:
        data=[r for r in traces if r['configuration']==config and r['schedule']==name and r['kernel']=='exact_rational']
        n=np.array([int(r['iteration']) for r in data]);energy=np.array([float(r['energy']) for r in data])
        mask=energy>=np.finfo(float).tiny
        ax.semilogy(n[mask],energy[mask],style,label=name.capitalize())
    ax.set(xlabel='Iteration',ylabel='Quadratic energy',title=title);ax.legend(loc='upper right')
finish(fig,6)
print('Generated Fig5 and Fig6 from recorded data.')
