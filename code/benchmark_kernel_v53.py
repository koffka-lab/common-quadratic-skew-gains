"""Single-thread timings of complete calls, including input conversion/rounding."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import csv,json,statistics,time,platform
import numpy as np
from certified_resolvent import apply_resolvent as exact
from stable_resolvent import apply_resolvent as scaled
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results'
cfg=json.loads((ROOT/'inputs/expansion_v53.json').read_text());rng=np.random.default_rng(cfg['seed']+2)
def dense(f,k,theta):
    p=len(k);M=np.eye(p+1);M[:p,p]=theta*k;M[p,:p]=-theta*k
    return np.linalg.solve(M,f)
rows=[]
for p in cfg['timing_dimensions']:
    f=rng.normal(size=p+1);k=rng.normal(size=p)*.25
    for theta in cfg['timing_strengths']:
        for name,method in [('exact_rational',exact),('scaled_binary64',scaled),('dense_binary64',dense)]:
            method(f,k,theta)
            times=[]
            for _ in range(cfg['timing_repetitions']):
                start=time.perf_counter_ns();out=method(f,k,theta);times.append((time.perf_counter_ns()-start)/1e6)
                assert np.all(np.isfinite(out))
            rows.append({'p':p,'theta':theta,'method':name,'median_ms':statistics.median(times),
                         'minimum_ms':min(times),'maximum_ms':max(times),'repetitions':len(times)})
with (OUT/'kernel_v53_timings.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(OUT/'kernel_v53_timings.json').write_text(json.dumps({'version':'v5.3.1-acta','input_settings_version':cfg['version'],'python':platform.python_version(),
 'numpy':np.__version__,'platform':platform.platform(),'machine':platform.machine(),'rows':len(rows),
 'processor_models':sorted({line.split(':',1)[1].strip() for line in Path('/proc/cpuinfo').read_text().splitlines() if line.startswith('model name')}) if Path('/proc/cpuinfo').is_file() else [platform.processor() or 'unavailable'],
 'numpy_build_dependencies':np.show_config(mode='dicts')['Build Dependencies'],
 'thread_environment':{name:os.environ.get(name) for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']},
 'metadata_revision':'v5.3.1-acta','threads':1,'repetitions':cfg['timing_repetitions'],'scope':'Timing observations on one host, no accuracy implication for the comparison methods.'},indent=2)+'\n')
print(json.dumps(rows,indent=2))
