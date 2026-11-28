"""Independent dense high-precision comparisons for the replacement kernel."""
from pathlib import Path
from fractions import Fraction as F
import csv,json,math,platform,sys
import numpy as np
import mpmath as mp
from certified_resolvent import apply_resolvent, round_binary64
from stable_resolvent import apply_resolvent as scaled

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results'
cfg=json.loads((ROOT/'inputs/expansion_v53.json').read_text())
mp.mp.dps=cfg['reference_digits'];rng=np.random.default_rng(cfg['seed'])
cases=[]
for p in cfg['accuracy_dimensions']:
    for fs,ks in cfg['scale_pairs']:
        f=rng.uniform(-1,1,p+1)*fs;k=rng.uniform(-1,1,p)*ks
        for theta in cfg['accuracy_strengths']:cases.append(('scale_grid',f,k,float(theta)))
z=2*math.pi
for delta in [0,1e-12,1e-8]:
    for theta in [1.,1e8,1e16,1e100]:
        cases.append(('mostly_active',np.array([z*(1+delta),z*(1-delta),0.]),np.array([.5,.5]),theta))
for t,f in [(1e160,1e100),(1e200,1e300),(1e308,1e300)]:
    cases.append(('intermediate_underflow',np.array([f,0.]),np.array([1.]),t))
tiny=float.fromhex('0x0.0000000000001p-1022');mx=sys.float_info.max
cases.extend([
 ('extreme',np.array([1.,1.,0.]),np.array([mx,mx]),mx),
 ('extreme',np.array([1.,0.]),np.array([tiny]),1e308),
 ('extreme',np.array([tiny,0.]),np.array([tiny]),tiny),
 ('extreme',np.array([mx,mx]),np.array([1.]),0.),
 ('extreme',np.array([1.,-1.,tiny]),np.array([0.,0.]),mx),
 ('extreme',np.array([1e-200,1e200,0.]),np.array([1e200,1e-200]),1e308),
])
rows=[];exact_residual_count=0;components=0;zero_rounds=0
for index,(kind,f,k,theta) in enumerate(cases):
    p=k.size;K=mp.matrix(p+1)
    for i in range(p):K[i,p]=mp.mpf(float(k[i]));K[p,i]=-K[i,p]
    fm=mp.matrix([mp.mpf(float(v)) for v in f]);tm=mp.mpf(theta)
    reference=mp.lu_solve(mp.eye(p+1)+tm*K,fm)
    replacement,exact=apply_resolvent(f,k,theta,return_exact=True)
    ff=[F.from_float(float(v)) for v in f];kk=[F.from_float(float(v)) for v in k];tt=F.from_float(theta)
    assert all(exact[i]+tt*kk[i]*exact[-1]==ff[i] for i in range(p))
    assert exact[-1]-tt*sum((kk[i]*exact[i] for i in range(p)),F(0))==ff[-1]
    exact_residual_count+=1
    for i,q in enumerate(exact):
        qm=mp.mpf(q.numerator)/q.denominator
        if q:
            assert abs((reference[i]-qm)/qm) < mp.mpf('1e-100')
        else:
            assert abs(reference[i]) < mp.mpf('1e-1000')*max(1,mp.norm(fm))
        # Independent rounding-cell check, including subnormal results.
        out=float(replacement[i]);outq=F.from_float(out)
        for direction in [-math.inf,math.inf]:
            neighbour=math.nextafter(out,direction)
            if math.isfinite(neighbour):assert abs(q-outq)<=abs(q-F.from_float(neighbour))
        components+=1;zero_rounds+=q!=0 and out==0
    methods={'exact_rational':replacement}
    try:methods['scaled_binary64']=scaled(f,k,theta)
    except (ValueError,FloatingPointError,OverflowError) as e:methods['scaled_binary64']=type(e).__name__
    with np.errstate(over='ignore',invalid='ignore',under='ignore'):
        mat=np.eye(p+1);mat[:p,p]=theta*k;mat[p,:p]=-theta*k
    if np.all(np.isfinite(mat)):
        try:methods['dense_binary64']=np.linalg.solve(mat,f)
        except np.linalg.LinAlgError:methods['dense_binary64']='LinAlgError'
    else:methods['dense_binary64']='nonfinite_matrix'
    for name,out in methods.items():
        row={'case':index,'kind':kind,'p':p,'theta':theta,'method':name,
             'reference_norm':mp.nstr(mp.norm(reference),18),
             'reference_norm_is_normal':bool(mp.norm(reference)>=mp.mpf(float(np.finfo(float).tiny))),
             'exact_output_all_zero':bool(np.all(replacement==0))}
        if isinstance(out,str) or not np.all(np.isfinite(out)):
            row.update(status=out if isinstance(out,str) else 'nonfinite_output',relative_norm_error='',max_component_relative_error='')
        else:
            om=mp.matrix([mp.mpf(float(v)) for v in out]);norm=mp.norm(reference)
            relative=mp.norm(om-reference)/norm if norm else mp.norm(om-reference)
            component=max([abs((om[i]-reference[i])/reference[i]) for i in range(p+1) if reference[i]] or [mp.mpf(0)])
            row.update(status='finite',relative_norm_error=mp.nstr(relative,18),max_component_relative_error=mp.nstr(component,18))
        rows.append(row)
    if index%30==0:print('Accuracy cases completed',index+1,flush=True)
# Exact midpoint ties, both signs, and the smallest subnormal boundary.
ties=[F(1)+F(1,2**53),F(1)+F(3,2**53),F(1,2**1075),F(3,2**1075)]
tie_tests=0
for q in ties:
    for sign in [-1,1]:
        v=round_binary64(sign*q)
        import struct
        assert struct.unpack('>Q',struct.pack('>d',v))[0]&1==0
        tie_tests+=1
try:apply_resolvent([mx,mx],[1.],.5)
except OverflowError:overflow_reported=True
else:raise AssertionError('finite output overflow must be reported')
with (OUT/'kernel_v53_accuracy.csv').open('w',newline='') as stream:
    w=csv.DictWriter(stream,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
summary={'version':cfg['version'],'python':platform.python_version(),'numpy':np.__version__,
 'cases':len(cases),'methods':3,'exact_system_residual_checks':exact_residual_count,
 'nearest_rounding_component_checks':components,'correctly_underflowed_nonzero_components':int(zero_rounds),
 'tie_tests':tie_tests,'output_overflow_reported':overflow_reported,'reference_digits':mp.mp.dps,
 'by_method':{name:{'finite':sum(r['method']==name and r['status']=='finite' for r in rows),
                    'unavailable':sum(r['method']==name and r['status']!='finite' for r in rows),
                    'max_relative_norm_error':mp.nstr(max(mp.mpf(r['relative_norm_error']) for r in rows if r['method']==name and r['status']=='finite'),18),
                    'max_relative_norm_error_normal_reference':mp.nstr(max(mp.mpf(r['relative_norm_error']) for r in rows if r['method']==name and r['status']=='finite' and r['reference_norm_is_normal']),18)}
              for name in ['exact_rational','scaled_binary64','dense_binary64']},
 'all_output_zero_cases':sum(r['method']=='exact_rational' and r['exact_output_all_zero'] for r in rows),
 'limits':'Correct rounding is for supplied binary64 inputs. Genuine final underflow may have relative error one. No guarantee for field evaluation or complete trajectories.'}
(OUT/'kernel_v53_accuracy.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
