"""Reproduce the v5.2.0-acta checks; no external data; fixed seed.
Legacy diagnostics remain separately reproducible with their original inputs.
"""
from pathlib import Path
import csv,json,math,platform
from collections import Counter
import numpy as np
import scipy.linalg as la
import sympy as sp
import mpmath as mp
from stable_resolvent import apply_resolvent,rotating_field,sharp_constant
from energy_check import decrease_residual
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
settings=json.loads((ROOT/'inputs/revision_v52.json').read_text())
rng=np.random.default_rng(settings['seed'])
def csv_out(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# Identities are constructed from the active matrix inverse, not copied tests.
a,b,R,t,C,chi=sp.symbols('a b R t C chi',positive=True)
J=sp.Matrix([[a,R],[0,b]]);J0=sp.Matrix([[0,1],[-1,0]]);W=sp.diag(a,b)
A=(sp.eye(2)+t*J0).T*J.inv().T*W
D=sp.simplify((A+A.T)/2)
expected=sp.Matrix([[1+t*R/b,-R/(2*b)],[-R/(2*b),1]])
assert sp.simplify(D-expected)==sp.zeros(2)
assert sp.simplify(D-D.subs(t,0)-sp.diag(t*R/b,0))==sp.zeros(2)
assert sp.simplify((C*D.subs({t:0,R:2*b*chi})-W).det()-((1-chi*chi)*C*C-(a+b)*C+a*b))==0
T=sp.symbols('T',positive=True)
assert sp.simplify((1/(1+T*T))-(1/T)**2/(1+(1/T)**2))==0
assert sp.simplify(T/(1+T*T)-(1/T)/(1+(1/T)**2))==0
# Independent generalized eigenvalues and PSD tests over varied sectors.
worst_eigen_relative=0.;minimum_normalized_psd=math.inf;max_root_ratio_error=0.
for i in range(settings['parameter_cases']):
    aa,bb=np.exp(rng.uniform(-2,2,2));aa=bb if i%10==0 else aa
    ccoupling=(1-10**(-6)) if i%25==0 else rng.uniform(.001,.999)
    SS=2*bb*ccoupling; cs=sharp_constant(aa,bb,SS)
    w=np.diag([aa,bb]);d0=np.array([[1,-ccoupling],[-ccoupling,1]])
    eig,vec=la.eigh(w,d0);cv=eig[-1]
    worst_eigen_relative=max(worst_eigen_relative,abs(cs-cv)/cs)
    g=vec[:,-1];ratio=(g@w@g)/(g@d0@g)
    max_root_ratio_error=max(max_root_ratio_error,abs(ratio-cs)/cs)
    for j in range(settings['sector_points_per_case']):
        rr=SS*(1 if j==0 else rng.random());tt=0 if j==0 else 10**rng.uniform(-8,12)
        dm=np.array([[1+tt*rr/bb,-rr/(2*bb)],[-rr/(2*bb),1.]])
        z=cs*dm-w;scaled=z/max(np.linalg.norm(z,2),cs,aa,bb)
        val=np.linalg.eigvalsh(scaled)[0];minimum_normalized_psd=min(minimum_normalized_psd,val)
        assert val>=-2e-12
assert worst_eigen_relative < 1e-8 and max_root_ratio_error<1e-8
# Compare against a 400-digit full linear solve, including very large strengths.
mp.mp.dps=settings['precision_decimal_digits'];accuracy=[]
for p in settings['precision_dimensions']:
    k=rng.normal(size=p)*.4;f=rng.normal(size=p+1)
    K=mp.matrix(p+1)
    for i in range(p):K[i,p]=mp.mpf(float(k[i]));K[p,i]=-K[i,p]
    fm=mp.matrix([mp.mpf(float(x)) for x in f])
    for theta in settings['precision_strengths']:
        answer=apply_resolvent(f,k,float(theta))
        reference=mp.lu_solve(mp.eye(p+1)+mp.mpf(float(theta))*K,fm)
        error=mp.sqrt(sum((mp.mpf(float(answer[i]))-reference[i])**2 for i in range(p+1)))
        norm=mp.sqrt(sum(x*x for x in reference));rel=float(error/norm)
        accuracy.append({'p':p,'theta':theta,'relative_norm_error':rel})
        assert rel<5e-14
# Scalar cancellation witness with exactly matched binary64 inputs.
y=1.;q=1/math.cosh(.05)**2;f=np.array([4+20*math.tanh(.05),1.]);k=np.array([q/2])
witness=[]
for theta in [1e8,1e12,1e16,1e100,1e200,1e308]:
    st=apply_resolvent(f,k,theta); tau=mp.mpf(theta)*mp.mpf(float(k[0]))
    ref=(mp.mpf(float(f[0]))-tau*mp.mpf(float(f[1])))/(1+tau*tau)
    with np.errstate(over='ignore',invalid='ignore'):
        gy=(f[1]+theta*k[0]*f[0])/(1+np.float64(theta)**2*k[0]**2)
        naive=f[0]-theta*k[0]*gy
    witness.append({'theta':theta,'subtractive_gz':float(naive) if np.isfinite(naive) else 'nonfinite',
                    'scaled_gz':float(st[0]),'reference_gz':mp.nstr(ref,35),
                    'scaled_component_relative_error':float(abs((mp.mpf(float(st[0]))-ref)/ref))})
# Two step choices with the same kernel and schedules; exact zeros/underflow flagged.
aa=4.;bb=1.;SS=np.sqrt(17)/4;weights=np.array([aa,aa,bb]);cs=sharp_constant(aa,bb,SS)
beta=(aa*aa+bb*bb-np.sqrt((aa*aa-bb*bb)**2+aa*aa*SS*SS))/2
L=np.linalg.norm([[aa,SS],[0,bb]],2);cold=max(aa,bb)*L*L/beta
schedules={'zero':lambda n:0.,'eight':lambda n:8.,'switching':lambda n:80.*((n//25)%2),'growing':lambda n:math.sqrt(n+1)}
sims=[];traces=[]
for label,constant in [('legacy_step',cold),('sharp_step',cs)]:
    gamma=settings['euler_step_fraction']*2/constant
    for name,schedule in schedules.items():
        x=np.array(settings['euler_initial_state'],dtype=float);counts=Counter();worst=-math.inf;violations=0
        for n in range(settings['euler_steps']):
            theta=schedule(n);new=x-gamma*rotating_field(x,theta)
            # Use the new theorem for both step choices, retaining the original
            # step size only as a comparator. Legacy residual files are unchanged.
            coefficient=gamma*(2-gamma*cs)*beta/(1+(theta*SS/2)**2)
            check=decrease_residual(x,new,coefficient,weights);counts[check['reason']]+=1
            if check['resolved']:
                worst=max(worst,check['residual']);violations+=check['residual']>settings['euler_relative_tolerance']
            x=new
            if n%100==0 or n==settings['euler_steps']-1:
                traces.append({'step_choice':label,'schedule':name,'iteration':n+1,'energy':float(np.sum(weights*x*x))})
        assert violations==0
        sims.append({'step_choice':label,'schedule':name,'gamma':gamma,'final_energy':float(np.sum(weights*x*x)),
          'final_state_norm':math.hypot(*x),'resolved':counts['resolved'],
          'resolution_limited':settings['euler_steps']-counts['resolved'],
          'max_signed_residual':worst,'positive_violations':violations,
          'resolution_reasons':dict(counts)})
# Root direction checks sharpness of quadratic decrease, not nonlinear divergence.
d0=np.array([[1,-SS/(2*bb)],[-SS/(2*bb),1.]])
ev,vec=la.eigh(np.diag([aa,bb]),d0);g=vec[:,-1]
e=la.solve(np.array([[aa,SS],[0,bb]]),g);energy0=e@np.diag([aa,bb])@e
root_tests=[]
for factor in [.99,1.,1.01]:
    gamma=factor*2/cs;next_e=e-gamma*g
    root_tests.append({'factor':factor,'relative_energy_change':float((next_e@np.diag([aa,bb])@next_e-energy0)/energy0)})
assert root_tests[0]['relative_energy_change']<0 and abs(root_tests[1]['relative_energy_change'])<1e-12 and root_tests[2]['relative_energy_change']>0
csv_out('revision_v52_precision.csv',accuracy);csv_out('revision_v52_cancellation.csv',witness)
csv_out('revision_v52_euler_traces.csv',traces)
csv_out('revision_v52_euler.csv',[{k:v for k,v in r.items() if k!='resolution_reasons'} for r in sims])
result={'version':settings['version'],'python':platform.python_version(),'numpy':np.__version__,
 'sympy':sp.__version__,'mpmath':mp.__version__,'symbolic_identities':5,
 'parameter_cases':settings['parameter_cases'],'sector_checks':settings['parameter_cases']*settings['sector_points_per_case'],
 'max_generalized_eigenvalue_relative_error':worst_eigen_relative,'max_sharpness_ratio_relative_error':max_root_ratio_error,
 'min_normalized_psd_eigenvalue':minimum_normalized_psd,
 'precision_cases':len(accuracy),'precision_max_relative_norm_error':max(r['relative_norm_error'] for r in accuracy),
 'constant_old':cold,'constant_sharp':cs,'ceiling_old':2/cold,'ceiling_sharp':2/cs,'ceiling_ratio':cold/cs,
 'cancellation_witness':witness,'euler':sims,'root_energy_boundary':root_tests,
 'limits':'finite diagnostics, no componentwise or all-input floating-point guarantee; legacy simulations retained separately'}
(OUT/'revision_v52.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ['cancellation_witness','euler']},indent=2))
print(json.dumps(sims,indent=2))
