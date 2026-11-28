"""Matched kernel comparisons for scalar and anisotropic nonlinear trajectories."""
from pathlib import Path
import csv,json,math,time
from collections import Counter
import numpy as np
from certified_resolvent import apply_resolvent as exact
from stable_resolvent import apply_resolvent as scaled
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results'
cfg=json.loads((ROOT/'inputs/expansion_v53.json').read_text())

def residual(x,y,coefficient,W):
    scale=max(np.max(np.abs(x)),np.max(np.abs(y)))
    if scale==0:return None,'zero_state'
    xs=x/scale;ys=y/scale
    old=float(xs@W@xs);new=float(ys@W@ys);required=float(coefficient*(xs@xs))
    energy=max(old,new);value=(new-old+required)/max(energy,abs(required))
    if scale<math.sqrt(64*np.finfo(float).tiny/energy):return value,'underflow_scale'
    if required<=64*np.finfo(float).eps*energy:return value,'decrease_below_resolution'
    return value,'resolved'

angle=.4;Q=np.array([[math.cos(angle),-math.sin(angle)],[math.sin(angle),math.cos(angle)]])
configs={'scalar4':4*np.eye(2),'anisotropy4':Q@np.diag([1.,4.])@Q.T,'anisotropy16':Q@np.diag([1.,16.])@Q.T}
schedules={'zero':lambda n:0.,'eight':lambda n:8.,'switching':lambda n:80.*((n//25)%2),'growing':lambda n:math.sqrt(n+1)}
rows=[];traces=[];saved={}
S=math.sqrt(17)/4;chi=S/2
for name,A in configs.items():
    amin,amax=np.linalg.eigvalsh(A)[[0,-1]]
    CA=(amax+1+math.sqrt((amax-1)**2+4*amax*chi*chi))/(2*(1-chi*chi))
    Li=np.linalg.norm([[1/amin,S/amin],[0,1]],2)
    gamma=cfg['euler_step_fraction']*2/CA
    W=np.zeros((3,3));W[:2,:2]=A;W[-1,-1]=1
    for schedule,policy in schedules.items():
        for kernel,apply in [('scaled_binary64',scaled),('exact_rational',exact)]:
            x=np.array([2.,-1.5,2.]);counts=Counter();maxres=-math.inf;violations=0
            for n in range(cfg['euler_steps']):
                y=float(x[-1]);v=np.array([1.,.25*math.cos(float(x[1]))])
                u=20*math.tanh(y/20);ee=math.exp(-abs(y)/10);q=4*ee/(1+ee)**2
                f=np.r_[A@x[:2]+u*v,y];theta=policy(n)
                new=x-gamma*apply(f,q*v/2,theta)
                coefficient=gamma*(2-gamma*CA)*(1-chi)/(Li*Li*(1+(theta*S/2)**2))
                value,reason=residual(x,new,coefficient,W);counts[reason]+=1
                if reason=='resolved':
                    maxres=max(maxres,value);violations+=value>1e-12
                x=new
                traces.append({'configuration':name,'schedule':schedule,'kernel':kernel,'iteration':n+1,
                               'energy':float(x@W@x),'resolution_reason':reason,'signed_residual':value})
            assert violations==0 and np.all(np.isfinite(x))
            saved[(name,schedule,kernel)]=x.copy()
            rows.append({'configuration':name,'schedule':schedule,'kernel':kernel,'gamma':gamma,'C_A':CA,
                'final_energy':float(x@W@x),'final_norm':math.hypot(*x),'resolved':counts['resolved'],
                'resolution_limited':cfg['euler_steps']-counts['resolved'],'max_signed_residual':maxres,'positive_violations':violations})
        print('Finished',name,schedule,flush=True)
comparisons=[]
for name in configs:
    for schedule in schedules:
        a=saved[name,schedule,'exact_rational'];b=saved[name,schedule,'scaled_binary64']
        comparisons.append({'configuration':name,'schedule':schedule,
          'final_state_relative_difference':math.hypot(*(a-b))/max(math.hypot(*a),np.finfo(float).tiny)})
for filename,data in [('euler_v53.csv',rows),('euler_v53_traces.csv',traces),('euler_v53_kernel_comparison.csv',comparisons)]:
    with (OUT/filename).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
result={'version':cfg['version'],'runs':len(rows),'steps_per_run':cfg['euler_steps'],
        'total_updates':len(rows)*cfg['euler_steps'],'resolved':sum(r['resolved'] for r in rows),
        'resolution_limited':sum(r['resolution_limited'] for r in rows),'positive_violations':sum(r['positive_violations'] for r in rows),
        'max_final_state_relative_difference':max(r['final_state_relative_difference'] for r in comparisons),
        'scope':'Finite binary64 trajectories; exact-input gain evaluation does not make field construction or the outer Euler step exact. No universal finite-precision convergence claim.'}
(OUT/'euler_v53.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
