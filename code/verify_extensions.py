"""Exact algebra, adversarial endpoints, and numerical diagnostics for v5.
Numerical tests are not proofs of universal statements. Run from any directory.
"""
from pathlib import Path
import csv, json, platform
import numpy as np
import scipy
import sympy as sp
import mpmath as mp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from energy_check import decrease_residual
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'; FIG=ROOT/'figures'
OUT.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
rng=np.random.default_rng(20261127)
def write_csv(name,header,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(header);w.writerows(rows)
def endpoints(b,S,theta):
    T=theta*S/2; A=T*T*b*b;B=4*b*b+2*T*S*b;C=4*b*b-S*S+4*T*S*b
    return 1+(B-np.sqrt(B*B+4*A*C))/(2*A),1+(B+np.sqrt(B*B+4*A*C))/(2*A)
def poly(a,b,S,k,th):
    return 4*k*a*b-S*S+th*S*S*(k*a+b)-th*th*S*S*(k*a-b)**2/4
# Independent symbolic construction from the gain matrix.
a,b,R,t,k,th,S,eta=sp.symbols('a b R t k theta S eta',real=True)
J=sp.Matrix([[a,R],[0,b]]);B=sp.Matrix([[1,-t],[t,1]])/(1+t*t)
H=sp.diag(1,k);N=(1+t*t)*(H*B*J+(H*B*J).T)/2
expected=4*k*a*b-R**2+2*t*R*(k*a+b)-t**2*(k*a-b)**2
assert sp.simplify(4*N.det()-expected)==0
assert sp.simplify(expected.subs({R:S,t:th*S/2})-(4*k*a*b-S*S+th*S*S*(k*a+b)-th**2*S*S*(k*a-b)**2/4))==0
assert sp.simplify(B.T*B-sp.eye(2)/(1+t*t))==sp.zeros(2)
T,d=sp.symbols('T d',real=True)
P=expected.subs({R:S,t:T,k:b*(1+d)/a})
assert sp.simplify(P-(4*b*b-S*S+4*T*S*b+(4*b*b+2*T*S*b)*d-T*T*b*b*d*d))==0
# Random parameter cases including empty windows and equal-curvature cases.
valid=invalid=points=0; smallest_slack=np.inf; worst_coco_ratio=0.
for i in range(1200):
    aa,bb=np.exp(rng.uniform(-1.2,1.2,2)); aa=bb if i%10==0 else aa
    SS=bb*rng.uniform(.1,3.0);theta=0. if i%20==0 else np.exp(rng.uniform(-3,4))
    kk=np.exp(rng.uniform(-3,3))*bb/aa
    p0=poly(aa,bb,SS,kk,0);p1=poly(aa,bb,SS,kk,theta)
    if min(p0,p1)>0:
        valid+=1
        m=min(4*kk*aa*bb,p0,p1)
        bound=min(aa,m/(4*(1+(theta*SS/2)**2)*(aa+kk*bb+kk*theta*SS*SS/2)))
        for j in range(100):
            rr=SS*rng.random();qq=rr*rng.random();theta_j=theta*rng.random();tt=theta_j*qq/2
            gain=np.array([[1,-tt],[tt,1]])/(1+tt*tt)
            mat=np.diag([1,kk])@gain@np.array([[aa,rr],[0,bb]])
            slack=np.linalg.eigvalsh((mat+mat.T)/2)[0]-bound
            smallest_slack=min(smallest_slack,slack);points+=1
            assert slack>-1e-10
    else:
        invalid+=1
        endpoint=0. if p0<=0 else theta;tt=endpoint*SS/2
        mat=np.diag([1,kk])@np.array([[1,-tt],[tt,1]])/(1+tt*tt)@np.array([[aa,SS],[0,bb]])
        assert np.linalg.eigvalsh((mat+mat.T)/2)[0]<=1e-10
    if SS<2*bb:
        beta=(aa*aa+bb*bb-np.sqrt((aa*aa-bb*bb)**2+aa*aa*SS*SS))/2
        L=np.linalg.norm([[aa,SS],[0,bb]],2);cc=max(aa,bb)*L*L/beta
        for j in range(30):
            rr=SS*rng.random();qq=rr*rng.random();theta_j=10**rng.uniform(-4,6);tt=theta_j*qq/2
            mat=np.array([[1,-tt],[tt,1]])/(1+tt*tt)@np.array([[aa,rr],[0,bb]])
            ww=np.diag([aa,bb]);sym=(ww@mat+mat.T@ww)/2
            v=rng.normal(size=2); ratio=(v@mat.T@ww@mat@v)/(cc*(v@sym@v))
            worst_coco_ratio=max(worst_coco_ratio,float(ratio));assert ratio<=1+1e-10
# High-precision boundary evaluations and collapse rate.
mp.mp.dps=70; rows=[];min_boundary_eig=mp.mpf('0'); boundary_residual=mp.mpf('0')
for theta in [1,2,4,8,16,64,256,1024,10000,1000000]:
    bb=mp.mpf(1); SS=mp.sqrt(17)/4;T=mp.mpf(theta)*SS/2
    A=T*T;Bv=4+2*T*SS;C=4-SS*SS+4*T*SS
    lo=1+(Bv-mp.sqrt(Bv*Bv+4*A*C))/(2*A);hi=1+(Bv+mp.sqrt(Bv*Bv+4*A*C))/(2*A)
    for e in [lo,hi]:
        residual=4*e-SS*SS+theta*SS*SS*(e+1)-theta*theta*SS*SS*(e-1)**2/4
        boundary_residual=max(boundary_residual,abs(residual))
    rows.append([theta,float(max(SS*SS/4,lo)),float(hi),float((hi-lo)*mp.sqrt(theta)),float(lo),float((hi-max(SS*SS/4,lo))*mp.sqrt(theta))])
assert boundary_residual<mp.mpf('1e-50')
write_csv('finite_window.csv',['theta','eta_lower','eta_upper','full_root_width_times_sqrt_theta','unclipped_eta_lower','admissible_width_times_sqrt_theta'],rows)
# Legacy conservative-step study with the original subtractive O(p) evaluator.
# Finite-range comparisons appear in the base suite; v5.2 uses stable_resolvent.py
# for the new scaled-kernel diagnostics. No unrestricted accuracy claim is made.
aa=4.;bb=1.;SS=np.sqrt(17)/4;ww=np.array([aa,aa,bb])
beta=(aa*aa+bb*bb-np.sqrt((aa*aa-bb*bb)**2+aa*aa*SS*SS))/2
L=np.linalg.norm([[aa,SS],[0,bb]],2);cc=max(aa,bb)*L*L/beta;gamma=.9*2/cc
def field(x,theta,noise=None):
    y=x[...,-1];v=np.stack([np.ones_like(y),.25*np.cos(x[...,1])],axis=-1)
    u=20*np.tanh(y/20);q=1-np.tanh(y/20)**2;kv=q[...,None]*v/2
    f=np.concatenate([aa*x[...,:2]+u[...,None]*v,y[...,None]],axis=-1)
    if noise is not None:f=f+noise
    gy=(f[...,-1]+theta*np.sum(kv*f[...,:2],axis=-1))/(1+theta**2*np.sum(kv*kv,axis=-1))
    return np.concatenate([f[...,:2]-np.asarray(theta)[...,None]*kv*gy[...,None],gy[...,None]],axis=-1)
# Diagnostic controls: scale invariance, deliberate violation and resolution flags.
for scale in [1., 1e-80, 1e-140]:
    assert decrease_residual(np.array([scale]),np.array([.9*scale]),.1,np.ones(1))["residual"] < 0
    assert decrease_residual(np.array([scale]),np.array([1.1*scale]),.1,np.ones(1))["residual"] > .1
assert decrease_residual(np.array([1e-160]),np.array([.9e-160]),.1,np.ones(1))["reason"] == "underflow_scale"
assert decrease_residual(np.ones(1),np.ones(1),1e-18,np.ones(1))["reason"] == "decrease_below_resolution"
assert decrease_residual(np.zeros(1),np.zeros(1),.1,np.ones(1))["reason"] == "zero_state"
steps=10000;policies={'fixed_0':lambda n:0.,'fixed_8':lambda n:8.,'switch_0_80':lambda n:80. if (n//25)%2 else 0.,'growing_sqrt':lambda n:np.sqrt(n+1)}
states={k:np.array([2.,-1.5,2.]) for k in policies};trajectory=[];max_energy_increase=-np.inf
diagnostics={name:{'checked':0,'resolution_limited':0,'max_signed_residual':-np.inf,
                  'max_positive_residual':0.,'worst_iteration':None,
                  'min_required_fraction':np.inf,'min_energy':np.inf} for name in policies}
for n in range(steps+1):
    if n%100==0:trajectory.append([n]+[float(np.sum(ww*x*x)) for x in states.values()])
    if n==steps:break
    for name,fn in policies.items():
        x=states[name];theta=fn(n);g=field(x,theta);new=x-gamma*g
        oldv=np.sum(ww*x*x);newv=np.sum(ww*new*new)
        coefficient=gamma*(2-gamma*cc)*beta/(1+(theta*SS/2)**2)
        required=coefficient*np.sum(x*x)
        # Original screen uses a MIXED absolute-relative tolerance.
        assert newv<=oldv-required+1e-12*(1+oldv)
        check=decrease_residual(x,new,coefficient,ww); diag=diagnostics[name]
        diag['min_energy']=min(diag['min_energy'],float(oldv),float(newv))
        if check['resolved']:
            diag['checked']+=1
            rr=check['residual']
            if rr>diag['max_signed_residual']:
                diag['max_signed_residual']=rr;diag['worst_iteration']=n
            diag['max_positive_residual']=max(diag['max_positive_residual'],rr)
            diag['min_required_fraction']=min(diag['min_required_fraction'],check['required_fraction'])
            assert rr<=1e-12, (name,n,check)
        else:
            diag['resolution_limited']+=1
        max_energy_increase=max(max_energy_increase,float(newv-oldv));states[name]=new
write_csv('euler_schedules.csv',['iteration']+list(policies),trajectory)
write_csv('euler_residuals.csv',['schedule']+list(next(iter(diagnostics.values()))),
          [[name]+list(d.values()) for name,d in diagnostics.items()])
# Explicit local instability above an allowed Euler step (not an optimality claim for our bound).
J0=np.array([[4,1],[0,1.]])
unstable_radius=max(abs(np.linalg.eigvals(np.eye(2)-.6*J0)))
assert unstable_radius>1
# Growing predictable strength: 256 paths, alpha=.7, r=.1; shared noises.
trials=256; nrng=np.random.default_rng(27112026)
x=np.tile([2.,-1.5,2.],(trials,1));srows=[]
for n in range(steps+1):
    if n%100==0:srows.append([n,float(np.mean(np.sum(x*x,axis=1)))])
    if n==steps:break
    gn=.15/(1+n/200)**.7; envelope=2*(1+n/200)**.1
    theta=envelope*(.5+.5*(np.linalg.norm(x,axis=1)>1))
    x-=gn*field(x,theta, .2*nrng.normal(size=x.shape))
write_csv('sa_growing.csv',['iteration','mean_squared_norm'],srows)
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'ps.fonttype':42})
fig,ax=plt.subplots(1,2,figsize=(10,3.6),layout='constrained')
arr=np.array(rows);ax[0].semilogx(arr[:,0],arr[:,1],label='Lower ratio endpoint');ax[0].semilogx(arr[:,0],arr[:,2],label='Upper ratio endpoint');ax[0].axhline(1,color='gray',ls=':');ax[0].set(xlabel='Maximum strength',ylabel='Normalized block ratio');ax[0].legend(fontsize=8)
ax[1].semilogx(arr[:,0],arr[:,3],label='Full polynomial-root width × sqrt(strength)');ax[1].semilogx(arr[:,0],arr[:,5],ls=':',label='Admissible width × sqrt(strength)');ax[1].axhline(2*np.sqrt(8),color='gray',ls='--',label='Asymptotic limit');ax[1].set(xlabel='Maximum strength',ylabel='Scaled width');ax[1].legend(fontsize=8)
fig.savefig(FIG/'finite_window.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(7.5,3.6),layout='constrained');arr=np.array(trajectory)
for j,key in enumerate(policies):ax.semilogy(arr[:,0],np.maximum(arr[:,j+1],1e-300),label=key.replace('_',' '))
ax.set(xlabel='Iteration',ylabel='Quadratic energy',title='One certified Euler step across strength schedules');ax.legend(fontsize=8);fig.savefig(FIG/'euler_schedules.pdf');plt.close(fig)
summary={'symbolic_identities':4,'random_parameter_cases':1200,'admissible_cases':valid,'inadmissible_endpoint_witnesses':invalid,'interior_sector_checks':points,'min_finite_window_slack':smallest_slack,'max_radial_update_ratio_to_bound':worst_coco_ratio,'endpoint_precision_digits':70,'max_boundary_polynomial_residual':str(boundary_residual),'euler':{'steps':steps,'beta0':beta,'C_star':cc,'step_upper_bound':2/cc,'step_used':gamma,'max_energy_increase':max_energy_increase,'decrease_checks':diagnostics,'normalized_tolerance':1e-12,'resolution_guard_eps':64,'resolution_guard_tiny':64,'final_energy':{k:float(np.sum(ww*x*x)) for k,x in states.items()},'unstable_root_radius_step_0_6':unstable_radius},'growing_sa':{'paths':trials,'steps':steps,'noise_sd':.2,'step':'.15/(1+n/200)^.7','predictable_strength':'2*(1+n/200)^.1 * (.5+.5*indicator(norm(x)>1))','final_mse':srows[-1][1]},'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'sympy':sp.__version__,'matplotlib':matplotlib.__version__,'seed':20261127,'device':'CPU'}}
(OUT/'extensions.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))

