"""Symbolic, sector and actual-state checks for anisotropic transverse drift."""
from pathlib import Path
import csv,json,math
import numpy as np
import sympy as sp
from certified_resolvent import apply_resolvent

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results'
cfg=json.loads((ROOT/'inputs/expansion_v53.json').read_text())
rng=np.random.default_rng(cfg['seed']+1)
# Build the update-coordinate form from a general symmetric 2x2 A.
a,c,d,b,r,q,theta,eta=sp.symbols('a c d b r q theta eta',real=True)
v1,v2=sp.symbols('v1 v2',real=True)
A=sp.Matrix([[a,c],[c,d]]);v=sp.Matrix([v1,v2])
J=A.row_join(r*v).col_join(sp.Matrix([[0,0,b]]))
K=sp.Matrix([[0,0,q*v1/2],[0,0,q*v2/2],[-q*v1/2,-q*v2/2,0]])
W=sp.diag(1,1,b);W[:2,:2]=A
T=J.inv()*(sp.eye(3)+theta*K)
D=sp.simplify((T.T*W+W*T)/2)
expected=(sp.eye(2)+theta*q*r*(v*v.T)/(2*b)).row_join(-r*v/(2*b)).col_join(sp.Matrix([[-r*v1/(2*b),-r*v2/(2*b),1]]))
assert sp.simplify(D-expected)==sp.zeros(3)
H=W.copy();H[2,2]=eta*b
De=sp.simplify((T.T*H+H*T)/2)
off=(-r/(2*b)+theta*q*(1-eta)/4)*v
expected_e=(sp.eye(2)+theta*q*r*(v*v.T)/(2*b)).row_join(off).col_join(sp.Matrix([[off[0],off[1],eta]]))
assert sp.simplify(De-expected_e)==sp.zeros(3)
R,t=sp.symbols('R t',real=True)
Da=sp.Matrix([[1+t*R/b,-R/(2*b)+t*(1-eta)/2],[-R/(2*b)+t*(1-eta)/2,eta]])
poly=4*b*b*eta-R*R+2*b*t*R*(1+eta)-b*b*t*t*(1-eta)**2
assert sp.simplify(4*b*b*Da.det()-poly)==0

def matrix(p,ratio):
    Q,_=np.linalg.qr(rng.normal(size=(p,p)))
    A=Q@np.diag(np.geomspace(1.,ratio,p))@Q.T
    return (A+A.T)/2

def inv_bound(A,b,S):
    amin=np.linalg.eigvalsh(A)[0]
    return np.linalg.norm([[1/amin,S/(b*amin)],[0,1/b]],2)

windows=[];feasible=0;sector_checks=0;min_slack=math.inf
for i in range(cfg['finite_window_cases']):
    p=cfg['anisotropic_dimensions'][i%3];ratio=cfg['anisotropy_ratios'][i%4]
    AA=matrix(p,ratio);bb=math.exp(rng.uniform(-1,1));SS=bb*rng.uniform(.2,2.5)
    ee=math.exp(rng.uniform(-2,2));Theta=0. if i%20==0 else 10**rng.uniform(-3,4)
    P0=4*bb*bb*ee-SS*SS
    PT=P0+bb*Theta*SS*SS*(1+ee)-bb*bb*Theta*Theta*SS*SS*(1-ee)**2/4
    admissible=P0>0 and PT>0
    H=np.zeros((p+1,p+1));H[:p,:p]=AA;H[p,p]=ee*bb
    endpoint_min=[]
    for th in [0.,Theta]:
        direction=rng.normal(size=p);direction/=np.linalg.norm(direction)
        vv=SS*direction;J=np.zeros_like(H);J[:p,:p]=AA;J[:p,p]=vv;J[p,p]=bb
        K=np.zeros_like(H);K[:p,p]=vv/2;K[p,:p]=-vv/2
        L=np.linalg.solve(np.eye(p+1)+th*K,J);M=(H@L+L.T@H)/2
        endpoint_min.append(float(np.linalg.eigvalsh(M)[0]))
    if admissible:
        feasible+=1
        m=min(4*bb*bb*ee,P0,PT)
        delta=min(1,m/(4*bb*bb*(1+ee+Theta*SS*SS/(2*bb))))
        constant=delta/(inv_bound(AA,bb,SS)**2*(1+(Theta*SS/2)**2))
        for j in range(cfg['sectors_per_window']):
            RR=SS*rng.random();tt=Theta*RR*rng.random()/2
            direction=rng.normal(size=p);direction/=np.linalg.norm(direction)
            J=np.zeros_like(H);J[:p,:p]=AA;J[:p,p]=RR*direction;J[p,p]=bb
            tK=np.zeros_like(H);tK[:p,p]=tt*direction;tK[p,:p]=-tt*direction
            L=np.linalg.solve(np.eye(p+1)+tK,J);M=(H@L+L.T@H)/2
            slack=(np.linalg.eigvalsh(M)[0]-constant)/max(np.linalg.norm(M,2),constant)
            assert slack >= -2e-12
            min_slack=min(min_slack,float(slack));sector_checks+=1
    else:
        assert min(endpoint_min)<=2e-10*max(np.linalg.norm(H,2)*np.linalg.norm(AA,2),1)
    windows.append({'case':i,'p':p,'anisotropy':ratio,'b':bb,'S':SS,'eta':ee,'Theta':Theta,
                    'P0':P0,'PTheta':PT,'admissible':admissible,'minimum_endpoint_eigenvalue':min(endpoint_min)})

states=[]
for p in cfg['anisotropic_dimensions']:
    for ratio in cfg['anisotropy_ratios']:
        AA=matrix(p,ratio);SS=math.sqrt(1+.04*(p-1));chi=SS/2;Li=inv_bound(AA,1.,SS)
        W=np.zeros((p+1,p+1));W[:p,:p]=AA;W[p,p]=1.
        max_difference=0.;minimum_margin=math.inf
        for j in range(cfg['states_per_configuration']):
            x=rng.uniform(-5,5,p+1);y=x[-1]
            vv=np.r_[1.,.2*np.cos(x[1:p])]
            u=2*math.tanh(y/2);ee=math.exp(-abs(y));qq=4*ee/(1+ee)**2
            f=np.r_[AA@x[:p]+u*vv,y];th=[0.,1.,10.,1e4,1e16][j%5]
            g=apply_resolvent(f,qq*vv/2,th)
            drift=float(x@W@g);constant=(1-chi)/(Li*Li*(1+(th*SS/2)**2))
            margin=(drift-constant*(x@x))/max(abs(drift),np.linalg.norm(x)*np.linalg.norm(W@g),1e-300)
            assert margin>=-2e-12
            minimum_margin=min(minimum_margin,float(margin))
        states.append({'p':p,'anisotropy':ratio,'states':cfg['states_per_configuration'],'minimum_normalized_drift_slack':minimum_margin})

for name,rows in [('anisotropic_v53_windows.csv',windows),('anisotropic_v53_states.csv',states)]:
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
result={'version':cfg['version'],'symbolic_matrix_identities':3,'window_cases':len(windows),
        'feasible_windows':feasible,'infeasible_windows':len(windows)-feasible,
        'interior_sector_checks':sector_checks,'minimum_normalized_sector_slack':min_slack,
        'nonlinear_configurations':len(states),'nonlinear_states':sum(r['states'] for r in states),
        'minimum_normalized_nonlinear_slack':min(r['minimum_normalized_drift_slack'] for r in states),
        'scope':'Finite floating-point diagnostics of analytical anisotropic theorems; not interval certificates.'}
(OUT/'anisotropic_v53.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
