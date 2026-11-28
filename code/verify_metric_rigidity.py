"""Targeted checks for the unrestricted-metric theorem and root-saturation example.

Finite floating-point screening does not prove the universal statements.
The manuscript supplies the proofs. CPU only, deterministic seeds.
"""
from pathlib import Path
import json
import time
import csv
import numpy as np
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'; FIG=ROOT/'figures'
OUT.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)


def symbolic():
    m,n,c,e=sp.symbols('m n c e',real=True)
    M=sp.Matrix([[m,c],[c,n]])
    P=sp.diag(0,1)
    A=(M*P+P*M)/2
    assert sp.simplify(A.det()+c*c/4)==0
    v=sp.Matrix([1,e]); P=sp.eye(2)-v*v.T/(1+e*e)
    M=sp.diag(m,n); A=(M*P+P*M)/2
    assert sp.simplify(A.det()+e*e*(m-n)**2/(4*(1+e*e)**2))==0
    # Exact root metric polynomial fixes the transverse/longitudinal ratio.
    a,b,rho,kappa,S,t=sp.symbols('a b rho kappa S t',real=True)
    N=sp.diag(rho,kappa)*sp.Matrix([[1,-t],[t,1]])*sp.Matrix([[a,S],[0,b]])
    N=(N+N.T)/2
    D=sp.expand(4*N.det())
    assert sp.simplify(D.coeff(t,2)+(kappa*a-rho*b)**2)==0
    assert sp.simplify(D.subs({kappa:rho*b/a,t:0})-rho*rho*(4*b*b-S*S))==0
    # A fixed-direction inactive coordinate can carry an independent metric.
    P=sp.diag(0,1,0); H=sp.diag(4,7,1)
    assert H*P==P*H
    return {'exact_identities':5}


def model(x,a=4.,b=1.,s=1.,U=20.,epsilon=.25):
    z=x[..., :-1]; y=x[..., -1]
    v=np.concatenate([np.ones_like(z[..., :1]),epsilon*np.cos(z[...,1:])],axis=-1)
    w=np.tanh(s*y/U); u=U*w; q=s*(1-w*w)
    F=np.concatenate([a*z+u[...,None]*v,(b*y)[...,None]],axis=-1)
    return F,v,q


def resolvent(F,v,q,theta):
    k=q[...,None]*v/2
    gy=(F[...,-1]+theta*np.sum(k*F[...,:-1],axis=-1))/(1+theta*theta*np.sum(k*k,axis=-1))
    gz=F[...,:-1]-theta*gy[...,None]*k
    return np.concatenate([gz,gy[...,None]],axis=-1)


def witnesses():
    records=[]
    choices=[
        ('mixed_z_y',np.array([[4.,0.,.2],[0.,4.,.1],[.2,.1,1.]]),np.array([0.,np.pi/2,-100.]),1e8),
        ('unequal_transverse',np.diag([4.,6.,1.]),np.array([-5*np.pi,np.pi,0.]),1e4),
        ('transverse_offdiagonal',np.array([[4.,.4,0.],[.4,4.,0.],[0.,0.,1.]]),np.array([-20.,np.pi/2,0.]),1e4),
    ]
    # A wrong scalar-block ratio is excluded by the root linearization.
    H=np.diag([4.,4.,2.]); theta=100.
    v0=np.array([1.,.25]); K=np.zeros((3,3));K[:2,2]=v0/2;K[2,:2]=-v0/2
    J=np.diag([4.,4.,1.]);J[:2,2]=v0
    G=np.linalg.solve(np.eye(3)+theta*K,J); A=H@G; A=(A+A.T)/2
    val,vec=np.linalg.eigh(A)
    choices.append(('wrong_block_ratio',H,1e-5*vec[:,0],theta))
    for name,H,x,theta in choices:
        assert np.linalg.eigvalsh(H)[0]>0
        F,v,q=model(x); G=resolvent(F,v,q,theta)
        radial=float(x@H@G); norm2=float(x@x)
        P=np.eye(2)-np.outer(v,v)/(v@v)
        Ginf=np.r_[4*P@x[:2],0.]
        assert radial<0,(name,radial)
        records.append({'name':name,'H':H.tolist(),'x':x.tolist(),'theta':theta,
                        'radial_value':radial,'radial_ratio':radial/norm2,
                        'projection_limit':float(x@H@Ginf),
                        'canonical_metric_radial_value':float(x@np.diag([4.,4.,1.])@G)})
    # S>2b: even the unique candidate metric fails at theta=0.
    s=3.; v0=s*np.array([1.,.25]); J=np.diag([4.,4.,1.]);J[:2,2]=v0
    W=np.diag([4.,4.,1.]); A=W@J; A=(A+A.T)/2
    val,vec=np.linalg.eigh(A);x=1e-5*vec[:,0]
    F,v,q=model(x,s=s)
    radial=float(x@W@F)
    assert radial<0
    records.append({'name':'coupling_above_2b','H':W.tolist(),'x':x.tolist(),'theta':0.,
                    's':s,'S':float(s*np.sqrt(1+.25**2)),
                    'radial_value':radial,'radial_ratio':radial/float(x@x)})
    return records


def dimension_screen():
    rng=np.random.default_rng(20261103)
    out=[]
    for p in [2,3,5]:
        a,b,s,eps=4.,1.,1.,.25
        S=s*np.sqrt(1+(p-1)*eps*eps)
        beta=(a*a+b*b-np.sqrt((a*a-b*b)**2+a*a*S*S))/2
        assert beta>0
        min_slack=np.inf; max_err=0.
        for _ in range(1000):
            x=rng.normal(size=p+1)*10**rng.uniform(-4,1.5)
            theta=10**rng.uniform(-3,3)
            F,v,q=model(x)
            G=resolvent(F,v,q,theta)
            W=np.diag([a]*p+[b]); norm2=x@x
            slack=(x@W@G)/norm2-beta/(1+(theta*S/2)**2)
            min_slack=min(min_slack,float(slack))
            K=np.zeros((p+1,p+1));K[:p,p]=q*v/2;K[p,:p]=-q*v/2
            dense=np.linalg.solve(np.eye(p+1)+theta*K,F)
            max_err=max(max_err,float(np.linalg.norm(dense-G)/(1+np.linalg.norm(dense))))
        assert min_slack>-1e-10 and max_err<1e-10
        out.append({'transverse_dimension':p,'states':1000,'min_weighted_slack':min_slack,'max_dense_error':max_err})
    return out


def bump_field(z,y,L=10.):
    v=np.where((z>L)&(z<L+2),np.sin(np.pi*(z-L)/2)**2,0.)
    u=np.tanh(y);q=1-u*u
    Fz=4*z+u*v; Fy=y
    return Fz,Fy,v,q


def saturation_screen():
    # All 61*201*201 points are diagnostics; the lower bound is analytical.
    z,y=np.meshgrid(np.linspace(8,14,201),np.linspace(-10,10,201),indexing='ij')
    Fz,Fy,v,q=bump_field(z,y)
    norm2=z*z+y*y; rows=[]
    for th in np.linspace(0,12,61):
        t=th*q*v/2
        Gz=(Fz-t*Fy)/(1+t*t); Gy=(t*Fz+Fy)/(1+t*t)
        vals=(z*Gz+y*Gy)/norm2
        bound=1/(1+(th/2)**2)
        assert np.min(vals)>=bound-1e-12
        rows.append([float(th),float(np.min(vals)),float(bound)])
    with open(OUT/'root_saturation.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['theta','sampled_minimum_radial_ratio','proved_lower_bound']);w.writerows(rows)
    old=2*(5+4*np.sqrt(10))/9
    arr=np.array(rows)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(figsize=(7.5,3.7),layout='constrained')
    ax.plot(arr[:,0],arr[:,1],label='Sampled minimum (translated interaction)')
    ax.plot(arr[:,0],arr[:,2],'--',label='Proved global lower bound')
    ax.axvline(old,color='darkred',ls=':',label=f'Root-saturated threshold {old:.3f}')
    ax.set(xlabel='Resolvent strength',ylabel='Euclidean radial ratio',title='Root saturation is essential for the necessary threshold')
    ax.legend(fontsize=8);ax.grid(alpha=.2)
    fig.savefig(FIG/'root_saturation.pdf');fig.savefig(FIG/'root_saturation.png',dpi=180);plt.close(fig)
    return {'grid_points':len(rows)*z.size,'theta_max':12.,'translated_support':[10.,12.],
            'nominal_root_saturated_threshold':float(old),'proved_uniform_margin':'1/37',
            'proved_margin_at_theta_5':'4/29','minimum_sampled_ratio':float(arr[:,1].min())}


if __name__=='__main__':
    start=time.perf_counter()
    result={'symbolic':symbolic(),'noncanonical_metric_witnesses':witnesses(),
            'dimension_screen':dimension_screen(),'root_saturation':saturation_screen(),
            'device':'CPU','seed':20261103}
    result['elapsed_seconds']=time.perf_counter()-start
    (OUT/'metric_rigidity.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

