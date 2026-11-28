"""Reproduce the algebra checks and numerical falsification checks in the note.

Run from any directory: python3 code/verify_extension.py
Dependencies: numpy, scipy, sympy, matplotlib. CPU only; fixed seed.
Numerical screening is not a proof of a uniform statement.
"""
from pathlib import Path
import csv
import json
import platform
import time

import numpy as np
import scipy
import sympy as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
FIG = ROOT / "figures"
OUT.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)
rng = np.random.default_rng(20261102)
started = time.perf_counter()


def symbolic_checks():
    a, b, R, t, Z, y = sp.symbols("a b R t Z y", real=True)
    J = sp.Matrix([[a, R], [0, b]])
    B = sp.Matrix([[1, -t], [t, 1]]) / (1+t*t)
    x = sp.Matrix([Z, y])
    M = (B*J + (B*J).T)/2
    det4 = 4*a*b-R*R+2*t*R*(a+b)-t*t*(a-b)**2
    assert sp.simplify(4*M.det()*(1+t*t)**2-det4) == 0
    weighted = (a*a*Z*Z+a*R*Z*y+(b*b+b*t*R)*y*y)/(1+t*t)
    assert sp.simplify((x.T*sp.diag(a,b)*B*J*x)[0]-weighted) == 0
    assert sp.simplify(sp.trace(B*J)-(a+b+t*R)/(1+t*t)) == 0
    assert sp.simplify((B*J).det()-a*b/(1+t*t)) == 0
    k = sp.symbols("k", real=True)
    C = sp.Matrix([[1-k*k,-2*k],[2*k,1-k*k]])/(1+k*k)
    assert sp.simplify((C*J).det()-a*b) == 0
    assert sp.simplify(sp.trace(C*J)-((1-k*k)*(a+b)+2*k*R)/(1+k*k)) == 0
    p, q = sp.symbols("p q", positive=True)
    N = sp.diag(p,q)*sp.Matrix([[1,-t],[t,1]])*J
    N = (N+N.T)/2
    assert sp.simplify(sp.expand(4*N.det()).coeff(t,2) + (a*q-b*p)**2) == 0
    # Exact rational local witness: a=4,b=1,S=1,theta=5; direction (-1,1).
    Jr = sp.Matrix([[4,1],[0,1]])
    Kr = sp.Matrix([[0,sp.Rational(1,2)],[-sp.Rational(1,2),0]])
    Br = (sp.eye(2)+5*Kr).inv()
    e = sp.Matrix([-1,1])
    radial = (e.T*Br*Jr*e)[0]
    wradial = (e.T*sp.diag(4,1)*Br*Jr*e)[0]
    assert radial == -sp.Rational(4,29)
    assert wradial == sp.Rational(62,29)
    return {"identities_passed":7, "rational_witness":{
        "a":4,"b":1,"S":1,"theta":5,"direction":[-1,1],
        "euclidean_directional_limit":str(radial),
        "weighted_directional_limit":str(wradial)}}


def thresholds(a,b,S):
    if abs(a-b) < 1e-13:
        tr = np.inf
        tc = 4/S
    else:
        tp = (S*(a+b)+2*np.sqrt(a*b*(S*S+(a-b)**2)))/(a-b)**2
        tr = 2*tp/S
        tc = (4/S)*tp/(1+np.sqrt(1+tp*tp))
    ts = (4/S)*(S+np.sqrt(S*S+(a+b)**2))/(a+b)
    return tr,tc,ts


def matrices(a,b,R,Q,theta,kind):
    J = np.array([[a,R],[0.,b]])
    K = np.array([[0.,Q/2],[-Q/2,0.]])
    if kind == "resolvent":
        B = np.linalg.solve(np.eye(2)+theta*K,np.eye(2))
    elif kind == "cayley":
        B = np.linalg.solve(np.eye(2)+theta*K/2,np.eye(2)-theta*K/2)
    else:
        B = np.eye(2)-theta*K
    return B@J


def sector_screen():
    n = 0
    failures = []
    worst = float("inf")
    root_failures = 0
    # Random admissible sector points, including highly unequal a,b.
    for k in range(250):
        a,b = np.exp(rng.uniform(-1.5,1.5,2))
        S = rng.uniform(.05,.98)*2*np.sqrt(a*b)
        tr,tc,_ = thresholds(a,b,S)
        for kind,T in [("resolvent",tr),("cayley",tc)]:
            theta = .99*T
            for j in range(48):
                R = S if j == 0 else rng.uniform(0,S)
                Q = R if j == 0 else rng.uniform(0,R)
                G = matrices(a,b,R,Q,theta,kind)
                lam = np.linalg.eigvalsh((G+G.T)/2)[0]
                worst=min(worst,float(lam)); n+=1
                if lam < -1e-10: failures.append([a,b,S,R,Q,theta,kind,lam])
            G = matrices(a,b,S,S,1.01*T,kind)
            lam=np.linalg.eigvalsh((G+G.T)/2)[0]
            assert lam < 0
            root_failures += 1
    assert not failures
    # Equal-curvature branch, where resolvent has no finite upper boundary.
    for theta in [0.,1.,100.,1e5]:
        for R in np.linspace(0,1.9,40):
            for Q in np.linspace(0,R,20):
                G=matrices(1,1,R,Q,theta,"resolvent")
                assert np.linalg.eigvalsh((G+G.T)/2)[0]>-1e-11
                n+=1
    return {"sector_points_checked":n,"counterexamples_below_boundary":len(failures),
            "smallest_sampled_eigenvalue_unequal_branch":worst,
            "negative_root_eigenvalues_above_boundary":root_failures}


a,b,s,epsilon,U = 4.,1.,1.,.25,20.
S = s*np.sqrt(1+epsilon*epsilon)
W = np.diag([a,a,b])


def field(x):
    y=x[...,2]
    u=U*np.tanh(s*y/U)
    v=np.stack([np.ones_like(y),epsilon*np.cos(x[...,1])],axis=-1)
    F=np.concatenate([a*x[...,:2]+u[...,None]*v,(b*y)[...,None]],axis=-1)
    q=s*(1-np.tanh(s*y/U)**2)
    return F,v,u,q


def gain_field(x,theta,noise=None):
    F,v,u,q=field(x)
    if noise is not None: F=F+noise
    k=q[...,None]*v/2
    dot=np.sum(k*F[...,:2],axis=-1)
    D=1+theta*theta*np.sum(k*k,axis=-1)
    gy=(F[...,2]+theta*dot)/D
    gz=F[...,:2]-theta*gy[...,None]*k
    return np.concatenate([gz,gy[...,None]],axis=-1)


def nonlinear_screen():
    errors=[]; lower_gaps=[]; sga_gaps=[]
    beta=(a*a+b*b-np.sqrt((a*a-b*b)**2+a*a*S*S))/2
    for _ in range(5000):
        x=rng.normal(size=3)*10**rng.uniform(-6,2)
        theta=10**rng.uniform(-2,2)
        F,v,u,q=field(x)
        K=np.zeros((3,3)); K[:2,2]=q*v/2; K[2,:2]=-q*v/2
        direct=np.linalg.solve(np.eye(3)+theta*K,F)
        low= gain_field(x,theta)
        errors.append(np.linalg.norm(direct-low)/(1+np.linalg.norm(direct)))
        lo=beta/(1+(theta*S/2)**2)*np.dot(x,x)
        lower_gaps.append((x@W@low-lo)/np.dot(x,x))
        sga=(np.eye(3)-theta*K)@F
        sga_gaps.append(x@W@sga/np.dot(x,x)-beta)
    assert max(errors)<1e-11 and min(lower_gaps)>-1e-10 and min(sga_gaps)>-1e-10
    tr,tc,ts=thresholds(a,b,S)
    vr=np.array([1,epsilon])/np.sqrt(1+epsilon*epsilon)
    witnesses=[]
    for kind,T in [("resolvent",tr),("cayley",tc)]:
        theta=1.05*T
        G=matrices(a,b,S,S,theta,kind)
        vals,vecs=np.linalg.eigh((G+G.T)/2)
        e=np.r_[vecs[0,0]*vr,vecs[1,0]]
        x=1e-5*e
        F,v,u,q=field(x)
        K=np.zeros((3,3)); K[:2,2]=q*v/2; K[2,:2]=-q*v/2
        if kind=="resolvent": B=np.linalg.solve(np.eye(3)+theta*K,np.eye(3))
        else: B=np.linalg.solve(np.eye(3)+theta*K/2,np.eye(3)-theta*K/2)
        ratio=x@B@F/(x@x)
        assert ratio < 0
        witnesses.append({"gain":kind,"theta":theta,"direction":e.tolist(),
                          "radius":1e-5,"radial_ratio":float(ratio),
                          "linearized_eigenvalue":float(vals[0])})
    y=100.
    negative_diagonal=a-epsilon*U*np.tanh(s*y/U)
    assert negative_diagonal<0
    return {"states_checked":5000,"max_dense_vs_rank_two_relative_error":max(errors),
            "min_weighted_bound_slack":min(lower_gaps),"min_sga_weighted_bound_slack":min(sga_gaps),
            "nonmonotone_derivative_at_z2_pi_over_2_y100":negative_diagonal,
            "witnesses":witnesses,"parameters":{"a":a,"b":b,"s":s,"epsilon":epsilon,"U":U,"S":S},
            "thresholds":{"resolvent_euclidean":tr,"cayley_euclidean":tc,"cayley_local_stability":ts}}


def figures_and_trajectories():
    tr,tc,ts=thresholds(a,b,S)
    theta=np.linspace(0,8,501)
    data=[]
    for th in theta:
        row=[th]
        for kind in ["resolvent","cayley"]:
            G=matrices(a,b,S,S,th,kind)
            row.extend([np.linalg.eigvalsh((G+G.T)/2)[0],min(np.linalg.eigvals(G).real)])
        Gr=matrices(a,b,S,S,th,"resolvent")
        WG=np.diag([a,b])@Gr
        row.append(np.linalg.eigvalsh((WG+WG.T)/2)[0]); data.append(row)
    data=np.array(data)
    with open(OUT/"root_boundaries.csv","w",newline="") as f:
        w=csv.writer(f); w.writerow(["theta","resolvent_euclidean_min_eig","resolvent_min_real_eig","cayley_euclidean_min_eig","cayley_min_real_eig","resolvent_weighted_min_eig"]);w.writerows(data)
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
    fig,ax=plt.subplots(1,2,figsize=(10.7,3.65),layout="constrained")
    ax[0].plot(theta,data[:,1],label="Euclidean radial margin")
    ax[0].plot(theta,data[:,5],label="Weighted radial margin")
    ax[0].plot(theta,data[:,2],"--",label="Smallest real eigenvalue")
    ax[0].axvline(tr,color="gray",ls=":",label=f"Euclidean boundary {tr:.3f}")
    ax[0].set(title="Resolvent: Euclidean failure is not instability",xlabel="Transform strength",ylabel="Root-linearization diagnostic")
    ax[1].plot(theta,data[:,3],label="Euclidean radial margin")
    ax[1].plot(theta,data[:,4],"--",label="Smallest real eigenvalue")
    ax[1].axvline(tc,color="gray",ls=":",label=f"Euclidean boundary {tc:.3f}")
    ax[1].axvline(ts,color="darkred",ls=":",label=f"Stability boundary {ts:.3f}")
    ax[1].set(title="Cayley: a separate local instability boundary",xlabel="Transform strength")
    for axi in ax:
        axi.axhline(0,color="black",lw=.7);axi.legend(fontsize=8);axi.grid(alpha=.15)
    fig.savefig(FIG/"boundaries.pdf");fig.savefig(FIG/"boundaries.png",dpi=180);plt.close(fig)

    # Illustrative SA paths with a shared innovation stream. No performance claim.
    trials=512; steps=10000
    labels=["theta_0","theta_2","theta_8","switch_0_8"]
    states={k:np.tile([2.,-1.5,2.],(trials,1)) for k in labels}
    rows=[]
    noise_rng=np.random.default_rng(42026)
    for n in range(steps+1):
        if n%100==0:
            row=[n]+[np.mean(np.sum(x*x,axis=1)) for x in states.values()]
            rows.append(row)
        if n==steps:break
        gamma=.15/(1+n/200)**.7
        noise=.2*noise_rng.normal(size=(trials,3))
        for label,theta_n in zip(labels,[0.,2.,8.,8. if (n//50)%2 else 0.]):
            states[label]-=gamma*gain_field(states[label],theta_n,noise)
    with open(OUT/"sa_mse.csv","w",newline="") as f:
        w=csv.writer(f);w.writerow(["iteration"]+labels);w.writerows(rows)
    rows=np.array(rows)
    fig,ax=plt.subplots(figsize=(7.5,3.8),layout="constrained")
    for j,label in enumerate([r"$\theta=0$",r"$\theta=2$",r"$\theta=8$",r"$\theta_n$ alternates 0 and 8"]):
        ax.semilogy(rows[:,0],rows[:,j+1],label=label)
    ax.set(xlabel="Iteration",ylabel="Mean squared distance to root",title="Nonlinear rotating example: 512 Gaussian-oracle trajectories")
    ax.legend(fontsize=9);ax.grid(alpha=.2)
    fig.savefig(FIG/"sa_paths.pdf");fig.savefig(FIG/"sa_paths.png",dpi=180);plt.close(fig)
    return {"trajectories_per_policy":trials,"steps":steps,"noise_sd":.2,
            "stepsize":"0.15/(1+n/200)^0.7","final_mse":dict(zip(labels,rows[-1,1:].tolist()))}


if __name__=="__main__":
    result={"symbolic":symbolic_checks(),"sector":sector_screen(),
            "nonlinear":nonlinear_screen(),"simulation":figures_and_trajectories()}
    result["environment"]={"python":platform.python_version(),"numpy":np.__version__,"scipy":scipy.__version__,
                           "sympy":sp.__version__,"matplotlib":matplotlib.__version__,"seed":20261102,
                           "device":"CPU","elapsed_seconds":time.perf_counter()-started}
    (OUT/"verification.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))

