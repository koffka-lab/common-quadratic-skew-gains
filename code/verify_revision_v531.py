"""Exact checks of corrected boundary regimes and independent kernel solves."""
from pathlib import Path
from fractions import Fraction as F
import json,random,math
import sympy as sp
from certified_resolvent import apply_resolvent
root=Path(__file__).resolve().parents[1]
b,T,d=sp.symbols('b T d',positive=True)
eta=1+d;S=2*b
P=4*b*b*eta-S*S+b*T*S*S*(1+eta)-b*b*T*T*S*S*(1-eta)**2/4
expected=8*b**3*T+(4*b*b+4*b**3*T)*d-b**4*T*T*d*d
assert sp.expand(P-expected)==0
# At critical coupling, the positive constant term and negative quadratic
# coefficient give one root on each side of d=0; P0>0 retains only d>0.
cut=F(9,4);Theta=100;SS=3
Pcut=4*cut-SS*SS+Theta*SS*SS*(1+cut)-F(Theta*Theta*SS*SS,4)*(1-cut)**2
Dcut=4+Theta*SS*SS-F(Theta*Theta*SS*SS,2)*(cut-1)
assert Pcut==F(-128925,4) and Dcut==-55346
assert 4*F(3)-9>0 # eta=3 is admissible at Theta=0.
rng=random.Random(298611);checks=0
for p in [1,2,3,5]:
 for _ in range(12):
  f=[math.ldexp(rng.uniform(-1,1),rng.randint(-250,250)) for _ in range(p+1)]
  k=[math.ldexp(rng.uniform(-1,1),rng.randint(-250,250)) for _ in range(p)]
  t=math.ldexp(rng.random(),rng.randint(-250,250))
  out,g=apply_resolvent(f,k,t,True)
  mat=[[F(int(i==j)) for j in range(p+1)]+[F(f[i])] for i in range(p+1)]
  for i in range(p):mat[i][p]=F(t)*F(k[i]);mat[p][i]=-F(t)*F(k[i])
  for i in range(p+1):
   pivot=mat[i][i];mat[i]=[a/pivot for a in mat[i]]
   for j in range(p+1):
    if j!=i:
     factor=mat[j][i];mat[j]=[a-factor*b for a,b in zip(mat[j],mat[i])]
  assert g==[row[-1] for row in mat]
  checks+=1
summary={'version':'v5.3.1-acta','critical_coupling_identity':True,
 'supercritical_example':{'b':1,'S':3,'Theta':100,'eta_cutoff':str(cut),'P_at_cutoff':str(Pcut),'derivative_at_cutoff':str(Dcut),'admissible_set_empty':True},
 'independent_full_rational_solves':checks,'note':'Targeted checks of the correction; not a new general accuracy experiment.'}
(root/'results/revision_v531.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
