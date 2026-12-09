"""Exact identification of every nine-weight candidate with the regular-curve boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations,permutations
ROOT=Path(__file__).resolve().parents[1]
D=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);u=s.Symbol('u');mod=8*u**4+1;weights=[tuple(w)for w in D['weights']];pairs=list(combinations(range(4),2));ix=list(combinations(range(12),2))
def red(e):
 num,den=s.cancel(e).as_numer_denom();return s.rem(num*s.invert(den,mod,u),mod,u).expand()
def matrix(z):
 C=s.zeros(12)
 for(a,b),v in zip(ix,N.T*s.Matrix(z)):C[a,b]=red(v);C[b,a]=-red(v)
 return C
def curve(t):
 z=[s.Integer(0)]*18
 for j in[3,6,7,17]:z[j]=s.Integer(1)
 for j,v in{14:t,15:2*t*t,12:2*t*t,2:-4*t**3,1:4*t**3,9:-1/(2*t*t),0:(1+8*t**4)/(2*t*t),11:2*t,5:2*t}.items():z[j]=v
 return z
zn=[s.Integer(0)]*18
for j in[3,6,7,17]:zn[j]=s.Integer(1)
for j,v in{0:4*u*u,1:-4*u**3,2:4*u**3,13:-4*u**3,16:4*u**3,10:-2*u,11:-2*u,14:u}.items():zn[j]=v
perm=[2,0,3,1];sc=[-4*u**3,1,2*u*u,-4*u**3];H=s.zeros(12);P=s.zeros(4)
for j in range(4):P[perm[j],j]=sc[j]
for j,(a,b)in enumerate(pairs):
 aa,bb=perm[a],perm[b];k=pairs.index(tuple(sorted((aa,bb))));H[k,j]=sc[a]*sc[b];H[k+6,j+6]=sc[a]*sc[b]*(1 if aa<bb else-1)
assert red(P.det())==-s.Rational(1,2)
assert all(red(q)==0 for q in H*matrix(curve(u))*H.T-matrix(zn)/2)
for eps in[1,-1,s.I,-s.I]:
 diag=[1,eps,eps**2,eps**3];T=s.diag(*[diag[a]*diag[b]for a,b in pairs]*2)
 assert all(red(q)==0 for q in T*matrix(curve(u))*T.T-eps*matrix(curve(eps*u)))
support={weights[j]for j,z in enumerate(zn)if z!=0 and weights[j]!=(1,1,1,1)}
assert len(support)==9
stabs=[pp for pp in permutations(range(4))if{tuple(w[pp[k]]for k in range(4))for w in support}==support];assert stabs==[(0,1,2,3)]
assert zn[14]!=0 and weights[14]==(1,1,1,1)
edges=[(w.index(2),w.index(0))for w in support];reachable={0}
while True:
 more=reachable|{b for a,b in edges if a in reachable}|{a for a,b in edges if b in reachable}
 if more==reachable:break
 reachable=more
assert len(reachable)==4
report={'status':'PASS','parameter_equation':'8u^4+1=0','boundary_to_normalized_matrix':[[str(q)for q in P.row(j)]for j in range(4)],'determinant':'-1/2','top_tensor_scale':'1/2','all_four_roots_isomorphic':True,'support_permutation_stabilizer':'identity','graded_automorphism_group':'G_m','scope':'Quadratic algebra isomorphisms, using the independently proved one-dimensional dual top. AS regularity follows separately from the cubic-extension proof.'}
(ROOT/'certificates/scalar_quarter_nine_weight_identification_certificate.json').write_text(json.dumps(report,indent=2)+'\n')
print('PASS: full tensor transformation, all four boundary roots, and nine-weight stabilizer')
