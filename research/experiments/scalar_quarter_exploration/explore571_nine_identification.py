import sympy as s,json
from pathlib import Path
from itertools import combinations,permutations
D=json.loads(Path('certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);u=s.Symbol('u');mod=8*u**4+1;weights=[tuple(w)for w in D['weights']];pairs=list(combinations(range(4),2));ix=list(combinations(range(12),2))
def red(e):
 num,den=s.cancel(e).as_numer_denom();return s.rem(num*s.invert(den,mod,u),mod,u).expand()
def matrix(z):
 C=s.zeros(12)
 for(a,b),v in zip(ix,N.T*s.Matrix(z)):C[a,b]=red(v);C[b,a]=-red(v)
 return C
zz=[s.Integer(0)]*18
for j in[3,6,7,17]:zz[j]=1
for j,v in{14:u,15:2*u*u,12:2*u*u,2:-4*u**3,1:4*u**3,9:-1/(2*u*u),11:2*u,5:2*u}.items():zz[j]=v
zn=[s.Integer(0)]*18
for j in[3,6,7,17]:zn[j]=1
for j,v in{0:4*u*u,1:-4*u**3,2:4*u**3,13:-4*u**3,16:4*u**3,10:-2*u,11:-2*u,14:u}.items():zn[j]=v
perm=[2,0,3,1];H=s.zeros(12)
for j,(a,b)in enumerate(pairs):
 aa,bb=perm[a],perm[b];k=pairs.index(tuple(sorted((aa,bb))));H[k,j]=1;H[k+6,j+6]=1 if aa<bb else-1
C=matrix(zz);CP=H*C*H.T;values=[CP[a,b]for a,b in ix];zp=[red(values[j])for j in D['free']];edges={(w.index(2),w.index(0)):j for j,w in enumerate(weights)if w!=(1,1,1,1)and zn[j]!=0};A={edge:red(zn[j]/zp[j])for edge,j in edges.items()};print('PERMUTED',list(enumerate(zp)),flush=True)
a,b=next(edge for edge in A if edge[::-1]in A);c2=red(1/(A[a,b]*A[b,a]));a,b,c=next((a,b,c)for a,b,c in permutations(range(4),3)if(a,b)in A and(b,c)in A and(c,a)in A);c3=red(1/(A[a,b]*A[b,c]*A[c,a]));c=red(c3/c2);assert red(c*c-c2)==0
scales={0:s.Integer(1)}
while len(scales)<4:
 for(a,b),v in A.items():
  if b in scales and a not in scales:scales[a]=red(c*v*scales[b])
  if a in scales and b not in scales:scales[b]=red(scales[a]/(c*v))
assert all(red(scales[a]/scales[b]-c*v)==0 for(a,b),v in A.items());kap=red(c*s.prod(scales.values()));B=s.diag(*[scales[a]*scales[b]for a,b in pairs]*2);assert all(red(q)==0 for q in B*CP*B.T-kap*matrix(zn));P=s.zeros(4)
for j in range(4):P[perm[j],j]=scales[perm[j]]
assert red(P.det())!=0
print('SCALES',scales,'TOP_SCALE',kap,'P',P,'DET',red(P.det()),flush=True)
# All four roots in the boundary curve are related by the already proved epsilon map.
support={weights[j]for j in edges.values()};stabs=[pp for pp in permutations(range(4))if{tuple(w[pp[k]]for k in range(4))for w in support}==support];assert stabs==[(0,1,2,3)];print('STABILIZER_PERMUTATIONS',stabs,flush=True)
Path('work/571_nine_identification.json').write_text(json.dumps({'status':'PASS','minimal_polynomial':str(mod),'permutation':perm,'diagonal':{str(k):str(v)for k,v in scales.items()},'top_scale':str(kap),'matrix':[[str(q)for q in P.row(j)]for j in range(4)],'determinant':str(red(P.det()))},indent=2)+'\n')
