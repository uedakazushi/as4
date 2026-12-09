"""Exceptional derivation Ore algebra: exact compatibility,top and full stabilizer."""
import json
from functools import lru_cache
from itertools import combinations,permutations
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1];zeta=(1+s.I)/s.sqrt(2)
# PBW order b<c<a. Each rewriting is the explicit automorphism Ore rule.
@lru_cache(None)
def nf(word):
 for j in range(len(word)-1):
  pair=word[j:j+2]
  if pair in[(1,0),(2,0),(2,1)]:
   coeff,new={ (1,0):(-1,(0,1)),(2,0):(zeta,(1,2)),(2,1):(zeta,(0,2))}[pair]
   return {w:s.simplify(coeff*v)for w,v in nf(word[:j]+new+word[j+2:]).items()}
 return {word:s.Integer(1)}
def add(*parts):
 out={}
 for P in parts:
  for w,v in P.items():out[w]=s.simplify(out.get(w,0)+v)
 return {w:v for w,v in out.items()if v!=0}
def scale(P,c):return {w:s.simplify(v*c)for w,v in P.items()}
def mul(P,Q):return add(*[scale(nf(w+v),a*b)for w,a in P.items()for v,b in Q.items()])
tau=[{(1,):-zeta},{(0,):-zeta},{(2,):-1}];delta=[nf((2,1)),scale(nf((2,0)),-1),{}]
rels=[{(0,1):1,(1,0):1},{(2,0):1,(1,2):-zeta},{(2,1):1,(0,2):-zeta}]
for rel in rels:
 tr={};dr={}
 for (x,y),co in rel.items():
  tr=add(tr,scale(mul(tau[x],tau[y]),co))
  dr=add(dr,scale(add(mul(delta[x],{(y,):1}),mul(tau[x],delta[y])),co))
 assert tr=={} and dr=={}
# Six target relations in the original coordinate order a,b,c,d.
pairs=list(combinations(range(4),2));R=s.zeros(16,6)
def rel(j,terms):
 for a,b,co in terms:R[4*a+b,j]=co
rel(0,[(1,2,1),(2,1,1)]);rel(1,[(0,1,1),(2,0,-zeta)]);rel(2,[(0,2,1),(1,0,-zeta)])
rel(3,[(3,1,1),(2,3,zeta),(0,2,-1)]);rel(4,[(3,2,1),(1,3,zeta),(0,1,1)]);rel(5,[(3,0,1),(0,3,1)])
def symproj(R):return s.Matrix([[R[4*a+b,j]+R[4*b+a,j]for j in range(6)]for a,b in pairs])
def skewproj(R):return s.Matrix([[(R[4*a+b,j]-R[4*b+a,j])/2 for j in range(6)]for a,b in pairs])
SP=symproj(R);det=s.simplify(SP.det());assert det!=0;Th=(skewproj(R)*SP.inv()).applyfunc(s.simplify)
base=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());assert base['status']=='PASS';z=s.symbols('z0:18');N=s.Matrix([[s.sympify(v)for v in row]for row in base['kernel']]);C=s.zeros(12)
for val,(j,k)in zip(N.T*s.Matrix(z),combinations(range(12),2)):C[j,k]=val;C[k,j]=-val
su={zz:0 for zz in z};u=2*s.sqrt(2);su.update({z[0]:1,z[3]:1,z[9]:1,z[11]:u,z[5]:u/4,z[10]:u/4});CC=C.subs(su);theta=(s.I*CC[6:,:6]*CC[:6,:6].inv()).applyfunc(s.simplify)
assert(CC[6:,6:]-CC[6:,:6]*CC[:6,:6].inv()*CC[:6,6:]).applyfunc(s.simplify)==s.zeros(6)
P=s.diag(s.I,1,1,1);RR=s.kronecker_product(P,P)*R
assert(skewproj(RR)-theta*symproj(RR)).applyfunc(s.simplify)==s.zeros(6)
weights={tuple(base['weights'][j])for j in[0,3,9]};perms=[p for p in permutations(range(4))if{tuple(w[p[j]]for j in range(4))for w in weights}==weights];assert len(perms)==2
# Full monomial stabilizer generators, and the diagonal two-dimensional torus.
la,mu=s.symbols('lambda mu',nonzero=True)
for P in[s.diag(la,mu,mu,la),s.Matrix([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,-1]])]:
 RR=s.kronecker_product(P,P)*R;assert(skewproj(RR)-Th*symproj(RR)).applyfunc(s.simplify)==s.zeros(6)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Explicit scalar Nakayama +/-i,c0 exceptional derivation Ore algebra D;not yet the full three-weight support classification.',
 'relations':'bc=-cb;ab=zeta ca;ac=zeta ba;db=-zeta cd+ac;dc=-zeta bd-ab;da=-ad; zeta=(1+i)/sqrt2',
 'Ore_compatibility':'tau and delta preserve all three defining relations of the first Ore extension,verified by exact PBW reductions.',
 'symmetric_projection_determinant':str(det),'top_repeated_weights':list(map(list,weights)),
 'automorphisms':'Gm^2 x C2, torus(a,d)->lambda(a,d),(b,c)->mu(b,c); involution b<->c,d->-d.',
 'limitations':['Existence and full automorphisms of this algebra only;full three-weight coverage is a separate obligation.','Independent audit,novelty and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_zero_commutator_exceptional_ore_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: exceptional Ore derivation,exact PBW compatibility,scalar-quarter top,c0 and all stabilizer generators')
