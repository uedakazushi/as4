"""All-parameter PBW matching family,scalar top,isomorphism maps and full stabilizers."""
import json
from functools import lru_cache
from itertools import combinations,permutations
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1];A=s.symbols('A',nonzero=True);K=-s.I*A-1/A
rules={(0,1):{(2,0):A,(1,3):K},(0,2):{(1,0):A,(2,3):-K},(3,1):{(1,0):s.I*A,(2,3):-A},(3,2):{(2,0):-s.I*A,(1,3):-A},(3,0):{(0,3):-1},(2,1):{(1,2):-1}}
def add(*parts):
 out={}
 for P in parts:
  for w,v in P.items():out[w]=out.get(w,0)+v
 return {w:s.cancel(v)for w,v in out.items()if s.cancel(v)!=0}
def scale(P,c):return {w:s.cancel(c*v)for w,v in P.items()}
@lru_cache(None)
def nf(word):
 for j in range(len(word)-1):
  if word[j:j+2]in rules:return add(*[scale(nf(word[:j]+ww+word[j+2:]),co)for ww,co in rules[word[j:j+2]].items()])
 return {word:s.Integer(1)}
critical=[(x,y,z)for x in range(4)for y in range(4)for z in range(4)if(x,y)in rules and(y,z)in rules];assert len(critical)==4
for word in critical:
 left=add(*[scale(nf(ww+word[2:]),co)for ww,co in rules[word[:2]].items()]);right=add(*[scale(nf(word[:1]+ww),co)for ww,co in rules[word[1:]].items()]);assert add(left,scale(right,-1))=={}
pairs=list(combinations(range(4),2));R=s.zeros(16,6)
for j,(lhs,rr)in enumerate(rules.items()):
 R[4*lhs[0]+lhs[1],j]=1
 for (a,b),co in rr.items():R[4*a+b,j]-=co
def SP(R):return s.Matrix([[R[4*a+b,j]+R[4*b+a,j]for j in range(6)]for a,b in pairs])
def KP(R):return s.Matrix([[(R[4*a+b,j]-R[4*b+a,j])/2 for j in range(6)]for a,b in pairs])
det=s.factor(SP(R).det());assert s.cancel(det-8*(s.I-2*A*A))==0;Th=(KP(R)*SP(R).inv()).applyfunc(s.cancel)
base=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());assert base['status']=='PASS';z=s.symbols('z0:18');N=s.Matrix([[s.sympify(v)for v in row]for row in base['kernel']]);C=s.zeros(12);ij=list(combinations(range(12),2))
for val,(j,k)in zip(N.T*s.Matrix(z),ij):C[j,k]=val;C[k,j]=-val
u=2*(1+s.I)/A;l=s.I/A**2-1;su={zz:0 for zz in z};su.update({z[0]:1,z[3]:1,z[9]:1,z[17]:l,z[11]:u,z[5]:u/4,z[10]:u/4});CC=C.subs(su).applyfunc(s.cancel)
assert(KP(R)-s.I*CC[6:,:6]*CC[:6,:6].inv()*SP(R)).applyfunc(s.cancel)==s.zeros(6)
assert(CC[6:,6:]-CC[6:,:6]*CC[:6,:6].inv()*CC[:6,6:]).applyfunc(s.cancel)==s.zeros(6)
assert s.cancel(CC[:6,:6].det()-(u*(l-1))**2)==0
la,mu=s.symbols('lambda mu',nonzero=True)
F=s.Matrix([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,-1]])
G=s.Matrix([[0,0,0,1/l],[0,1,0,0],[0,0,-1,0],[1,0,0,0]])
def check(P,target):
 RR=s.kronecker_product(P,P)*R.subs(A,target);assert(KP(RR)-Th*SP(RR)).applyfunc(s.cancel)==s.zeros(6)
for P in[s.diag(la,mu,mu,la),F,G]:check(P,A)
check(s.diag(1,-1,1,-1),-A)
assert(F*F)==s.eye(4);assert(G*G-s.diag(1/l,1,1,1/l)).applyfunc(s.cancel)==s.zeros(4);assert(G*F+F*G).applyfunc(s.cancel)==s.zeros(4)
# Pair-exchange map F_B -> F_A, B^2=i-A^2.
B=s.symbols('B',nonzero=True);P=s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,0,-B/A],[0,0,-B/A,0]]);RR=s.kronecker_product(P,P)*R.subs(A,B)
for e in KP(RR)-Th*SP(RR):assert s.rem(s.cancel(e).as_numer_denom()[0],B*B+A*A-s.I,B)==0
# Necessity of the parameter orbit from the intrinsic repeated-weight ratio.
weights={tuple(base['weights'][j])for j in[0,3,9,17]};allowed=[];ratio_actions=[]
for perm in permutations(range(4)):
 if{tuple(w[perm[j]]for j in range(4))for w in weights}!=weights:continue
 allowed.append(perm);H=s.zeros(12)
 for j,(a,b)in enumerate(pairs):
  aa,bb=perm[a],perm[b];k=pairs.index(tuple(sorted((aa,bb))));H[k,j]=1;H[k+6,j+6]=1 if aa<bb else-1
 CP=H*CC*H.T;zp=[CP[ij[ff][0],ij[ff][1]]for ff in base['free']];ratio=s.cancel(zp[0]*zp[17]/(zp[3]*zp[9]));assert s.cancel(ratio-l)==0 or s.cancel(ratio-1/l)==0;ratio_actions.append(str(ratio))
assert len(allowed)==8
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Explicit full one-parameter matching family F_A,including the exceptional D specialization;not yet all four-weight supports.',
 'parameters':'A!=0; A^2!=i/2; K=-i*A-1/A',
 'relations':'ab=A ca+K bd;ac=A ba-K cd;db=iA ba-A cd;dc=-iA ca-A bd;da=-ad;cb=-bc',
 'PBW_critical_words':critical,'symmetric_projection_determinant':str(det),
 'isomorphisms':'A prime squared is A^2 or i-A^2,with both parameters nonzero;the A^2=i specialization is D.',
 'nonredundant_parameter':'x=A^2(i-A^2) in k minus {-1/4};x=0 is D.',
 'automorphisms':'D(lambda,mu){1,F,G,GF} if A^2!=i;G: a->d,d->a/l,b->b,c->-c;l=i/A^2-1. At A^2=i only D(lambda,mu){1,F}.',
 'permitted_permutations':list(map(list,allowed)),'ratio_actions':ratio_actions,
 'limitations':['AS regularity follows from PBW plus the nondegenerate scalar cyclic top in the written proof.','Exhaustiveness of the other four-weight supports and all larger supports,other base geometries,independent audit and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_zero_commutator_matching_family_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: matching PBW family,all four diamonds,full scalar top,all parameter maps and full stabilizer formulas')
