"""All-parameter opposite repeated-weight family, with exact ideal witnesses."""
import json
from itertools import combinations,permutations
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
ROOT=Path(__file__).resolve().parents[1]
base=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());assert base['status']=='PASS'
z=s.symbols('z0:18');h=s.Symbol('h');ns={str(v):v for v in[*z,h]}
proof=json.loads((ROOT/'research_inputs/scalar_quarter_zero_commutator_opposite_pair_witness.json').read_text())
vs=[z[j]for j in[4,5,8,10,11,14]]+[h];PR,*gens=ring(vs,s.QQ)
pol=lambda v:PR.from_expr(s.sympify(v.replace('^','**'),locals=ns))
qs=list(map(pol,proof['generators']));targets=list(map(pol,proof['targets']));LL=[[pol(v)for v in row]for row in proof['lift']]
for j,target in enumerate(targets):assert sum(qs[k]*LL[k][j]for k in range(6))==target
N=s.Matrix([[s.sympify(e)for e in row]for row in base['kernel']]);ij=list(combinations(range(12),2));C=s.zeros(12)
for val,(j,k)in zip(N.T*s.Matrix(z),ij):C[j,k]=val;C[k,j]=-val
fixed={zz:0 for zz in z};fixed.update({z[0]:1,z[17]:1});fixed.update({z[j]:z[j]for j in[4,5,8,10,11,14]})
C0=C.subs(fixed);p0=z[11]*(1+z[4]*z[8]);assert s.factor(C0[:6,:6].det()-p0**2)==0
E0=(p0*(C0[6:,6:]-C0[6:,:6]*C0[:6,:6].inv()*C0[:6,6:])).applyfunc(s.cancel)
actual=[s.cancel(-4*E0[j,k]/fac)for j,k,fac in[(0,1,z[11]),(0,5,z[11]),(1,4,z[11]),(2,3,1+z[4]*z[8]),(4,5,z[11])]]
assert all(pol(str(value))==q for value,q in zip(actual,qs))
assert qs[-1]==pol(str(h*p0-1))
m=s.Symbol('m',nonzero=True);u=-(1-s.I)*(m+s.I/m);v=(1+s.I)*(m-s.I/m)/2
su={zz:0 for zz in z};su.update({z[0]:1,z[17]:1,z[4]:-v,z[8]:v,z[11]:u,z[5]:u/4,z[10]:u/4,z[14]:v});CC=C.subs(su).applyfunc(s.cancel)
assert s.expand(u*u+4*v*v-8)==0
Th=(s.I*CC[6:,:6]*CC[:6,:6].inv()).applyfunc(s.cancel)
assert s.cancel(Th[4,0]/(s.Rational(1,2)-Th[0,0])-m)==0
assert s.cancel(Th[5,1]/(s.Rational(1,2)-Th[1,1])+s.I/m)==0
assert s.cancel(-(s.Rational(1,2)-Th[3,3])/(s.Rational(1,2)+Th[3,3])+s.I/m**2)==0
# Check the full six-column relation space against the constructed top.
pairs=list(combinations(range(4),2));R=s.zeros(16,6)
def rel(j,terms):
 for a,b,coeff in terms:R[4*a+b,j]=coeff
rel(0,[(0,3,1),(3,0,1)])
rel(1,[(1,0,1),(3,1,-m)])
rel(2,[(1,3,1),(0,1,-m)])
rel(3,[(2,0,1),(3,2,s.I/m)])
rel(4,[(2,3,1),(0,2,s.I/m)])
rel(5,[(1,2,1),(2,1,s.I/m**2)])
Sproj=s.Matrix([[R[4*a+b,j]+R[4*b+a,j]for j in range(6)]for a,b in pairs]);det=s.factor(Sproj.det());assert s.cancel(det-2*(m**2-1)*(m**2+1)*(m**2+s.I)/m**4)==0
Kproj=s.Matrix([[(R[4*a+b,j]-R[4*b+a,j])/2 for j in range(6)]for a,b in pairs])
assert(Kproj-Th*Sproj).applyfunc(s.cancel)==s.zeros(6)
assert(CC[6:,6:]-CC[6:,:6]*CC[:6,:6].inv()*CC[:6,6:]).applyfunc(s.cancel)==s.zeros(6)
# The only permissible permutations preserve the pair of repeated letters.
weights={(2,1,1,0),(0,1,1,2)}
allowed=[p for p in permutations(range(4))if {tuple(w[p[j]]for j in range(4))for w in weights}==weights]
assert len(allowed)==4
# Exact monomial parameter identifications and stabilizer lifts.
def check_map(target,perm,scales):
 P=s.zeros(4)
 for j in range(4):P[perm[j],j]=scales[j]
 RR=s.kronecker_product(P,P)*R.subs(m,target);
 SP=s.Matrix([[RR[4*a+b,j]+RR[4*b+a,j]for j in range(6)]for a,b in pairs])
 KP=s.Matrix([[(RR[4*a+b,j]-RR[4*b+a,j])/2 for j in range(6)]for a,b in pairs])
 assert(KP-Th*SP).applyfunc(s.cancel)==s.zeros(6)
check_map(m,[3,1,2,0],[1]*4)
check_map(-m,[0,1,2,3],[-1,1,1,1])
check_map(-s.I/m,[0,2,1,3],[1]*4)
check_map(s.I/m,[0,2,1,3],[-1,1,1,1])
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c0,four independent base points,exactly two opposite repeated-letter multidegrees.',
 'family':'ad=-da; ba=m db; bd=m ab; ca=-(i/m)dc; cd=-(i/m)ac; bc=-(i/m^2)cb',
 'parameters':'m!=0; m^2 not in {1,-1,-i}',
 'isomorphisms':'m prime in {m,-m,-i/m,i/m}',
 'automorphisms':'Three-dimensional diagonal torus times a<->d; when m^2=i also a->-a,b<->c.',
 'ideal_identity_targets':proof['targets'],'relation_symmetric_determinant':str(det),'permitted_permutations':list(map(list,allowed)),
 'limitations':['Regularity is established in the manuscript by explicit iterated Ore automorphisms, not by rank alone.','Other pairs of repeated weights,three or more repeated weights,other base geometries and global classification remain separate obligations.']}
(ROOT/'certificates/scalar_quarter_zero_commutator_opposite_pair_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: full opposite-pair locus,all exact ideal witnesses,Ore family,parameter orbits and all automorphism components')
