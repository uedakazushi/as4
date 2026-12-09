"""Complete Hesse split-projection locus; structural rank proof avoids giant parameter elimination."""
import json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
SLUG="scalar_quarter_onepoint_hesse_complete"
import sympy as s
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS,RIGHT,REVLEFT,LEFT,LOOKUP
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
a,b,c,d=Y
ell=s.Symbol('ell',real=True); Q=[a*b,a*c,a*d,b*b-ell*c*d,c*c-ell*b*d,d*d-ell*b*c]
frame=s.Matrix.hstack(*[tensor_quad(q) for q in Q],*[s.I*q for q in WEDGES])
tensors=s.Matrix.hstack(*[s.kronecker_product(frame[:,j],frame[:,k])-s.kronecker_product(frame[:,k],frame[:,j]) for j,k in PAIRS]); M=tensors[RIGHT,:]+s.I*tensors
rat=M.applyfunc(s.re); assert M==rat-s.I*rat[REVLEFT,:]
print('constraints ready',flush=True)
K=s.QQ.poly_ring(ell);dm=DomainMatrix.from_Matrix(rat).convert_to(K);print('domain ready',flush=True)
rr,den,piv=dm.rref_den();print('rref ready',flush=True)
free=[j for j in range(66) if j not in piv];ker=s.zeros(66,len(free));rr=rr.to_Matrix();den=K.to_sympy(den)
for j,k in enumerate(free):
 ker[k,j]=1
 for row,pivot in enumerate(piv):ker[pivot,j]=s.cancel(-rr[row,k]/den)
print('normalized ready',flush=True)
assert (rat*ker).applyfunc(s.cancel)==s.zeros(256,ker.cols)
print('GENERIC N',ker.cols,'denominators',s.factor(s.lcm([s.denom(x) for x in ker])),flush=True)
pivcols=list(piv)
pivrows=list(dm.extract(range(256),pivcols).transpose().rref_den()[2])
print('minor rows ready',flush=True)
witness=dm.extract(pivrows,pivcols).det()
witness=s.factor(K.to_sympy(witness));assert s.cancel(witness+3*ell**6*(ell**3-1)**5*(ell**3+8)**2/2**38)==0
print('rank witness PASS',flush=True)
products=[s.expand(x*y) for x in [b,c,d] for y in Q[3:]]
mons=[b**3,c**3,d**3,b*b*c,b*b*d,b*c*c,b*d*d,c*c*d,c*d*d]
L=s.Matrix([[s.expand(poly).coeff(b,s.degree(m,b)).coeff(c,s.degree(m,c)).coeff(d,s.degree(m,d)) for poly in products] for m in mons])
assert s.expand(L.det()+(ell**3-1)**2)==0
print('no linear syzygy witness PASS',flush=True)


from itertools import product
# Uniform weight support and the exact block shape used in the rank-six proof.
w=(tensors*ker).applyfunc(s.cancel)
for word,j in LOOKUP.items():
    if word.count(0) in [0,3,4]:assert w[j,:]==s.zeros(1,13)
values=s.symbols('v:13');w=w*s.Matrix(values);W=s.Matrix(16,16,list(w))
X=[1,2,3,4,8,12];YY=[4*j+k for j,k in product([1,2,3],repeat=2)]
XX=W[X,X];KK=XX[:3,:3]
assert (XX-s.diag(KK,s.I*KK)).applyfunc(s.cancel)==s.zeros(6)
assert W[YY,YY]==s.zeros(9)
N=(s.I*s.eye(3)).col_join(s.eye(3))
assert (N.T*XX*N-(s.I-1)*KK).applyfunc(s.cancel)==s.zeros(3)
# Smooth Hesse nets with lambda=0 or lambda^3=-8 are covered by the earlier Fermat theorem.
xi=s.Symbol('xi');mod=xi**2+xi+1
red=lambda x:s.rem(s.expand(x),mod,xi)
lin=[b+c+d,b+xi*c+xi**2*d,b+xi**2*c+xi*d]
assert red(sum(x**3 for x in lin)+6*s.prod(lin)-9*(b**3+c**3+d**3))==0
assert red(s.det(s.Matrix([[1,1,1],[1,xi,xi**2],[1,xi**2,xi]])))!=0
mons=[b**3,c**3,d**3,b*b*c,b*b*d,b*c*c,b*d*d,c*c*d,c*d*d,b*c*d]
M=s.zeros(9,10)
for k,f in enumerate(mons):
 for j,x in enumerate([b,c,d]):
  p=s.Poly(s.diff(f,x),b,c,d)
  M[3*j,k]=p.coeff_monomial(c*d)+ell*p.coeff_monomial(b*b)
  M[3*j+1,k]=p.coeff_monomial(b*d)+ell*p.coeff_monomial(c*c)
  M[3*j+2,k]=p.coeff_monomial(b*c)+ell*p.coeff_monomial(d*d)

gradient_witness=s.factor(M[:,1:].det())
assert gradient_witness!=0

fvector=s.Matrix([1,1,1,0,0,0,0,0,0,-3*ell])
assert M*fvector==s.zeros(9,1)
assert s.expand(gradient_witness+9*ell**2*(ell**3+8)**2)==0
refs={}
for slug in ['scalar_quarter_onepoint_monomial_complete','scalar_quarter_onepoint_hesse_family','scalar_quarter_onepoint_hesse_isomorphism']:
    path=ROOT/'certificates'/(slug+'_certificate.json');data=json.loads(path.read_text());assert data['status']=='PASS';refs[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
report={'status':'PASS','scope':'All scalar +/-i,c0 projections GL-equivalent to U_lambda=<ab,ac,ad,b^2-lambda cd,c^2-lambda bd,d^2-lambda bc>,lambda^3!=1.',
 'conclusion':'Exactly the Hesse Sklyanin extension family, with the full 24-action isomorphisms and all Aut from its theorem.',
 'generic_kernel_dimension':13,'rank_53_witness':str(witness),'rank_witness_rows':pivrows,'rank_witness_columns':pivcols,
 'kernel_basis_denominator':str(s.factor(s.lcm([s.denom(x) for x in ker]))),
 'generic_domain':'lambda*(lambda^3-1)*(lambda^3+8)!=0',
 'special_values':'lambda0 is the proved monomial projection;lambda^3=-8 is conjugate to it by diag(1,1,xi) and Fourier.',
 'no_linear_syzygy_witness':'-(lambda^3-1)^2','cyclic_gradient_witness':str(gradient_witness),
 'structural_rank_six_proof':'W_YY=0,rankB=3;SS invertible identifies its row space with the complete-intersection net;no linear syzygies forces left/right symmetric partials equal,hence full partials equal;annihilator restriction (i-1)K forces K0.',
 'certificate_dependencies':refs,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['One-point projections not known to be Hesse split extensions, empty/two-point bases and the global classification remain open.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS entire Hesse split-projection locus: all lambda^3!=1, structural rank-six coverage, full iso/Aut',flush=True)
