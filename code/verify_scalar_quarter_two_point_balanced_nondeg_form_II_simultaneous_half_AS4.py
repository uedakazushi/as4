"""Concrete simultaneous closed AS4: fresh original relations and full finite Koszul certificate.

Finite-field arithmetic selects pivots only; every original relation, actual
quadratic dual, apolar product, colon and nonzero constant norm is checked in
characteristic zero over QQ(i,sqrt165).
"""
import sys,json,hashlib,time,itertools
from pathlib import Path
from functools import lru_cache
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from flint import nmod_mat
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
from exact_multivariate_hilbert import quotient,hilbert
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_half_AS4'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['family_input','uniform_kernel_dependency']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
family=json.loads((ROOT/literal['family_input']).read_text());x=s.Symbol('x',real=True);at=s.Rational(literal['parameter']);assert at==s.Rational(1,2);ys=(at*at-1)/4;vv=s.Matrix([s.cancel(s.sympify(c,locals={'x':x}).subs(x,at))for c in family['u']])
xx,yy,u,w=s.symbols('x y u w',real=True);params=[xx,yy,u,w];chart=next(c for c in json.loads((ROOT/literal['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(co,locals={str(p):p for p in params}).subs({xx:at,yy:ys,u:1,w:0})for co in row]for row in chart['polynomial_kernel']]);C=s.zeros(12)
for co,(i,j)in zip(N*vv,PAIRS):C[i,j]=co;C[j,i]=-co
CC=DM.from_Matrix(C).convert_to(s.QQ_I);cv=CC.to_list()
@lru_cache(None)
def pf(ix):
 if not ix:return s.QQ_I.one
 return sum(((-1 if j%2==0 else 1)*cv[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),s.QQ_I.zero)
P=pf(tuple(range(6)));assert P==s.QQ_I.from_sympy(s.Rational(7**2*73**4,2**9*3**6))
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
A=CC.extract(range(6),range(6));graph=CC.extract(range(12),range(6))*A.inv();assert(CC-graph*A*graph.transpose()).is_zero_matrix
expected=s.Matrix(literal['relation_integer_matrix'])/literal['relation_integer_denominator'];assert graph.extract(range(6,12),range(6)).to_Matrix()==expected
qa,qb,qc,qd=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in [qa*qb,qa*qd,qb*qd-qa*qa,qc*qd,qd*qd-qa*qc,qb*qb+qb*qc+at*qa*qa+ys*qa*qc]],*[s.I*q for q in WEDGES])).convert_to(s.QQ_I);relations=frame*graph;WW=frame*CC*frame.transpose();W0=[co for row in WW.to_list()for co in row];ii=s.QQ_I.from_sympy(s.I);assert all(W0[RIGHT[j]]+ii*W0[j]==s.QQ_I.zero for j in range(256))
unused=s.Symbol('unused',real=True);B=GaussianMultivariateFunctionField(unused);assert s.sympify(literal['point_square'])==165;z=s.Symbol('z');assert s.Poly(z*z-165,z,domain=s.QQ_I).is_irreducible;F=NativeQuadraticFunctionField(B,B.from_sympy(165));Q=s.QQ_I.frac_field(unused)
prime,im,em=map(int,literal['embedding']);assert s.isprime(prime)and(im*im+1)%prime==0 and(em*em-165)%prime==0

def fb(expr):return F(B.from_sympy(s.sympify(expr,locals={'I':s.I})))
def rational_mod(q):q=s.Rational(q);return int(q.p)*pow(int(q.q),-1,prime)%prime
def smod(expr):a,b=s.expand(expr).as_real_imag();return(rational_mod(a)+im*rational_mod(b))%prime
def evB(c):
 p=B.to_fraction_field(Q,c);assert all(not any(mon)for pp in [p.numer,p.denom]for mon,co in pp.terms());return smod(Q.to_sympy(p))
def sample(c):return(evB(c.a)+em*evB(c.b))%prime
points=[[fb(a)+fb(b)*F.generator for a,b in point]for point in literal['points']];assert points[0]==[F.zero,F.zero,F.one,F.zero]and points[1]==[F.zero,F.one,-F.one,F.zero];cycle=points[2:];assert len(cycle)==4
ell=fb((41+55*s.I)/24)+fb(s.Rational(7,48)+s.Rational(28,27)*s.I)*F.generator
assert cycle[0]==[F.one,fb((495+657*s.I)/4177)*ell+fb((250855-276889*s.I)/133664),ell,fb((-55+73*s.I)/24)]
RR=[[fb(s.QQ_I.to_sympy(co))for co in row]for row in relations.to_list()];wd=[fb(s.QQ_I.to_sympy(co))for co in W0]
unit_norms=[]
def serB(c):return str(s.expand(Q.to_sympy(B.to_fraction_field(Q,c))))
def unit(norm):
 p=B.to_fraction_field(Q,norm);assert p and all(not any(mon)for poly in [p.numer,p.denom]for mon,co in poly.terms());unit_norms.append(serB(norm))
def det(M):
 n=len(M);ans=F.zero
 for perm in itertools.permutations(range(n)):
  co=F((-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n)))
  for i,j in enumerate(perm):co*=M[i][j]
  ans+=co
 return ans
for k,p in enumerate(cycle):
 nextp=cycle[(k+1)%len(cycle)];M=[[sum((p[j]*RR[4*i+j][ell]for j in range(4)),F.zero)for ell in range(6)]for i in range(4)];assert all(not sum((nextp[i]*M[i][ell]for i in range(4)),F.zero)for ell in range(6));E,rank=nmod_mat([[sample(co)for co in row]for row in M],prime).rref();assert rank==3;cols=[next(j for j in range(6)if E[i,j])for i in range(3)];T,rank2=nmod_mat([[sample(M[i][j])for i in range(4)]for j in cols],prime).rref();assert rank2==3;rows=[next(j for j in range(4)if T[i,j])for i in range(3)];unit(det([[M[i][j]for j in cols]for i in rows]).norm())
print('EXACT_CLOSED_HALF_ALL_FOUR_EDGES_PASS',flush=True)
# Actual quadratic dual from the orthogonal complement of the original six relations.
data={k:{j:RR[j][k]for j in range(16)if RR[j][k]}for k in range(6)};co,free,piv=quotient(data,16,F);assert len(free)==10;dual=[[(i,j,co[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if co[4*i+j].get(k)]for k in range(10)];HD,steps=hilbert(dual,F,5);assert HD==[1,4,6,4,1,0]
def rowbasis(rows):
 rows=[list(row)for row in rows];pivot=0
 for j in range(4):
  choice=next((i for i in range(pivot,len(rows))if sample(rows[i][j])),None)
  if choice is None:continue
  rows[pivot],rows[choice]=rows[choice],rows[pivot];v=rows[pivot][j];unit(v.norm());rows[pivot]=[c/v for c in rows[pivot]]
  for i in range(len(rows)):
   if i!=pivot:
    c=rows[i][j]
    if c:rows[i]=[a-c*b for a,b in zip(rows[i],rows[pivot])]
  pivot+=1
 assert all(not c for row in rows[pivot:]for c in row);return rows[:pivot]
oldtable={int(i):edge for i,edge in literal['table'].items()};spaces={0:[]};quotient_points=[];table={}
for idx in oldtable:
 spaces[idx]=rowbasis([points[j]for j in literal['spans'][str(idx)]])
for idx,(smaller,row,target)in oldtable.items():quotient_points.append(spaces[idx][row]);table[idx]=(smaller,len(quotient_points)-1,target)
fil=certify(wd,F,sample,prime,spaces,quotient_points,table,int(literal['full']),unit_callback=unit);norms=fil.pop('pivot_norms');print('EXACT_CLOSED_HALF_KOSZUL_AS4_FINITE_CERTIFICATE_PASS',len(norms),len(unit_norms),time.monotonic()-start,flush=True)
def serF(c):return[serB(c.a),serB(c.b)]

assert len(table)==11 and fil['dimensions']==[1,4,6,4,1]
report={
 'status':'PASS_ORIGINAL_CONCRETE_SIMULTANEOUS_HALF_KOSZUL_AS4',
 'scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),
 'projection':'Q=b²+bc+a²/2-3ac/16','compact_u':list(map(str,vv)),
 'original_P':'7²*73^4/(2^9*3^6)','original_border_Pfaffians':15,'original_cyclic_coefficients':256,
 'actual_quadratic_dual_H':HD,'point_field':'QQ(i,sqrt165)','exact_point_cycle_length':4,
 'finite_nonzero_ideals':len(table),'apolar_filtration':fil,
 'verified_pivot_norms':len(norms),'all_verified_constant_norms_including_edges_and_spaces':len(unit_norms),
 'nonzero_QQi_norm_values':unit_norms,
 'relation_integer_denominator':literal['relation_integer_denominator'],'relation_integer_matrix':literal['relation_integer_matrix'],
 'AS_inference':'Actual dual146410 equals original apolar Frobenius14641; full finite left Koszul filtration proves Koszulity, then Koszul Frobenius duality gives AS4 and H=(1-t)^(-4). Field extension is faithful.',
 'full_Aut_gr':'Gm; the fixed nonzero second-form projection has only scalar stabilizer',
 'separation_from_old_axes':'Nonzero a² correction is preserved by all projection normalizers; all AS members of the two single correction axes have a² correction zero.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['One concrete closed parameter; all-closed curve/surface regularity and full simultaneous candidate coverage remain open.','Global classification, independent audit and novelty review remain open.'],
 'elapsed_seconds':time.monotonic()-start,
}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS_ORIGINAL_CONCRETE_SIMULTANEOUS_HALF_AS4',time.monotonic()-start,flush=True)
