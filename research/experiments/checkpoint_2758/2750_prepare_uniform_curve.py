from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_curve_uniform_AS'
half=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_half_AS4.json').read_text());points=json.loads(Path('work/2745_curve_finite_filtration.json').read_text())['points'];cy=json.loads(Path('work/2744_curve_exact_cycle.json').read_text());family='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_curve_generic_AS.json';inp={'family_input':family,'family_input_sha256':hashlib.sha256(Path(family).read_bytes()).hexdigest(),'point_square':cy['D'],'embedding':cy['embedding'],'points':points,'spans':half['spans'],'table':half['table'],'full':36,'degree3_minor_patches':[[20,21,22,23]],'candidate_open':'(x**2-1)*(x**3-3*x**2-x-5)*(x**3+x**2-x-9)','scope':'All candidate closed parameters of the specific curve r=-1; including point-cover ramification. No all-closed simultaneous surface or full candidate coverage.'};Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
original=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_curve_generic_AS.py').read_text();a=original.index("x=s.Symbol('x',real=True)");b=original.index('D=s.Poly');reconstruct=original[a:b].replace("literal['u']","family['u']").replace("literal['uniform_kernel_dependency']","family['uniform_kernel_dependency']")
head='''"""All closed curve AS4 by exact raw rank covers of a finite Koszul filtration.

Original C/R/W are freshly reconstructed. Norm-gcd covers certify ranks at
both quadratic roots, including ramified fibers; GF selects minors only.
"""
import hashlib,itertools,json,random,sys,time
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
from apolar_native_quadratic_filtration import Matrix
ROOT=Path(__file__).resolve().parents[1]
SLUG='''+repr(slug)+'''
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
assert hashlib.sha256((ROOT/literal['family_input']).read_bytes()).hexdigest()==literal['family_input_sha256']
family=json.loads((ROOT/literal['family_input']).read_text());assert hashlib.sha256((ROOT/family['uniform_kernel_dependency']).read_bytes()).hexdigest()==family['uniform_kernel_dependency_sha256']
'''
head+=reconstruct
head+='''print('FRESH_ORIGINAL_CURVE_PF_AND_CYCLIC_PASS',time.monotonic()-start,flush=True)
B=GaussianMultivariateFunctionField(x);Q=K;ds=s.sympify(literal['point_square'],locals={'x':x});assert s.Poly(ds,x).eval(-1)==0 and s.Poly(ds,x).diff().eval(-1)!=0
F=NativeQuadraticFunctionField(B,B.from_sympy(ds));prime,im,em,at=literal['embedding'];assert s.isprime(prime)and(im*im+1)%prime==0
def rat(q):q=s.Rational(q);return int(q.p)*pow(int(q.q),-1,prime)%prime
def evpoly(poly):return sum(rat(s.Rational(str(co)))*pow(at,mon[0],prime)for mon,co in poly.to_dict().items())%prime
def evB(c):return(evpoly(c.real)+im*evpoly(c.imag))*pow(evpoly(c.den),-1,prime)%prime
def sample(c):return(evB(c.a)+em*evB(c.b))%prime
assert(em*em-evB(B.from_sympy(ds)))%prime==0
def fb(expr):return F(B.from_sympy(s.sympify(expr,locals={'x':x,'I':s.I})))
points=[[fb(a)+fb(b)*F.generator for a,b in p]for p in literal['points']];assert points[:2]==[[F.zero,F.zero,F.one,F.zero],[F.zero,F.one,-F.one,F.zero]];cycle=points[2:];assert len(cycle)==4
RR=[[F(B.from_fraction_field(K,co))for co in row]for row in relations.to_list()];wd=[F(B.from_fraction_field(K,co))for co in W]
for p,q in zip(cycle,cycle[1:]+cycle[:1]):assert all(not sum((q[i]*p[j]*RR[4*i+j][k]for i in range(4)for j in range(4)),F.zero)for k in range(6))
oldtable={int(i):edge for i,edge in literal['table'].items()};spaces={0:[]};quotient_points=[];table={}
for idx in oldtable:spaces[idx]=[points[j]for j in literal['spans'][str(idx)]]
def rank(rows):return nmod_mat([[sample(co)for co in row]for row in rows],prime).rank()if rows else 0
for idx,(smaller,row,target)in oldtable.items():
 p=next(p for p in spaces[idx]if rank(spaces[smaller]+[p])==len(spaces[smaller])+1)
 quotient_points.append(p);table[idx]=(smaller,len(quotient_points)-1,target)
def det(M):
 n=len(M);ans=F.zero
 for perm in itertools.permutations(range(n)):
  co=F((-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n)))
  for i,j in enumerate(perm):co*=M[i][j]
  ans+=co
 return ans
'''
raw=Path('work/2749_curve_raw_cover.py').read_text();body=raw[raw.index('def verify_patch('):raw.index('patch=verify_patch')]
body=body.replace('D3=det(D3mat);assert D3.norm()','D3=det(D3mat);assert D3==fb((x**3+x*x-x-9)**4/(64*(x-1)**4*(x+1)**6));assert D3.norm()')
end='''patches=[verify_patch(rows)for rows in literal['degree3_minor_patches']]
allowed=s.Poly(s.sympify(literal['candidate_open'],locals={'x':x}),x,domain=s.QQ_I)
for patch in patches:
 nn=K.from_sympy(s.sympify(patch['degree3_minor_norm'],locals={'x':x,'I':s.I}))
 for poly in [nn.numer,nn.denom]:
  pp=s.Poly(poly.as_expr(),x,domain=s.QQ_I)
  while pp.degree()>0:
   gg=pp.gcd(allowed);assert gg.degree()>0;pp=pp.exquo(gg)
report={'status':'PASS_ALL_CANDIDATE_CLOSED_SIMULTANEOUS_CURVE_KOSZUL_AS4','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'candidate_open':literal['candidate_open'],'point_square':literal['point_square'],'original_border_Pfaffians':15,'original_cyclic_coefficients':256,'apolar_dimensions':[1,4,6,4,1],'finite_nonzero_ideals':11,'patches':patches,'ramification_handled':'No inversion of point discriminant. All rank bounds are exact regular raw matrices and norm-gcd minors. Surjective finite quadratic cover includes h=0 branch fibers.','AS_inference':'Each closed apolar fiber has full finite left Koszul filtration, so is quadratic Koszul Frobenius. Its quadratic dual is exactly the original six-relation algebra, hence Koszul AS4 and H=(1-t)^(-4).','full_isomorphisms':'F_x~F_xprime iff xprime=x; Aut_gr=Gm, by previously proved full projection normalizer.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Only r=-1 curve; all-closed AS surface and full simultaneous candidate coverage remain open.','Global classification, independent audit and novelty research remain open.'],'seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,separators=(',',':'))+'\\n');print('PASS_ALL_CLOSED_SIMULTANEOUS_CURVE_KOSZUL_AS4',time.monotonic()-start,flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(head+body+end)
