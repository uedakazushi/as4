from pathlib import Path
import sys,json,time,itertools
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
st=time.monotonic();d=json.load(open('work/4999_third_component_elliptic_exact_u_model.json'));proposed=json.load(open('work/5012_third_point_QQ_candidates.json'));assert not proposed['failed_rational_reconstructions'];B=GaussianMultivariateFunctionField(S.Symbol('u'));K=IteratedQuadraticAlgebra(B,2)
def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
 return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))
E=IteratedQuadraticAlgebra(K,decode(d['s_square'],K));F=IteratedQuadraticAlgebra(E,decode(d['f_square'],E));R=[[decode(v,F)for v in row]for row in d['R']];r=F(E(K.generator));y=F(E.generator);eta=F.generator;im=F(S.I)
def rational(v):
 def pol(cs):return B.context.from_dict({(j,):fmpq(c)for j,c in enumerate(cs)if c!='0'})
 return GaussianMultivariateFraction(B,pol(v['numer']),B.polynomial_zero,pol(v['denom']))
answers=[]
for row in proposed['rational_functions']:
 v=F.zero
 for ex,rec in zip(proposed['basis'],row):
  if not rec['numer']:continue
  a,b,c,e=ex;v+=F(E(K(rational(rec))))*im**a*r**b*y**c*eta**e
 answers.append(v)
rho,ell0,ell1,b,c=answers;print('QQ_POINT_COEFFICIENTS_DECODED',time.monotonic()-st,flush=True);disc=b*b-4*c;assert full_norm(disc);Q=IteratedQuadraticAlgebra(F,disc);q=(-Q(b)+Q.generator)/2;point=[Q.one,Q(ell0)+Q(ell1)*q,q,Q(rho)];RQ=[[Q(v)for v in row]for row in R]
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return [encode(v.a),encode(v.b)]
# A positive sample chooses rows only; every original equation is checked exactly below.
p=1009
def scalar(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def ev(v,at,im,roots):
 if isinstance(v,GaussianMultivariateFraction):return(scalar(v.real(at))+im*scalar(v.imag(at)))*pow(scalar(v.den(at)),-1,p)%p
 return(ev(v.a,at,im,roots[:-1])+roots[-1]*ev(v.b,at,im,roots[:-1]))%p
sample=None
for at in range(2,60):
 try:
  roots=[int(S.sqrt_mod(2,p,all_roots=True)[0])];ii=int(S.sqrt_mod(-1,p,all_roots=True)[0])
  for sq in [E.square,F.square,Q.square]:
   vals=S.sqrt_mod(ev(sq,at,ii,roots),p,all_roots=True)
   if not vals or vals==[0]:raise ValueError('nonsplit')
   roots.append(int(vals[0]))
  for v in point:ev(v,at,ii,roots)
  sample=(at,ii,roots);break
 except(ValueError,ZeroDivisionError):continue
assert sample;at,ii,roots=sample;samplev=lambda v:ev(v,at,ii,roots)
print('EXACT_POINT_GOOD_SAMPLE',sample,time.monotonic()-st,flush=True)
def det3(a):return sum(((-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3))*a[0][perm[0]]*a[1][perm[1]]*a[2][perm[2]]for perm in itertools.permutations(range(3))),Q.zero)
def nextpoint(point):
 N=[[sum((RQ[4*i+j][k]*point[j]for j in range(4)),Q.zero)for i in range(4)]for k in range(6)]
 chosen=next(rows for rows in itertools.combinations(range(6),3)if any(samplev(det3([[N[i][k]for k in range(4)if k!=omit]for i in rows]))for omit in range(4)))
 v=[(-1)**omit*det3([[N[i][k]for k in range(4)if k!=omit]for i in chosen])for omit in range(4)];assert any(v)
 for k,row in enumerate(N):assert not sum((a*b for a,b in zip(row,v)),Q.zero),('ORIGINAL_POINT_BILINEAR_RELATION_FAILED',k)
 print('ALL_SIX_ORIGINAL_POINT_EQUATIONS_EXACT',chosen,time.monotonic()-st,flush=True)
 chart=next(j for j in [0,3,1,2]if full_norm(v[j]));return[w/v[chart]for w in v]
points=[point];v=point
for j in range(4):
 v=nextpoint(v);points.append(v);print('PASS_EXACT_POINT_CYCLE_STEP',j+1,time.monotonic()-st,flush=True)
assert v==point
out={'status':'PASS_EXACT_QQ_THIRD_COMPONENT_POINT_FORMULAS_AND_FOUR_CYCLE','source':'Fresh-source normalized u model prepared in4999; source reproduction still needed in permanent helper.','proposed_formulas_verified_by_all_six_original_bilinear_relations_every_step':True,'aux_square':encode(disc),'points':[[encode(v)for v in point]for point in points[:4]],'sample':sample,'seconds':time.monotonic()-st};Path('work/5013_third_point_exact_source_verified.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],time.monotonic()-st,flush=True)
