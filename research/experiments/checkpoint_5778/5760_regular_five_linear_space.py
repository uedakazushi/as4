from pathlib import Path
import json,sys,time
import sympy as S
from flint import fmpq,fmpq_poly
sys.path.insert(0,'code');from exact_number_field_polynomial import NumberFieldPolynomial
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();data=json.load(open('work/5722_double_tau_linear_RR.json'))['linear_forms'];z=fmpq_poly([]);o=fmpq_poly([1]);tau=S.Symbol('tau');F=GaussianMultivariateFunctionField(tau);fc=F.context

def fld(p):return GaussianMultivariateFraction(F,fc.from_dict({(i,):c for i,c in enumerate(p.coeffs())if c}),fc.constant(0),fc.constant(1),False)
old=[[(fmpq_poly([fmpq(c)for c in v['n']]),fmpq_poly([fmpq(c)for c in v['d']]))for v in row]for row in data];M=[];T=[[F.zero]*5 for i in range(5)];det=o
for i,row in enumerate(old):
 D=o
 for n,d in row:D=D//D.gcd(d)*d
 M.append([n*(D//d)for n,d in row]);T[i][i]=fld(D);det*=D
factors=[fmpq_poly([0,1]),fmpq_poly([fmpq(-196413,26080),fmpq(-200788,26080),1])];ops=[]
def dependency(M,f):
 K=NumberFieldPolynomial(f);piv=[]
 for i,source in enumerate(M):
  v=[a%f for a in source];co=[o if j==i else z for j in range(5)]
  for p,row,comb in piv:
   a=v[p]
   if a:v=[(b-a*c)%f for b,c in zip(v,row)];co=[(b-a*c)%f for b,c in zip(co,comb)]
  if not any(v):return co
  p=next(j for j,a in enumerate(v)if a);iv=K.iv(v[p]);v=[a*iv%f for a in v];co=[a*iv%f for a in co];piv.append((p,v,co))
 return None
for f in factors:
 for repeat in range(20):
  co=dependency(M,f)
  if co is None:break
  j=max(i for i,c in enumerate(co)if c);iv=NumberFieldPolynomial(f).iv(co[j]);co=[c*iv%f for c in co];assert co[j]==o;nr=[sum((c*M[i][k]for i,c in enumerate(co)if c),z)for k in range(12)];assert all(not p%f for p in nr);M[j]=[p//f for p in nr];T[j]=[sum((fld(c)*T[i][k]for i,c in enumerate(co)if c),F.zero)/fld(f)for k in range(5)];assert not det%f;det//=f;ops.append({'factor':list(map(str,f.coeffs())),'row_replaced':j,'combination':[list(map(str,c.coeffs()))for c in co]})
 else:raise AssertionError('REGULARIZATION_DID_NOT_TERMINATE')
 assert dependency(M,f)is None
for i in range(5):
 for j in range(12):assert fld(M[i][j])==sum((T[i][k]*fld(old[k][j][0])/fld(old[k][j][1])for k in range(5)),F.zero)
plane=json.load(open('work/5730_double_r2_simple_plane.json'))['matrix']
for row in M:
 for j in range(3):assert not sum((row[k]*fmpq_poly([fmpq(c)for c in plane[k][j]['n']])/fmpq(plane[k][j]['d'][0])for k in range(12)),z)
# All possible rank drops were supported on tau,H initially; local row moves only divide determinants by these factors.
_,fac=det.factor();assert all(f.degree()in[1,2]and any(not f%q for q in factors)for f,e in fac)
def enc(v):assert not v.imag;return {'n':str(v.real),'d':str(v.den)}
out={'status':'PASS_GLOBAL_POLYNOMIAL_FIVE_LINEAR_SPACE_REGULAR_AT_EVERY_TAU','polynomial_rows':[[list(map(str,p.coeffs()))for p in row]for row in M],'operations':ops,'generic_transform_from_initial_RREF':[[enc(v)for v in row]for row in T],'every_coefficient_of_generic_rowspace_equality_verified':True,'remaining_first5_minor':list(map(str,det.coeffs())),'remaining_minor_factors_only_tau_and_H':True,'rank5_over_both_residue_fields_tau_and_H':True,'rank5_at_every_closed_tau':True,'simple_marked_plane_contained_every_coefficient_all_tau':True,'seconds':time.monotonic()-st};Path('work/5760_regular_five_linear_space.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'moves',len(ops),'degrees',[[p.degree()for p in row]for row in M],'seconds',out['seconds'],flush=True)
