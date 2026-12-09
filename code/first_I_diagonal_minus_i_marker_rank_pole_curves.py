"""Exact univariate determinant-norm covers of the three rank-minor curves.

Univariate QQ gcd/Bezout is used, never multivariable gcd1=>unitideal.
Scalar1600degree/250000bit/100000terms/1mproducts;integerclearing24000/
40000bit;120s stage/600s whole/2GiB;matrix2mcells unchanged.
"""
import functools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(curve='F1'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=ScalarField(sp.Symbol('z'));a=K(K.parameters[0]);z,o=K.zero,K.one;ii=K('I');X=fmpq_poly([0,1])
 if curve=='F1':h=-1/(a*a);u=a;U=X*(X**4-1)*(X**4+1)*(X**4-X*X+1)
 elif curve in['F2plus','F2minus']:h=a;u=(ii if curve=='F2plus'else-ii)/a;U=X*(X**4-1)*(X*X+X+1)
 else:assert curve=='F3';h=-a*a;u=1/(a**3);U=X*(X**12-1)*(X**4+1)*(X**4-X*X+1)
 k=1 if curve=='F1'else 3 if curve=='F3'else 2;assert h**k*u*u+1==0;r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_parent_quadratic_marker_regular_source.json'))
 def dec(q):
  p=lambda pp:sum((K(v)*h**int(m[0])*u**int(m[1])for m,v in pp),z)
  return(p(q['real'])+ii*p(q['imag']))/p(q['den'])
 M=[[dec(q)for q in row]for row in r['parent_matrix']]
 def poly(q):
  dd={int(m[0]):v for m,v in q.to_dict().items()};return fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)])
 def ib(q):
  assert q.degree()<=24000 and len(q.coeffs())<=100000
  assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in q.coeffs());return q
 def allowed(q):
  if not q:return False
  sf=q//q.gcd(q.derivative());return(sf//sf.gcd(U)).degree()<=0
 assert all(allowed(poly(q.den))for row in M for q in row);records=[];Ns=[];Bez=[];G=fmpq_poly([0]);state=912367
 def rand():
  nonlocal state
  state=(1103515245*state+12345)%(2**31);return state%5-2
 for attempt in range(8):
  if attempt==0:
   rr=[0,1,2,6,7,8];cc=[0,1,2,3,4,5];R=[[int(j==rr[i])for j in range(12)]for i in range(6)];C=[[int(i==cc[j])for j in range(6)]for i in range(12)]
  else:R=[[rand()for j in range(12)]for i in range(6)];C=[[rand()for j in range(6)]for i in range(12)]
  RM=[[sum((R[i][a]*M[a][j]for a in range(12)if R[i][a]and M[a][j]),z)for j in range(12)]for i in range(6)];A=[[sum((RM[i][a]*C[a][j]for a in range(12)if RM[i][a]and C[a][j]),z)for j in range(6)]for i in range(6)]
  @functools.cache
  def det(k,js):
   if not js:return o
   return sum((K((-1)**j)*A[k][c]*det(k+1,js[:j]+js[j+1:])for j,c in enumerate(js)if A[k][c]),z)
  D=det(0,tuple(range(6)))
  if not D:continue
  N=D.norm();assert not N.imag;num,den=poly(N.real),poly(N.den);assert allowed(den);ib(num);ib(den);Ns.append(num);records.append({'R':R,'C':C,'actual_compressed6det':encode(D),'actual_Gaussian_norm_numerator':list(map(str,num.coeffs())),'actual_norm_denominator':list(map(str,den.coeffs()))})
  if not G:G=num/num.leading_coefficient();Bez=[fmpq_poly([1/num.leading_coefficient()])]
  else:
   gg,s0,t0=G.xgcd(num);assert s0*G+t0*num==gg;Bez=[ib(s0*b)for b in Bez]+[ib(t0)];G=ib(gg)
  assert ib(sum((ib(b*n)for b,n in zip(Bez,Ns)),fmpq_poly([0])))==G;print('MINUS_I_MARKER_CURVE_RANK_COVER',curve,'attempt',attempt,'gcddegree',G.degree(),'seconds',time.monotonic()-st,'scalar',K.max_degrees,'products',K.multiplications,flush=True)
  if allowed(G):break
 else:raise AssertionError('rank cover residual polynomial remains;do not infer rank6')
 assert allowed(G);out={'status':'EXACT_ALL_CLOSED_RANK6_ON_MARKER_PARENT_MINOR_POLE_CURVE','curve':curve,'h':encode(h),'u':encode(u),'allowed_unit_polynomial':list(map(str,U.coeffs())),'all_actual_parent_matrix_denominators_supported_on_allowed_units':True,'actual_compressed_minor_norms':records,'QQ_norm_numerator_gcd':list(map(str,G.coeffs())),'QQ_Bezout_coefficients':[list(map(str,b.coeffs()))for b in Bez],'all_QQ_Bezout_coefficients_remultiplied_exact':True,'gcd_squarefree_support_divides_allowed_units':True,'rank_logic':'If originalM rank<6ataclosedallowedz,eachRMCdetis0,andallactualGaussian normnumeratorsvanish.BezoutforcesGzero,butallGrootssitontheexplicitbaseexcludedunitpolynomialU.Contradiction.','scalar_max_degree':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_marker_rank_curve_{curve}.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],curve,'seconds',time.monotonic()-st,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'F1')
