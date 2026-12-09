from pathlib import Path
import json,gzip,sys,functools,time
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mat
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());seps={r['n']:r for r in json.load(open('work/4618_closed_point_multiplicities.json'))};N=24;I=fmpq_mat(N,N)
for j in range(N):I[j,j]=1
Z=fmpq_mat(N,N);T=fmpq_poly([0,1]);tt=S.Symbol('T');reports=[]
def trace(A):return sum(A[i,i]for i in range(N))
def spec(poly,at):
 dd={}
 for ex,c in poly.to_dict().items():dd[ex[1:9]]=dd.get(ex[1:9],fmpq(0))+c*at**int(ex[0])
 return {ex:c for ex,c in dd.items()if c}
for value in ['7','0','5/3','2','-2']:
 lit=json.loads(gzip.decompress(Path('work/4617_closed_n'+value.replace('/','_')+'/finite_algebra_literal.json.gz').read_bytes()));M=[fmpq_mat([[fmpq(c)for c in row]for row in mat])for mat in lit['multiplication_matrices']];E=fmpq_mat([[fmpq(c)for c in row]for row in lit['Punit_idempotent']]);sep=seps[value];L=sep['shift_on_Punit']*E
 for c,B in zip(sep['linear_coefficients'],M):L=L+c*(E*B)
 cp=L.charpoly();s=next(j for j,c in enumerate(cp.coeffs())if c);unitcp=cp//T**s;co,fs=unitcp.factor();G=fmpq_poly([1])
 for f,e in fs:G=G*(f/f.leading_coefficient())
 degree=int(G.degree());powers=[E]
 for k in range(1,2*degree-1):powers.append(powers[-1]*L)
 traces=[trace(B)for B in powers];H=fmpq_mat([[traces[i+j]for j in range(degree)]for i in range(degree)]);left=fmpq_mat([[powers[k][i,j]for i in range(N)for j in range(N)]for k in range(degree)]);right=fmpq_mat([[B[j,i]for B in M]for i in range(N)for j in range(N)]);B=left*right;X=H.solve(B,algorithm='dixon');assert H*X==B;W=[fmpq_poly([X[k,j]for k in range(degree)])for j in range(8)]
 for j,p in enumerate(W):
  op=fmpq_mat(N,N)
  for k,c in enumerate(p.coeffs()):op=op+c*powers[k]
  residual=E*M[j]-op
  assert residual*residual==Z
  if value!='7':assert residual==Z
 @functools.cache
 def monomial(ex):
  if not any(ex):return fmpq_poly([1])
  j=next(j for j,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1;return (W[j]*monomial(tuple(pre)))%G
 at=fmpq(value);polys=[spec(p,at)for p in source['Q']+source['Pf']];exps=sorted({ex for p in polys for ex in p});A=fmpq_mat([[p.get(ex,fmpq(0))for ex in exps]for p in polys]);V=fmpq_mat([[monomial(ex)[j]for j in range(degree)]for ex in exps]);assert A*V==fmpq_mat(510,degree)
 P=fmpq_poly([])
 for ex,c in spec(source['P'],at).items():P=(P+c*monomial(ex))%G
 assert P.gcd(G).degree()==0;assert (fmpq_poly([sep['shift_on_Punit']])+sum((c*p for c,p in zip(sep['linear_coefficients'],W)),fmpq_poly([]))-T)%G==fmpq_poly([])
 gaussian=[];product=S.Integer(1)
 for f,e in G.factor()[1]:
  expr=sum(S.Rational(str(c))*tt**k for k,c in enumerate(f.coeffs()));poly=S.Poly(expr,tt,extension=S.I)
  for h,m in poly.factor_list()[1]:
   assert m==1;h=h.monic();coeff=[]
   for k in range(h.degree()+1):
    a,b=S.expand(h.nth(k)).as_real_imag();a=S.Rational(a);b=S.Rational(b);coeff.append([str(a),str(b)])
   gaussian.append({'degree':int(h.degree()),'coefficients':coeff});product*=h.as_expr()
 assert S.expand(product-sum(S.Rational(str(c))*tt**k for k,c in enumerate(G.coeffs())))==0
 r={'n':value,'status':'EXACT_REDUCED_CANDIDATE_COORDINATES_AND_GAUSSIAN_FIELD_FACTORS','degree':degree,'squarefree_polynomial':list(map(str,G.coeffs())),'W_coordinates':[list(map(str,p.coeffs()))for p in W],'P_mod_polynomial':list(map(str,P.coeffs())),'Gaussian_factors':gaussian,'all510_original_remainders_zero':True,'P_unit_gcd':True,'coordinate_operator_residuals_square_zero':True,'seconds':time.monotonic()-st};reports.append(r);Path('work/4625_reduced_candidate_coordinates.json').write_text(json.dumps(reports,indent=2)+'\n');print('REDUCED_CANDIDATE_FIELD_FACTORS',value,degree,[f['degree']for f in gaussian],time.monotonic()-st,flush=True)
