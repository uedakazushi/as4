from pathlib import Path
import sys,json,gzip,time,functools,itertools
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mat
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());T=fmpq_poly([0,1]);tt=S.Symbol('T');reports=[]
for label in ['fzero_quadratic','imaginary','auxiliary_quadratic']:
 lit=json.loads(gzip.decompress(Path('work/4667_'+label+'_chart0/finite_algebra_literal.json.gz').read_bytes()));dim=48
 def mat(raw):return fmpq_mat([[fmpq(c) for c in row] for row in raw])
 M=[mat(raw) for raw in lit['multiplication_matrices']];NS=mat(lit['n_scalar_matrix']);E=mat(lit['Punit_idempotent']);unit=fmpq_mat([[fmpq(c)] for c in lit['unit_vector']]);I=fmpq_mat(dim,dim)
 for j in range(dim):I[j,j]=1
 Z=fmpq_mat(dim,dim);variables=[NS]+M;expected=20 if label=='fzero_quadratic' else 24;found=False
 for weights in [[19,1,2,3,5,7,11,13,17],[23,2,3,5,7,11,13,17,19],[31,3,1,4,1,5,9,2,6]]:
  for shift in [1,2,3,5]:
   L=shift*E
   for c,B in zip(weights,variables):L=L+c*(E*B)
   cp=L.charpoly();zero=next(j for j,c in enumerate(cp.coeffs()) if c);characteristic=cp//T**zero;co,fs=characteristic.factor();degree=sum(int(f.degree()) for f,e in fs)
   if zero!=dim-int(E.rank()) or degree!=expected:continue
   found=True;break
  if found:break
 assert found;print('PARAMETER_COORD_SEPARATOR_READY',label,degree,time.monotonic()-st,flush=True);G=fmpq_poly([1])
 for f,e in fs:G=G*(f/f.leading_coefficient())
 assert G.gcd(G.derivative()).degree()==0
 def trace(A):return sum(A[i,i] for i in range(dim))
 powers=[E]
 for k in range(1,2*degree-1):powers.append(powers[-1]*L)
 traces=[trace(A) for A in powers];H=fmpq_mat([[traces[i+j] for j in range(degree)] for i in range(degree)]);left=fmpq_mat([[powers[k][i,j] for i in range(dim) for j in range(dim)] for k in range(degree)]);right=fmpq_mat([[B[j,i] for B in variables] for i in range(dim) for j in range(dim)]);B=left*right;X=H.solve(B,algorithm='dixon');assert H*X==B;print('PARAMETER_COORD_TRACE_KRYLOV_SOLVED',label,degree,time.monotonic()-st,flush=True);coordinates=[fmpq_poly([X[k,j] for k in range(degree)]) for j in range(9)];residuals=[]
 for j,p in enumerate(coordinates):
  op=fmpq_mat(dim,dim)
  for k,c in enumerate(p.coeffs()):op=op+c*powers[k]
  R=E*variables[j]-op;assert R**48==Z
  if label!='fzero_quadratic':assert R==Z
  residuals.append(R==Z)
 assert (fmpq_poly([shift])+sum((c*p for c,p in zip(weights,coordinates)),fmpq_poly([]))-T)%G==fmpq_poly([])
 n=coordinates[0];W=coordinates[1:];minimal=fmpq_poly([fmpq(c) for c in lit['coefficient_minimal_polynomial']]);out=fmpq_poly([])
 for c in reversed(minimal.coeffs()):out=(out*n+c)%G
 assert not out;oldW8=fmpq_poly([1])-lit['chart']*W[0];values=[n]+W+[oldW8]
 @functools.cache
 def monomial(ex):
  if not any(ex):return fmpq_poly([1])
  j=next(j for j,e in enumerate(ex) if e);pre=list(ex);pre[j]-=1;return (values[j]*monomial(tuple(pre)))%G
 polys=source['Q']+source['Pf'];dictionaries=[p.to_dict() for p in polys];exps=sorted({ex for p in dictionaries for ex in p});print('PARAMETER_COORD_SOURCE_MATRIX',label,len(exps),time.monotonic()-st,flush=True);A=fmpq_mat([[p.get(ex,fmpq(0)) for ex in exps] for p in dictionaries]);B=fmpq_mat([[monomial(ex)[j] for j in range(degree)] for ex in exps]);assert A*B==fmpq_mat(510,degree)
 P=sum((c*monomial(ex) for ex,c in source['P'].to_dict().items()),fmpq_poly([]))%G;assert P.gcd(G).degree()==0
 print('PARAMETER_COORD_ALL510_ORIGINAL_REMAINDERS_PASS',label,time.monotonic()-st,flush=True);gaussian=[];product=S.Integer(1)
 for f,e in G.factor()[1]:
  expr=sum(S.Rational(str(c))*tt**k for k,c in enumerate(f.coeffs()));poly=S.Poly(expr,tt,extension=S.I)
  for h,m in poly.factor_list()[1]:
   assert m==1;h=h.monic();coeff=[]
   for k in range(h.degree()+1):
    a,b=S.expand(h.nth(k)).as_real_imag();coeff.append([str(S.Rational(a)),str(S.Rational(b))])
   gaussian.append({'degree':int(h.degree()),'coefficients':coeff});product*=h.as_expr()
 assert S.expand(product-sum(S.Rational(str(c))*tt**k for k,c in enumerate(G.coeffs())))==0
 r={'label':label,'status':'EXACT_PARAMETERIZED_REDUCED_CANDIDATES_OVER_ALL_QUADRATIC_COEFFICIENT_CONJUGATES','coefficient_minimal_polynomial':lit['coefficient_minimal_polynomial'],'chart':lit['chart'],'degree_over_QQ':degree,'squarefree_polynomial':list(map(str,G.coeffs())),'n_coordinate':list(map(str,n.coeffs())),'W_coordinates':[list(map(str,p.coeffs())) for p in W],'W8_coordinate':list(map(str,oldW8.coeffs())),'P_mod_polynomial':list(map(str,P.coeffs())),'Gaussian_factors':gaussian,'separating_shift':shift,'separating_weights_n_and_W8':weights,'all510_original_remainders_zero':True,'n_minimal_polynomial_remainder_zero':True,'all_nine_coordinate_operator_residuals_nilpotent':True,'coordinate_operator_residuals_zero':residuals,'seconds':time.monotonic()-st};reports.append(r);Path('work/4671_quadratic_coefficient_reduced_coordinates.json').write_text(json.dumps(reports,indent=2)+'\n');print('PARAMETERIZED_REDUCED_CANDIDATES',label,degree,[f['degree'] for f in gaussian],time.monotonic()-st,flush=True)
