from pathlib import Path
import sys,runpy,json,time,inspect,itertools,sympy as S
sys.path.insert(0,'code')
from diagonal_original_sources import fresh_diagonal_sources
from diagonal_parameterized_candidate_field import simplify_parameterized_candidate,original_parameterized_algebra
from exact_gaussian_number_field import Wrapped,ii
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from exact_iterated_quadratic_algebra import encode,full_norm
from apolar_native_quadratic_filtration import certify
ns=runpy.run_path('work/4629_candidate_finite_filtration.py',run_name='point_discovery');point_quadratic=ns['point_quadratic'];null=ns['null'];echelon=ns['echelon'];func=inspect.getsource(point_quadratic);func=func.replace('Q=NativeQuadraticFunctionField(F,b*b-4*c);assert Q.square\n q=(-Q(b)+Q.generator)/2','D=b*b-4*c;Q=NativeQuadraticFunctionField(F,D) if D else F\n q=(-Q(b)+Q.generator)/2 if D else -b/2');exec(compile(func,'parameterized_confluent_point_quadratic','exec'))
st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));records=json.load(open('work/4671_quadratic_coefficient_reduced_coordinates.json'));ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));reports=json.load(open('work/4674_parameterized_candidate_finite_filtrations.json')) if Path('work/4674_parameterized_candidate_finite_filtrations.json').exists() else []
if len(sys.argv)>1:records=[r for r in records if r['label'] in sys.argv[1:]]
def find_embedding(F,Q):
 K=F.K;T=S.Symbol('T')
 for prime in S.primerange(1000000000,1000050000):
  prime=int(prime)
  if prime%4!=1:continue
  imod=int(S.sqrt_mod(-1,prime,all_roots=True)[0]);coeff={}
  try:
   for (a,b),c in K.h.to_dict().items():coeff[a]=(coeff.get(a,0)+int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(imod,b,prime))%prime
   roots=S.Poly(sum(c*T**a for a,c in coeff.items()),T,modulus=prime).ground_roots()
   for at0 in roots:
    at=int(at0)%prime
    def sb(a):return sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,e[0],prime)*pow(imod,e[1],prime) for e,c in F(a).p.to_dict().items())%prime
    qs=[0] if Q is F else S.sqrt_mod(sb(Q.square),prime,all_roots=True)
    if qs:
     qm=int(qs[0])
     def sample(a):return sb(a) if Q is F else (sb(a.a)+qm*sb(a.b))%prime
     return prime,sample,[prime,imod,at,qm]
  except (ZeroDivisionError,ValueError):continue
 raise AssertionError('NO_GOOD_EMBEDDING_FOUND')
for rec in records:
 for fi,fac in enumerate(rec['Gaussian_factors']):
  try:
   K,n,W,data=simplify_parameterized_candidate(rec,fac);F=Wrapped(K);model=original_parameterized_algebra(K,n,W,source,family);R=[[F(c) for c in row] for row in model['R']];print('PARAMETERIZED_ORIGINAL_CANDIDATE_READY',rec['label'],fi,K.m,data['primitive'],data['coefficient_complexity'],time.monotonic()-st,flush=True)
   errors=[]
   for chart in [0,3]:
    try:Q,psi,up,um=point_quadratic(F,R,chart);break
    except (AssertionError,StopIteration,ZeroDivisionError) as exc:errors.append([chart,type(exc).__name__,str(exc)])
   else:raise AssertionError(('NO_POINT_QUADRATIC',errors))
   prime,sample,emb=find_embedding(F,Q);RQ=[[Q(c) for c in row] for row in R]
   def nextpoint(v):
    M=[[sum((RQ[4*i+j][k]*v[j] for j in range(4)),Q.zero) for i in range(4)] for k in range(6)];ker=null(M,4,Q);assert len(ker)==1;p=ker[0];j=next(j for j in [chart,3-chart,1,2] if p[j]);return [c/p[j] for c in p]
   points=[[Q(c) for c in up],[Q(c) for c in um]];first=[c/psi[chart] for c in psi];v=first
   for k in range(4):points.append(v);v=nextpoint(v)
   assert v==first;spaces={int(j):[points[k] for k in ids] for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v) for j,v in ref['filtration'].items()};result=certify([Q(F(c)) for c in model['tensor']],Q,sample,prime,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert len(norms)==197 and all(full_norm(v) for v in norms)
   r={'label':rec['label'],'Gaussian_factor':fi,'status':'EXACT_PARAMETERIZED_CLOSED_CANDIDATE_FINITE_KOSZUL_FILTRATION','field_degree_over_Qi':K.m,'field':data,'chart':chart,'embedding':emb,'auxiliary_square':None if Q is F else encode(Q.square,F),'points':[[encode(c,F) for c in row] for row in points],'finite_filtration':result,'full_recursive_unit_norms':197,'seconds':time.monotonic()-st}
  except Exception as exc:
   import traceback;traceback.print_exc();r={'label':rec['label'],'Gaussian_factor':fi,'status':'FAILED_NO_AS_CONCLUSION','exception':type(exc).__name__,'message':str(exc)}
  reports=[a for a in reports if not (a['label']==r['label'] and a['Gaussian_factor']==r['Gaussian_factor'])];reports.append(r);Path('work/4674_parameterized_candidate_finite_filtrations.json').write_text(json.dumps(reports,indent=2)+'\n');print('PARAMETERIZED_FILTRATION_RESULT',rec['label'],fi,r['status'],time.monotonic()-st,flush=True)
