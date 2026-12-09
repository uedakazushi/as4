from pathlib import Path
import sys,runpy,json,time,inspect,itertools,functools,sympy as S
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
certify=runpy.run_path('work/4704_apolar_basis_trace.py',run_name='basis_trace')['certify']
from flint import nmod_mat,fmpq_poly
modelns=runpy.run_path('work/4694_generic_diagonal_projective_model.py',run_name='generic_model');construct=modelns['construct'];ns=runpy.run_path('work/4629_candidate_finite_filtration.py',run_name='point_discovery');null=ns['null'];echelon=ns['echelon'];NativeQuadraticFunctionField=IteratedQuadraticAlgebra;ii=S.I
func=inspect.getsource(ns['point_quadratic']);func=func.replace('Q=NativeQuadraticFunctionField(F,b*b-4*c);assert Q.square\n q=(-Q(b)+Q.generator)/2','D=b*b-4*c;Q=NativeQuadraticFunctionField(F,D) if D else F\n q=(-Q(b)+Q.generator)/2 if D else -b/2')
old="rows,pivs=echelon([[q.get(m,z) for m in mons] for q in polys],len(mons),F)";new="rawrows=[[q.get(m,z) for m in mons] for q in polys];ER,rank=nmod_mat([[sampleF(c) for c in row] for row in rawrows],prime).transpose().rref();selected=[next(j for j in range(ER.ncols()) if ER[i,j]) for i in range(rank)];rows,pivs=echelon([rawrows[j] for j in selected],len(mons),F)";assert old in func;func=func.replace(old,new);exec(compile(func,'generic_GF_selected_exact_point_quad','exec'))
st=time.monotonic();reports=[];ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'))
def embedding(model,Q=None):
 B,H,F=model['B'],model['H'],model['F']
 for at in [2,3,1,0,4]:
  if model['branch']=='quadratic' and at in [0,1]:continue
  for p in S.primerange(1009,5000):
   p=int(p)
   if p%4!=1:continue
   imod=int(S.sqrt_mod(-1,p,all_roots=True)[0])
   try:
    def sb(a):
     def ev(poly):return sum(int(c.numerator)*pow(int(c.denominator)%p,-1,p)*pow(at,ex[0],p) for ex,c in poly.to_dict().items())%p
     return (ev(a.real)+imod*ev(a.imag))*pow(ev(a.den),-1,p)%p
    for km0 in S.sqrt_mod(sb(H.square),p,all_roots=True):
     km=int(km0)
     def sh(a):return (sb(a.a)+km*sb(a.b))%p
     for fm0 in S.sqrt_mod(sh(F.square),p,all_roots=True):
      fm=int(fm0)
      def sf(a):return (sh(a.a)+fm*sh(a.b))%p
      roots=[0] if Q is None or Q is F else S.sqrt_mod(sf(Q.square),p,all_roots=True)
      if roots:
       qm=int(roots[0])
       def sq(a):return sf(a) if Q is F else (sf(a.a)+qm*sf(a.b))%p
       return p,sf,sq,[p,at,imod,km,fm,qm]
   except (ZeroDivisionError,ValueError):continue
 raise AssertionError('NO_GENERIC_FUNCTION_FIELD_SAMPLE')
def encode(value):
 if isinstance(value,GaussianMultivariateFraction):
  return {'real':[[int(ex[0]),str(c)] for ex,c in value.real.to_dict().items()],'imag':[[int(ex[0]),str(c)] for ex,c in value.imag.to_dict().items()],'den':[[int(ex[0]),str(c)] for ex,c in value.den.to_dict().items()]}
 return [encode(value.a),encode(value.b)]
for branch in sys.argv[1:] or ['h1','quadratic']:
 model=construct(Path.cwd(),branch);B,H,F=model['B'],model['H'],model['F'];print('GENERIC_DIAGONAL_ORIGINAL_MODEL_READY',branch,model['construction_seconds'],time.monotonic()-st,flush=True);R=model['R'];prime,sampleF,_,emb0=embedding(model);print('GENERIC_POINT_MINOR_SAMPLE',branch,emb0,flush=True);errors=[]
 for chart in [0,3]:
  try:Q,psi,up,um=point_quadratic(F,R,chart);break
  except (AssertionError,StopIteration,ZeroDivisionError) as exc:errors.append([chart,type(exc).__name__,str(exc)])
 else:raise AssertionError(('NO_GENERIC_POINT_QUADRATIC',errors))
 prime,sampleF,sampleQ,emb=embedding(model,Q);print('GENERIC_DIAGONAL_AUXILIARY_POINT_READY',branch,chart,emb,time.monotonic()-st,flush=True);RQ=[[Q(c) for c in row] for row in R]
 def nextpoint(v):
  M=[[sum((RQ[4*i+j][k]*v[j] for j in range(4)),Q.zero) for i in range(4)] for k in range(6)];ker=null(M,4,Q);assert len(ker)==1;p=ker[0];j=next(j for j in [chart,3-chart,1,2] if p[j]);return [c/p[j] for c in p]
 points=[[Q(c) for c in up],[Q(c) for c in um]];first=[c/psi[chart] for c in psi];v=first
 for k in range(4):points.append(v);v=nextpoint(v)
 assert v==first;print('GENERIC_DIAGONAL_POINT_CYCLE_READY',branch,time.monotonic()-st,flush=True);spaces={int(j):[points[k] for k in ids] for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v) for j,v in ref['filtration'].items()};result=certify([Q(c) for c in model['tensor']],Q,sampleQ,prime,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert len(norms)==197 and all(full_norm(v) for v in norms);fullnorms=[full_norm(v) for v in norms];print('PASS_GENERIC_DIAGONAL_FULL_FINITE_KOSZUL_FILTRATION',branch,time.monotonic()-st,flush=True)
 # Preserve exact finite forms and norms first; localization factor processing may be long.
 report={'branch':branch,'status':'EXACT_GENERIC_DIAGONAL_FINITE_KOSZUL_FILTRATION_LOCALIZATION_NOT_YET_PROCESSED','scope':'Generic one-variable function field only; no allclosed AS assertion until denominator and determinant-norm localization audited','embedding':emb,'chart':chart,'s_discriminant':encode(H.square),'f_square':encode(F.square),'auxiliary_square':None if Q is F else encode(Q.square),'points':[[encode(c) for c in row] for row in points],'filtration':result,'full_pivot_norms':[encode(v) for v in fullnorms],'P_norm':encode(full_norm(model['P'])),'s_norm':encode(full_norm(model['s'])),'f_norm':encode(full_norm(model['f'])),'seconds':time.monotonic()-st};reports.append(report);Path('work/4704_generic_diagonal_basis_trace_filtration.json').write_text(json.dumps(reports,separators=(',',':'))+'\n')
 denominators={};normpolys={}
 def walk(v):
  if isinstance(v,GaussianMultivariateFraction):denominators[str(v.den)]=v.den
  else:walk(v.a);walk(v.b)
 for v in [H.square,F.square,model['P'],model['s'],model['f'],model['normalization_scale']]+model['V']+model['tensor']+[c for row in points for c in row]+norms:
  walk(v)
 if Q is not F:walk(Q.square)
 for v in fullnorms+[full_norm(model['P']),full_norm(model['s']),full_norm(model['f']),full_norm(model['normalization_scale'])]:normpolys[str(v.real*v.real+v.imag*v.imag)]=v.real*v.real+v.imag*v.imag;walk(v)
 polynomials=list(denominators.values())+list(normpolys.values());factors={}
 for j,p in enumerate(polynomials):
  assert p;dd=p.to_dict();degree=max(ex[0] for ex in dd);poly=fmpq_poly([dd.get((k,),0) for k in range(degree+1)])
  for g,e in poly.factor()[1]:
   if g.degree()>0:g=g/g.leading_coefficient();factors[tuple(map(str,g.coeffs()))]=list(map(str,g.coeffs()))
  if j%25==0:print('GENERIC_DIAGONAL_LOCALIZATION_FACTORS',branch,j,len(polynomials),len(factors),time.monotonic()-st,flush=True)
 report['status']='EXACT_GENERIC_DIAGONAL_FINITE_KOSZUL_FILTRATION_WITH_FINITE_LOCALIZATION_LIST';report['localization_factors']=list(factors.values());report['squarefree_localization_degree']=sum(len(v)-1 for v in factors.values());report['localized_entry_denominators']=len(denominators);report['localized_pivot_and_structure_norms']=len(normpolys);report['seconds']=time.monotonic()-st;Path('work/4704_generic_diagonal_basis_trace_filtration.json').write_text(json.dumps(reports,separators=(',',':'))+'\n');print('GENERIC_DIAGONAL_LOCALIZATION_COMPLETE',branch,len(factors),report['squarefree_localization_degree'],time.monotonic()-st,flush=True)
