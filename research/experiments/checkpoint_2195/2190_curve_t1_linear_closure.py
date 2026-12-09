import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from flint import nmod_mat
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span_blocks import certify_polynomial_span_blocks
t=s.Symbol('t',real=True);rec=json.load(open('work/2133_unbalanced_double_main_compact.json'));N=s.Matrix([[s.sympify(co,locals={'t':t}).subs(t,1)for co in row]for row in rec['kernel']]);original=N;basis=s.eye(12);layers=[];dummy=s.Symbol('dummy');prime=1000000007
for step in range(8):
 n=N.cols;native=native_pfaffians(N,(dummy,),());R,*_=ring(s.symbols('v:'+str(n)),s.QQ)
 def conv(pp):
  dd={}
  for mon,co in pp.to_dict().items():assert not mon[-1];dd[tuple(int(e)for e in mon[:n])]=R.domain.convert(co)
  return R.from_dict(dd)
 P=conv(native['SS'])
 if not P:print('EXACT_P_ZERO_ALL_CANDIDATES_EXCLUDED',step,flush=True);layers.append({'Pzero':True});break
 raw={}
 for ix,pp in native['sources']:
  if pp:
   qq=conv(pp);qq=qq/next(iter(qq.values()));raw[str(qq)]=qq
 sources=list(raw.values());targets=[P*v for v in R.gens];mons=sorted({m for pp in sources+targets for m in pp});mi={m:j for j,m in enumerate(mons)}
 def row(pp):
  out=[0]*len(mons)
  for mon,co in pp.items():out[mi[mon]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
  return out
 E,rank=nmod_mat([row(pp)for pp in sources],prime).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];TT=[row(pp)for pp in targets];coef=nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in TT],prime);rem=nmod_mat(TT,prime)-coef*E;X,nullity=rem.transpose().nullspace();B=nmod_mat([[X[j,k]for j in range(n)]for k in range(nullity)],prime);BB,rk=B.rref();relations=[];coefficient_rows=[]
 for k in range(rk):
  co=[_integer_rational_reconstruction(int(BB[k,j]),prime,s.ZZ)for j in range(n)];assert all(c is not None for c in co);coefficient_rows.append(co);relations.append(sum((R.domain.convert(c)*R.gens[j]for j,c in enumerate(co)),R.zero))
 print('LINEAR_CLOSURE_STEP',step,'DIM',n,'SOURCE',len(sources),'GF_RANK',rank,'RELATIONS',list(map(str,relations)),flush=True)
 if not relations:break
 layer={'dimension':n,'relations':list(map(str,relations)),'source_count':len(sources)};witness=certify_polynomial_span_blocks(sources,[P*L for L in relations],max_primes=16);layer['QQ_witness']=witness;layers.append(layer);A=s.Matrix(coefficient_rows);BB=s.Matrix.hstack(*A.nullspace());assert A*BB==s.zeros(A.rows,BB.cols);N=N*BB;basis=basis*BB;assert N==original*basis
 Path('work/2190_curve_t1_linear_closure.json').write_text(json.dumps({'scope':'Onlyfixedt1;eachappliedlinearconditionprovedbyoriginalQQP*LidentitywithPunit;completecandidatecoveronresultingsubspace,notASclassification.','layers':layers,'kernel':N.tolist(),'basis_to_original':basis.tolist()},indent=2,default=str)+'\n');print('LINEAR_CLOSURE_ORIGINAL_QQ_STEP_PASS',step,'NEW_DIM',N.cols,flush=True)
