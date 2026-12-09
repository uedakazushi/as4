import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span_blocks import certify_polynomial_span_blocks
t=s.Symbol('t',real=True);data=json.load(open('work/2133_unbalanced_double_main_compact.json'));N=s.Matrix([[s.sympify(co,locals={'t':t}).subs(t,1)for co in row]for row in data['kernel']]);native=native_pfaffians(N,(t,),());R,*_=ring(s.symbols('v:12'),s.QQ)
def conv(pp):
 dd={}
 for mon,co in pp.to_dict().items():assert not mon[-1];dd[tuple(int(e)for e in mon[:12])]=s.QQ.convert(co)
 return R.from_dict(dd)
raw={}
for ix,pp in native['sources']:
 if pp:
  q=conv(pp);q=q/next(iter(q.values()));raw[str(q)]=q
sources=list(raw.values());P=conv(native['SS']);targets=[P*v for v in R.gens];prime=1000000007;mons=sorted({m for pp in sources+targets for m in pp});mi={m:j for j,m in enumerate(mons)}
def row(pp):
 out=[0]*len(mons)
 for mon,co in pp.items():out[mi[mon]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
 return out
print('FIXED_T1_LINEAR_INPUT',len(sources),len(mons),flush=True);E,rank=nmod_mat([row(pp)for pp in sources],prime).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];T=[row(pp)for pp in targets];coeff=nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in T],prime);rem=nmod_mat(T,prime)-coeff*E;X,nullity=rem.transpose().nullspace();B=nmod_mat([[X[j,k]for j in range(12)]for k in range(nullity)],prime);BB,rr=B.rref();relations=[]
for k in range(rr):
 co=[_integer_rational_reconstruction(int(BB[k,j]),prime,s.ZZ)for j in range(12)];assert all(c is not None for c in co);relations.append(sum((R.domain.convert(c)*R.gens[j]for j,c in enumerate(co)),R.zero))
print('FIXED_T1_LINEAR_GF_RECONSTRUCTED',rank,nullity,list(map(str,relations)),flush=True);report={'scope':'Onlyt=1inGLOBALcompactcurvebasis;GFdiscoveryuntiloriginalQQidentityverified.','GF_source_rank':rank,'linear_relations':list(map(str,relations)),'source_count':len(sources)}
if relations:
 try:report['QQ_witness']=certify_polynomial_span_blocks(sources,[P*L for L in relations],max_primes=16);print('FIXED_T1_ORIGINAL_QQ_LINEAR_NECESSITY_PASS',flush=True)
 except Exception as error:report['QQ_unresolved']=type(error).__name__+':'+str(error)[-400:];print(report['QQ_unresolved'],flush=True)
Path('work/2183_curve_t1_linear_necessity.json').write_text(json.dumps(report,indent=2)+'\n')
