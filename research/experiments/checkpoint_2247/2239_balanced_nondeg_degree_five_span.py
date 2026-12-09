import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS
from exact_polynomial_span_blocks import certify_polynomial_span_blocks
x,y=s.symbols('x y',real=True);rec=json.load(open('work/2234_balanced_nondeg_vzero_compact.json'));N=s.Matrix([[s.sympify(co,locals={'x':x,'y':y}).subs({x:0,y:0})for co in row]for row in rec['kernel']]);fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(fw[PAIRS[ix][0]]+fw[PAIRS[ix][1]])%6for ix in rec['free_rows']]
for row,(i,j)in enumerate(PAIRS):
 for col in range(12):
  if N[row,col]:assert(fw[i]+fw[j]-vc[col])%6==0
native=native_pfaffians(N,(x,),());R,*_=ring(s.symbols('v:12'),s.QQ)
def conv(pp):return R.from_dict({tuple(int(e)for e in mon[:12]):s.QQ.convert(co)for mon,co in pp.to_dict().items()})
P=conv(native['SS']);records=[];prime=1000000007
for char in range(6):
 raw={}
 for ix,pp in native['sources']:
  if not pp:continue
  q=conv(pp);weight=sum(fw[j]for j in ix)%6
  for j,vv in enumerate(R.gens):
   if(weight+vc[j])%6!=char:continue
   qq=q*vv;qq=qq/next(iter(qq.values()));raw[str(qq)]=qq
 sources=list(raw.values());labels=[(j,k)for j in range(12)for k in range(j,12)if(3+vc[j]+vc[k])%6==char];targets=[P*R.gens[j]*R.gens[k]for j,k in labels];mons=sorted({m for pp in sources+targets for m in pp});mi={m:j for j,m in enumerate(mons)}
 def row(pp):
  out=[0]*len(mons)
  for mon,co in pp.items():out[mi[mon]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
  return out
 print('DEGREE_FIVE_BLOCK_START',char,len(sources),len(mons),len(labels),flush=True);E,rank=nmod_mat([row(pp)for pp in sources],prime).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];TT=[row(pp)for pp in targets];coef=nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in TT],prime);rem=nmod_mat(TT,prime)-coef*E;XX,nullity=rem.transpose().nullspace();B=nmod_mat([[XX[j,k]for j in range(len(labels))]for k in range(nullity)],prime);BB,rr=B.rref();relations=[]
 for k in range(rr):
  coeff=[_integer_rational_reconstruction(int(BB[k,j]),prime,s.ZZ)for j in range(len(labels))];assert all(c is not None for c in coeff);relations.append(sum((R.domain.convert(c)*R.gens[j]*R.gens[k]for c,(j,k)in zip(coeff,labels)),R.zero))
 print('DEGREE_FIVE_QUAD_DISCOVERY',char,rank,nullity,list(map(str,relations)),flush=True);record={'scope':'OnlyfixedvzeroQ=b²+c²; originalQQidentitynecessaryifwitnessPASS.','character':char,'source_count':len(sources),'monomial_count':len(mons),'rank_mod_prime':rank,'quadratic_relations':list(map(str,relations))}
 if relations:
  try:record['QQ_witness']=certify_polynomial_span_blocks(sources,[P*L for L in relations],max_primes=16);print('DEGREE_FIVE_ORIGINAL_QQ_QUADRATIC_PASS',char,flush=True)
  except Exception as er:record['QQ_unresolved']=type(er).__name__+':'+str(er)[-300:];print(record['QQ_unresolved'],flush=True)
 records.append(record);Path('work/2239_balanced_nondeg_degree_five_span.json').write_text(json.dumps({'free_rows':rec['free_rows'],'coordinate_characters_mod6':vc,'records':records},indent=2)+'\n')
