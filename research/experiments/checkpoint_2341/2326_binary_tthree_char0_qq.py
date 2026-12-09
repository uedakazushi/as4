import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS
import exact_polynomial_span_blocks
from exact_polynomial_span_blocks import certify_polynomial_span_blocks
sys.path.insert(0,"work")
from importlib import import_module
exact_polynomial_span_blocks.certify_polynomial_span=import_module("2299_direct_qq_span").direct_span
x,y,t=s.symbols('x y t',real=True);rec=json.load(open('work/2282_balanced_nondeg_three_parameter_kernel.json'));N=s.Matrix([[s.sympify(co,locals={'x':x,'y':y,'t':t}).subs({x:0,y:0,t:3})for co in row]for row in rec['kernel']]);fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(fw[PAIRS[ix][0]]+fw[PAIRS[ix][1]])%3 for ix in rec['at_origin_compact_rows']]
for row,(i,j)in enumerate(PAIRS):
 for col in range(12):
  if N[row,col]:assert(fw[i]+fw[j]-vc[col])%3==0
native=native_pfaffians(N,(x,),());R,*_=ring(s.symbols('v:12'),s.QQ)
def conv(pp):return R.from_dict({tuple(int(e)for e in mon[:12]):s.QQ.convert(co)for mon,co in pp.to_dict().items()})
P=conv(native['SS']);records=[];prime=1000000007
for char in [0]:
 raw={}
 for ix,pp in native['sources']:
  if not pp:continue
  q=conv(pp);weight=sum(fw[j]for j in ix)%3
  for j,vv in enumerate(R.gens):
   if(weight+vc[j])%3!=char:continue
   qq=q*vv;qq=qq/next(iter(qq.values()));raw[str(qq)]=qq
 sources=list(raw.values());labels=[(j,k)for j in range(12)for k in range(j,12)if(3+vc[j]+vc[k])%3==char];targets=[P*R.gens[j]*R.gens[k]for j,k in labels];mons=sorted({m for pp in sources+targets for m in pp});mi={m:j for j,m in enumerate(mons)}
 def row(pp):
  out=[0]*len(mons)
  for mon,co in pp.items():out[mi[mon]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
  return out
 print('DEGREE_FIVE_BLOCK_START',char,len(sources),len(mons),len(labels),flush=True);crt=None;modulus=1
 for prime in [1000000007,1000000009,1000000021]:
  E,rank=nmod_mat([row(pp)for pp in sources],prime).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];TT=[row(pp)for pp in targets];coef=nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in TT],prime);rem=nmod_mat(TT,prime)-coef*E;XX,nullity=rem.transpose().nullspace();B=nmod_mat([[XX[j,k]for j in range(len(labels))]for k in range(nullity)],prime);BB,rr=B.rref()
  flat=[int(BB[k,j])for k in range(rr)for j in range(len(labels))]
  if crt is None:crt=flat;modulus=prime
  else:
   inv=pow(modulus%prime,-1,prime);crt=[a+modulus*((b-a)*inv%prime)for a,b in zip(crt,flat)];modulus*=prime
  coefficients=[_integer_rational_reconstruction(a,modulus,s.ZZ)for a in crt]
  if all(c is not None for c in coefficients):break
 assert all(c is not None for c in coefficients);relations=[]
 for k in range(rr):
  coeff=coefficients[k*len(labels):(k+1)*len(labels)];relations.append(sum((R.domain.convert(c)*R.gens[jj]*R.gens[kk]for c,(jj,kk)in zip(coeff,labels)),R.zero))
 print('DEGREE_FIVE_QUAD_DISCOVERY',char,rank,nullity,list(map(str,relations)),flush=True);record={'scope':'GF_DISCOVERY_ONLY Q=b²+3bc+c²; noQQidentitywitness/no necessary-condition proof.','character':char,'source_count':len(sources),'monomial_count':len(mons),'rank_mod_prime':rank,'quadratic_relations':list(map(str,relations))}
 record['QQ_witness']=certify_polynomial_span_blocks(sources,[P*L for L in relations]);record['scope']='FIXED_BINARY_FIBER_ORIGINAL_QQ_IDENTITIES_PASS';print('FIXED_BINARY_CHAR0_EXACT_QQ_PASS',flush=True)
 records.append(record);Path('work/2326_binary_tthree_char0_qq.json').write_text(json.dumps({'free_rows':rec['at_origin_compact_rows'],'coordinate_characters_mod3':vc,'records':records},indent=2)+'\n')
