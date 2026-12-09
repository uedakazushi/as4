"""GF-only candidate-necessity discovery at canonical formII base Q=b²+bc."""
import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import nmod_mat
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(c for c in data['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:0,y:0,u:1,w:0})for c in row]for row in rec['polynomial_kernel']]);fw=[2,1,0,0,2,1,2,2,1,1,0,0];vc=[(fw[PAIRS[ix][0]]+fw[PAIRS[ix][1]])%3 for ix in rec['compact_free_rows']]
for row,(i,j)in enumerate(PAIRS):
 for k in range(12):
  if N[row,k]:assert(fw[i]+fw[j])%3==vc[k]
native=native_pfaffians(N,(x,),());R,*_=ring(s.symbols('v:12'),s.QQ)
def conv(pp):return R.from_dict({tuple(map(int,m[:12])):s.QQ.convert(c)for m,c in pp.to_dict().items()})
P=conv(native['SS']);prime=1000000007;records=[]
for char in range(3):
 raw={}
 for ix,pp in native['sources']:
  if not pp:continue
  p=conv(pp);parity=sum(fw[j]for j in ix)%3
  for j,v in enumerate(R.gens):
   if(parity+vc[j])%3!=char:continue
   poly=p*v;cc=sorted(poly.items())[0][1];poly=poly/cc;key=tuple((m,str(c))for m,c in sorted(poly.items()));raw[key]=poly
 sources=list(raw.values());labels=[(i,j)for i in range(12)for j in range(i,12)if(vc[i]+vc[j])%3==char];targets=[P*R.gens[i]*R.gens[j]for i,j in labels];mons=sorted({m for poly in sources+targets for m in poly});lookup={m:j for j,m in enumerate(mons)}
 def row(poly):
  out=[0]*len(mons)
  for m,c in poly.items():out[lookup[m]]=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)%prime
  return out
 print('FORM_II_BASE_GF_MATRIX',char,len(sources),len(mons),'SECONDS',time.monotonic()-start,flush=True);E,rank=nmod_mat([row(poly)for poly in sources],prime).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];TT=[row(poly)for poly in targets];coeff=nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in TT],prime);rem=nmod_mat(TT,prime)-coeff*E;XX,nul=rem.transpose().nullspace();K=nmod_mat([[int(XX[j,k])for j in range(len(labels))]for k in range(nul)],prime);KK,rr=K.rref();proposals=[];failed=0
 for k in range(rr):
  cc=[_integer_rational_reconstruction(int(KK[k,j]),prime,s.ZZ)for j in range(len(labels))]
  if any(c is None for c in cc):failed+=1;continue
  proposals.append(str(sum((R.domain.convert(c)*R.gens[i]*R.gens[j]for c,(i,j)in zip(cc,labels)),R.zero)))
 records.append({'character':char,'source_count':len(sources),'monomial_count':len(mons),'GF_rank':rank,'GF_quad_nullity':nul,'rational_proposals':proposals,'failed_reconstruction':failed});Path('work/2563_form_II_binary_base_GF_discovery.json').write_text(json.dumps({'scope':'GF DISCOVERY ONLY, proposed QQquadrics need original necessitywitnesses; no AS/candidatecoverageclaim','coordinate_characters_mod3':vc,'records':records,'seconds':time.monotonic()-start},indent=2)+'\n');print('FORM_II_BASE_GF_QUADRICS',char,nul,'PROPOSALS',len(proposals),'SECONDS',time.monotonic()-start,flush=True)
