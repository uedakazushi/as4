"""Exact full finite Koszul flags at Cmu's additional quartic roots."""
import sys,json,gzip,runpy,time,itertools,hashlib
from functools import lru_cache
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat,nmod_poly
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1]
start=time.monotonic();ns=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'),init_globals={'AS4_WRITE_CERTIFICATE':False});literal_path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_mu_zero_witness.json.gz';literal=json.loads(gzip.decompress(literal_path.read_bytes()))
assert hashlib.sha256((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_bytes()).hexdigest()==literal['original_input_sha256']
from scalar_quarter_binary_mu_zero_necessities import verify_B,verify_cover
necessary_report={'B':verify_B(ROOT,literal['quad_witness']),'cover':verify_cover(ns,ROOT)}
pd=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));root=s.sqrt(10+6*s.sqrt(2));K=s.QQ.algebraic_field(s.I,root);ii=K.from_sympy(s.I);tt=K.from_sympy(root);T=tt*tt;assert K.mod.degree()==8 and s.expand(K.ext.as_expr()-s.I-root)==0
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)
memo={};powers={0:K.one}
def power(e):
 if e not in powers:powers[e]=tt**e
 return powers[e]
def poly(terms):
 key=tuple((int(e),str(c))for e,c in terms)
 if key not in memo:memo[key]=sum((K.convert(s.Rational(c))*power(e)for e,c in key),K.zero)
 return memo[key]
def lb(co):
 den=poly(co['den']);assert den;return(poly(co['real'])+ii*poly(co['imag']))/den
def mapB(co):
 def raw(q):return[(int(m[0]),str(c))for m,c in q.to_dict().items()]
 return lb({'real':raw(co.real),'imag':raw(co.imag),'den':raw(co.den)})
results=[]
for label in ['mu_zero','mu_nonzero']:
 eta=tt*(T-4)/2*(-1 if label=='mu_zero'else 1);mu=K.zero if label=='mu_zero'else tt*(T-19)/2;S=1-T if label=='mu_zero'else 59*T-1091;R=NativeQuadraticFunctionField(Adapter(),S);rr=R.generator
 def mapH(co):return mapB(co.a)+eta*mapB(co.b)
 def mapF(co):return R(mapH(co.a))+rr*R(mapH(co.b))
 assert R(mapH(ns['S']))==rr*rr and mapF(ns['mu'])==R(mu)
 Fs={j:mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]))for j in [0,4,7]};Gs={j:mapF(ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z']))for j in [3,5,6,10]};ff=mapF(ns['f']);assert ff.norm();Bv={1:(R.one-rr)/4,2:R(-(T-6)*(mu+tt/4)),8:(R.one+3*rr)/8,9:R(mu)}
 def param(co,gaussian=False):return R(sum((K.from_sympy(c)*power(int(m[0]))for m,c in s.Poly(co,ns['t'],domain=s.QQ_I if gaussian else s.QQ).terms()),K.zero))
 N=[[param(c)for c in row]for row in ns['N']];KA=ns['CubicAlgebra'](R,ff);z=KA.generator;zinv=z**2*KA(R.one/ff);v=[KA.zero]*12
 for j,c in Bv.items():v[j]=KA(c)
 for j,c in Fs.items():v[j]=z*KA(c)
 for j,c in Gs.items():v[j]=zinv*KA(c)
 v[11]=z;CC=[[KA.zero]*12 for i in range(12)]
 for row,(i,j)in zip(N,ns['PAIRS']):CC[i][j]=sum((KA(c)*v for c,v in zip(row,v)),KA.zero);CC[j][i]=-CC[i][j]

 @lru_cache(None)
 def seedpf(ix):
  if not ix:return KA.one
  return sum((CC[ix[0]][ix[j]]*seedpf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),KA.zero)
 PP=seedpf(tuple(range(6)))
 for i,j in itertools.combinations(range(6,12),2):assert not seedpf(tuple(range(6))+(i,j))
 pmat=[(PP*z**j).co for j in range(3)];pdet=R.zero
 for perm in itertools.permutations(range(3)):
  term=R((-1)**sum(perm[a]>perm[b]for a in range(3)for b in range(a+1,3)))
  for a,b in enumerate(perm):term*=pmat[a][b]
  pdet+=term
 assert pdet.norm()
 frame=[[(j,param(co,True))for j,co in enumerate(row)if co]for row in ns['frame'].tolist()];weights=[0,-1,2,1];wd=[]
 for row in range(16):
  for col in range(16):
   ww=sum((KA(a)*CC[i][j]*KA(b)for i,a in frame[row]for j,b in frame[col]),KA.zero);a,b=divmod(row,4);c,d=divmod(col,4);exponent=2-sum(weights[j]for j in [a,b,c,d]);ww=ww*(z**exponent if exponent>=0 else zinv**(-exponent));assert not ww.co[1]and not ww.co[2];wd.append(ww.co[0])
 G=NativeQuadraticFunctionField(R,R(T-4))
 def liftR(co):return NativeQuadraticFraction(G,co,R.zero)
 def e4(co):
  a,b,c,d=map(lb,co);return R(a+eta*b)+rr*R(c+eta*d)
 def e8(co):return NativeQuadraticFraction(G,e4(co[:4]),e4(co[4:]))
 bb=e8(pd['point_quadratic']['b']);cc=e8(pd['point_quadratic']['c']);DD=bb*bb-4*cc;assert DD.norm().norm();Q=NativeQuadraticFunctionField(G,DD)
 def liftQ(co):return NativeQuadraticFraction(Q,co,G.zero)
 def e16(co):return NativeQuadraticFraction(Q,e8(co[0]),e8(co[1]))
 points=[[e16(c)for c in row]for row in pd['points']];wq=[liftQ(liftR(c))for c in wd]
 assert points[:2]==[[Q.zero,Q.one,liftQ(liftR(ff)*(-G(tt)+G.generator)/2),Q.zero],[Q.zero,Q.one,liftQ(liftR(ff)*(-G(tt)-G.generator)/2),Q.zero]]
 print('Cmu_EXACT_ORIGINAL_W_POINTS_BUILT',label,'SECONDS',time.monotonic()-start,flush=True)

 prime,im,tp,kk,rm,dm,tm=literal['pivot_embeddings'][label];embedding=literal['pivot_embeddings'][label]
 assert s.isprime(prime)and im*im%prime==prime-1 and (tp**4-20*tp*tp+28)%prime==0 and kk%prime==(im+tp)%prime
 def sampleK(co):
  out=0
  for a in co.to_list():out=(out*kk+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
 def sampleR(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime
 def sampleG(co):return(sampleR(co.a)+dm*sampleR(co.b))%prime
 def sample(co):return(sampleG(co.a)+tm*sampleG(co.b))%prime
 assert rm*rm%prime==sampleK(S)and dm*dm%prime==sampleR(G.square)and tm*tm%prime==sampleG(DD)
 relations=[[wq[16*i+j]for j in range(6)]for i in range(16)]
 for j in range(4):
  point=points[2+j];target=points[2+(j+1)%4];MM=[[sum((relations[4*i+l][k]*point[l]for l in range(4)),Q.zero)for k in range(6)]for i in range(4)]
  assert all(not sum((target[i]*MM[i][k]for i in range(4)),Q.zero)for k in range(6))
  assert nmod_mat([[sample(co)for co in row]for row in MM],prime).rank()==3
 subsets={int(j):v for j,v in pd['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in pd['filtration'].items()}
 def unit(nn):assert nn.norm().norm()
 fil=certify(wq,Q,sample,prime,spaces,points,table,int(pd['full']),unit_callback=unit);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(nn.norm().norm()for nn in norms)

 results.append({'case':label,'status':'PASS','mu':'0'if label=='mu_zero'else't(T−19)/2','r_square':'1−T'if label=='mu_zero'else'59T−1091','original_GL_coefficients':256,'original_seed_border_Pfaffians':15,'original_P_unit_all_cubic_roots':True,'original_point_edges':4,'verified_nonzero_pivot_norms':197,'filtration':fil,'embedding_for_pivots_only':embedding});print('PASS EXACT_Cmu_FULL_FINITE_KOSZUL_FLAG',label,'SECONDS',time.monotonic()-start,flush=True)
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_mu_zero_complete'
necessary_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_necessity_certificate.json';necessary=json.loads(necessary_path.read_text());assert necessary['status']=='PASS'
necessary_input=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz';assert hashlib.sha256(necessary_input.read_bytes()).hexdigest()==necessary['input_sha256']
assert len(results)==2 and len(necessary_report['cover'])==2
report={'status':'PASS','scope':'ENTIRE closed T²−20T+28=0 binary projection fibers: exactly12 normalized P-unit rank6 scalar-cyclic tops per fixedt, ALL AS4/HS4, TWO full classes per Nakayama sign, full gradedAutGm. Includes mu0; additional original PLBD witness restores LB0. Not global classification.','T_values':'10±6√2','Y_values':'±(8T−14)','normalized_closed_candidates_per_fixed_t':12,'AS_classes_per_fixed_t_and_sign':2,'full_graded_Aut':'Gm','original_necessities_and_cover':necessary_report,'finite_flags':results,'input_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),'AS_recognition':'ExactscalarcyclicapolarfiniteKoszulfiltration=>Equadratic=A!=>originalAS4HS4;nofiniteHshortcut.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','input_dependencies':{name:hashlib.sha256((ROOT/'research_inputs'/name).read_bytes()).hexdigest()for name in ['scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json','scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz']},'limitations':['Highdegree generic pivotnorm/rankminor exception factors remain unclassified; noallclosedbinaryclaim.','General xa²+yac corrections and other globalstrata/coverage/audits remain open.','Only graded automorphism groups.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_CLOSED_Cmu_QUARTIC_TWELVE_AS_TWO_CLASSES',time.monotonic()-start,flush=True)
