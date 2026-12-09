"""Exact full finite Koszul flags at Cmu's additional quartic roots."""
import sys,json,gzip,runpy,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat,nmod_poly
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False});pd=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));root=s.sqrt(10+6*s.sqrt(2));K=s.QQ.algebraic_field(s.I,root);ii=K.from_sympy(s.I);tt=K.from_sympy(root);T=tt*tt;assert K.mod.degree()==8 and s.expand(K.ext.as_expr()-s.I-root)==0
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
 embedding=None
 for prime in s.primerange(1000000,1500000):
  if prime%4!=1:continue
  ims=s.sqrt_mod(-1,prime,all_roots=True)
  if not ims:continue
  roots=[(-int(q[0])*pow(int(q[1]),-1,prime))%prime for q,e in nmod_poly([28,0,-20,0,1],prime).factor()[1]if q.degree()==1]
  if not roots:continue
  im=int(ims[0]);tp=roots[0];kk=im+tp
  def sampleK(co):
   out=0
   for a in co.to_list():out=(out*kk+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
   return out
  try:
   rs=s.sqrt_mod(sampleK(S),prime,all_roots=True)
   if len(rs)!=2:continue
   rm=int(rs[0])
   def sampleR(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime
   ds=s.sqrt_mod(sampleR(G.square),prime,all_roots=True)
   if len(ds)!=2:continue
   dm=int(ds[0])
   def sampleG(co):return(sampleR(co.a)+dm*sampleR(co.b))%prime
   qs=s.sqrt_mod(sampleG(DD),prime,all_roots=True)
   if len(qs)!=2:continue
   tm=int(qs[0])
   for co in wd:sampleR(co)
   for row in points:
    for co in row:sampleG(co.a);sampleG(co.b)
  except(ValueError,ZeroDivisionError):continue
  embedding=[int(prime),im,tp,kk,rm,dm,tm];break
 assert embedding
 print('Cmu_PIVOT_ONLY_EMBEDDING',label,embedding,flush=True)
 def sample(co):return(sampleG(co.a)+tm*sampleG(co.b))%prime
 relations=[[wq[16*i+j]for j in range(6)]for i in range(16)]
 for j in range(4):
  point=points[2+j];target=points[2+(j+1)%4];MM=[[sum((relations[4*i+l][k]*point[l]for l in range(4)),Q.zero)for k in range(6)]for i in range(4)]
  assert all(not sum((target[i]*MM[i][k]for i in range(4)),Q.zero)for k in range(6))
  assert nmod_mat([[sample(co)for co in row]for row in MM],prime).rank()==3
 subsets={int(j):v for j,v in pd['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in pd['filtration'].items()}
 def unit(nn):assert nn.norm().norm()
 fil=certify(wq,Q,sample,prime,spaces,points,table,int(pd['full']),unit_callback=unit);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(nn.norm().norm()for nn in norms)
 results.append({'case':label,'status':'PASS','mu':'0'if label=='mu_zero'else't(T−19)/2','r_square':'1−T'if label=='mu_zero'else'59T−1091','original_GL_coefficients':256,'original_point_edges':4,'verified_nonzero_pivot_norms':197,'filtration':fil,'embedding':embedding});Path('work/2485_binary_Cmu_exact_flags.json').write_text(json.dumps({'scope':'ExactactualclosedCmuquarticfiniteKoszulflags/256GL. EntirecandidatecoverdependsadditionalPLBDwitness andoriginalA/Jcompanion.','status':'PARTIAL'if len(results)<2 else'PASS','cases':results,'seconds':time.monotonic()-start},indent=2)+'\n');print('PASS EXACT_Cmu_FULL_FINITE_KOSZUL_FLAG',label,'SECONDS',time.monotonic()-start,flush=True)
print('PASS BOTH_Cmu_EXACT_FINITE_KOSZUL_FLAGS',time.monotonic()-start,flush=True)
