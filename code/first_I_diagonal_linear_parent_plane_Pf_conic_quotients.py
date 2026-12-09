"""Extract actual Pf/T quadratic quotients modulo the necessary monic Q.
Generic field inversion is discovery only; all returned quotient denominators
must be actual working units and all original coefficients are replayed.
"""
import itertools,json,math,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_linear_parent_n_u_polynomial_source import NUArithmetic as Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();h,u=a.h,a.u;z,o=a.Z,a.O;x=json.load(open(ROOT/'work/linear_parent_plane_conic_source.json'))
 def decode(row):return{tuple(m):a.decode(v)for m,v in row}
 def encode(A):return[[list(m),a.encode(v)]for m,v in sorted(A.items())]
 def add(A,B):
  out=dict(A)
  for m,v in B.items():out[m]=a.add(out.get(m,z),v)
  return{m:v for m,v in out.items()if v[0]}
 def scale(A,c):return{m:a.mul(v,c)for m,v in A.items()if v[0]and c[0]}
 def mul(A,B):
  out={}
  for m,v in A.items():
   for n,w in B.items():k=tuple(i+j for i,j in zip(m,n));out[k]=a.add(out.get(k,z),a.mul(v,w))
  return{k:v for k,v in out.items()if v[0]}
 Q=decode(x['actual_original_necessary_monic_quadric']);assert Q[(0,0,2)]==o
 def reduceQ(poly):
  R=dict(poly);W={}
  while any(m[2]>=2 for m in R):
   m=max((m for m in R if m[2]>=2),key=lambda m:(m[2],m[0],m[1]));v=R[m];n=(m[0],m[1],m[2]-2);W[n]=a.add(W.get(n,z),v);R=add(R,scale(mul({n:v},Q),a.neg(o)))
  assert add(R,mul(W,Q))==poly;return R
 def primitive(row):
  D=a.o
  for n,d in row.values():D=a.pmul(D,d//D.gcd(d))
  G=a.z
  for n,d in row.values():G=G.gcd(a.pmul(n,D//d))
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
   num=0;den=1
   for n,d in row.values():
    for c in(n*(D//d)//U).to_dict().values():num=math.gcd(num,abs(int(c.numerator)));den=math.lcm(den,int(c.denominator))
   U=U*a.C.constant(fmpq(num,den))
  sc=a.norm(U,D)if row else o;a.unit(sc[0]);a.unit(sc[1]);return scale(row,a.inv(sc)),sc
 T=decode(x['actual_reduced_conic_targets'][1]);tc=T[(0,1,1)];a.unit(tc[0]);a.unit(tc[1]);T=scale(T,a.inv(tc));P,psc=primitive(decode(x['actual_P_on_plane']));pf=[];scales=[]
 for row in x['actual_Pf15_on_plane']:p,c=primitive(reduceQ(decode(row)));pf.append(p);scales.append(c)
 mons=lambda d:[tuple(v.count(j)for j in range(3))for v in itertools.combinations_with_replacement(range(3),d)if v.count(2)<2]
 m2=mons(2);m4=mons(4);assert len(m2)==5 and len(m4)==9
 mults=[reduceQ(mul(T,{m:o}))for m in m2];R=[[p.get(m,z)for p in mults]for m in m4];W=[[o if i==j else z for j in range(9)]for i in range(9)]
 for k in range(5):
  candidates=[]
  for i in range(k,9):
   if R[i][k][0]:n,d=R[i][k];candidates.append(((len(n.to_dict())+len(d.to_dict()),max(map(int,n.degrees())),i),i))
  assert candidates;_,i=min(candidates);R[k],R[i]=R[i],R[k];W[k],W[i]=W[i],W[k];inv=a.inv(R[k][k]);R[k]=[a.mul(v,inv)for v in R[k]];W[k]=[a.mul(v,inv)for v in W[k]]
  for i in range(9):
   if i==k or not R[i][k][0]:continue
   value=R[i][k];R[i]=[a.sub(v,a.mul(value,w))for v,w in zip(R[i],R[k])];W[i]=[a.sub(v,a.mul(value,w))for v,w in zip(W[i],W[k])]
  print('CONIC_MULTIPLICATION_FIELD_LEFTINVERSE',k,'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
 quot=[]
 for idx,row in enumerate(pf):
  coeff=[a.total(a.mul(W[k][j],row.get(m,z))for j,m in enumerate(m4))for k in range(5)];qq={m:v for m,v in zip(m2,coeff)if v[0]};assert reduceQ(mul(T,qq))==row,('ALL9_PF_CONIC_QUOTIENT',idx)
  for v in qq.values():a.unit(v[1])
  quot.append(qq);print('EXACT_PF_CONIC_QUOTIENT',idx,'degrees',[(m,list(map(int,v[0].degrees())),list(map(int,v[1].degrees())))for m,v in qq.items()],'products',a.products,flush=True)
 out={'status':'ALL15_ORIGINAL_PF_MOD_Q_EQUALS_ACTUAL_SECOND_CONIC_TIMES_QUADRATIC_WITH_WORKINGUNIT_DENOMINATORS','actual_monic_Q':encode(Q),'actual_normalized_reduced_second_conic':encode(T),'actual_second_conic_unit_scale':a.encode(tc),'actual_unit_normalized_mainP':encode(P),'actual_mainP_unit_scale':a.encode(psc),'actual_fifteen_unit_normalized_reduced_Pf':list(map(encode,pf)),'actual_Pf_unit_scales':list(map(a.encode,scales)),'actual_fifteen_Pf_second_conic_quadratic_quotients':list(map(encode,quot)),'all135_phase4_quotient_coefficients_replayed_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/linear_parent_plane_Pf_conic_quotients.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALL15_EXACT_PLANE_PF_CONIC_QUOTIENTS',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
