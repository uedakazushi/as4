"""Allclosed closedK C=u unit identities, exact native coefficient replay.
Sparse literal functionfield weights; four full quotient algebras cover
all45 foreign coefficient roots. No CAS is called by this helper.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_k_zero_C_equals_u_positive_replay import Algebraic
from first_I_bounded_sparse_functionfield_weights import decode_weight
INPUT='research_inputs/first_I_diagonal_C_equals_u_K_zero_allclosed_positive_weights.json.gz'
NAMES=('n','s','f','g','k')
class Field(Arithmetic):
 def __init__(self):
  super().__init__();self.C=fmpq_mpoly_ctx.get(NAMES);self.z=self.C.constant(0);self.o=self.C.constant(1);self.Z=(self.z,self.o);self.O=(self.o,self.o);self.maxdegrees=[0]*5;self.names={name:self.poly(v)for name,v in zip(NAMES,self.C.gens())}
 def inv(self,A):
  assert all(not any(m[:-1])for m in A[0].to_dict());return super().inv(A)
class Closed(Algebraic):
 def __init__(self,coeffs):
  names=NAMES[:-1]+('a',);self.C=fmpq_mpoly_ctx.get(names);self.z=self.C.constant(0);self.o=self.C.constant(1);self.Z=self.z;self.O=self.o;self.products=0;self.field_products=0;self.field_divisions=0;self.field_max_degree=0;self.maxdegrees=[0]*5;self.maxbits=0;self.mod=fmpq_poly([fmpq(v)for v in coeffs]);self.mod=self.mod/self.mod[self.mod.degree()];self.degree=int(self.mod.degree());assert self.degree in(1,4,14,26);self.names=dict(zip(names,self.C.gens()));self.powers=[fmpq_poly([1])]
  for j in range(1,2*self.degree-1):self.powers.append(self.fmul(self.powers[-1],fmpq_poly([0,1]))%self.mod)
 def source_image(self,p):
  groups={}
  for m,c in p.to_dict().items():groups.setdefault(m[:-1],{})[m[-1]]=c
  dd={}
  for ex,co in groups.items():
   poly=self.fbound(fmpq_poly([co.get(j,fmpq(0))for j in range(max(co)+1)]));q,r=divmod(poly,self.mod);self.field_divisions+=1;self.fbound(q);self.fbound(r);assert self.fbound(self.fmul(q,self.mod)+r)==poly
   for j,c in enumerate(r.coeffs()):
    if c:dd[ex+(j,)]=c
  return self.bound(self.C.from_dict(dd))

def run(data=None,fresh_texts=None):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 if data is None:data=archive(INPUT)
 if fresh_texts is None:fresh_texts=json.load(open(ROOT/'work/A_zero_C_equals_u_K_zero_affine_Horner_source.json'))['actual_original_positive_quadric_source_texts']
 a=Field();I=[a.bound(fmpq_mpoly(t,a.C))for t in data['source_texts']];fresh=[a.bound(fmpq_mpoly(t,a.C))for t in fresh_texts];assert I==fresh and len(I)==18,'ALL18_FRESH_ACTUAL_ORIGINAL_POSITIVE_K_ZERO_Q_SOURCES';W=[];fp=0
 for t in data['generic_weights']:w,count=decode_weight(a,t);W.append(w);fp+=count
 assert len(W)==18;total=a.total(a.mul(a.poly(p),w)for p,w in zip(I,W));assert total==a.O;assert a.products+fp<=1000000;D=a.o
 for w in W:D=a.pmul(D,w[1]//D.gcd(w[1]))
 n,s,f,g,k=a.C.gens();foreign=[];working=[k,k-1,k+1,k*k+1,k*k+k+1]
 for p,e in D.factor()[1]:
  if p not in working:foreign.append([str(p.to_dict().get((0,0,0,0,j),fmpq(0)))for j in range(int(p.degrees()[-1])+1)])
 assert sorted(foreign)==sorted(r['modulus_coefficients']for r in data['closed_records']),'EXACTLY_ALL_FOREIGN_COEFFICIENT_POLES';generic={'actual_positive_weights':list(map(a.encode,W)),'actual_common_denominator':a.encode(a.poly(D)),'all_coefficients_exact':True,'native_multivariate_products':a.products,'native_literal_coefficient_polynomial_products':fp,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_CU_K0_GENERIC_NATIVE_UNIT_ALL_COEFFICIENTS',a.products,fp,a.maxdegrees,a.maxbits,flush=True);closed=[]
 for rec in data['closed_records']:
  signal.alarm(120);cs=time.monotonic();b=Closed(rec['modulus_coefficients']);II=[b.source_image(p)for p in I];WW=[b.bound(fmpq_mpoly(t,b.C))for t in rec['weights']];assert len(II)==len(WW)==18;assert all(p.degrees()[-1]<b.degree for p in WW);total=b.Z
  for p,w in zip(II,WW):total=b.add(total,b.mul(p,w))
  assert total==b.O,('ALL_CLOSED_K_N_S_F_G_ALPHA_UNIT_COEFFICIENTS',rec['tag']);closed.append({'tag':rec['tag'],'modulus_coefficients':rec['modulus_coefficients'],'actual_positive_weights':list(map(b.encode,WW)),'all_coefficients_exact':True,'all_embeddings_covered':True,'native_multivariate_products':b.products,'native_coefficient_algebra_products':b.field_products,'native_coefficient_algebra_divisions':b.field_divisions,'native_max_degrees':b.maxdegrees,'native_field_max_degree':b.field_max_degree,'native_max_coefficient_bits':b.maxbits});print('PASS_CU_K0_CLOSED_NATIVE_UNIT',rec['tag'],b.products,b.field_products,b.maxdegrees,b.maxbits,time.monotonic()-cs,flush=True)
 signal.alarm(0);assert time.monotonic()-st<600;out={'status':'ALL_CLOSED_C_EQUALS_U_K_ZERO_ORIGINAL_AS_EXCLUSION_BY_FIVE_NATIVE_UNIT_IDENTITIES','actual_generic_positive_unit_identity':generic,'actual_four_closed_coefficient_unit_identities':closed,'all45_foreign_k_roots_covered':True,'seconds':time.monotonic()-st};(ROOT/'work/A_zero_C_equals_u_K_zero_positive_replay.json').write_text(json.dumps(out,indent=2)+'\n');return out
if __name__=='__main__':run()
