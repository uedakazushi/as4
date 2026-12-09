"""Native positive scalar identities, including every closed coefficient pole.
QQ(k)[n,r] generic and QQ[alpha]/(F) closed, r=u²; no CAS in replay.
Each coefficient algebra covers ALL its embeddings, with Euclid inverses.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_k_zero_positive_support_replay import parse,Quadratic
from first_I_diagonal_A_zero_k_zero_C_equals_u_positive_replay import Algebraic

class KField(Arithmetic):
 def __init__(self):
  super().__init__();self.C=fmpq_mpoly_ctx.get(('n','r','k'));self.z=self.C.constant(0);self.o=self.C.constant(1);self.Z=(self.z,self.o);self.O=(self.o,self.o);self.maxdegrees=[0]*3;self.names={name:self.poly(g)for name,g in zip(('n','r','k'),self.C.gens())}
 def inv(self,A):
  assert all(not any(m[:2])for m in A[0].to_dict()),'COEFFICIENT_DENOMINATOR_NOT_K_ONLY';return super().inv(A)

class ClosedK(Algebraic):
 def __init__(self,coeffs):
  names=('n','r','a');self.C=fmpq_mpoly_ctx.get(names);self.z=self.C.constant(0);self.o=self.C.constant(1);self.Z=self.z;self.O=self.o;self.products=0;self.field_products=0;self.field_divisions=0;self.field_max_degree=0;self.maxdegrees=[0]*3;self.maxbits=0;self.mod=fmpq_poly([fmpq(v)for v in coeffs]);self.mod=self.mod/self.mod[self.mod.degree()];self.degree=int(self.mod.degree());assert self.degree in(1,2,44);self.names=dict(zip(names,self.C.gens()));self.powers=[fmpq_poly([1])];self.inverse_cache={}
  for j in range(1,2*self.degree-1):self.powers.append(self.fmul(self.powers[-1],fmpq_poly([0,1]))%self.mod)
  alpha=fmpq_poly([0,1])%self.mod;self.names['a']=self.C.from_dict({(0,0,j):c for j,c in enumerate(alpha.coeffs())if c});self.names['k']=self.names['a']
 def inv(self,A):
  key=tuple(sorted(A.to_dict().items()))
  if key not in self.inverse_cache:self.inverse_cache[key]=super().inv(A)
  return self.inverse_cache[key]

def run(data=None,fresh_texts=None):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 if data is None:data=archive('research_inputs/first_I_diagonal_C_zero_K_unit_allclosed_positive_scalar_weights.json.gz')
 if fresh_texts is None:
  from first_I_diagonal_A_zero_C_zero_K_unit_scalar_original_source import run as source
  fresh_texts=source()['source_texts']
 g=KField();I=[parse(g,t)for t in data['source_texts']];fresh=[parse(g,t)for t in fresh_texts];assert I==fresh,'ALL26_FRESH_ORIGINAL_SCALAR_SOURCE_POLYNOMIALS';W=[parse(g,t)for t in data['generic_K_weights']];assert len(I)==len(W)==26;total=g.total(g.mul(w,p)for w,p in zip(W,I));n,r,k=g.C.gens();assert total==g.poly(r*k-k*k-k-1);D=g.o
 for w in W:
  assert all(not any(m[:2])for m in w[1].to_dict());D=g.pmul(D,w[1]//D.gcd(w[1]))
 foreign=[]
 for p,e in D.factor()[1]:
  if p not in(k,k-1,k+1):foreign.append([str(c)for c in fmpq_poly([p.to_dict().get((0,0,j),fmpq(0))for j in range(int(p.degrees()[2])+1)]).coeffs()])
 assert sorted(foreign)==sorted(rec['modulus_coefficients']for rec in data['closed_records']),'EXACTLY_ALL_FOREIGN_K_DENOMINATOR_FACTORS';generic={'actual_weights':list(map(g.encode,W)),'actual_common_denominator':g.encode(g.poly(D)),'all_coefficients_exact':True,'native_products':g.products,'native_max_degrees':g.maxdegrees,'native_max_coefficient_bits':g.maxbits};print('PASS_C0_GENERIC_K_POSITIVE_ALL_COEFFICIENTS',g.products,g.maxdegrees,g.maxbits,flush=True);closed=[]
 for rec in data['closed_records']:
  signal.alarm(120);cs=time.monotonic();a=ClosedK(rec['modulus_coefficients']);I=[parse(a,t)for t in data['source_texts']];W=[parse(a,t)for t in rec['weights']];assert len(I)==len(W)==26;total=a.Z
  for w,p in zip(W,I):total=a.add(total,a.mul(w,p))
  target=parse(a,rec['target']);assert total==target,('ALL_CLOSED_K_N_R_ALPHA_COEFFICIENTS',rec['tag']);assert rec['target_kind']in('K','n');assert target==(parse(a,'r*k-k^2-k-1')if rec['target_kind']=='K'else a.names['n']);closed.append({'tag':rec['tag'],'modulus_coefficients':rec['modulus_coefficients'],'target':rec['target'],'target_kind':rec['target_kind'],'actual_weights':list(map(a.encode,W)),'all_coefficients_exact':True,'all_embeddings_covered':True,'native_polynomial_products':a.products,'native_coefficient_field_products':a.field_products,'native_coefficient_field_divisions':a.field_divisions,'native_max_degrees':a.maxdegrees,'native_field_max_degree':a.field_max_degree,'native_max_coefficient_bits':a.maxbits});print('PASS_C0_CLOSED_K_NATIVE_POSITIVE',rec['tag'],a.products,a.field_products,a.maxdegrees,a.maxbits,time.monotonic()-cs,flush=True)
 signal.alarm(0);assert time.monotonic()-st<600;out={'status':'ALL_CLOSED_K_POSITIVE_SCALAR_AS_EXCLUSION_IDENTITIES','actual_generic_K_identity':generic,'actual_closed_coefficient_pole_identities':closed,'all_closed_N_U_K_COVERED_VIA_R_EQUALS_U_SQUARE':True,'seconds':time.monotonic()-st};(ROOT/'work/A_zero_C_zero_K_unit_positive_scalar_replay.json').write_text(json.dumps(out,indent=2)+'\n');return out
if __name__=='__main__':run()
