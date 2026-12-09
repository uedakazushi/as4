"""Full native unit identities on the closed C=u,kappa0 parent branch.
Generic QQ(u) coefficients and both quartic pole algebras, ALL embeddings.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic
from first_I_diagonal_A_zero_k_zero_positive_support_replay import Generic,Quadratic,parse
INPUT='research_inputs/first_I_diagonal_A_zero_k_zero_C_equals_u_positive_support_weights.json.gz'
PARAMETERS=('n','S','F','G','V')

def fresh_sources():
 a=AZeroArithmetic();x=json.load(open(ROOT/'work/A_zero_k_zero_C_equals_u_original_Q_four.json'));mons=x['actual_phase2_monomials'];polys=[]
 for row in x['actual_original15Q']:
  terms=[]
  for m,c in zip(mons,row):
   p,d=a.decode(c);assert d==a.o and all(not mm[2]and not mm[3]for mm in p.to_dict())
   if p:terms.append('('+str(p)+')*'+'*'.join(v+'^'+str(j)for v,j in zip(('S','F','G'),m[:3])if j)if any(m[:3])else'('+str(p)+')')
  polys.append('+'.join(terms)or'0')
 polys.append('V*(n*(n-1)*(n+1)*(n-3))-1');assert len(polys)==16;return polys

class Algebraic(Quadratic):
 def __init__(self,coeffs):
  names=PARAMETERS+('a',);self.C=fmpq_mpoly_ctx.get(names);self.z=self.C.constant(0);self.o=self.C.constant(1);self.Z=self.z;self.O=self.o;self.products=0;self.field_products=0;self.field_divisions=0;self.field_max_degree=0;self.maxdegrees=[0]*len(names);self.maxbits=0;self.mod=fmpq_poly([fmpq(v)for v in coeffs]);self.mod=self.mod/self.mod[self.mod.degree()];self.degree=int(self.mod.degree());assert self.degree==4;self.names=dict(zip(names,self.C.gens()));self.names['u']=self.C.gens()[-1];self.powers=[fmpq_poly([1])]
  for j in range(1,2*self.degree-1):self.powers.append(self.fmul(self.powers[-1],fmpq_poly([0,1]))%self.mod)
 def fbound(self,p):
  self.field_max_degree=max(self.field_max_degree,int(p.degree()));assert p.degree()<=100
  for c in p.coeffs():self.maxbits=max(self.maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert self.maxbits<=40000
  return p
 def fmul(self,A,B):self.field_products+=1;assert self.products+self.field_products<=1000000;return self.fbound(A*B)
 def reduce(self,p):
  dd={}
  for m,c in p.to_dict().items():
   assert m[-1]<len(self.powers)
   for j,v in enumerate(self.powers[m[-1]].coeffs()):
    if v:at=m[:-1]+(j,);dd[at]=dd.get(at,fmpq(0))+c*v
  return self.bound(self.C.from_dict(dd))
 def inv(self,A):
  dd=A.to_dict();assert all(not any(m[:-1])for m in dd),'ALGEBRAIC_DENOMINATOR_NOT_IN_COEFFICIENT_ALGEBRA';p=fmpq_poly([dd.get((0,)*(len(self.maxdegrees)-1)+(j,),fmpq(0))for j in range(self.degree)]);r0,r1=self.mod,p;s0,s1=fmpq_poly([]),fmpq_poly([1])
  while r1:
   q,r2=divmod(r0,r1);self.field_divisions+=1;s0,s1=s1,self.fbound(s0-self.fmul(q,s1));r0,r1=r1,r2
  assert r0.degree()==0 and r0[0];inv=(s0/r0[0])%self.mod;assert self.fmul(p,inv)%self.mod==fmpq_poly([1]);return self.bound(self.C.from_dict({(0,)*(len(self.maxdegrees)-1)+(j,):v for j,v in enumerate(inv.coeffs())if v}))

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));data=archive(INPUT);assert [r['modulus_coefficients']for r in data['closed_records']]==[['5','0','8','0','5'],['-3','0','-1','0','6']];g=Generic(PARAMETERS);u=g.C.gens()[1];g.units=[u,u-1,u+1,u*u+1,5*u**4+8*u*u+5,6*u**4-u*u-3];I=[parse(g,t)for t in data['source_polynomial_texts']];fresh=[parse(g,t)for t in fresh_sources()];assert I==fresh and len(I)==16,'ALL16_FRESH_ORIGINAL_DEHOMOGENIZED_Q_AND_PARAMETER_UNIT_SOURCES';W=[parse(g,t)for t in data['generic_weights']];assert len(W)==16;total=g.Z;D=g.o
 for w,p in zip(W,I):g.unit(w[1]);D=g.pmul(D,w[1]//D.gcd(w[1]));total=g.add(total,g.mul(w,p))
 assert total==g.O,'ALL_GENERIC_C_EQUALS_U_N_U_S_F_G_V_COEFFICIENTS';g.unit(D);generic={'actual_positive_weights':list(map(g.encode,W)),'actual_common_u_denominator':g.encode(g.poly(D)),'actual_u_denominator_factorization':g.unit(D),'all_coefficients_exact':True,'native_products':g.products,'native_max_degrees':g.maxdegrees,'native_max_coefficient_bits':g.maxbits};print('PASS_C_EQUALS_U_K0_GENERIC_NATIVE_UNIT_IDENTITY',g.products,g.maxdegrees,g.maxbits,flush=True);closed=[]
 for rec in data['closed_records']:
  signal.alarm(120);a=Algebraic(rec['modulus_coefficients']);I=[parse(a,t)for t in data['source_polynomial_texts']];W=[parse(a,t)for t in rec['weights']];assert len(W)==16;total=a.Z
  for w,p in zip(W,I):total=a.add(total,a.mul(w,p))
  assert total==a.O,('ALL_C_EQUALS_U_QUARTIC_COEFFICIENTS',rec['tag']);closed.append({'tag':rec['tag'],'modulus_coefficients':rec['modulus_coefficients'],'actual_positive_weights':list(map(a.encode,W)),'all_coefficients_exact':True,'all_four_u_roots_covered':True,'native_polynomial_products':a.products,'native_coefficient_field_polynomial_products':a.field_products,'native_coefficient_field_divisions':a.field_divisions,'native_max_degrees':a.maxdegrees,'native_field_max_degree':a.field_max_degree,'native_max_coefficient_bits':a.maxbits});print('PASS_C_EQUALS_U_K0_CLOSED_QUARTIC_NATIVE_UNIT_IDENTITY',rec['tag'],a.products,a.field_products,a.maxdegrees,a.maxbits,flush=True)
 signal.alarm(0);assert time.monotonic()-st<600;out={'status':'ALL_CLOSED_C_EQUALS_U_KAPPA_ZERO_ORIGINAL_AS_EXCLUSION_BY_THREE_NATIVE_POSITIVE_UNIT_IDENTITIES','actual_generic_unit_identity':generic,'actual_two_quartic_closed_u_unit_identities':closed,'all_three_original_source_positive_identities_and_source_bindings_native_char0_exact':True,'seconds':time.monotonic()-st};(ROOT/'work/A_zero_k_zero_C_equals_u_positive_replay.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALL_CLOSED_C_EQUALS_U_K0_NATIVE_AS_EXCLUSION',out['seconds'],flush=True);return out
if __name__=='__main__':run()
