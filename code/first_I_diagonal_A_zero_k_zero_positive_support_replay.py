"""Full native coefficient replay of generic and two closed-u unit identities.
The auxiliary V encodes only declared nonzero parameters. CAS is discovery;
fixed positive weights are multiplied against freshly reconstructed sources.
"""
import ast,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
INPUT='research_inputs/first_I_diagonal_A_zero_k_zero_C_unit_all_three_pole_factors_positive_weights.json.gz'

def fresh_sources():
 a=AZeroArithmetic();n,u,C,k=a.C.gens();a.units.extend([C,u-C]);x=json.load(open(ROOT/'work/A_zero_k_zero_C_unit_two_linear_source.json'));fr=json.load(open(ROOT/'work/A_zero_k_zero_C_unit_three_quadric_unit_frame.json'));R=[[a.decode(v)for v in row]for row in fr['actual_quadric_rows']];rows=[[a.decode(v)for v in row]for row in x['actual_S_beta_linear_rows']];rows=[list(reversed(row))for row in rows if any(v[0]for v in row)];rows.append([R[3][5],R[3][2],R[3][0]]);assert R[0][4]==a.O and R[0][1]==a.Z and R[1][1]==a.O and R[1][4]==a.Z;rows.append([R[1][5],a.sub(R[1][2],R[0][5]),a.sub(R[1][0],R[0][2]),a.neg(R[0][0])]);polys=[];scales=[]
 for row in rows:
  D=a.o
  for p,d in row:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);pp=[a.pmul(p,D//d)for p,d in row];G=a.z
  for p in pp:G=G.gcd(p)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  pp=[p//U for p in pp];scale=a.norm(D,U);a.unit(scale[0]);a.unit(scale[1]);scales.append(a.encode(scale))
  for p,v in zip(pp,row):assert a.mul(v,scale)==a.poly(p)
  polys.append('+'.join('('+str(p)+')*s^'+str(j)for j,p in enumerate(pp)if p)or'0')
 polys.append('V*(n*(n-1)*(n+1)*(n-3)*C*(u-C))-1');assert len(polys)==15;return polys,scales,{'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits}

class Generic(Arithmetic):
 def __init__(self,parameters=("n","C","s","V")):
  super().__init__();names=parameters[:1]+('u',)+parameters[1:];self.C=fmpq_mpoly_ctx.get(names);u=self.C.gens()[1];self.z=self.C.constant(0);self.o=self.C.constant(1);self.Z=(self.z,self.o);self.O=(self.o,self.o);self.maxdegrees=[0]*len(names);self.units=[u,u-1,u+1,u*u+1,u*u-3,3*u*u-1,2*u*u+1];self.names={name:self.poly(g)for name,g in zip(names,self.C.gens())}
 def inv(self,v):
  assert all(int(d)<=0 for j,d in enumerate(v[0].degrees())if j!=1),'GENERIC_DENOMINATOR_IS_NOT_U_ONLY';return super().inv(v)

class Quadratic:
 def __init__(self,scale,delta,parameters=("n","C","s","V")):
  self.delta=fmpq(delta);assert self.delta;names=parameters+('a',);self.C=fmpq_mpoly_ctx.get(names);self.z=self.C.constant(0);self.o=self.C.constant(1);self.Z=self.z;self.O=self.o;self.products=0;self.scalar_products=0;self.maxdegrees=[0]*len(names);self.maxbits=0;alpha=self.C.gens()[-1];self.names=dict(zip(names,self.C.gens()));self.names['u']=alpha*fmpq(scale)
 def bound(self,p):
  assert len(p.to_dict())<=100000
  for j,d in enumerate(p.degrees()):self.maxdegrees[j]=max(self.maxdegrees[j],int(d));assert d<=100
  for c in p.to_dict().values():self.maxbits=max(self.maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert self.maxbits<=40000
  return p
 def reduce(self,p):
  dd={}
  for m,c in p.to_dict().items():at=m[:-1]+(m[-1]%2,);dd[at]=dd.get(at,fmpq(0))+c*self.delta**(m[-1]//2)
  return self.bound(self.C.from_dict(dd))
 def mul(self,A,B):self.products+=1;assert self.products<=1000000;return self.reduce(self.bound(A*B))
 def add(self,A,B):return self.bound(A+B)
 def neg(self,A):return-A
 def sub(self,A,B):return self.add(A,-B)
 def inv(self,A):
  dd=A.to_dict();assert all(not any(m[:-1])for m in dd),'QUADRATIC_DENOMINATOR_NOT_IN_COEFFICIENT_FIELD';zero=(0,)*len(self.maxdegrees);r=dd.get(zero,fmpq(0));s=dd.get(zero[:-1]+(1,),fmpq(0));D=r*r-self.delta*s*s;self.scalar_products+=3;assert D;return self.bound(self.C.constant(r/D)-self.C.gens()[-1]*(s/D))
 def encode(self,A):return[[list(map(int,m)),str(v)]for m,v in sorted(A.to_dict().items())]

def parse(a,text):
 def visit(v):
  if isinstance(v,ast.Name):return a.names[v.id]
  if isinstance(v,ast.Constant):assert isinstance(v.value,int);return a.O*v.value if isinstance(a,Quadratic)else a.poly(a.C.constant(v.value))
  if isinstance(v,ast.UnaryOp):assert isinstance(v.op,(ast.USub,ast.UAdd));p=visit(v.operand);return a.neg(p)if isinstance(v.op,ast.USub)else p
  assert isinstance(v,ast.BinOp)
  if isinstance(v.op,ast.Pow):
   assert isinstance(v.right,ast.Constant)and isinstance(v.right.value,int)and 0<=v.right.value<=100;A=visit(v.left);out=a.O
   for repeat in range(v.right.value):out=a.mul(out,A)
   return out
  A,B=visit(v.left),visit(v.right)
  if isinstance(v.op,ast.Add):return a.add(A,B)
  if isinstance(v.op,ast.Sub):return a.sub(A,B)
  if isinstance(v.op,ast.Mult):return a.mul(A,B)
  assert isinstance(v.op,ast.Div);return a.mul(A,a.inv(B))
 return visit(ast.parse(text.replace('^','**'),mode='eval').body)

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));data=archive(INPUT);assert [(r['u_scale'],r['alpha_square'])for r in data['closed_records']]==[('1',3),('1/3',3),('1/2',-2)];fresh,scales,stats=fresh_sources();assert len(data['source_polynomial_texts'])==15;g=Generic();I=list(map(lambda t:parse(g,t),data['source_polynomial_texts']));J=list(map(lambda t:parse(g,t),fresh));assert I==J,'ALL15_FRESH_NECESSARY_SOURCE_POLYNOMIALS';weights=[parse(g,t)for t in data['generic_weights']];assert len(weights)==15;total=g.Z;D=g.o
 for W,P in zip(weights,I):
  assert all(int(d)<=0 for j,d in enumerate(W[1].degrees())if j!=1);g.unit(W[1]);D=g.pmul(D,W[1]//D.gcd(W[1]));total=g.add(total,g.mul(W,P))
 assert total==g.O,'ALL_GENERIC_N_U_C_S_V_COEFFICIENTS';factors=g.unit(D);generic={'actual_positive_weights':list(map(g.encode,weights)),'actual_common_u_denominator':g.encode(g.poly(D)),'actual_denominator_unit_factorization_including_two_closed_u_factors':factors,'all_coefficients_exact':True,'native_products':g.products,'native_max_degrees':g.maxdegrees,'native_max_coefficient_bits':g.maxbits};print('PASS_A0_K0_CUNIT_GENERIC_NATIVE_UNIT_IDENTITY',g.products,g.maxdegrees,g.maxbits,flush=True);closed=[]
 for rec in data['closed_records']:
  signal.alarm(120);a=Quadratic(rec['u_scale'],rec['alpha_square']);sources=[parse(a,t)for t in data['source_polynomial_texts']];WW=[parse(a,t)for t in rec['weights']];assert len(WW)==15;total=a.Z
  for W,P in zip(WW,sources):total=a.add(total,a.mul(W,P))
  assert total==a.O,('ALL_CLOSED_QUADRATIC_N_C_S_V_ALPHA_COEFFICIENTS',rec['tag']);closed.append({'tag':rec['tag'],'u_scale':rec['u_scale'],'coefficient_field':'QQ(alpha),alpha2='+str(rec['alpha_square'])+',ALL embeddings','actual_positive_weights':list(map(a.encode,WW)),'all_coefficients_exact':True,'native_polynomial_products':a.products,'native_coefficient_inverse_scalar_products':a.scalar_products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits});print('PASS_A0_K0_CUNIT_CLOSED_NATIVE_UNIT_IDENTITY',rec['tag'],a.products,a.maxdegrees,a.maxbits,flush=True)
 signal.alarm(0);assert time.monotonic()-st<600;out={'status':'ALL_CLOSED_A_ZERO_KAPPA_ZERO_C_TIMES_U_MINUS_C_UNIT_ORIGINAL_AS_EXCLUSION_BY_FOUR_NATIVE_POSITIVE_IDENTITIES','fresh_source_unit_normalizations':scales,'fresh_source_stats':stats,'actual_generic_positive_unit_identity':generic,'actual_three_closed_quadratic_positive_unit_identities':closed,'generic_u_denominators_have_no_nonworking_factors_other_than_u2_minus3_and_3u2_minus1_and_2u2_plus1':True,'all_four_identities_and_fresh_source_bindings_native_char0_exact':True,'seconds':time.monotonic()-st};(ROOT/'work/A_zero_k_zero_C_unit_positive_support_replay.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALL_CLOSED_A0_K0_CUNIT_NATIVE_EXCLUSION',out['seconds'],flush=True);return out
if __name__=='__main__':run()
