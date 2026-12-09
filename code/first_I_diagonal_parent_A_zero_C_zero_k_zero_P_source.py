"""Actual four-source C and principal Pf on A=C=k=0; no Q splitting."""
import functools,itertools,json,math,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();z,o=a.Z,a.O;n,u,CC,kk=a.C.gens();x=json.load(open(ROOT/'work/parent_A_zero_C_zero_k_zero_four_source.json'));assert x['rank']==8 and not x['remaining_nonzero_rows'];Cb=[[[a.decode(c)for c in row]for row in cb]for cb in x['actual_original_C_basis']];N=[[a.decode(c)for c in row]for row in x['actual_kernel_basis']];columns=[];scales=[]
 for q in range(4):
  co=[a.total(a.mul(Cb[h][i][j],N[h][q])for h in range(12))for i,j in itertools.product(range(12),repeat=2)];D=a.o
  for p,d in co:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);pp=[a.pmul(p,D//d)for p,d in co];G=a.z
  for p in pp:G=G.gcd(p)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  pp=[p//U for p in pp];s=a.norm(U,D);a.unit(s[0]);a.unit(s[1]);columns.append(pp);scales.append(s)
  for p,c in zip(pp,co):assert a.mul(a.poly(p),s)==c
 ctx=fmpq_mpoly_ctx.get(('n','u','z0','z1','z2','z3'));CZ=ctx.constant(0);CO=ctx.constant(1);products=0;maxdegrees=[0]*6;maxbits=0
 def bound(p):
  nonlocal maxbits
  assert len(p.to_dict())<=100000
  for i,d in enumerate(p.degrees()):maxdegrees[i]=max(maxdegrees[i],int(d));assert d<=100
  for q in p.to_dict().values():maxbits=max(maxbits,abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length());assert maxbits<=40000
  return p
 def mul(A,B):
  nonlocal products
  products+=1;assert products<=1000000;return bound(A*B)
 C=[]
 for i in range(12):
  row=[]
  for j in range(12):
   pp=CZ
   for q in range(4):
    for m,v in columns[q][12*i+j].to_dict().items():assert m[2:]==(0,0);at=(m[0],m[1])+tuple(int(h==q)for h in range(4));pp+=ctx.from_dict({at:v})
   row.append(pp)
  C.append(row)
 @functools.lru_cache(None)
 def pf(ids):
  if not ids:return CO
  ans=CZ
  for j in range(1,len(ids)):
   term=mul(C[ids[0]][ids[j]],pf(ids[1:j]+ids[j+1:]));ans+=term if j%2 else-term
  return bound(ans)
 P=pf(tuple(range(6)));groups={}
 for m,v in P.to_dict().items():groups.setdefault(m[2:],{});groups[m[2:]][(m[0],m[1],0,0)]=v
 G=a.z
 for row in groups.values():G=G.gcd(a.C.from_dict(row))
 print('C0_K0_PRINCIPAL_P_CONTENT',str(G.factor()),'phase_terms',len(groups),flush=True)
 def ep(poly):
  groups={}
  for m,v in poly.to_dict().items():groups.setdefault(m[2:],[]);groups[m[2:]].append([int(m[0]),int(m[1]),str(v)])
  return[[list(map(int,m)),sorted(row)]for m,row in sorted(groups.items())]
 pfrows=[ep(pf(tuple(range(6))+(i,j)))for i,j in itertools.combinations(range(6,12),2)]
 out={'actual_Pf15':pfrows,'status':'ACTUAL_C0_K0_FOUR_SOURCE_AND_PRINCIPAL_P','actual_polynomial_C_columns':[[a.encode(a.poly(p))for p in row]for row in columns],'actual_column_unit_scales':list(map(a.encode,scales)),'actual_mainP':ep(P),'actual_mainP_parameter_content':a.encode(a.poly(G)),'native_source_products':a.products,'native_pf_products':products,'native_pf_max_degrees':maxdegrees,'native_pf_max_coefficient_bits':maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/parent_A_zero_C_zero_k_zero_P_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C0_K0_ACTUAL_P_SOURCE',a.products,products,maxdegrees,maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
