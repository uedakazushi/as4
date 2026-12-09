from pathlib import Path
import json,itertools,time,sys,math
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
sys.path.insert(0,'code');from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();d=json.load(open('work/5966_eight_one_flag_pencil.json'));ks,ts,us=S.symbols('k tau u');F=GaussianMultivariateFunctionField(ks,ts,us);fc=F.context;k,tau,u=fc.gens();z,o=F.zero,F.one;Epoly=[[fmpq_mpoly(p,fc)for p in row]for row in d['matrix_E6x8']];E=[[GaussianMultivariateFraction(F,p,fc.constant(0),fc.constant(1),False)for p in row]for row in Epoly]
def ff(p):return GaussianMultivariateFraction(F,p,fc.constant(0),fc.constant(1),False)
def ev(x):
 prime=1009
 def pp(p):return sum(int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(8,int(a),prime)*pow(9,int(b),prime)*pow(2,int(cu),prime)for(a,b,cu),c in p.to_dict().items())%prime
 return pp(x.real)*pow(pp(x.den),-1,prime)%prime
R,rank=nmod_mat([[ev(c)for c in row]for row in E],1009).rref();assert rank==6;pv=[next(j for j in range(8)if R[i,j])for i in range(6)];free=[j for j in range(8)if j not in pv];orig=[row[:]for row in E]
for i,col in enumerate(pv):
 hit=next(h for h in range(i,6)if E[h][col]);E[i],E[hit]=E[hit],E[i];dd=E[i][col];E[i]=[a/dd for a in E[i]]
 for h in range(6):
  if i!=h and E[h][col]:cc=E[h][col];E[h]=[a-cc*b for a,b in zip(E[h],E[i])]
 print('EIGHT_RATIO_FIELD_RREF',i,'SEC',time.monotonic()-st,flush=True)
XX=[[z,z]for j in range(8)]
for q,j in enumerate(free):XX[j][q]=o
for i,j in enumerate(pv):XX[j]=[-E[i][free[0]],-E[i][free[1]]]
assert all(not sum((row[j]*XX[j][q]for j in range(8)),z)for row in orig for q in range(2));columns=[];removed=[]
for q in range(2):
 D=fc.constant(1)
 for row in XX:D=D//D.gcd(row[q].den)*row[q].den
 col=[row[q].real*(D//row[q].den)for row in XX];g=fc.constant(0)
 for p in col:g=g.gcd(p)
 assert g;col=[p//g for p in col];columns.append(col);removed.append(str(D));print('KERNEL_COLUMN_DEGREES_U',q,[max((int(ex[2])for ex in p.monoms()),default=-1)for p in col],'SEC',time.monotonic()-st,flush=True)
wc=fmpq_mpoly_ctx.get(('a','b','k','tau','u'));a,b,wk,wt,wu=wc.gens();wz=wc.constant(0)
def emb(p):return wc.from_dict({(0,0)+ex:c for ex,c in p.to_dict().items()})
X=[emb(columns[0][j])*a+emb(columns[1][j])*b for j in range(8)];old=fmpq_mpoly_ctx.get(('m0','m1')+tuple('s'+str(i)for i in range(6))+('k','tau'));sub=X+[wk,wt];contents=[]
def primitive(p):
 if not p:return p
 groups={}
 for ex,c in p.to_dict().items():groups.setdefault(ex[:2],{})[ex[2:]]=c
 g=fc.constant(0)
 for dd in groups.values():g=g.gcd(fc.from_dict(dd))
 contents.append(str(g))
 if g:p//=emb(g)
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;gg=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/gg
P=primitive(fmpq_mpoly(d['adapted_P'],old).compose(*sub));assert P;print('EIGHT_KERNEL_BINARY_P_TERMS',len(P),'SEC',time.monotonic()-st,flush=True)
def coeffs(p,degree):return[ff(fc.from_dict({ex[2:]:c for ex,c in p.to_dict().items()if ex[:2]==(j,degree-j)}))for j in range(degree+1)]
def trim(q):
 q=q[:]
 while q and not q[-1]:q.pop()
 return q
all_den=[]
def rem(q,r):
 q=trim(q);r=trim(r);assert r
 while len(q)>=len(r):
  c=q[-1]/r[-1];all_den.append(c.den);j=len(q)-len(r)
  for i in range(len(r)):q[i+j]-=c*r[i]
  q=trim(q)
 return q

def gcdpoly(q,r):
 q,r=trim(q),trim(r)
 while r:q,r=r,rem(q,r)
 if q:q=[c/q[-1]for c in q]
 return q

def multiply(q,r):
 out=[z]*(len(q)+len(r)-1)
 for i,c in enumerate(q):
  for j,d in enumerate(r):out[i+j]+=c*d
 return trim(out)
PP=coeffs(P,3);P2=multiply(PP,PP);g=[];quadrecords=[];infinity=True;passed=False
for index,text in enumerate(d['adapted_quadrics']):
 q=primitive(fmpq_mpoly(text,old).compose(*sub))
 if not q:continue
 qc=coeffs(q,2);infinity=infinity and not qc[2];g=gcdpoly(g,qc);quadrecords.append({'Q_index':index,'binary_quadric':str(q),'gcd_degree':len(g)-1});print('BINARY_QUAD_GCD',index,len(g)-1,'SEC',time.monotonic()-st,flush=True)
 if g and not rem(P2,g)and(not infinity or not PP[3]):passed=True;break
assert passed
# Inspect kernel basis degeneration and the actual row-rank locus separately.
wedge_gcd=fc.constant(0)
for i,j in itertools.combinations(range(8),2):wedge_gcd=wedge_gcd.gcd(columns[0][i]*columns[1][j]-columns[0][j]*columns[1][i])
cache={}
def determinant(ri,ci):
 key=tuple(ri),tuple(ci)
 if key in cache:return cache[key]
 if not ri:return fc.constant(1)
 p=sum(((-1 if j%2 else 1)*Epoly[ri[0]][col]*determinant(ri[1:],ci[:j]+ci[j+1:])for j,col in enumerate(ci)),fc.constant(0));cache[key]=p;return p
minor_gcd=fc.constant(0);used=[]
for cols in itertools.combinations(range(8),6):
 if 0 not in cols and 1 not in cols:continue
 p=determinant(list(range(6)),list(cols));minor_gcd=minor_gcd.gcd(p);used.append(list(cols))
 if minor_gcd and all(ex[2]==0 for ex in minor_gcd.monoms()):break
print('EIGHT_PENCIL_RANK_LOCUS_U_DEG',max((int(ex[2])for ex in minor_gcd.monoms()),default=-1),'BASIS_LOCUS_U_DEG',max((int(ex[2])for ex in wedge_gcd.monoms()),default=-1),'SEC',time.monotonic()-st,flush=True)
def enc(x):assert not x.imag;return{'n':str(x.real),'d':str(x.den)}
report={'status':'PASS_EIGHT_ONE_FLAG_GENERIC_RATIO_Q_IMPLIES_PZERO_NOT_ALL_RATIO_VALUES','field':'QQ(k,tau,u)','pivots':pv,'free':free,'kernel_polynomial_columns':[[str(p)for p in col]for col in columns],'kernel_cleared_denominators':removed,'kernel_basis_wedge_gcd':str(wedge_gcd),'row_rank_six_minor_gcd':str(minor_gcd),'minor_columns_used':used,'binary_P':str(P),'quadric_records':quadrecords,'final_binary_gcd':list(map(enc,g)),'P_square_divisible_by_binary_gcd':True,'binary_infinity_checked_generic_ratio':True,'normalization_contents':contents,'division_denominators':list(map(str,all_den)),'all_closed_ratio_values_handled':False,'u_infinity_handled':False,'seconds':time.monotonic()-st};Path('work/5967_eight_ratio_kernel_and_binary_gcd.json').write_text(json.dumps(report,indent=2)+'\n');print('EIGHT_GENERIC_RATIO_Q_IMPLIES_PZERO_PASS_STILL_BAD_RATIO_LOCUS_OPEN',time.monotonic()-st,flush=True)
