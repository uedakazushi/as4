from pathlib import Path
import json,time,sys,itertools,sympy as s
from flint import nmod_mat,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta,t,rho=s.symbols('xi eta t rho',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();prime=1009;xx,ee=3,5

def degree_mons(n,degree):
 out=[]
 for ix in itertools.combinations_with_replacement(range(n),degree):
  m=[0]*12
  for j in ix:m[j]+=1
  out.append(tuple(m))
 return out
zero_mons=degree_mons(11,5);quartics=degree_mons(12,4);positive=[]
for m in quartics:mm=list(m);mm[11]+=1;positive.append(tuple(mm))
mons=zero_mons+positive;where={m:k for k,m in enumerate(mons)};qwhere={m:k for k,m in enumerate(quartics)};inverse={}
def ev(poly):
 out={}
 for m,c in poly.to_dict().items():
  den=int(c.denominator)
  if den not in inverse:inverse[den]=pow(den,-1,prime)
  co=int(c.numerator)*inverse[den]*pow(xx,m[-2],prime)*pow(ee,m[-1],prime)%prime;k=m[:12];out[k]=(out.get(k,0)+co)%prime
 return {m:co for m,co in out.items()if co}
A=nmod_mat(495*12,len(mons),prime)
for h,(ix,p)in enumerate(nn['sources']):
 vv=ev(p)
 for j in range(12):
  for m,c in vv.items():mm=list(m);mm[j]+=1;A[h*12+j,where[tuple(mm)]]=c
print('DEGREE5_POINT_MACAULAY_READY',A.nrows(),A.ncols(),time.monotonic()-start,flush=True);E,rank=A.rref();del A;piv=[];j=0
for i in range(rank):
 while not E[i,j]:j+=1
 piv.append(j);j+=1
zero_rank=sum(j<len(zero_mons)for j in piv);positive_rank=rank-zero_rank;print('DEGREE5_POINT_SATURATION_RANKS',rank,zero_rank,positive_rank,time.monotonic()-start,flush=True);B=nmod_mat([[int(E[i,len(zero_mons)+j])for j in range(len(quartics))]for i in range(zero_rank,rank)],prime);bpiv=[j-len(zero_mons)for j in piv[zero_rank:]];del E
model=json.loads(Path('work/2887_reduced_B_model.json').read_text());P=ev(nn['SS']);targets=[];labels=[]
for j in range(12):
 if j in[0,9,11]:continue
 expr=s.expand(s.sympify(model['coordinates'][j],locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t));a=s.diff(expr,t).subs({xi:xx,eta:ee});b=expr.subs({t:0,xi:xx,eta:ee});a=int(a.p)*pow(int(a.q),-1,prime)%prime;b=int(b.p)*pow(int(b.q),-1,prime)%prime;row=[0]*len(quartics)
 for m,co in P.items():
  for k,value in[(j,1),(9,-a),(11,-b)]:mm=list(m);mm[k]+=1;col=qwhere[tuple(mm)];row[col]=(row[col]+co*value)%prime
 targets.append(row);labels.append(j)
T=nmod_mat(targets,prime);coeff=nmod_mat([[int(T[i,j])for j in bpiv]for i in range(len(targets))],prime);res=T-coeff*B;results=[]
for i,label in enumerate(labels):
 nnz=sum(bool(res[i,j])for j in range(res.ncols()));results.append({'B_defect':label,'S_P_linear_in_original_degree5_span':nnz==0,'residual_terms':nnz});print('DEGREE5_POINT_LINEAR_TARGET',label,nnz==0,nnz,time.monotonic()-start,flush=True)
Path('work/2922_point_degree5_S_saturation.json').write_text(json.dumps({'status':'POINT_GF_DEGREE5_S_SATURATION_ONLY','point':[xx,ee],'prime':prime,'full_degree5_rank':rank,'zeroS_degree5_rank':zero_rank,'S_divided_quartic_rank':positive_rank,'previous_Pf_plus_cubic_times_variable_rank':633,'missing_quartic_dimension':positive_rank-633,'target_results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
