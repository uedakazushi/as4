from pathlib import Path
import json,time,sys,itertools,sympy as s
from flint import nmod_mat,fmpq
from sympy.polys.modulargcd import _integer_rational_reconstruction
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2861_adapted_zero_chart_kernel.json').read_text());N0=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);N0=N0.extract(range(66),list(range(7))+[8,9,10]);T=s.eye(10);T[2,1]=xi/2;T[2,4]=xi/2;assert T.det()==1;N=(N0*T).applyfunc(s.cancel);assert all(s.degree(c,xi)<=1 for c in N if c);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();P=nn['SS'];ss=[(ix,p)for ix,p in nn['sources']if ix[:6]==tuple(range(6))];assert len(ss)==15;basis=[(a,n-a)for n in range(3)for a in range(n+1)];sources=[];descriptors=[]
for ix,p in ss:
 for k in range(10):
  for a,b in basis:sources.append(p*g[k]*g[-2]**a*g[-1]**b);descriptors.append([list(ix),k,a,b])
targets=[(k,power,g[-1]**power*P*g[k]**2)for k in[1,4]for power in range(3)];mons=sorted(set(m for p in sources+[p for k,power,p in targets]for m in p.to_dict()));where={m:j for j,m in enumerate(mons)};prime=1000000007;unknowns=len(sources);A=nmod_mat(len(mons),unknowns+len(targets),prime);inverse={}
def residue(c):
 den=int(c.denominator)
 if den not in inverse:inverse[den]=pow(den,-1,prime)
 return int(c.numerator)*inverse[den]%prime
for j,p in enumerate(sources):
 for m,c in p.to_dict().items():A[where[m],j]=residue(c)
for j,(k,power,p)in enumerate(targets):
 for m,c in p.to_dict().items():A[where[m],unknowns+j]=residue(c)
print('DIRECT_GLOBAL_POLYNOMIAL_COEFFICIENT_SYSTEM',A.nrows(),A.ncols(),time.monotonic()-start,flush=True);RR,rk=A.rref();piv=[];j=0
for i in range(rk):
 while not RR[i,j]:j+=1
 piv.append(j);j+=1
r0=sum(j<unknowns for j in piv);results=[]
for index,(k,power,target)in enumerate(targets):
 consistent=all(not RR[i,unknowns+index]for i in range(r0,rk));record={'target_defect':k,'eta_power':power,'GF_direct_global_system_consistent':consistent};print('GLOBAL_SQUARE_IDENTITY_SYSTEM_RESULT',k,power,consistent,time.monotonic()-start,flush=True)
 if consistent:
  coeff=[s.QQ.zero]*unknowns
  for i,j in enumerate(piv[:r0]):coeff[j]=_integer_rational_reconstruction(int(RR[i,unknowns+index]),prime,s.ZZ)
  ok=all(c is not None for c in coeff);record['rational_reconstruction_succeeded']=ok
  if ok:
   answer=ctx.constant(0);witness=[]
   for j,c in enumerate(coeff):
    if c:c=fmpq(str(c));answer+=c*sources[j];witness.append([j,str(c)])
   equal=answer==target;record.update({'global_QQ_identity':equal,'witness':witness,'nonzero_coefficients':len(witness),'difference_terms':len(answer-target)});print('GLOBAL_QQ_SQUARE_IDENTITY',k,power,equal,len(witness),len(answer-target),time.monotonic()-start,flush=True)
 results.append(record)
out={'status':'DIRECT_GLOBAL_POLYNOMIAL_SQUARE_IDENTITIES_DISCOVERY','assumption':'proved global L7=0','compact_change':[[str(c)for c in row]for row in T.tolist()],'source_descriptors':descriptors,'source_parameter_degree_bound':2,'GF_prime':prime,'matrix_shape':[A.nrows(),A.ncols()],'GF_source_rank':r0,'GF_augmented_rank':rk,'results':results,'seconds':time.monotonic()-start};Path('work/2877_global_L1_L4_polynomial_identities.json').write_text(json.dumps(out,indent=2)+'\n')
