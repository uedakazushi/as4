from pathlib import Path
import json,time,sys,sympy as s
from flint import nmod_mat,fmpq,fmpq_mat,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());cubics=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']];sources=[p for ix,p in nn['sources']]+[p*g[j]for p in cubics for j in range(12)];polys=[];descriptors=[]
for i,p in enumerate(sources):
 ep=int(min(m[-1]for m in p.to_dict()));p=p//g[-1]**ep;lc=p.leading_coefficient();p=p/lc
 for a,b in [(0,0),(1,0),(0,1)]:polys.append(p*g[-2]**a*g[-1]**b);descriptors.append([i,ep,str(lc),a,b])
target=nn['SS']*(g[4]-g[1]+(g[-2]-1)*g[9]-(g[-1]+g[-2])*g[11]);target_ep=int(min(m[-1]for m in target.to_dict()));target=target//g[-1]**target_ep
target_mons=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(3,0),(2,1),(1,2),(0,3)]
targets=[target*g[-2]**a*g[-1]**b for a,b in target_mons]
allp=polys+targets;dicts=[p.to_dict()for p in allp];mons=sorted(set(m for dd in dicts for m in dd));where={m:j for j,m in enumerate(mons)};prime=1000000007;A=nmod_mat(len(mons),len(allp),prime);inverse={}
for j,dd in enumerate(dicts):
 for m,c in dd.items():
  den=int(c.denominator)
  if den not in inverse:inverse[den]=pow(den,-1,prime)
  A[where[m],j]=int(c.numerator)*inverse[den]%prime
print('PARAMETER_TORSION_QQ_MATRIX',len(mons),len(allp),time.monotonic()-start,flush=True);RR,rank=A.rref();pivcols=[];j=0
for i in range(rank):
 while not RR[i,j]:j+=1
 pivcols.append(j);j+=1
free=[j for j in range(len(polys),len(allp))if j not in pivcols];print('PARAMETER_TORSION_RELATIONS',rank,free,time.monotonic()-start,flush=True)
if not free:
 Path('work/2911_parameter_torsion_linear_relation.json').write_text(json.dumps({'status':'NO_RELATION_IN_SELECTED_BOUNDED_ANSATZ','rank':rank,'shape':[len(mons),len(allp)],'seconds':time.monotonic()-start},indent=2)+'\n');sys.exit()
del RR
AT=A.transpose();del A;TT,r2=AT.rref();assert r2==rank;pivrows=[];j=0
for i in range(rank):
 while not TT[i,j]:j+=1
 pivrows.append(j);j+=1
del AT,TT
zero=fmpq(0);AA=fmpq_mat([[dicts[j].get(mons[i],zero)for j in pivcols]for i in pivrows]);BB=fmpq_mat([[dicts[j].get(mons[i],zero)for j in free]for i in pivrows]);X=AA.solve(BB,algorithm='dixon');assert AA*X==BB;out=[]
for k,j in enumerate(free):
 answer=sum((X[h,k]*allp[i]for h,i in enumerate(pivcols)if X[h,k]),ctx.constant(0));assert answer==allp[j]
 coeff={j:fmpq(1)}
 for h,i in enumerate(pivcols):
  if X[h,k]:coeff[i]=-X[h,k]
 factor=ctx.constant(0)
 for i,co in coeff.items():
  if i>=len(polys):a,b=target_mons[i-len(polys)];factor+=co*g[-2]**a*g[-1]**b
 assert factor;out.append({'parameter_factor':str(factor),'witness':[[int(i),str(co)]for i,co in coeff.items()]});print('EXACT_QQ_PARAMETER_FACTOR_NECESSITY',str(factor),time.monotonic()-start,flush=True)
Path('work/2911_parameter_torsion_linear_relation.json').write_text(json.dumps({'status':'EXACT_QQ_PARAMETER_FACTOR_TIMES_P_LINEAR_NECESSITIES','relations':out,'source_descriptors':descriptors,'target_eta_removed':target_ep,'target_parameter_monomials':target_mons,'rank':rank,'shape':[len(mons),len(allp)],'seconds':time.monotonic()-start},indent=2)+'\n')
