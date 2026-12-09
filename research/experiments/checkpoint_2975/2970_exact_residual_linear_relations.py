from pathlib import Path
import json,time,itertools
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat,fmpq_mat
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in range(12)]+['xi','eta']),ordering='lex');g=ctx.gens();data=json.loads(Path('work/2968_global_P_linear_targets.json').read_text());targets=data['targets'];forms=[fmpq_mpoly(rec['linear_form'],ctx)for rec in targets];decoded=[(fmpq_mpoly(rec['residual']['polynomial'],ctx),rec['residual']['xi_shift'],rec['residual']['eta_shift'])for rec in targets];xs=min(x for p,x,e in decoded if p);es=min(e for p,x,e in decoded if p);residual=[p*g[-2]**(x-xs)*g[-1]**(e-es)for p,x,e in decoded];all_relations=[];seen=set();stages=[]
for degree in range(3):
 powers=[(a,b)for total in range(degree+1)for a in range(total,-1,-1)for b in [total-a]];sources=[];descriptors=[];linear=[]
 for i,(r,L)in enumerate(zip(residual,forms)):
  for a,b in powers:sources.append(r*g[-2]**a*g[-1]**b);linear.append(L*g[-2]**a*g[-1]**b);descriptors.append([i,a,b])
 dicts=[p.to_dict()for p in sources];mons=sorted(set(m for dd in dicts for m in dd));where={m:i for i,m in enumerate(mons)};prime=1000000007;A=nmod_mat(len(mons),len(sources),prime);inverses={}
 for j,dd in enumerate(dicts):
  for m,c in dd.items():
   den=int(c.denominator)
   if den not in inverses:inverses[den]=pow(den,-1,prime)
   A[where[m],j]=int(c.numerator)*inverses[den]%prime
 print('RESIDUAL_PARAMETER_QQ_MATRIX',degree,len(mons),len(sources),time.monotonic()-start,flush=True);RR,rank=A.rref();pivcols=[];j=0
 for i in range(rank):
  while not RR[i,j]:j+=1
  pivcols.append(j);j+=1
 free=[j for j in range(len(sources))if j not in pivcols];del RR;AT=A.transpose();del A;TT,r2=AT.rref();assert r2==rank;pivrows=[];j=0
 for i in range(rank):
  while not TT[i,j]:j+=1
  pivrows.append(j);j+=1
 del AT,TT
 if free:
  zero=fmpq(0);AA=fmpq_mat([[dicts[j].get(mons[i],zero)for j in pivcols]for i in pivrows]);BB=fmpq_mat([[dicts[j].get(mons[i],zero)for j in free]for i in pivrows]);X=AA.solve(BB,algorithm='dixon');assert AA*X==BB
  for k,j in enumerate(free):
   coeff={j:fmpq(1)}
   for i,h in enumerate(pivcols):
    if X[i,k]:coeff[h]=-X[i,k]
   answer=sum((co*sources[h]for h,co in coeff.items()),ctx.constant(0));assert not answer
   L=sum((co*linear[h]for h,co in coeff.items()),ctx.constant(0));assert L;ex=int(min(m[-2]for m in L.to_dict()));ee=int(min(m[-1]for m in L.to_dict()));L=L//(g[-2]**ex*g[-1]**ee);lc=L.leading_coefficient();L=L/lc
   if str(L)in seen:continue
   seen.add(str(L));all_relations.append({'parameter_degree':degree,'witness_descriptors':descriptors,'witness':[[int(h),str(co)]for h,co in coeff.items()],'removed_xi_power':ex,'removed_eta_power':ee,'removed_rational_leading_coefficient':str(lc),'necessary_linear_form':str(L)});print('EXACT_GLOBAL_RESIDUAL_LINEAR_NECESSITY',len(all_relations),degree,str(L),time.monotonic()-start,flush=True)
 stages.append({'degree':degree,'shape':[len(mons),len(sources)],'exact_QQ_rank':rank,'kernel_count':len(free),'new_unique_linear_forms':len(all_relations)})
 Path('work/2970_exact_residual_linear_relations.json').write_text(json.dumps({'status':'EXACT_QQ_FULL_POLYNOMIAL_RESIDUAL_RELATIONS_AND_GLOBAL_LINEAR_NECESSITIES','scope':'Originalxi*eta*P*u11 nonzero; no parameterfactor beyondxi/eta inverted. Row basis necessities and exact residual relations imply each displayed linear form.','common_residual_xi_shift':xs,'common_residual_eta_shift':es,'target_defects':[r['defect']for r in targets],'stages':stages,'necessary_linear_forms':all_relations,'seconds':time.monotonic()-start},indent=2)+'\n')
