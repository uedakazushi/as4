from pathlib import Path
import json,gzip,pickle,sys,time,math
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq,nmod_mat,fmpq_mat
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');g=ctx.gens();L,z0,z1,decode=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary');allrows=[]
with gzip.open('work/3189_conditional5_degree4_unit_residual.binary.gz','rb')as st:
 parent=pickle.load(st)
 for i in range(parent['selected_count']+parent['target_count']):p,x,e,loc=pickle.load(st);allrows.append(L(codec.unpack_polynomial(p,ctx),x,e,loc))
 assert pickle.load(st)['complete']
active=parent['active_source_indices'];rr=[allrows[i]for i in active];tt=allrows[parent['selected_count']:];xmin=min(r.x for r in rr+tt);emin=min(r.e for r in rr+tt);lmin=tuple(min(r.loc[k]for r in rr+tt)for k in range(3));factors=[g[-2]**2-4*g[-1],g[-1]-g[-2]+1,9*g[-1]-2*g[-2]**2-g[-2]+1]
unit_records=[]
def clear(r):
 p=r.p;removed=[]
 for factor in [g[-2],g[-1],*factors]:
  k=0
  while p.total_degree()>0:
   q,rem=divmod(p,factor)
   if rem:break
   p=q;k+=1
  removed.append(k)
 lc=p.leading_coefficient();p=p/lc;u=L(ctx.constant(lc),r.x+removed[0],r.e+removed[1],tuple(a+b for a,b in zip(r.loc,removed[2:])))
 assert u.unit()and not(r-u*L(p));unit_records.append(u.encode());return p
sources=[clear(r)for r in rr];targets=[clear(r)for r in tt];units=[ctx.constant(1),g[-2],g[-1],*factors,g[-2]*g[-1]*factors[0]*factors[1]*factors[2]];units += [factors[0]**2,factors[1]**2,factors[2]**2,factors[0]*factors[1],factors[0]*factors[2],factors[1]*factors[2],factors[0]*factors[1]*factors[2],factors[0]**2*factors[1]*factors[2],factors[0]*factors[1]**2*factors[2],factors[0]*factors[1]*factors[2]**2];assert all(L(u).unit()for u in units);rhs=[p*u for p in targets for u in units];rhsdesc=[(j,k)for j in range(2)for k in range(len(units))];prime=1000000007;inverses={};reports=[]
def mod(c):
 den=int(c.denominator)
 if den not in inverses:inverses[den]=pow(den,-1,prime)
 return int(c.numerator)*inverses[den]%prime
for degree in range(4):
 mons=[(a,total-a)for total in range(degree+1)for a in range(total+1)];polys=[p*g[-2]**a*g[-1]**b for p in sources for a,b in mons];dd=[p.to_dict()for p in polys];bb=[p.to_dict()for p in rhs];mm=sorted(set(m for d in dd+bb for m in d));where={m:i for i,m in enumerate(mm)};A=nmod_mat(len(mm),len(dd),prime);B=nmod_mat(len(mm),len(bb),prime)
 for j,d in enumerate(dd):
  for m,c in d.items():A[where[m],j]=mod(c)
 for j,d in enumerate(bb):
  for m,c in d.items():B[where[m],j]=mod(c)
 R,rank=A.rref();pc=[];j=0
 for i in range(rank):
  while not R[i,j]:j+=1
  pc.append(j);j+=1
 T,r2=A.transpose().rref();assert r2==rank;pr=[];j=0
 for i in range(rank):
  while not T[i,j]:j+=1
  pr.append(j);j+=1
 M=nmod_mat([[A[i,j]for j in pc]for i in pr],prime);NB=nmod_mat([[B[i,j]for j in range(len(bb))]for i in pr],prime);NX=M.solve(NB);S=nmod_mat([[A[i,j]for j in pc]for i in range(len(mm))],prime);answer=S*NX;hits=[j for j in range(len(bb))if all(answer[i,j]==B[i,j]for i in range(len(mm)))];print('COND5_LOW_DEGREE_GF_COEFFICIENT_FIT',degree,'shape',len(mm),len(dd),'rank',rank,'hits',[rhsdesc[j]for j in hits],time.monotonic()-start,flush=True);rec={'degree':degree,'shape':[len(mm),len(dd)],'rank':rank,'GF_candidate_rhs':[rhsdesc[j]for j in hits],'QQ_verified_identities':[]}
 if hits:
  AA=fmpq_mat([[dd[j].get(mm[i],fmpq(0))for j in pc]for i in pr]);BB=fmpq_mat([[bb[j].get(mm[i],fmpq(0))for j in hits]for i in pr]);X=AA.solve(BB,algorithm='dixon');assert AA*X==BB
  for col,j in enumerate(hits):
   result=sum((polys[k]*X[i,col]for i,k in enumerate(pc)if X[i,col]),ctx.constant(0))
   if result!=rhs[j]:continue
   weights=[ctx.constant(0)for p in sources]
   for i,k in enumerate(pc):
    if X[i,col]:si,mi=divmod(k,len(mons));a,b=mons[mi];weights[si]+=ctx.constant(X[i,col])*g[-2]**a*g[-1]**b
   assert sum((p*ww for p,ww in zip(sources,weights)),ctx.constant(0))==rhs[j];rec['QQ_verified_identities'].append({'target':rhsdesc[j][0],'target_unit':str(units[rhsdesc[j][1]]),'weights':[str(ww)for ww in weights]});print('COND5_NATIVE_QQ_LOW_DEGREE_TARGET_IDENTITY_PASS',rhsdesc[j],degree,time.monotonic()-start,flush=True)
 reports.append(rec);Path('work/3196_conditional5_low_degree_target_lifts.json').write_text(json.dumps({'status':'EXACT_QQ_LOW_DEGREE_CONDITIONAL5_TARGET_LIFT_SEARCH','active_source_indices':active,'source_and_target_unit_factors':unit_records,'independent_Runit_numerator_normalization':True,'common_shift':[xmin,emin,list(lmin)],'source_polynomials':[str(p)for p in sources],'target_polynomials':[str(p)for p in targets],'reports':reports,'seconds':time.monotonic()-start},indent=2,default=int)+'\n')
 if {r['target']for report in reports for r in report['QQ_verified_identities']}=={0,1}:break
