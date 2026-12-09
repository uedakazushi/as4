from pathlib import Path
import json,gzip,pickle,sys,time
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,nmod_mat
from importlib import import_module
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');codec=import_module('2977_native_polynomial_binary');rows=[]
with gzip.open('work/3140_small594_native_projection.binary.gz','rb')as st:
 h=pickle.load(st)
 for i in range(h['source_count']+h['target_count']):p,x,e,loc=pickle.load(st);rows.append(codec.unpack_polynomial(p,ctx))
 assert pickle.load(st)['complete']
assert h['projection_complete'];prime=1000000007;ds=[p.to_dict()for p in rows];inverses={};out=[]
for X,Y in [(3,5),(4,7),(2,3),(5,2),(1,3),(-1,2)]:
 assert X*Y*(X*X-4*Y)*(Y-X+1)*(9*Y-2*X*X-X+1)%prime
 vals=[];xp={i:pow(X,i,prime)for i in range(60)};yp={i:pow(Y,i,prime)for i in range(60)}
 for dd in ds:
  d={}
  for m,c in dd.items():
   den=int(c.denominator)
   if den not in inverses:inverses[den]=pow(den,-1,prime)
   cp=tuple(map(int,m[:12]));z=int(c.numerator)*inverses[den]*xp[int(m[-2])]*yp[int(m[-1])];d[cp]=(d.get(cp,0)+z)%prime
  vals.append({m:c for m,c in d.items()if c})
 mons=sorted(set(m for dd in vals for m in dd));where={m:i for i,m in enumerate(mons)};A=nmod_mat(len(mons),len(vals),prime)
 for j,dd in enumerate(vals):
  for m,c in dd.items():A[where[m],j]=c
 R,rank=A.rref();pc=[];j=0
 for i in range(rank):
  while not R[i,j]:j+=1
  pc.append(j);j+=1
 n=h['source_count'];rec={'point':[X,Y],'residual_source_rank':sum(j<n for j in pc),'full_source_rank':594+sum(j<n for j in pc),'target_membership':[n+j not in pc for j in range(10)]};out.append(rec);print(rec,flush=True)
Path('work/3143_small594_multi_point_rank.json').write_text(json.dumps({'status':'MULTI_GF_POINT_DIAGNOSTIC_NOT_QQ_OR_CLOSED_PROOF','prime':prime,'results':out,'seconds':time.monotonic()-start},indent=2)+'\n');print('MULTI_GF_POINT_DIAGNOSTIC_DONE',time.monotonic()-start,flush=True)
