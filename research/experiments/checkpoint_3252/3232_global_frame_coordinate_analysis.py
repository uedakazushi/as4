from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');xi,eta=pc.gens();po=pc.constant(1);source=json.loads(Path('work/3231_exact_source83_coordinates.json').read_text());targets=[json.loads(Path('work/3200_target_'+str(j)+'_flat_identity.json').read_text())for j in range(5)]
def exact(a,b):q,r=divmod(a,b);assert not r;return q
Ds=[fmpq_mpoly(source['common_denominator_D'],pc)]+[fmpq_mpoly(t['common_denominator_D'],pc)for t in targets];D=po
for d in Ds:D=exact(D,D.gcd(d))*d;D=D/D.leading_coefficient()
A=[fmpq_mpoly(p,pc)*exact(D,Ds[0])for p in source['cleared_coordinates']];C=[[fmpq_mpoly(p,pc)*exact(D,d)for p in t['cleared_weights']]for t,d in zip(targets,Ds[1:])];H=fmpq_mpoly(targets[0]['nonunit_multiplier_H'],pc);H=H/H.leading_coefficient();unit=exact(D,H);allowed=[xi,eta,xi**2-4*eta,eta-xi+1,9*eta-2*xi**2-xi+1]
def strip(p):
 for F in allowed:
  while p.total_degree()>0:
   q,r=divmod(p,F)
   if r:break
   p=q
 return p/p.leading_coefficient()
assert strip(unit).total_degree()==0;info=[]
for i,p in enumerate(A):
 if not p:continue
 q=strip(p);info.append({'index':i,'degree':int(p.total_degree()),'primitive_nonunit_degree':int(q.total_degree()),'primitive_nonunit_terms':len(q),'primitive_nonunit_polynomial':str(q)})
info.sort(key=lambda r:(r['primitive_nonunit_degree'],r['primitive_nonunit_terms']));print('SOURCE83_COMMON_D_H',D.total_degree(),H.total_degree(),'minimumA',[(r['index'],r['primitive_nonunit_degree'],r['primitive_nonunit_terms'])for r in info[:12]],flush=True)
cross=[]
for k in [40,48]:
 okay=True
 for j,row in enumerate(C):
  for i,c in enumerate(row):
   rem=(A[k]*c-row[k]*A[i])%H
   if rem:okay=False;print('CROSS_DIVISION_FAILURE',k,j,i,flush=True);break
  if not okay:break
 cross.append({'index':k,'all_five_times_49_cross_minors_divisible_H':okay});print('EXACT_CROSS_MINOR_H_DIVISIBILITY',k,okay,time.monotonic()-start,flush=True)
report={'status':'NATIVE_QQ_SOURCE83_COORDINATE_STRUCTURE_AUDIT','common_D':str(D),'H':str(H),'D_over_H':str(unit),'common_A':[str(p)for p in A],'common_C':[[str(p)for p in row]for row in C],'primitive_coordinate_info':info,'cross_divisibility':cross,'seconds':time.monotonic()-start};Path('work/3232_global_frame_coordinate_analysis.json').write_text(json.dumps(report,indent=2)+'\n')
