from pathlib import Path
import json,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();base=json.load(open('work/6075_resonant_double_curve_model.json'));frame=json.load(open('work/6106_global_five_frame_field_membership.json'))
old=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k',));new=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(4))+('k',));pc=fmpq_mpoly_ctx.get(('k',));K=new.gen(4);Z=new.gens()[:4];zero=new.constant(0);kap=pc.gen(0)
def embed(p):return new.from_dict({(0,)*4+tuple(map(int,e)):c for e,c in p.to_dict().items()})
images=[sum((embed(fmpq_mpoly(t,pc))*z for t,z in zip(row,Z)),zero)for row in frame['global_four_kernel_matrix']]
for row in frame['primitive_five_linear_rows']:assert not sum((embed(fmpq_mpoly(t,pc))*p for t,p in zip(row,images)),zero)
S=kap*(kap*kap-1)*(kap*kap+1)*(kap+2)*(2*kap+1)
def fullcontent(p):
 groups={}
 for ex,c in p.to_dict().items():groups.setdefault(tuple(map(int,ex[:4])),{})[(int(ex[4]),)]=c
 g=pc.constant(0)
 for dd in groups.values():g=g.gcd(pc.from_dict(dd))
 return g
def constantprimitive(p):
 if not p:return p
 clear=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=clear;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/g
Praw=fmpq_mpoly(base['P'],old).compose(*(images+[K]));assert Praw;Pcontent=fullcontent(Praw);P=constantprimitive(Praw//embed(Pcontent));U=S*Pcontent
removed=[]
def restrict(text):
 p=fmpq_mpoly(text,old).compose(*(images+[K]))
 if not p:removed.append({'content':'0','removed_unit':'1','retained_nonunit_content':'0'});return p
 g=fullcontent(p);unit=pc.constant(1);remaining=g
 while True:
  h=remaining.gcd(U)
  if h.total_degree()==0:break
  unit*=h;remaining//=h
 removed.append({'content':str(g),'removed_unit':str(unit),'retained_nonunit_content':str(remaining)})
 return constantprimitive(p//embed(unit))
Q=[restrict(t)for t in base['quadrics']];Phi=[restrict(t)for t in base['original_Pf33']]
oldfour=json.load(open('work/6086_resonant_curve_four_space.json'));oldlin=json.load(open('work/6087_native_further_linear_memberships.json'))['linear_forms'];free=oldfour['free_w_indices']
proposed=[constantprimitive(fmpq_mpoly(t,new).compose(*([images[j]for j in free]+[K])))for t in oldlin]
report={'status':'EXACT_GLOBAL_FOUR_KERNEL_PULLBACK_UNIT_TRACKED_NOT_CLOSED_NECESSITY_PROOF','embedding_w9':list(map(str,images)),'quadrics':list(map(str,Q)),'Pf33':list(map(str,Phi)),'P':str(P),'original_P_pullback_content':str(Pcontent),'S':str(S),'allowed_units':str(U),'source_content_removals':removed,'candidate_further_linear_forms':list(map(str,proposed)),'scope':'Global four kernel at every closed k; conditional on NEW closed5L necessities. Source polynomial contents removed only if supported in S or Pcontent. Pcontent=0 forces originalP=0 on global fourspace, so noPunitcandidate atsuchfibres once5L necessary. Additional2linears currently generic proposals, no closed necessity claimed.','seconds':time.monotonic()-start}
Path('work/6110_global_four_space.json').write_text(json.dumps(report,indent=2)+'\n')
print(report['status'],'Qterms',list(map(len,Q)),'Pfmax',max(map(len,Phi)),'Pterms',len(P),'Pcontent',Pcontent,'seconds',report['seconds'],flush=True)
print('NONUNIT_SOURCE_CONTENTS',[(i,r['retained_nonunit_content'])for i,r in enumerate(removed)if r['retained_nonunit_content']not in ['0','1']],flush=True)
