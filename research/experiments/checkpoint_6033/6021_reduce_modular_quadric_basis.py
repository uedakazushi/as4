from pathlib import Path
import json,time
from flint import nmod_mpoly_ctx,nmod_mpoly,nmod_mat
st=time.monotonic();prime=469762049;ctx=nmod_mpoly_ctx.get(('k','tau'),prime);k,tau=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);data=json.load(open('work/6018_quadric_double_kernel_GF_verified.json'));rows=[[nmod_mpoly(p,ctx)for p in row]for row in data['quadric_coefficient_columns']];history=[]

def leading(row):
 degree=max(int(p.degrees()[0])for p in row if p);position=max(i for i,p in enumerate(row)if p and int(p.degrees()[0])==degree);co=ctx.from_dict({(0,e[1]):c for e,c in row[position].to_dict().items()if e[0]==degree});assert co;return degree,position,co

def profile(row):return {'parameter_degrees':[max(int(p.degrees()[i])for p in row if p)for i in range(2)],'terms':sum(len(p)for p in row)}
iterations=0;status='IN_PROGRESS'
while True:
 leads=[leading(row)for row in rows];groups={}
 for j,(d,pos,co)in enumerate(leads):groups.setdefault(pos,[]).append(j)
 conflicts=[g for g in groups.values()if len(g)>1]
 if not conflicts:status='WEAK_POPOV_COMPLETE_GF_FUNCTION_FIELD_ONLY';break
 if time.monotonic()-st>60:status='TIMEGUARD_PARTIAL_GF_FIELD_BASIS_ONLY';break
 # Reduce a row of large degree by the least complex possible row sharing its lead.
 choices=[]
 for group in conflicts:
  for r in group:
   for s in group:
    if r!=s and leads[r][0]>=leads[s][0]:choices.append((leads[s][0],profile(rows[s])['parameter_degrees'][1],profile(rows[s])['terms'],-leads[r][0],r,s))
 *_,r,s=min(choices);dr,pos,cr=leads[r];ds,_,cs=leads[s];shift=k**(dr-ds);new=[cs*a-shift*cr*b for a,b in zip(rows[r],rows[s])];assert any(new),'field basis became dependent';g=zero
 for p in new:g=g.gcd(p)
 assert g;new=[p//g for p in new];ln=leading(new);assert ln[0]*45+ln[1]<dr*45+pos,('NONDECREASING_MEASURE',r,s,ln,leads[r]);rows[r]=new;iterations+=1
 if iterations%5==0:
  pr=[profile(row)for row in rows];terms=sum(x['terms']for x in pr);history.append({'iteration':iterations,'degrees':[x['parameter_degrees']for x in pr],'terms':terms,'seconds':time.monotonic()-st});print('POPOV_PROGRESS',iterations,'terms',terms,'degrees',history[-1]['degrees'],'seconds',history[-1]['seconds'],flush=True)
  if terms>250000:status='SIZEGUARD_PARTIAL_GF_FIELD_BASIS_ONLY';break
# Check every reduced vector still lies in the verified original quadric space.
N=[[nmod_mpoly(p,ctx)for p in row]for row in data['left_annihilator_columns']]
for l in N:
 for row in rows:assert not sum((a*b for a,b in zip(l,row)),zero)
assert nmod_mat([[int(p(8,9))for p in row]for row in rows],prime).rank()==15
report={'status':status,'prime':prime,'iterations':iterations,'all45_component_annihilator_products_checked':450,'rank_at_8_9':15,'profiles':[profile(row)for row in rows],'quadric_coefficient_columns':[[str(p)for p in row]for row in rows],'history':history,'seconds':time.monotonic()-st};Path('work/6021_reduced_modular_quadric_basis.json').write_text(json.dumps(report,indent=2)+'\n');print(status,'iterations',iterations,'profiles',report['profiles'],'seconds',report['seconds'],flush=True)
