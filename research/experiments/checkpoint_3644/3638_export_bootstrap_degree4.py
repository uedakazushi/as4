from pathlib import Path
import json,pickle,struct,hashlib,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();p=1048573;ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'),ordering='lex');g=ctx.gens();cache=pickle.load(open('work/3592_exact_QQ_raw_Pf_cache.pickle','rb'));ip=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');assert cache['input_sha256']==hashlib.sha256(ip.read_bytes()).hexdigest();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));Q=[fmpq_mpoly(q,ctx)for q in D['known_six_quadrics']+[a['quadric']for a in D['records']]+[D['reflected_quadric']]]
def group(q):
 dd={}
 for m,c in q.to_dict().items():
  vk=sum(int(m[i])<<(4*i)for i in range(12));pk=int(m[12])|(int(m[13])<<8)|(int(m[14])<<16);dd.setdefault(vk,[]).append((pk,int(c.numerator),int(c.denominator)))
 return dd
mons=[(a,b)for a in range(12)for b in range(a,12)];meta=[{'kind':'rawPf','index':j}for j in range(495)]+[{'kind':'necessaryQ_times_V2','quadric':i,'monomial':[a,b]}for i in range(15)for a,b in mons];sources=cache['pfs']+[group(q*g[a]*g[b])for q in Q for a,b in mons];targets=[]
for j in range(12):targets.append({vk+(1<<(4*j)):terms for vk,terms in cache['P'].items()})
out=Path('work/3638_bootstrap_degree4_p1048573.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344D,p,len(sources),len(targets)))
 for j,dd in enumerate(sources+targets):
  f.write(struct.pack('<II',j,len(dd)))
  for vk,vals in dd.items():
   f.write(struct.pack('<QI',vk,len(vals)))
   for pk,n,d in vals:f.write(struct.pack('<II',pk,n*pow(d,-1,p)%p))
Path('work/3638_bootstrap_source_metadata.json').write_text(json.dumps(meta,indent=2)+'\n');R={'status':'EXACT_QQ_BOOTSTRAP_INPUT_EXPORTED_MOD_PRIME','prime':p,'sources':len(sources),'source_breakdown':[495,1170],'targets':12,'bytes':out.stat().st_size,'seconds':time.monotonic()-st,'scope':'Sources rawPf and knownnecessaryQ*V2; on rank6/Punit all vanish. Any QQ identity P*H=sum(weights*sources) proves necessity of H on that chart; not adopted before exact QQ check.'};Path('work/3638_bootstrap_export_report.json').write_text(json.dumps(R,indent=2,default=int)+'\n');print(R,flush=True)
