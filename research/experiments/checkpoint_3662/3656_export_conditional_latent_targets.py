from pathlib import Path
import json,pickle,itertools,struct,hashlib,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();p=1048573;ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),ordering='lex');g=ctx.gens();z=ctx.constant(0);par=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));Q=[fmpq_mpoly(q,ctx)for q in qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']]];L=[sum((fmpq_mpoly(c,ctx)*g[j]for j,c in enumerate(row)),z)for row in par['linear_rows']];cache=pickle.load(open('work/3592_exact_QQ_raw_Pf_cache.pickle','rb'));assert cache['input_sha256']==hashlib.sha256(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_bytes()).hexdigest()
def group(q):
 d={}
 for m,c in q.to_dict().items():
  vk=sum(int(m[j])<<(4*j)for j in range(12));pk=int(m[12])|(int(m[13])<<8)|(int(m[14])<<16);d.setdefault(vk,[]).append((pk,int(c.numerator),int(c.denominator)))
 return d
def blobs(d):return{vk:struct.pack('<I',len(vals))+b''.join(struct.pack('<II',pk,n*pow(den,-1,p)%p)for pk,n,den in vals)for vk,vals in d.items()}
pd={}
for vk,vals in cache['P'].items():
 for pk,n,den in vals:pd[tuple((vk>>(4*j))&15 for j in range(12))+(pk&255,(pk>>8)&255,(pk>>16)&255)]=fmpq(n,den)
P=ctx.from_dict(pd);B=g[3]-g[13]*g[4]+2*g[14]*g[5]-2*g[6];E=[g[4]*g[1]+B*(g[13]*g[4]+B-g[6]),2*g[4]*g[8]+B*(g[14]*g[5]-g[6])];meta=[];out=Path('work/3656_conditional_latent_p1048573.bin');ns=15495
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344D,p,ns,2))
 def writecol(key,d,shift=0):
  f.write(struct.pack('<II',key,len(d)))
  for vk,b in d.items():f.write(struct.pack('<Q',vk+shift));f.write(b)
 key=0
 for i,pf in enumerate(cache['pfs']):
  bb=blobs(pf)
  for j in range(12):writecol(key,bb,1<<(4*j));meta.append({'kind':'rawPfV','Pf':i,'V':j});key+=1
 for kind,polys,degree in [('knownQ',Q,3),('assumedL',L,4)]:
  for i,q in enumerate(polys):
   bb=blobs(group(q))
   for ii in itertools.combinations_with_replacement(range(12),degree):
    shift=sum(1<<(4*j)for j in ii);writecol(key,bb,shift);meta.append({'kind':kind,'index':i,'Vmonomial':ii});key+=1
 assert key==ns
 for j,q in enumerate(E):writecol(ns+j,blobs(group(P*q)))
Path('work/3656_conditional_source_metadata.json').write_text(json.dumps(meta,indent=2)+'\n');R={'status':'EXACT_QQ_CONDITIONAL_LATENT_INPUT_MOD_PRIME','prime':p,'sources':ns,'source_breakdown':[5940,5460,4095],'targets':['P*(v4*v1+B*(y*v4+B-v6))','P*(2*v4*v8+B*(t*v5-v6))'],'B':'v3-y*v4+2*t*v5-2*v6','target_terms':[len((P*q).to_dict())for q in E],'bytes':out.stat().st_size,'seconds':time.monotonic()-st,'scope':'Conditional on all three L=0 and Punit; knownQ necessary. No QQ identity adopted from GF discovery.'};Path('work/3656_conditional_latent_export_report.json').write_text(json.dumps(R,indent=2,default=int)+'\n');print(R,flush=True)
