"""Build the exact degree-four residual; its Q-membership is not assumed."""
from pathlib import Path
import json,struct,time,math,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly_ctx,fmpz_mpoly
start=time.monotonic();qc=fmpq_mpoly_ctx.get(('k','tau'));pc=fmpz_mpoly_ctx.get(('k','tau'));Z=pc.constant(0);meta=json.load(open('work/6019_unique_Pf_proposal_exact_flag_audit.json'));Dq=fmpq_mpoly(meta['common_denominator'],qc);Nq=[fmpq_mpoly(s,qc)for s in meta['cleared_Pf_numerators_for_PA0']];coeff=[c for p in[Dq]+Nq for c in p.to_dict().values()];C=math.lcm(*(int(c.denominator)for c in coeff));g=math.gcd(*(abs(int(c*C))for c in coeff))
def integer_polynomial(p):
 p=p*C/g;assert all(c.denominator==1 for c in p.to_dict().values());return pc.from_dict({tuple(map(int,e)):int(c)for e,c in p.to_dict().items()})
D=integer_polynomial(Dq);N=[integer_polynomial(p)for p in Nq];assert D and len(N)==33;ids=meta['original_Pf_source_indices'];assert sorted(ids)==list(range(675,708));A=[fmpz_mpoly(s,pc)for s in json.load(open('work/5900_conditional_parameter_module.json'))['targets'][0]['linear_coefficients']];data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();assert hashlib.sha256(data).hexdigest()=='3881e13c619cae4186dcb86d8aab082e1983289668050da83959e22348325232';pos=16;columns={};rows=set()
for j in range(717):
 pos+=4;count=struct.unpack_from('<I',data,pos)[0];pos+=4;col={}
 for _ in range(count):
  row,nt=struct.unpack_from('<QI',data,pos);pos+=12;dd={}
  for _ in range(nt):
   e,ln=struct.unpack_from('<II',data,pos);pos+=8
   if j>=675:assert e>>16==0;dd[e&255,(e>>8)&255]=int(data[pos:pos+ln])
   pos+=ln
  if j>=675:col[row]=pc.from_dict(dd);rows.add(row)
 if j>=675:columns[j]=col
assert pos==len(data);residual={};nonzero=[]
for at,row in enumerate(sorted(rows)):
 target=sum((a*columns[708+j].get(row,Z)for j,a in enumerate(A)if a),Z);value=D*target
 for j,n in zip(ids,N):
  if n and row in columns[j]:value-=n*columns[j][row]
 if value:residual[tuple((row>>(4*h))&15 for h in range(9))]=value
 if at%50==0:print('ORIGINAL_PF_RESIDUAL_ROW_PROGRESS',at,'of',len(rows),'seconds',time.monotonic()-start,flush=True)
assert residual;content=min(residual.values(),key=len)
for p in residual.values():
 if content==pc.constant(1)or content==-pc.constant(1):break
 content=content.gcd(p)
assert content;primitive={m:p//content for m,p in residual.items()};priority=json.load(open('work/6051_compact_GB_candidate_degree4.json'))['variable_priority'];key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)));encoded=[[list(m),str(p)]for m,p in sorted(primitive.items(),key=lambda t:key(t[0]),reverse=True)];report={'status':'EXACT_ORIGINAL_PA0_MINUS33PF_RESIDUAL_PREPARED_NOT_Q_MEMBERSHIP_PROOF','source_sha256':hashlib.sha256(data).hexdigest(),'original_Pf_source_indices':ids,'common_D_nonzero':str(D),'removed_global_content':str(content),'constant_coefficient_clearer_bits':C.bit_length(),'constant_coefficient_gcd_bits':g.bit_length(),'w_terms':len(primitive),'parameter_terms':sum(len(p)for p in primitive.values()),'maximum_parameter_degrees':[max(int(p.degrees()[i])for p in primitive.values())for i in range(2)],'variable_priority':priority,'residual':encoded,'proof_obligation':'Native NF(residual)=0 modulocharacteristiczeroverifieddegree4GB whoseideal4equalsoriginalQ4. Sincecontent/commonD nonzeroinQQ(k,tau), thisimpliesPA0belongsQ+originalPf33. ThenoriginalPunitA0necessary withparent767/formal770; notallclosed.','seconds':time.monotonic()-start};Path('work/6058_original_Pf_residual.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'wterms',report['w_terms'],'parameterterms',report['parameter_terms'],'degrees',report['maximum_parameter_degrees'],'seconds',report['seconds'],flush=True)
