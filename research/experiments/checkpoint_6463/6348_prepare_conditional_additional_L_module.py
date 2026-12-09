from pathlib import Path
import json,struct,hashlib,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();raw=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B and(ns,nt)==(708,9);pos=16;records=[];targets=[];ctx=fmpq_mpoly_ctx.get(('k','tau'));zero=ctx.constant(0)
for j in range(ns+nt):
 begin=pos;key,nr=struct.unpack_from('<II',raw,pos);pos+=8;col={}
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',raw,pos);pos+=12;dd={}
  for _ in range(nn):
   ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;co=int(raw[pos:pos+nc]);pos+=nc;assert ex>>16==0
   if j>=ns:dd[(ex&255,ex>>8)]=co
  if j>=ns:col[row]=ctx.from_dict(dd)
 if j<ns:records.append(raw[begin:pos])
 else:targets.append(col)
assert pos==len(raw);forms=json.load(open('work/5900_conditional_parameter_module.json'))['targets'];newtargets=[]
for form in forms:
 coefficients=[fmpq_mpoly(s,ctx)for s in form['linear_coefficients']];assert len(coefficients)==9;col={}
 for c,target in zip(coefficients,targets):
  for row,p in target.items():col[row]=col.get(row,zero)+c*p
 col={r:p for r,p in col.items()if p};assert all(c.denominator==1 for p in col.values()for c in p.to_dict().values());newtargets.append(col)
path=Path('work/6348_conditional_additional_L_module.bin')
with path.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,ns,3))
 for r in records:f.write(r)
 for j,col in enumerate(newtargets):
  f.write(struct.pack('<II',6003+j,len(col)))
  for row,p in sorted(col.items()):
   f.write(struct.pack('<QI',row,len(p)))
   for ex,c in sorted(p.to_dict().items()):
    v=str(int(c)).encode();f.write(struct.pack('<II',int(ex[0])|(int(ex[1])<<8),len(v)));f.write(v)
model=json.load(open('work/5889_double_surface_conditional_model.json'));extras=json.load(open('work/5894_double_surface_conditional_source_report.json'))
for s in model['parameter_contents']+extras['extra_parameter_contents']+[model['embedding_common_denominator']]:
 p=fmpq_mpoly(s,ctx);assert len(p)==1 and next(iter(p.monoms()))[0]>=0 and next(iter(p.monoms()))[1]>=0
report={'status':'EXACT_CONDITIONAL_ADDITIONAL_A0_A1_A2_P_MULTIPLES_PREPARED_NOT_NECESSITY','source_count':ns,'target_keys':[6003,6004,6005],'conditional_on':'original three construction L vanish; nine-space map only divides k and tau units','source_parent_sha256':hashlib.sha256(raw).hexdigest(),'new_raw_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'new_raw_bytes':path.stat().st_size,'target_word_rows':[len(c)for c in newtargets],'target_terms':[sum(len(p)for p in c.values())for c in newtargets],'all_model_removed_contents_and_embedding_D_are_only_k_tau_monomials':True,'no_pilot_denominator_assumed_nonzero':True,'forms':forms,'seconds':time.monotonic()-st};Path('work/6348_conditional_additional_L_input.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k!='forms'},flush=True)
