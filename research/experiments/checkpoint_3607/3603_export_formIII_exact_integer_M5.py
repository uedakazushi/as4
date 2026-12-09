from pathlib import Path
import json,gzip,sys,time,itertools,struct,math,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();rawpath=Path('work/3364_PML_preconditioned_native.json.gz');D=json.loads(gzip.decompress(rawpath.read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('ell',),ordering='lex');g=ctx.gens();pf=[fmpq_mpoly(q,ctx)for q in D['pf']];P=fmpq_mpoly(D['P'],ctx);forms=[fmpq_mpoly(q,ctx)for q in D['forms']];keys=json.load(open('work/3447_corrected_scalar_unit_precondition.json'))['remaining_source_keys'];assert len(keys)==1608;out=Path('work/3603_III_exact_integer_M5.bin');maxbits=0;entries=0;terms=0;lcds=[]
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153345A,0,len(keys),14))
 for j,key in enumerate(keys+list(range(100000,100014))):
  q=pf[key//12]*g[key%12]if j<len(keys)else P*forms[j-len(keys)]**2;dd=q.to_dict();lcd=1
  for c in dd.values():lcd=math.lcm(lcd,int(c.denominator))
  lcds.append(lcd);groups={}
  for m,c in dd.items():
   vk=sum(int(m[i])<<(4*i)for i in range(12));e=int(m[-1]);v=int(c*lcd);assert abs(v)<2**63;maxbits=max(maxbits,abs(v).bit_length());groups.setdefault(vk,{})[e]=v;terms+=1
  f.write(struct.pack('<II',key,len(groups)));entries+=len(groups)
  for vk,co in groups.items():
   n=max(co)+1;f.write(struct.pack('<QI',vk,n));f.write(b''.join(struct.pack('<q',co.get(k,0))for k in range(n)))
report={'status':'EXACT_QQ_CLEARED_COLUMN_INTEGER_POLYNOMIAL_MATRIX','normalized_input_sha256':hashlib.sha256(rawpath.read_bytes()).hexdigest(),'sources':len(keys),'targets':14,'source_key_definition':'normalized_original_Pf[sourcekey//12]*v[sourcekey%12]; sourcekey>=100000 means P*forms[sourcekey-100000]^2','entries':entries,'terms':terms,'max_input_integer_coefficient_bits':maxbits,'max_column_LCD_bits':max(d.bit_length()for d in lcds),'bytes':out.stat().st_size,'scope':'Generic QQ(ell) only; normalized Pfaffians remove ell/ell+-1 units. Final original-frame map/localization still must be checked before theorem.','seconds':time.monotonic()-st};Path('work/3603_III_integer_export_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
