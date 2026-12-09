from pathlib import Path
import json,struct,time,sys
source=Path('work/3525_first_form_global_polynomial_unit_pivots.py').read_text();exec(compile(source[:source.index('Pf=[pf')],'global_symbolic_Pf_setup','exec'))
A=json.load(open('work/3528_universal_source_precondition_report.json'));B=json.load(open('work/3527_universal_source_precondition_report.json'));keep=A['remaining_source_keys'];assert keep==B['remaining_source_keys'];wanted=set(keep);dest=Path('work/3530_preconditioned_global_M5.bin');out=dest.open('wb');out.write(struct.pack('<IIII',0x4153344D,p,len(keep),3));entries=0;terms=0
# Parameter exponents use one byte each; source degree bounds are checked.
def encoded(q):
 groups={}
 for m,c in q.to_dict().items():
  assert max(m[12:],default=0)<256;vk=sum(int(m[j])<<(4*j)for j in range(12));pk=int(m[12])|(int(m[13])<<8)|(int(m[14])<<16);groups.setdefault(vk,[]).append((pk,int(c)))
 return{vk:struct.pack('<I',len(tt))+b''.join(struct.pack('<II',pk,c)for pk,c in tt)for vk,tt in groups.items()}
def writecol(key,co,shift):
 global entries,terms
 out.write(struct.pack('<II',key,len(co)));buf=bytearray()
 for vk,blob in co.items():buf.extend(struct.pack('<Q',vk+shift));buf.extend(blob);entries+=1;terms+=struct.unpack('<I',blob[:4])[0]
 out.write(buf)
for i,ix in enumerate(itertools.combinations(range(12),8)):
 selected=[j for j in range(12)if 12*i+j in wanted]
 if not selected:continue
 co=encoded(pf(ix))
 for j in selected:writecol(12*i+j,co,1<<(4*j))
 if i%100==0:print('M5_BINARY_EXPORT_PF',i,'entries',entries,'seconds',time.monotonic()-st,flush=True)
P=pf(tuple(range(6)))
for j,row in enumerate(D['linear_rows']):
 L=sum((nmod_mpoly(c,ctx)*v[k]for k,c in enumerate(row)if c!='0'),zero);writecol(5940+j,encoded(P*L*v[11]),0)
out.close();report={'status':'GF_PARAMETER_POLYNOMIAL_RAW_M5_EXPORTED_WITH_EXACT_SOURCE_PRECONDITION','prime':p,'source_columns':len(keep),'targets':3,'matrix_entries':entries,'parameter_polynomial_terms':terms,'bytes':dest.stat().st_size,'seconds':time.monotonic()-st};Path('work/3530_export_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
