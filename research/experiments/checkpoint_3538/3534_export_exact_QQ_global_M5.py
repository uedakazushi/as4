from pathlib import Path
import json,struct,time,sys
source=Path('work/3525_first_form_global_polynomial_unit_pivots.py').read_text();source=source[:source.index('Pf=[pf')];source=source.replace('nmod_mpoly,nmod_mpoly_ctx','fmpq_mpoly,fmpq_mpoly_ctx').replace('nmod_mpoly_ctx.get','fmpq_mpoly_ctx.get').replace(",p,ordering='lex'",",ordering='lex'").replace('nmod_mpoly(c,ctx)','fmpq_mpoly(c,ctx)');exec(compile(source,'exact_QQ_global_symbolic_Pf_setup','exec'))
A=json.load(open('work/3528_universal_source_precondition_report.json'));keep=A['remaining_source_keys'];wanted=set(keep);dest=Path('work/3534_exact_QQ_global_M5.bin');out=dest.open('wb');out.write(struct.pack('<IIII',0x41533451,0,len(keep),3));entries=0;terms=0;maxnum=0;maxden=0
def encoded(q):
 global maxnum,maxden
 groups={}
 for m,c in q.to_dict().items():
  a,b=int(c.numerator),int(c.denominator);assert abs(a)<2**63 and b<2**64;maxnum=max(maxnum,abs(a).bit_length());maxden=max(maxden,b.bit_length());assert max(m[12:],default=0)<256;vk=sum(int(m[j])<<(4*j)for j in range(12));pk=int(m[12])|(int(m[13])<<8)|(int(m[14])<<16);groups.setdefault(vk,[]).append((pk,a,b))
 return{vk:struct.pack('<I',len(tt))+b''.join(struct.pack('<IqQ',pk,a,b)for pk,a,b in tt)for vk,tt in groups.items()}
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
 if i%100==0:print('QQ_M5_BINARY_EXPORT_PF',i,'entries',entries,'seconds',time.monotonic()-st,flush=True)
P=pf(tuple(range(6)))
for j,row in enumerate(D['linear_rows']):
 L=sum((fmpq_mpoly(c,ctx)*v[k]for k,c in enumerate(row)if c!='0'),zero);writecol(5940+j,encoded(P*L*v[11]),0)
out.close();report={'status':'EXACT_QQ_PARAMETER_POLYNOMIAL_RAW_M5_EXPORTED_WITH_EXACT_SOURCE_PRECONDITION','source_columns':len(keep),'targets':3,'matrix_entries':entries,'parameter_polynomial_terms':terms,'max_input_numerator_bits':maxnum,'max_input_denominator_bits':maxden,'bytes':dest.stat().st_size,'seconds':time.monotonic()-st};Path('work/3534_exact_QQ_export_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
