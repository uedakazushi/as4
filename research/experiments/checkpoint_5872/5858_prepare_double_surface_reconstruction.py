from pathlib import Path
import json,struct,hashlib,time
st=time.monotonic();meta=json.load(open('work/5856_double_surface_basis300.json'));p=Path('work/5853_double_surface_selected304.bin');data=p.read_bytes();pos=0

def ui():
 global pos
 r=struct.unpack_from('<I',data,pos)[0];pos+=4;return r
assert ui()==0x41533447;ns,nr,nt=ui(),ui(),ui();assert(ns,nr,nt)==(304,494,2);keys=[ui()for j in range(ns+nt)];pos+=8*ns;selected=set(meta['source_keys']);cols={}
for key in keys:
 start=pos;n=ui()
 for i in range(n):
  pos+=8;nn=ui()
  for j in range(nn):pos+=4;length=ui();pos+=length
 if key in selected or key in keys[ns:]:cols[key]=data[start:pos]
assert pos==len(data)and len(cols)==302;chosen=meta['source_keys']+keys[ns:];out=Path('work/5858_double_surface_basis300.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,300,494,2));f.write(struct.pack('<'+'I'*302,*chosen));f.write(struct.pack('<'+'Q'*300,*meta['monomial_rows']))
 for key in chosen:f.write(cols[key])
report={'status':'PROPOSAL_BASIS300_SUBSET_COPIED_EXACTLY_FROM_FRESH_SELECTED304_NO_GENERIC_IDENTITY_PROVED','selected304_sha256':hashlib.sha256(data).hexdigest(),'basis300_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'source_keys':chosen[:300],'target_keys':chosen[300:],'minor_rows':meta['monomial_rows'],'bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/5858_double_surface_basis300.json').write_text(json.dumps(report,indent=2)+'\n')
s=Path('code/global_first_I_reconstruct_witness.cpp').read_text();s=s.replace('auto p=FFInt::p;static','auto p=FFInt::p;auto k=v[0];std::vector<FFInt>parameter{(k+FFInt(2))*(FFInt(2)*k+FFInt(1))/k,(k+FFInt(2))*(k+FFInt(2))*(k+FFInt(2))/k,v[1]};static').replace('powers[j][k-1]*v[j]','powers[j][k-1]*parameter[j]').replace('std::vector<FFInt>{v[0][j],v[1][j],v[2][j]}','std::vector<FFInt>{v[0][j],v[1][j]}').replace('{{6,8,49},{11,7,5}}','{{2,9},{3,7}}').replace('<<point[2]','<<"double"').replace('Reconstructor<Box>r(3,2,1,bb','Reconstructor<Box>r(2,2,1,bb').replace('a.to_string({"s","q","u"})','a.to_string({"k","tau"})');Path('work/5858_double_surface_reconstruct.cpp').write_text(s);print(report['status'],report['bytes'],report['seconds'])
