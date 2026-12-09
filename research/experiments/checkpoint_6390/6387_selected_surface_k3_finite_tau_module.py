from pathlib import Path
import struct,json,time,hashlib
st=time.monotonic();raw=Path('work/6385_surface_selected_lift_support_sources.bin').read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B;pos=16;columns=[];rows=set();prime=1000003
def fmt(dd):
 terms=[]
 for e,c in sorted(dd.items()):
  c%=prime
  if not c:continue
  if c>prime//2:c-=prime
  terms.append('('+str(c)+')'+('*tau^'+str(e)if e else''))
 return '+'.join(terms)if terms else'0'
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',raw,pos);pos+=8;col={}
 for _ in range(nr):
  word,nn=struct.unpack_from('<QI',raw,pos);pos+=12;dd={}
  for _ in range(nn):
   ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;co=int(raw[pos:pos+nc]);pos+=nc;assert ex>>16==0;a,b=ex&255,ex>>8;dd[b]=(dd.get(b,0)+co*pow(3,a,prime))%prime
  text=fmt(dd)
  if text!='0':col[word]=text;rows.add(word)
 columns.append(col)
assert pos==len(raw);rows=sorted(rows);path=Path('work/6387_selected_surface_k3_finite_tau_module.sing')
with path.open('w')as f:
 f.write('ring r=1000003,(tau),(dp,c);\nshort=0;\n')
 for name,cc in [('M',columns[:ns]),('T',columns[ns:])]:f.write('module '+name+'='+',\n'.join('['+','.join(col.get(w,'0')for w in rows)+']'for col in cc)+';\n')
 f.write('print("SELECTED_K3_LOADED");module G=std(M);print("SELECTED_K3_STD "+string(size(G)));\npoly S=24*tau*(tau-2)*(tau-4)*(16-3*tau);int power;module rem;\nfor(power=0;power<=3;power++){rem=reduce(S^power*T,G);print("SELECTED_K3_TARGET_POWER "+string(power));print(size(rem));}\nprint("SELECTED_K3_FINISHED");exit;\n')
report={'status':'FINITE_K3_TAU_POLYNOMIAL_MODULE_INPUT_ONLY','sources':ns,'targets':nt,'rows':len(rows),'prime':prime,'k':3,'parent_sha256':hashlib.sha256(raw).hexdigest(),'singular_input_bytes':path.stat().st_size,'seconds':time.monotonic()-st};Path('work/6387_selected_surface_k3_finite_tau_input.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
