from pathlib import Path
import struct,json,time,hashlib
st=time.monotonic();path=Path('work/6319_three_L_residual_source.bin');raw=path.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B;pos=16;columns=[];keys=[];rows=set();prime=1000003
def fmt(dd):
 collected={}
 for ex,co in dd.items():
  a,b=ex&255,(ex>>8)&255;assert ex>>16==0;collected[b]=(collected.get(b,0)+co*pow(2,a,prime))%prime
 terms=[]
 for b,co in sorted(collected.items()):
  if not co:continue
  if co>prime//2:co-=prime
  value='('+str(co)+')'
  if b:value+='*tau^'+str(b)
  terms.append(value)
 return '+'.join(terms)if terms else'0'

for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',raw,pos);pos+=8;col={};keys.append(key)
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',raw,pos);pos+=12;dd={}
  for _ in range(nn):
   ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;dd[ex]=int(raw[pos:pos+nc]);pos+=nc
  text=fmt(dd)
  if text!='0':col[row]=text;rows.add(row)
 columns.append(col)
assert pos==len(raw);rows=sorted(rows);out=Path('work/6321_k2_parameter_line_module_gf.sing')
with out.open('w')as f:
 f.write('ring r='+str(prime)+',(k,tau),(c,dp);\n')
 def module(name,cols):f.write('module '+name+'='+',\n'.join('['+','.join(col.get(r,'0')for r in rows)+']'for col in cols)+';\n')
 module('baseSources',columns[:ns]);module('newTargets',columns[ns:]);f.write('print("PARAMETER_MODULE_LOADED");\nprint(size(baseSources));\nprint("PARAMETER_MODULE_STD_START");\nmodule groebnerSources=std(baseSources);\nprint("PARAMETER_MODULE_STD_COMPLETE");\nprint(size(groebnerSources));\npoly coverFactor=6*tau*(tau-2)*(tau-4)*(9-2*tau);\nmodule remainders;\nint exponent;\nfor(exponent=0;exponent<=3;exponent++){\n remainders=reduce(coverFactor^exponent*newTargets,groebnerSources);\n print("TARGET_POWER "+string(exponent));\n print(remainders==0);\n print(size(remainders));\n if(remainders==0){\n  print("POLYNOMIAL_SOURCE_LIFT_START");\n  matrix sourceLift=lift(baseSources,coverFactor^exponent*newTargets);\n  print("POLYNOMIAL_SOURCE_LIFT_PRODUCT_CHECK");\n  print(baseSources*sourceLift==coverFactor^exponent*newTargets);\n  link resultFile=":w work/6321_k2_gf_module_lift_coefficients.txt";\n  write(resultFile,string(nrows(sourceLift))+" "+string(ncols(sourceLift))+" "+string(exponent));\n  int ii;int jj;\n  for(jj=1;jj<=ncols(sourceLift);jj++){for(ii=1;ii<=nrows(sourceLift);ii++){write(resultFile,string(sourceLift[ii,jj]));}}\n  close(resultFile);break;\n }\n}\nprint("PARAMETER_MODULE_PROBE_FINISHED");\nexit;\n')
meta={'status':'FINITE_FIELD_PARAMETER_MODULE_INPUT_ONLY_NOT_MEMBERSHIP_PROOF','prime':prime,'source_keys':keys[:ns],'target_keys':keys[ns:],'rows':rows,'source_count':ns,'target_count':nt,'ambient_rank':len(rows),'raw_source_sha256':hashlib.sha256(raw).hexdigest(),'singular_input_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'singular_input_bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/6321_k2_parameter_line_module_gf_input.json').write_text(json.dumps(meta,indent=2)+'\n');print({k:v for k,v in meta.items()if k not in ['source_keys','target_keys','rows']},flush=True)
