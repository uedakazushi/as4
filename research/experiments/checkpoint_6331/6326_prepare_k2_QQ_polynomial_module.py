from pathlib import Path
import json,struct,time,math,hashlib
st=time.monotonic();raw=Path('work/6319_three_L_residual_source.bin').read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B;pos=16;columns=[];keys=[];rows=set();normalizers=[]
def fmt(dd):
 terms=[]
 for ex,c in sorted(dd.items()):
  if not c:continue
  text='('+str(c)+')'
  if ex:text+='*tau^'+str(ex)
  terms.append(text)
 return '+'.join(terms)if terms else'0'
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',raw,pos);pos+=8;col={};keys.append(key)
 for _ in range(nr):
  word,nterms=struct.unpack_from('<QI',raw,pos);pos+=12;dd={}
  for _ in range(nterms):
   ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;co=int(raw[pos:pos+nc]);pos+=nc;a,b=ex&255,(ex>>8)&255;assert ex>>16==0;dd[b]=dd.get(b,0)+co*2**a
  dd={e:c for e,c in dd.items()if c}
  if dd:col[word]=dd;rows.add(word)
 g=math.gcd(*(abs(c)for dd in col.values()for c in dd.values()))if col else 1;power=min(e for dd in col.values()for e in dd)if col else 0
 col={w:{e-power:c//g for e,c in dd.items()}for w,dd in col.items()};columns.append(col);normalizers.append({'key':key,'divided_integer_content':str(g),'divided_tau_unit_power':power})
assert pos==len(raw);rows=sorted(rows);base=Path('work/6326_k2_primitive_univariate_source.bin')
with base.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,ns,nt))
 for key,col in zip(keys,columns):
  f.write(struct.pack('<II',key,len(col)))
  for word,dd in sorted(col.items()):
   f.write(struct.pack('<QI',word,len(dd)))
   for e,c in sorted(dd.items()):v=str(c).encode();f.write(struct.pack('<II',e<<8,len(v)));f.write(v)
out=Path('work/6326_k2_QQ_parameter_module.sing')
with out.open('w')as f:
 f.write('ring r=0,(tau),(dp,c);\nshort=0;\n')
 for name,cc in [('baseSources',columns[:ns]),('newTargets',columns[ns:])]:f.write('module '+name+'='+',\n'.join('['+','.join(fmt(col.get(w,{}))for w in rows)+']'for col in cc)+';\n')
 f.write('print("QQ_PARAMETER_MODULE_LOADED");\nmodule groebnerSources=std(baseSources);\nprint("QQ_PARAMETER_STD_COMPLETE");\nprint(size(groebnerSources));\npoly coverFactor=6*tau*(tau-2)*(tau-4)*(9-2*tau);\nmodule remainders;\nint exponent;\nfor(exponent=0;exponent<=3;exponent++){\n remainders=reduce(coverFactor^exponent*newTargets,groebnerSources);\n print("QQ_TARGET_POWER "+string(exponent));\n print(size(remainders));\n if(size(remainders)==0){\n  print("QQ_POLYNOMIAL_LIFT_START");\n  matrix sourceLift=lift(baseSources,coverFactor^exponent*newTargets);\n  matrix sourceMatrix=baseSources;matrix targetMatrix=newTargets;\n  print("QQ_MATRIX_PRODUCT_RESIDUAL");\n  matrix difference=sourceMatrix*sourceLift-coverFactor^exponent*targetMatrix;\n  print(size(ideal(difference)));\n  link resultFile="ASCII:w work/6326_k2_QQ_lift_coefficients.txt";\n  write(resultFile,string(nrows(sourceLift))+" "+string(ncols(sourceLift))+" "+string(exponent));\n  int ii;int jj;\n  for(jj=1;jj<=ncols(sourceLift);jj++){for(ii=1;ii<=nrows(sourceLift);ii++){write(resultFile,string(sourceLift[ii,jj]));}}\n  close(resultFile);break;\n }\n}\nprint("QQ_PARAMETER_MODULE_FINISHED");\nexit;\n')
report={'status':'EXACT_K2_SOURCE_SPECIALIZATION_AND_COLUMN_UNIT_NORMALIZATION_ONLY','source_keys':keys[:ns],'target_keys':keys[ns:],'rows':rows,'normalizers':normalizers,'raw_parent_sha256':hashlib.sha256(raw).hexdigest(),'primitive_raw_sha256':hashlib.sha256(base.read_bytes()).hexdigest(),'primitive_raw_bytes':base.stat().st_size,'QQ_singular_input_bytes':out.stat().st_size,'seconds':time.monotonic()-st,'scope':'Atκ2 everycolumn dividedONLYnonzerointeger andτunitmonomial; targetunitmapsfrom817prefixmustalsodividebyrecordedtargetnormalizer. Allsource/Plinearrelations necessaryonlyafterexactQQidentity; no resultfrompreparation.'};Path('work/6326_k2_QQ_module_input.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k not in ['source_keys','target_keys','rows','normalizers']},flush=True)
