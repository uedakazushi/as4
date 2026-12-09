from pathlib import Path
import struct,json,time,hashlib,math
from flint import fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();raw=Path('work/6307_two_parameter_original_all_source.bin').read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B and(ns,nt)==(1665,12);pos=16;cols=[];keys=[]
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',raw,pos);pos+=8;keys.append(key);col={}
 for _ in range(nr):
  word,nn=struct.unpack_from('<QI',raw,pos);pos+=12;dd={}
  for _ in range(nn):
   ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;c=int(raw[pos:pos+nc]);pos+=nc;assert ex>>16==0;a,b=ex&255,ex>>8;dd[b]=dd.get(b,0)+c*2**a
  p=fmpz_poly([dd.get(e,0)for e in range(max(dd,default=-1)+1)])
  if p:col[word]=p
 cols.append(col)
assert pos==len(raw);ctx=fmpq_mpoly_ctx.get(('k','tau'));desc=json.load(open('research/experiments/checkpoint_6324/6319_three_L_residual_targets_summary.json'));targets=[]
for form in desc['reports']:
 row=[]
 for text in form['descended_L_coefficients']:
  dd={}
  for ex,c in fmpq_mpoly(text,ctx).to_dict().items():assert c.denominator==1;dd[int(ex[1])]=dd.get(int(ex[1]),0)+int(c)*2**int(ex[0])
  row.append(fmpz_poly([dd.get(e,0)for e in range(max(dd,default=-1)+1)]))
 out={}
 for j,c in enumerate(row):
  for word,p in cols[ns+j].items():out[word]=out.get(word,fmpz_poly([]))+c*p
 targets.append({w:p for w,p in out.items()if p})
outpath=Path('work/6398_original_k2_all_sources_three_L.bin');normalizers=[]
with outpath.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,ns,3))
 for j,col in enumerate(cols[:ns]+targets):
  key=keys[j]if j<ns else 6000+j-ns;content=math.gcd(*(abs(int(c))for p in col.values()for c in p if c))if col else 1;power=min((i for p in col.values()for i,c in enumerate(p)if c),default=0);normalizers.append({'key':key,'divided_integer_content':str(content),'divided_tau_power':power});f.write(struct.pack('<II',key,len(col)))
  for word,p in sorted(col.items()):
   terms=[(e-power,int(c)//content)for e,c in enumerate(p)if c];f.write(struct.pack('<QI',word,len(terms)))
   for e,c in terms:
    assert 0<=e<256;v=str(c).encode();f.write(struct.pack('<II',e<<8,len(v)));f.write(v)
report={'status':'EXACT_ORIGINAL_K2_SPECIALIZATION_BEFORE_ANY_GENERIC_UNIT_PREFIX_AND_DIRECT_THREE_P_L_TARGETS','source_count':ns,'target_count':3,'parent_sha256':hashlib.sha256(raw).hexdigest(),'output_sha256':hashlib.sha256(outpath.read_bytes()).hexdigest(),'output_bytes':outpath.stat().st_size,'normalizers':normalizers,'original_L_descent_source':'checkpoint6324/6319_three_L_residual_targets_summary.json originalLcoefficients only; NOT its post-prefix residual targets','transport':'Each new target is actual original P times the corresponding descended L at k=2, divided ONLY nonzero integer and tau unit monomial. No 711/817 intermediate source transformations used. Sources are original Q*quadratic and all495Pf at k2.','seconds':time.monotonic()-st};Path('work/6398_original_k2_all_sources_input.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k!='normalizers'},flush=True)
