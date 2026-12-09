from pathlib import Path
from fractions import Fraction
import struct,json,math,hashlib,time,sys
st=time.monotonic();tau=Fraction(sys.argv[1]);out=sys.argv[2];assert tau and tau not in [Fraction(2),Fraction(4),Fraction(9,2)]
def read(path,already_fixed):
 raw=Path(path).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B;at=16;keys=[];cols=[];powers={0:Fraction(1)}
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',raw,at);at+=8;col={}
  for _ in range(nr):
   row,nn=struct.unpack_from('<QI',raw,at);at+=12;c=Fraction(0)
   for _ in range(nn):
    ex,l=struct.unpack_from('<II',raw,at);at+=8;v=int(raw[at:at+l]);at+=l;assert ex>>16==0;a,b=ex&255,ex>>8
    if already_fixed:assert a==0,'EXTRA_PF_ALREADY_HAS_ORIGINAL_KAPPA_FIXED2'
    if b not in powers:powers[b]=tau**b
    c+=v*2**a*powers[b]
   if c:col[row]=c
  keys.append(key);cols.append(col)
 assert at==len(raw);return ns,nt,keys,cols,hashlib.sha256(raw).hexdigest()
ns,nt,keys,cols,h1=read('work/5894_double_surface_conditional_708_plus9.bin',False);assert(ns,nt)==(708,9)
es,et,ek,ec,h2=read('work/6445_conditional_k2_all_original_pf_sources.bin',True);assert(es,et)==(1203,3)and ek[708:1203]==list(range(20000,20495));newkeys=keys[:708]+ek[708:1203]+keys[708:];newcols=cols[:708]+ec[708:1203]+cols[708:];normalizers=[]
with open(out+'_source.bin','wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,1203,9))
 for key,col in zip(newkeys,newcols):
  den=math.lcm(*(v.denominator for v in col.values()))if col else 1;ints={r:int(v*den)for r,v in col.items()};content=math.gcd(*(abs(v)for v in ints.values()))if ints else 1;normalizers.append({'key':key,'positive_integer_divisor':str(content),'cleared_QQ_denominator':str(den),'QQscale':str(Fraction(den,content))});f.write(struct.pack('<II',key,len(col)))
  for row,c in sorted(ints.items()):s=str(c//content).encode();f.write(struct.pack('<QI',row,1));f.write(struct.pack('<II',0,len(s)));f.write(s)
targetnorms=[r for r in normalizers if r['key']in keys[708:]];assert len(targetnorms)==9 and len({(r['positive_integer_divisor'],r['cleared_QQ_denominator'])for r in targetnorms})==1
r={'status':'EXACT_FIXED_KAPPA2_RATIONAL_TAU_NINE_ORIGINAL_PW_TARGETS_NO_ADDITIONAL_A_ASSUMED','tau':str(tau),'source_count':1203,'target_count':9,'target_keys':keys[708:],'all_nine_input_P_normalizations_exactly_equal':True,'old708_parent_sha256':h1,'extra495_parent_sha256':h2,'all_nonzero_integer_normalizers':normalizers,'output_sha256':hashlib.sha256(Path(out+'_source.bin').read_bytes()).hexdigest(),'seconds':time.monotonic()-st};Path(out+'_source_report.json').write_text(json.dumps(r,indent=2)+'\n');print({k:v for k,v in r.items()if k!='all_nonzero_integer_normalizers'},flush=True)
