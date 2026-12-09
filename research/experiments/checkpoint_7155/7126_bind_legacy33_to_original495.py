from pathlib import Path
import json,struct,itertools,time
from flint import fmpq_poly
start=time.monotonic();data=Path('work/7124_full495_conditional_B_unscaled_kappa3_allrows.bin').read_bytes();magic,ns,nrows,nt=struct.unpack_from('<IIII',data);assert(magic,ns,nt)==(0x4153344C,1203,3);at=16;keys=list(struct.unpack_from('<'+'I'*(ns+nt),data,at));at+=4*(ns+nt);nm,=struct.unpack_from('<I',data,at);at+=4+8*nm;cols={}
for key in keys:
 nr,=struct.unpack_from('<I',data,at);at+=4;c={}
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',data,at);at+=12;d={}
  for _ in range(nn):
   e,n=struct.unpack_from('<II',data,at);at+=8;assert e<256;d[e]=int(data[at:at+n]);at+=n
  c[row]=fmpq_poly([d.get(i,0)for i in range(max(d,default=-1)+1)])
 cols[key]=c
assert at==len(data);indices={ix:j for j,ix in enumerate(itertools.combinations(range(12),8))};spec=json.load(open('work/5875_double_surface_extra_Pf_selection.json'));mapping=[(675+i,20000+indices[tuple(range(6))+ij])for i,ij in enumerate(itertools.combinations(range(6,12),2))]+[(690+i,20000+indices[tuple(ix)])for i,ix in enumerate(spec['extra_Pf_subsets'])];assert len(mapping)==33;s=fmpq_poly([0,1]);units=[s,s-2,s-4,3*s-16,2*s-3,4*s+3]
def split(p):
 ex=[]
 for f in units:
  e=0
  while p.degree()>0:
   q,r=divmod(p,f)
   if r:break
   p=q;e+=1
  ex.append(e)
 assert p.degree()==0;return str(p[0]),ex
rowschecked=0;records=[]
for old,new in mapping:
 a=cols[old];b=cols[new];assert set(a)==set(b)
 if not a:records.append({'legacy_source_key':old,'original_Pf_key':new,'both_zero':True});continue
 r=min(a);g=a[r].gcd(b[r]);num=a[r]//g;den=b[r]//g;qn,en=split(num);qd,ed=split(den)
 for row in a:assert a[row]*den==b[row]*num;rowschecked+=1
 records.append({'legacy_source_key':old,'original_Pf_key':new,'numerator_QQ':qn,'denominator_QQ':qd,'unit_factor_powers':[x-y for x,y in zip(en,ed)],'all_actual_word_rows_equal':True})
r={'status':'PASS_ALL33_LEGACY_PFAFFIAN_SOURCE_COLUMNS_EXACT_UNIT_MULTIPLES_OF_ACTUAL_ORIGINAL495_COLUMNS_AT_KAPPA3','records':records,'all_nonzero_word_rows_checked':rowschecked,'only_declared_six_factors_and_QQ_constants_in_ratios':True,'no_unknown_parameter_content_division_assumed':True,'seconds':time.monotonic()-start};Path('work/7126_legacy33_to_original495_exact_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'])
