from pathlib import Path
import struct,json,time,math,hashlib,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();parent,outprefix=sys.argv[1:3];info=json.load(open('work/6306_two_parameter_top_coordinate_unit_pivot.json'));assert info['pivot_original_column_order']==list(range(12));assert info['all66x12_C_reconstruction_identities_checked']and info['inverse_denominators_only_k_tau_unit_monomials'];ctx=fmpq_mpoly_ctx.get(('k','tau'));weights=[]
for unit in info['all_selected_pivot_units']:
 assert unit['d']=='1';p=fmpq_mpoly(unit['n'],ctx);assert len(p)==1;ex,c=next(iter(p.to_dict().items()));assert c==1;weights.append(tuple(map(int,ex)))
raw=Path(parent).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B;pos=16;normalizers=[];before_degrees=[];after_degrees=[];row_weights={};path=Path(outprefix+'.bin')
with path.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344D,0,ns,nt))
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',raw,pos);pos+=8;col={};oldtau=-1
  for _ in range(nr):
   word,nn=struct.unpack_from('<QI',raw,pos);pos+=12;ee=[(word>>(4*h))&15 for h in range(12)];assert word>>48==0 and sum(ee)==4
   ak=sum(e*w[0]for e,w in zip(ee,weights));bt=sum(e*w[1]for e,w in zip(ee,weights));assert ak<=8 and bt<=4;sh=(8-ak,4-bt);row_weights[word]=sh;dd={}
   for _ in range(nn):
    ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;c=int(raw[pos:pos+nc]);pos+=nc;assert ex>>16==0;a,b=ex&255,ex>>8;oldtau=max(oldtau,b);dd[(a+sh[0],b+sh[1])]=c
   col[word]=dd
  content=math.gcd(*(abs(c)for dd in col.values()for c in dd.values()))if col else 1;mk=min((a for dd in col.values()for a,b in dd),default=0);mt=min((b for dd in col.values()for a,b in dd),default=0)
  f.write(struct.pack('<II',key,len(col)))
  for word,dd in sorted(col.items()):
   f.write(struct.pack('<QI',word,len(dd)))
   for(a,b),c in sorted(dd.items()):
    v=str(c//content).encode();f.write(struct.pack('<III',a-mk,b-mt,len(v)));f.write(v)
  normalizers.append({'key':key,'divided_positive_integer_content':str(content),'divided_k_power':mk,'divided_tau_power':mt,'is_target':j>=ns});before_degrees.append(oldtau);after_degrees.append(max((b-mt for dd in col.values()for a,b in dd),default=-1))
assert pos==len(raw)
report={'status':'EXACT_INVERTIBLE_K_TAU_MONOMIAL_WORD_ROW_TRANSFORM_AND_COLUMN_UNIT_NORMALIZATION_ONLY','parent':parent,'parent_sha256':hashlib.sha256(raw).hexdigest(),'output_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'sources':ns,'targets':nt,'top_variable_k_tau_weights':weights,'word_row_transform':'D_word=k^(8-sum e_j*k_weight_j)*tau^(4-sum e_j*tau_weight_j); degree4 words. D_word and its inverse are units whenever k*tau nonzero.','all_column_normalizers':normalizers,'target_transport':'Tnew=D_word*Told/(recorded integer*k^a*tau^b). Every source has the same D_word row operation and its own unit column factor. Invert row operation after any exact identity; no new parameter factors excluded.','max_source_tau_degree_before':max(before_degrees[:ns]),'max_source_tau_degree_after':max(after_degrees[:ns]),'sum_source_tau_degrees_before':sum(before_degrees[:ns]),'sum_source_tau_degrees_after':sum(after_degrees[:ns]),'row_weights':{str(w):list(e)for w,e in sorted(row_weights.items())},'seconds':time.monotonic()-st};Path(outprefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k not in ['all_column_normalizers','row_weights']},flush=True)
