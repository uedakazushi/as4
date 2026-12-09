from pathlib import Path
from flint import nmod_mat
import struct,gzip,json,time
start=time.monotonic();path=Path('work/7114_full495_conditional_B_fixed_kappa3_raw_univariate.bin.gz');data=gzip.open(path,'rb').read();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert(magic,ns,nt)==(0x4153344B,1203,3);at=16;cols=[];keys=[];rows=set();prime=1000000007
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',data,at);at+=8;keys.append(key);c={}
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',data,at);at+=12;p={}
  for _ in range(nn):
   e,n=struct.unpack_from('<II',data,at);at+=8;assert e<256;p[e]=int(data[at:at+n]);at+=n
  c[row]=p;rows.add(row)
 cols.append(c)
assert at==len(data);rows=sorted(rows);meta=json.load(gzip.open('work/7114_full495_conditional_B_fixed_kappa3_column_units.json.gz','rt'));from fractions import Fraction
assert all(Fraction(c['QQscalar']).denominator%prime for c in meta['columns'])
trials=[]
for point,label in [(756531399,'uncovered_irreducible15_root'),(302002885,'uncovered_irreducible7_root'),(666666674,'uncovered_3s_minus8_root'),(3,'old_generic_rankdrop_s3'),(5,'generic_s5')]:
 assert all(f%prime for f in[point,point-2,point-4,3*point-16,2*point-3,4*point+3]);powers=[pow(point,e,prime)for e in range(256)];v=[[sum(c*powers[e]for e,c in col.get(r,{}).items())%prime for r in rows]for col in cols];full=nmod_mat(v[:ns],prime).rank();aug=nmod_mat(v,prime).rank();old=nmod_mat(v[:708],prime).rank();oldaug=nmod_mat(v[:708]+v[ns:],prime).rank();q={'prime':prime,'original_tau':point,'label':label,'full1203_source_rank':full,'full1203_augmented_rank':aug,'old708_source_rank':old,'old708_augmented_rank':oldaug,'full_original495_Pf_targets_membership_diagnostic':full==aug,'not_characteristic_zero_membership_or_rank_upper_bound':True};trials.append(q);print('FINITE_ALL_ORIGINAL495_PF_AT_UNCOVERED_ROOT',q,flush=True)
r={'status':'FINITE_ALL_ORIGINAL495_PF_UNCOVERED_ROOT_DIAGNOSTIC_ONLY_NOT_A_MEMBERSHIP_PROOF','sources':ns,'targets':nt,'all_word_rows':len(rows),'trials':trials,'seconds':time.monotonic()-start};Path('work/7123_finite_all495_Pf_uncovered_root_diagnostic.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
