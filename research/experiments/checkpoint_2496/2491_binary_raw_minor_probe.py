"""Prototype exact raw space/ideal maximal-minor norm gcd; no uniform theorem claimed."""
import sys,json,gzip,time,itertools,random,argparse,hashlib
from pathlib import Path
sys.path.insert(0,'code')
from flint import fmpq,fmpq_poly,nmod_mat
start_raw=time.monotonic();setup_path=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.py');setup_src=setup_path.read_text();exec(compile(setup_src[:setup_src.index('point_minors=[]')],str(setup_path),'exec'))
parser=argparse.ArgumentParser();parser.add_argument('--label',type=int,default=25);parser.add_argument('--degree',type=int,default=1);parser.add_argument('--trials',type=int,default=8);args=parser.parse_args();label_id=args.label;degree_id=args.degree
ref=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open_certificate.json').read_text());subsets={int(j):ids for j,ids in data['ideal_point_subsets'].items()};expected_rank=ref['filtration']['ideal_dimensions'][str(label_id)][degree_id];TT=t*t;low_expr=t*(TT-1)*(TT-2)*(TT-4)*(4*TT-7)*(TT-7)*(TT*TT-25*TT+36)*(625*TT*TT-3074*TT+7921)*(TT*TT-8*TT+25)*(TT*TT-4*TT+9)*(TT*TT-20*TT+28)
def upoly(poly):
 dd=poly.to_dict();size=max((int(m[0])for m in dd),default=0)+1;out=[fmpq(0)]*size
 for m,c in dd.items():out[int(m[0])]=c
 return fmpq_poly(out)
LOW=upoly(B(low_expr).real)
def monic(poly):return poly/poly[poly.degree()]if poly else poly
def strip_low(poly):
 while poly and poly.degree()>0:
  common=poly.gcd(LOW)
  if common.degree()==0:break
  quotient,remainder=divmod(poly,common);assert not remainder;poly=quotient
 return monic(poly)
def enc(poly):return[str(poly[j])for j in range(poly.degree()+1)]if poly else[]
def norm_polynomial(co):
 for step in range(4):co=co.norm()
 assert co
 if co.imag:num=upoly(co.real*co.real+co.imag*co.imag);den=upoly(co.den*co.den)
 else:num=upoly(co.real);den=upoly(co.den)
 common=num.gcd(den);num,rn=divmod(num,common);den,rd=divmod(den,common);assert not rn and not rd
 assert strip_low(den).degree()==0,('UnexpectedNormDenominator',den.degree())
 return monic(num),monic(den)
def determinant(mm):
 size=len(mm);left=[list(row)for row in mm];det=Q.one
 for col in range(size):
  choice=next((j for j in range(col,size)if left[j][col]and left[j][col].norm()),None)
  if choice is None:return Q.zero
  if choice!=col:left[col],left[choice]=left[choice],left[col];det=-det
  pivot=left[col][col];det*=pivot
  for row in range(col+1,size):
   if not left[row][col]:continue
   co=left[row][col]/pivot;left[row][col]=Q.zero
   for j in range(col+1,size):left[row][j]-=co*left[col][j]
 return det
# Degree one uses the original E1 coordinates. Higher degrees use raw contraction images.
if degree_id==1:
 raw_rows=[points[j]for j in subsets[label_id]];ncols=4
else:
 if degree_id==2:
  suffix_maps=[[(1,1),(4,1)],[(3,1),(12,1)],[(7,1),(13,1)],[(11,1),(14,1)],[(15,1)],[(5,1)]]
  target=[[sum((wd[16*word+k]*co for k,co in selection),Q.zero)for selection in suffix_maps]for word in range(16)];ncols=6
 else:
  ncols=4**(4-degree_id);target=[wd[word*ncols:(word+1)*ncols]for word in range(4**degree_id)]
 raw_rows=[]
 for pid in subsets[label_id]:
  generator=points[pid]
  for word in range(4**(degree_id-1)):
   raw_rows.append([sum((generator[k]*target[4*word+k][col]for k in range(4)if generator[k]),Q.zero)for col in range(ncols)])
mod_rows=[[sample(co)for co in row]for row in raw_rows];numeric_rank=nmod_mat(mod_rows,prime).rank();assert numeric_rank==expected_rank
print('RAW_RANK_MATRIX_READY',label_id,degree_id,'SHAPE',len(raw_rows),ncols,'RANK',expected_rank,'SECONDS',time.monotonic()-start_raw,flush=True)
records=[];running=None;seen=set();rng=random.Random(24910000+100*label_id+degree_id)
for trial in range(args.trials):
 row_order=list(range(len(raw_rows)));col_order=list(range(ncols))
 if trial:rng.shuffle(row_order);rng.shuffle(col_order)
 sample_matrix=nmod_mat([[mod_rows[i][j]for j in col_order]for i in row_order],prime);rr,rank0=sample_matrix.rref();cc=[next(j for j in range(rr.ncols())if rr[k,j])for k in range(rank0)];rt,rank1=sample_matrix.transpose().rref();rri=[next(j for j in range(rt.ncols())if rt[k,j])for k in range(rank1)];assert rank0==rank1==expected_rank;selected_rows=[row_order[j]for j in rri];selected_cols=[col_order[j]for j in cc];key=(tuple(sorted(selected_rows)),tuple(sorted(selected_cols)))
 if key in seen:continue
 seen.add(key);minor=[[raw_rows[i][j]for j in selected_cols]for i in selected_rows];print('RAW_MINOR_DETERMINANT_START',trial,selected_rows,selected_cols,'SECONDS',time.monotonic()-start_raw,flush=True);det=determinant(minor)
 if not det:print('SKIP_NONUNIT_GENERIC_MINOR',trial,flush=True);continue
 print('RAW_MINOR_NORM_START',trial,'SECONDS',time.monotonic()-start_raw,flush=True)
 try:num,den=norm_polynomial(det)
 except AssertionError as exc:
  print('RAW_MINOR_NORM_FAILURE',trial,str(exc),flush=True);raise
 extra=strip_low(num);running=extra if running is None else monic(running.gcd(extra));rec={'trial':trial,'selected_rows':selected_rows,'selected_columns':selected_cols,'norm_numerator':enc(num),'norm_denominator':enc(den),'norm_extra_after_LOW':enc(extra),'running_extra_gcd':enc(running)};records.append(rec)
 report={'scope':'Exactrawmatrixlower-rank normgcdcertificate prototype only; genericupperandallmatrixcoverage notyetintegrated','label':label_id,'degree':degree_id,'shape':[len(raw_rows),ncols],'expected_generic_rank':expected_rank,'status':'PASS_LOWER_RANK_OFF_LOW'if running.degree()==0 else'PARTIAL_EXTRA_FACTOR','trials':records,'seconds':time.monotonic()-start_raw};dest=Path(f'work/2491_raw_rank_{label_id}_{degree_id}.json.gz');tmp=dest.with_suffix('.tmp');tmp.write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));tmp.replace(dest);print('RAW_MINOR_NORM_GCD',trial,'NUMDEG',num.degree(),'EXTRADEG',extra.degree(),'GCDDEG',running.degree(),'SECONDS',time.monotonic()-start_raw,flush=True)
 if running.degree()==0:break
print('RAW_RANK_PROBE_FINISHED',label_id,degree_id,'REMAINING_EXTRA_GCD_DEGREE',None if running is None else running.degree(),'SECONDS',time.monotonic()-start_raw,flush=True)
