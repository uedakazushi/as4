from pathlib import Path
import json,itertools,time,sys
from flint import nmod_mat,ctx as flint_context,fmpq
source=Path('work/3513_first_form_original_Pf_linear_necessity_probe.py').read_text();exec(compile(source[:source.index('targets=[P*vj')],'fresh_raw_point_Pf','exec'));flint_context.threads=4
mons=[]
for ix in itertools.combinations_with_replacement(range(12),5):
 m=[0]*12
 for j in ix:m[j]+=1
 mons.append(tuple(m))
where={m:i for i,m in enumerate(mons)};qmons=list(itertools.combinations_with_replacement(range(12),2));A=nmod_mat(len(mons),5940+78,p)
for i,q in enumerate(pfs):
 for m,c in q.to_dict().items():
  for j in range(12):mm=list(m);mm[j]+=1;A[where[tuple(mm)],12*i+j]=int(c)
for j,(a,b)in enumerate(qmons):
 for m,c in P.to_dict().items():mm=list(m);mm[a]+=1;mm[b]+=1;A[where[tuple(mm)],5940+j]=int(c)
print('FULL_P_COLON_READY',A.nrows(),A.ncols(),time.monotonic()-st,flush=True);RR,rank=A.rref();pivots={};c=0
for i in range(rank):
 while not RR[i,c]:c+=1
 pivots[c]=i;c+=1
srank=sum(j<5940 for j in pivots);image=rank-srank;K=[]
for j in range(78):
 if 5940+j in pivots:continue
 row=[0]*78;row[j]=1
 for col,r in pivots.items():
  if col>=5940:row[col-5940]=(-int(RR[r,5940+j]))%p
 K.append(row)
Dq=json.loads(__import__('gzip').decompress(Path('work/3491_global_QQ_low_quadrics_d2.json.gz').read_bytes()));Q=[]
for row in Dq['rows']:
 vec=[]
 for j in range(78):
  value=0
  for k,(a,b,c)in enumerate(Dq['parameter_monomials']):
   co=fmpq(row[j*len(Dq['parameter_monomials'])+k]);value+=int(co.numerator)*pow(int(co.denominator),-1,p)*pow(at[0],a,p)*pow(at[1],b,p)*pow(at[2],c,p)
  vec.append(value%p)
 Q.append(vec)
report={'status':'GF_POINT_FULL_DEGREE5_P_COLON_QUADRATIC_SPACE_NOT_GENERIC_QQ_PROOF','prime':p,'point':at,'source_rank':srank,'augmented_rank':rank,'P_times_quadratic_quotient_dimension':image,'necessary_quadric_kernel_dimension':len(K),'constructed_quadric_rank':nmod_mat(Q,p).rank(),'joint_quadric_rank':nmod_mat(K+Q,p).rank(),'seconds':time.monotonic()-st};Path('work/3553_full_P_colon_point_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
