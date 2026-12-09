from pathlib import Path
import runpy,json,struct,itertools,time
from flint import fmpq,fmpq_mat
st=time.monotonic();n=runpy.run_path('work/6467_k2_closed_K_quadric_identities.py');Q=[n['evaluate'](p,fmpq(1,2))for p in n['Q']];P=n['evaluate'](n['P'],fmpq(1,2));K=n['evaluate'](n['K'],fmpq(1,2));Phi=[n['evaluate'](n['spec'](s),fmpq(1,2))for s in n['data']['Phi33']];V=n['V'];source=[q*V[i]*V[j]for q in Q for i in range(6)for j in range(i,6)]+Phi;target=P*K;polys=[n['normalize'](p)[0]for p in source+[target]]
def column(p):
 d={}
 for e,c in p.to_dict().items():assert sum(e[:6])==4 and e[6]==0 and c.denominator==1;d[sum(int(v)<<(4*j)for j,v in enumerate(e[:6]))]=int(c)
 return d
C=list(map(column,polys));rows=sorted(set().union(*(set(c)for c in C)));M=fmpq_mat([[c.get(r,0)for c in C[:-1]]for r in rows]);rr,rank=M.rref();chosen=[next(j for j in range(len(source))if rr[i,j])for i in range(rank)];rt,r2=fmpq_mat([[C[j].get(r,0)for r in rows]for j in chosen]).rref();assert r2==rank;minor=[rows[next(j for j in range(len(rows))if rt[i,j])]for i in range(rank)];A=fmpq_mat([[C[j].get(r,0)for j in chosen]for r in minor]);B=fmpq_mat([[C[-1].get(r,0)]for r in minor]);X=A.solve(B);passed=fmpq_mat([[C[j].get(r,0)for j in chosen]for r in rows])*X==fmpq_mat([[C[-1].get(r,0)]for r in rows]);report={'status':'PASS_EXACT_CONSTANT_QQ_ALL_ROWS_PK_MEMBERSHIP'if passed else'REJECT_EXACT_CONSTANT_QQ_DEGREE4_PK_MEMBERSHIP_NO_AS_CONCLUSION','source_count':len(source),'exact_QQ_source_rank':rank,'all_word_rows':len(rows),'tau':'1/2','conditional_space':'Six-space under originalL3+additionalA3, rank3 atthispoint; freshsourcebinding still required','seconds':time.monotonic()-st}
if passed:
 out='work/6473_half_tau_PK_actual_frame'
 with open(out+'.bin','wb')as f:
  f.write(struct.pack('<IIII',0x41533447,rank,len(rows),1));f.write(struct.pack('<'+'I'*(rank+1),*(chosen+[9000])));f.write(struct.pack('<'+'Q'*rank,*minor))
  for j in chosen+[len(source)]:
   col=C[j];f.write(struct.pack('<I',len(col)))
   for r,c in sorted(col.items()):s=str(c).encode();f.write(struct.pack('<QI',r,1));f.write(struct.pack('<II',0,len(s)));f.write(s)
 with open(out+'_proposal.txt','w')as f:
  for j in range(rank):q=X[j,0];f.write('('+str(q.numerator)+')/('+str(q.denominator)+');\n')
 report['actual_frame']=out
Path('work/6473_half_tau_PK_QQ_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
