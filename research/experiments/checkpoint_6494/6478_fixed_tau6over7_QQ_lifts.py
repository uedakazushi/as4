from pathlib import Path
import struct,json,time,hashlib
from flint import nmod_mat,fmpq_mat
st=time.monotonic();path='work/6477_fixed_k2_tau6over7_prefix_residual.bin';raw=Path(path).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B and nt==9;at=16;keys=[];cols=[]
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',raw,at);at+=8;col={}
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',raw,at);at+=12;assert nn==1;ex,nc=struct.unpack_from('<II',raw,at);at+=8;assert ex==0;col[row]=int(raw[at:at+nc]);at+=nc
 keys.append(key);cols.append(col)
assert at==len(raw);rows=sorted(set().union(*(set(c)for c in cols)));prime=1000000007;order=sorted(range(ns),key=lambda j:(len(cols[j]),max((abs(v).bit_length()for v in cols[j].values()),default=0),keys[j]));M=nmod_mat([[cols[j].get(r,0)for j in order]for r in rows],prime);rr,rank=M.rref();selected=[order[next(j for j in range(ns)if rr[i,j])]for i in range(rank)]
combined=selected+list(range(ns,ns+nt));A=nmod_mat([[cols[j].get(r,0)for j in combined]for r in rows],prime);ra,aug=A.rref();hits=[next(j for j in range(len(combined))if ra[i,j])for i in range(aug)];assert hits[:rank]==list(range(rank));free=[combined[h]for h in hits[rank:]];dependent=[j for j in range(ns,ns+nt)if j not in free];basis=selected+free;n=len(basis);ntarget=len(dependent);assert n==aug and n<len(rows)and ntarget
rt,trank=nmod_mat([[cols[j].get(r,0)for r in rows]for j in basis],prime).rref();assert trank==n;minor=[rows[next(j for j in range(len(rows))if rt[i,j])]for i in range(n)];square=fmpq_mat([[cols[j].get(r,0)for j in basis]for r in minor]);rhs=fmpq_mat([[cols[j].get(r,0)for j in dependent]for r in minor]);sol=square.solve(rhs)
allsource=fmpq_mat([[cols[j].get(r,0)for j in basis]for r in rows]);alltarget=fmpq_mat([[cols[j].get(r,0)for j in dependent]for r in rows]);assert allsource*sol==alltarget,'EXACT_QQ_ALL_WORD_ROWS_REJECT'
out='work/6478_fixed_tau6over7_actual_small_frame';included=basis+dependent;allrows=sorted(set().union(*(set(cols[j])for j in included)));assert set(allrows)==set(rows)
with open(out+'.bin','wb')as f:
 f.write(struct.pack('<IIII',0x41533447,n,len(allrows),ntarget));f.write(struct.pack('<'+'I'*len(included),*(keys[j]for j in included)));f.write(struct.pack('<'+'Q'*n,*minor))
 for j in included:
  f.write(struct.pack('<I',len(cols[j])))
  for row,c in sorted(cols[j].items()):s=str(c).encode();f.write(struct.pack('<QI',row,1));f.write(struct.pack('<II',0,len(s)));f.write(s)
with open(out+'_proposal.txt','w')as f:
 for j in range(ntarget):
  for i in range(n):q=sol[i,j];f.write('('+str(q.numerator)+')/('+str(q.denominator)+');\n')
scales={u['key']:u for u in json.load(open('work/6477_fixed_k2_tau6over7_prefix_report.json'))['target_unit_scales']};assert all(not any(u['factor_powers'])for u in scales.values())
input_norms={u['key']:u['positive_integer_divisor']for u in json.load(open('work/6477_fixed_k2_tau6over7_source_report.json'))['all_nonzero_integer_normalizers']};assert len({input_norms[keys[j]]for j in range(ns,ns+nt)})==1,'ALL_NINE_PW_INPUTS_MUST_SHARE_THE_SAME_P_NORMALIZATION'
from flint import fmpq
embedding=[None]*9;freeindices=[j-ns for j in free]
for i,j in enumerate(freeindices):embedding[j]=[str(int(i==q))for q in range(len(free))]
for h,j in enumerate(dependent):
 coeff=[]
 for q,fj in enumerate(free):coeff.append(str(sol[rank+q,h]*fmpq(scales[keys[fj]]['QQscalar'])/fmpq(scales[keys[j]]['QQscalar'])))
 embedding[j-ns]=coeff
report={'status':'PASS_SMALL_CONSTANT_QQ_ALL_RESIDUAL_WORD_ROWS_KERNEL_LIFTS_PENDING_NATIVE_INTEGER_NEGATIVE_AND_ORIGINAL_BINDING','source_binary':path,'source_binary_sha256':hashlib.sha256(raw).hexdigest(),'finite_guided_actual_source_basis_count':rank,'finite_guided_augmented_count':aug,'free_Pw_keys_LEFT_NONVANISHING':[keys[j]for j in free],'dependent_Pw_keys':[keys[j]for j in dependent],'full_original_W9_embedding_in_free_coordinates':embedding,'all_residual_word_rows_checked_QQ':len(rows),'minor_word_rows':minor,'actual_source_keys':[keys[j]for j in selected],'G_binary_sha256':hashlib.sha256(Path(out+'.bin').read_bytes()).hexdigest(),'scope':'Free Pw columns are left variables, NEVER vanishing sources. Embedding describes kernel of the derived monic necessary relations; all original Q/Pf/P must still be imposed, no sufficiency or source-rank upper bound assumed.','seconds':time.monotonic()-st};Path('work/6478_fixed_tau6over7_QQ_kernel_lifts.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k not in ['full_original_W9_embedding_in_free_coordinates','minor_word_rows','actual_source_keys']},flush=True)
