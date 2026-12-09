from pathlib import Path
from flint import nmod_mat
import gzip,json,collections
D=json.load(gzip.open('work/6856_k5_tau7_finite_row_candidates_finite_matrix.json.gz','rt'));p=D['prime'];ns=D['source_count'];words=D['word_rows'];v=D['row_values'];N,dim=nmod_mat([row[:ns]for row in v],p).transpose().nullspace();hist=collections.Counter();records=[]
for j in range(dim):
 support=[i for i in range(N.nrows())if int(N[i,j])];hist[len(support)]+=1
 if len(support)>13:continue
 cf=[int(N[i,j])for i in support];assert all(sum(c*v[i][col]for i,c in zip(support,cf))%p==0 for col in range(len(D['keys'])))
 R,rank=nmod_mat([v[i][:ns]for i in support[:-1]],p).rref();assert rank==len(support)-1;cols=[next(c for c in range(ns)if int(R[i,c]))for i in range(rank)]
 records.append(dict(rows=[words[i]for i in support],anchor_source_keys=[D['keys'][j]for j in cols],finite_coefficients=cf))
lines=[str(len(records))]
for c in records:lines.append(' '.join(map(str,[len(c['rows']),*c['rows'],*c['anchor_source_keys']])))
Path('work/6859_higher_rank_sample_candidates.txt').write_text('\n'.join(lines)+'\n');out=dict(status='FINITE_HIGHER_OBSERVED_RANK_SAMPLE_KERNEL_CANDIDATES_ONLY',source='work/6853_actual_large_sparse_row_reduction_factorized.bin.gz',rows=len(words),source_columns=ns,prime=p,kappa=D['kappa'],tau=D['tau'],finite_nullity=dim,support_histogram=dict(sorted(hist.items())),candidates=records,scope='Observed finite rank173 is NOT a char0 upper bound; all polynomial identities still need exact verification.')
Path('work/6859_higher_rank_sample_kernel_inventory.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'nullity',dim,'hist',sorted(hist.items()),'small_candidates',len(records))
