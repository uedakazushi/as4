from pathlib import Path
from flint import nmod_mat
import json,collections,gzip,hashlib,time
start=time.monotonic();D=json.load(open('work/7200_actual_R15_child_finite_matrix.json'));p=D['prime'];ns=D['source_count'];v=D['row_values'];words=D['word_rows'];N,dim=nmod_mat([row[:ns]for row in v],p).transpose().nullspace();hist=collections.Counter();records=[]
for j in range(dim):
 support=[i for i in range(N.nrows())if int(N[i,j])];hist[len(support)]+=1;cf=[int(N[i,j])for i in support]
 assert all(sum(c*v[i][col]for i,c in zip(support,cf))%p==0 for col in range(len(D['keys'])))
 if len(support)>16:continue
 R,rank=nmod_mat([v[i][:ns]for i in support[:-1]],p).rref();assert rank==len(support)-1;cols=[next(c for c in range(ns)if int(R[i,c]))for i in range(rank)]
 records.append(dict(rows=[words[i]for i in support],anchor_source_keys=[D['keys'][c]for c in cols],finite_coefficients=cf))
records.sort(key=lambda r:(len(r['rows']),r['rows']));r=dict(status='FINITE_R15_CHILD_ROW_KERNEL_CANDIDATES_ONLY_ALL_AUGMENTED_FINITE_CHECKED',source=D['source'],finite_matrix_file='work/7200_actual_R15_child_finite_matrix.json',rows=len(words),source_columns=ns,prime=p,kappa=5,tau=7,finite_nullity=dim,support_histogram=dict(sorted(hist.items())),candidates=records,scope='Finite characteristic proposals only. No char0 rank upper bound or exact row relation. All columns including3targets verified only atonefinitepoint.',seconds=time.monotonic()-start)
Path('work/7201_current_R15_row_kernel_inventory.json').write_text(json.dumps(r,indent=2)+'\n');selected=[x for x in records if len(x['rows'])>2][:3];Path('work/7201_selected_three_polynomial_interpolation_candidates.json').write_text(json.dumps(selected,indent=2)+'\n');print(r['status'],dim,sorted(hist.items()),'selectedsizes',[len(x['rows'])for x in selected]);
with gzip.GzipFile('work/7200_actual_R15_child_finite_matrix.json.gz','wb',mtime=0)as f:f.write(Path('work/7200_actual_R15_child_finite_matrix.json').read_bytes())
