from pathlib import Path
from flint import nmod_mat
import json,collections,time
start=time.monotonic();D=json.load(open('work/7200_actual_R15_child_finite_matrix.json'));p=D['prime'];ns=D['source_count'];v=D['row_values'];words=D['word_rows'];N,dim=nmod_mat([row[:ns]for row in v],p).transpose().nullspace();B=nmod_mat([[int(N[i,j])for i in range(N.nrows())]for j in range(dim)],p);records=[];seen=set();hists={}
for name,order in [('forward',list(range(len(words)))),('reverse',list(reversed(range(len(words)))) )]:
 A=nmod_mat([[int(B[i,j])for j in order]for i in range(dim)],p);R,rank=A.rref();assert rank==dim;hist=collections.Counter()
 for j in range(rank):
  support=sorted(order[i]for i in range(R.ncols())if int(R[j,i]));hist[len(support)]+=1
  if not 2<=len(support)<=16:continue
  cf=[int(R[j,order.index(i)])for i in support];assert all(sum(c*v[i][col]for i,c in zip(support,cf))%p==0 for col in range(len(D['keys'])))
  if tuple(support)in seen:continue
  A,rr=nmod_mat([v[i][:ns]for i in support[:-1]],p).rref()
  if rr!=len(support)-1:continue
  cols=[next(c for c in range(ns)if int(A[i,c]))for i in range(rr)];seen.add(tuple(support));records.append(dict(rows=[words[i]for i in support],anchor_source_keys=[D['keys'][c]for c in cols],finite_coefficients=cf,finite_discovery_order=name))
 hists[name]=dict(sorted(hist.items()))
records.sort(key=lambda r:(len(r['rows']),r['rows']));out=dict(status='FINITE_R15_KERNEL_BASIS_RREF_SPARSIFICATION_CANDIDATES_ONLY',source=D['source'],finite_nullity=dim,support_histograms=hists,candidates=records,scope='RREF ofthe actual finite kernel BASIS, notofthe originalsource rows. Sparse finite proposals only. Characteristic-zero relations notyetchecked.',seconds=time.monotonic()-start);Path('work/7202_RREF_sparsified_R15_row_kernel_inventory.json').write_text(json.dumps(out,indent=2)+'\n');selected=[x for x in records if len(x['rows'])>2][:3];Path('work/7202_selected_three_interpolation_candidates.json').write_text(json.dumps(selected,indent=2)+'\n');print(out['status'],hists,'selectedsizes',[len(x['rows'])for x in selected])
# Compact literal frame extractor input: union of source-only anchors and supported rows.
needed={}
for x in selected:
 for key in x['anchor_source_keys']:needed.setdefault(key,set()).update(x['rows'])
Path('work/7202_selected_anchor_rows.txt').write_text(str(len(needed))+'\n'+''.join(str(key)+' '+str(len(rows))+' '+' '.join(map(str,sorted(rows)))+'\n'for key,rows in sorted(needed.items())))
