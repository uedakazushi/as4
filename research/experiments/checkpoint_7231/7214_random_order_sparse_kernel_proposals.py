from pathlib import Path
from flint import nmod_mat
import json,random,collections,time
start=time.monotonic();D=json.load(open('work/7200_actual_R15_child_finite_matrix.json'));p=D['prime'];proof=json.load(open('work/7209_actual_six_rechecked_report.json'));assert proof['valid_relations']==6;drops={r['drop']for r in proof['relations']};keep=[i for i,w in enumerate(D['word_rows'])if w not in drops];v=[D['row_values'][i]for i in keep];words=[D['word_rows'][i]for i in keep];ns=D['source_count'];N,dim=nmod_mat([row[:ns]for row in v],p).transpose().nullspace();B=[[int(N[i,j])for i in range(N.nrows())]for j in range(dim)];rng=random.Random(7214);records=[];seen=set();hists={};allhist=collections.Counter()
for trial in range(64):
 order=list(range(len(words)))
 if trial==1:order.reverse()
 elif trial>1:rng.shuffle(order)
 R,rank=nmod_mat([[row[i]for i in order]for row in B],p).rref();assert rank==dim;hist=collections.Counter()
 for j in range(rank):
  positions=[i for i in range(R.ncols())if int(R[j,i])];support=sorted(order[i]for i in positions);hist[len(support)]+=1;allhist[len(support)]+=1
  if not 2<=len(support)<=32 or tuple(support)in seen:continue
  seen.add(tuple(support));at={order[i]:int(R[j,i])for i in positions};cf=[at[i]for i in support];A,rr=nmod_mat([v[i][:ns]for i in support[:-1]],p).rref()
  if rr!=len(support)-1:continue
  assert all(sum(c*v[i][col]for i,c in zip(support,cf))%p==0 for col in range(len(D['keys'])))
  cols=[next(c for c in range(ns)if int(A[i,c]))for i in range(rr)];records.append(dict(rows=[words[i]for i in support],anchor_source_keys=[D['keys'][c]for c in cols],finite_coefficients=cf,trial=trial))
 if trial<2:hists[str(trial)]=dict(sorted(hist.items()))
 if(trial+1)%16==0:print('SPARSE_KERNEL_RANDOM_ORDERS',trial+1,'unique_circuit_candidates',len(records),flush=True)
records.sort(key=lambda r:(len(r['rows']),r['rows']));matrix=[[0]*len(words)for r in records];wi={w:i for i,w in enumerate(words)}
for a,r in zip(matrix,records):
 for w,c in zip(r['rows'],r['finite_coefficients']):a[wi[w]]=c
sparse_rank=nmod_mat(matrix,p).rank()if matrix else 0
out=dict(status='FINITE_64_ROW_ORDER_RREF_SPARSE_CIRCUIT_PROPOSALS_ONLY',base_finite_source='work/7200_actual_R15_child_finite_matrix.json',six_exact_unit_rows_virtually_projected='work/7209_actual_six_rechecked_report.json',rows=len(words),finite_nullity=dim,sparse_circuit_vector_rank=sparse_rank,candidate_count=len(records),candidate_support_histogram=dict(sorted(collections.Counter(len(r['rows'])for r in records).items())),initial_order_histograms=hists,candidates=records,seconds=time.monotonic()-start,scope='Finite point proposals only, no char0 upper rank or actual new rowrelation. Virtual projection uses six known exact relations; native7213actualbytesinversepending.');Path('work/7214_random_order_sparse_kernel_proposals.json').write_text(json.dumps(out,indent=2)+'\n');selected=records[:3];Path('work/7214_selected_three_proposals.json').write_text(json.dumps(selected,indent=2)+'\n');Path('work/7214_selected_three_anchors.txt').write_text(str(len(selected))+'\n'+''.join(' '.join(map(str,[len(r['rows']),*r['rows'],*r['anchor_source_keys']]))+'\n'for r in selected));print('FINITE_SPARSE_PROPOSALS_DONE',out['candidate_support_histogram'],'rank',sparse_rank,'selectedsizes',[len(x['rows'])for x in selected],'seconds',out['seconds'],flush=True)
