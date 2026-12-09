"""Deterministic finite fingerprints propose triples; no char0 claims."""
from pathlib import Path
import json,gzip,itertools,time
start=time.monotonic();data=json.load(gzip.open('work/6805_thirteen_unit_redundant_row_candidates_finite_matrix.json.gz','rt'));p=data['prime'];drop=set(json.load(open('work/6813_actual_exact_row_reduction_report.json'))['removed_rows'])|set(json.load(open('work/6818_actual_exact_three_row_reduction_report.json'))['removed_rows']);pairs=[(word,tuple(values))for word,values in zip(data['word_rows'],data['row_values'])if word not in drop];keys=data['keys'];ns=data['source_count'];words=[w for w,v in pairs];values=[v for w,v in pairs]
state=0x7138AF25
weights=[]
for _ in range(4):
 row=[]
 for _ in keys:
  state^=(state<<13)&0xffffffff;state^=state>>17;state^=(state<<5)&0xffffffff;state&=0xffffffff;row.append(state%p)
 weights.append(row)
fingerprints=[tuple(sum(a*b for a,b in zip(v,w))%p for w in weights)for v in values];coords=list(itertools.combinations(range(4),2));lines={};projected_degenerate_pairs=0
for i,j in itertools.combinations(range(len(words)),2):
 a,b=fingerprints[i],fingerprints[j];plucker=tuple((a[u]*b[v]-a[v]*b[u])%p for u,v in coords);first=next((x for x in plucker if x),None)
 if first is None:projected_degenerate_pairs+=1;continue
 iv=pow(first,-1,p);line=tuple(x*iv%p for x in plucker)
 if line not in lines:lines[line]=[i,j]
 else:lines[line].extend([i,j])
line_candidates=[sorted(set(rows))for rows in lines.values()if len(rows)>2];triples=[];verified_lines=[];rejected_rows=0
for rowids in line_candidates:
 i,j=rowids[:2];a,b=values[i],values[j];anchor=None
 for u in range(ns):
  if not a[u]and not b[u]:continue
  for v in range(u+1,ns):
   determinant=(a[u]*b[v]-a[v]*b[u])%p
   if determinant:anchor=(u,v,determinant);break
  if anchor:break
 if anchor is None:continue
 u,v,det=anchor;iv=pow(det,-1,p);good=[i,j]
 for h in rowids[2:]:
  c=values[h];alpha=(c[u]*b[v]-c[v]*b[u])*iv%p;beta=(a[u]*c[v]-a[v]*c[u])*iv%p
  if all((alpha*x+beta*y-z)%p==0 for x,y,z in zip(a,b,c)):
   triples.append(dict(rows=[words[i],words[j],words[h]],anchor_source_keys=[keys[u],keys[v]],finite_alpha=alpha,finite_beta=beta));good.append(h)
  else:rejected_rows+=1
 if len(good)>2:verified_lines.append([words[h]for h in good])
text=[str(len(triples))]
for t in triples:text.append(' '.join(map(str,[*t['rows'],*t['anchor_source_keys']])))
Path('work/6831_finite_three_row_candidates.txt').write_text('\n'.join(text)+'\n')
r=dict(status='FINITE_THREE_ROW_SYZYGY_CANDIDATES_ONLY_NOT_CHAR0_IDENTITIES',prime=p,kappa=data['kappa'],tau=data['tau'],input_finite_matrix='work/6805_thirteen_unit_redundant_row_candidates_finite_matrix.json.gz',certified_pair_rows_removed=sorted(drop),remaining_rows=len(words),fingerprint_dimension=4,deterministic_xorshift_seed='0x7138AF25',projected_degenerate_pairs=projected_degenerate_pairs,projected_candidate_lines=len(line_candidates),full_finite_augmented_row_lines=verified_lines,full_finite_triples=triples,rejected_projected_rows=rejected_rows,seconds=time.monotonic()-start,scope='Source-only anchor minors and all augmented finite entries checked; actual rational polynomial syzygies/unit coefficients/negatives must still be verified before row deletion.')
Path('work/6831_finite_three_row_candidates.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],'projected_lines',len(line_candidates),'actual_finite_triples',len(triples),'max_line',max(map(len,verified_lines),default=0),'seconds',r['seconds'],flush=True)
