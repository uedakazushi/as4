from pathlib import Path
from flint import nmod_mat
import json,gzip,time
start=time.monotonic();data=json.load(gzip.open('work/6833_current_finite_matrix.json.gz','rt'));projected=json.load(open('work/6835_finite_four_row_projected_planes.json'));p=data['prime'];keys=data['keys'];ns=data['source_count'];byword=dict(zip(data['word_rows'],data['row_values']));candidates=[];rejected=[]
for group in projected['projected_planes_with_at_least_four_rows']:
 base=group[:3];vectors=[byword[w]for w in base];R,rank=nmod_mat([row[:ns]for row in vectors],p).rref()
 if rank!=3:rejected.append(dict(rows=group,reason='SOURCE_BASE_RANK_NOT_THREE'));continue
 js=[next(j for j in range(ns)if int(R[i,j]))for i in range(3)];B=nmod_mat([[v[j]for j in js]for v in vectors],p)
 for word in group[3:]:
  v=byword[word];coeff=B.transpose().solve(nmod_mat([[v[j]]for j in js],p));alpha=[int(coeff[i,0])for i in range(3)]
  if all((sum(alpha[i]*vectors[i][j]for i in range(3))-v[j])%p==0 for j in range(len(keys))):candidates.append(dict(rows=[*base,word],anchor_source_keys=[keys[j]for j in js],finite_coefficients=alpha))
  else:rejected.append(dict(rows=[*base,word],reason='FOUR_FINGERPRINT_COLLISION_FAILS_FULL_AUGMENTED_FINITE_ROWS'))
lines=[str(len(candidates))]
for c in candidates:lines.append(' '.join(map(str,[*c['rows'],*c['anchor_source_keys']])))
Path('work/6836_finite_four_row_candidates.txt').write_text('\n'.join(lines)+'\n')
r=dict(status='FINITE_FULL_AUGMENTED_FOUR_ROW_CANDIDATES_ONLY_NOT_CHAR0_IDENTITIES',prime=p,kappa=data['kappa'],tau=data['tau'],projected_plane_groups=len(projected['projected_planes_with_at_least_four_rows']),candidates=candidates,rejected_projected_candidates=rejected,seconds=time.monotonic()-start,scope='All finite source and target entries verified using source-only three-column anchors. Exact polynomial cofactor identities and known-unit row coefficient remain mandatory.')
Path('work/6836_finite_four_row_candidates.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],'accepted',len(candidates),'rejected',len(rejected),'seconds',r['seconds'],flush=True)
