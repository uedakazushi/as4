from pathlib import Path
import json,sys,time
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
from univariate_commutative_quotient_prefix import verify_quotient_prefix
st=time.monotonic();root=Path.cwd();data=fresh_diagonal_sources(root);base=Path('work/4582_diagonal_commutative_vectors');metadata=[]
for degree in [2,3,4]:
 pairs=[]
 for path in sorted(base.glob('d'+str(degree)+'_run*_pivots.txt')):pairs.extend(tuple(map(int,line.split()))for line in path.read_text().splitlines()[1:])
 metadata.append({'rows':[a for a,b in pairs],'columns':[b for a,b in pairs]})
r=verify_quotient_prefix(data,[base/('d'+str(i)+'_coordinates.json.gz')for i in [2,3,4]],list(range(495)),metadata,4);assert r['dimensions']==[1,9,30,47,24];r['fresh_total_seconds']=time.monotonic()-st;Path('work/4588_independent_diagonal_quotient.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['dimensions'],r['fresh_total_seconds'],flush=True)
