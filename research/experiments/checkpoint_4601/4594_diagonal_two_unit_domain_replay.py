from pathlib import Path
import json,sys,time
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
from diagonal_closed_unit_domain import verify_diagonal_unit_domain
st=time.monotonic();reports=[]
for name,prefix,inv,perm in [('original','4582_diagonal_commutative_vectors','4587_diagonal_unit_bad_inventory',None),('permuted','4589_diagonal_permuted_vectors','4591_permuted_unit_bad_inventory',[4,0,7,2,8,5,1,6,3])]:
 data=fresh_diagonal_sources(Path.cwd(),perm);meta=json.load(open('work/'+inv+'.json'));pathprefix='4586'if perm is None else'4590';base=Path('work')/prefix;r=verify_diagonal_unit_domain(data,[base/('d'+str(j)+'_coordinates.json.gz')for j in [2,3,4]],[Path('work/'+pathprefix+'_d'+str(j)+'_all_pivots.txt')for j in [2,3,4]],list(range(495)),meta['factors'],4);assert r['dimensions']==[1,9,30,47,24];r['basis_name']=name;reports.append(r);Path('work/4594_diagonal_two_unit_domain_replay.json').write_text(json.dumps(reports,indent=2)+'\n');print('PASS_FULL_CLOSED_UNIT_DOMAIN',name,time.monotonic()-st,flush=True)
