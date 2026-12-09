from pathlib import Path
import json,sys,time
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
from diagonal_boundary_matrix import fresh_boundary_columns,monomial_rows
from full_monomial_unit_certificate import verify_full_monomial_units
st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());reports=[]
for name,folder,inventory,perm in [('original','4602_boundary_zero','4604_boundary_zero_bad_inventory',None),('permuted','4602_boundary_zero_permuted','4607_boundary_zero_permuted_bad_inventory',[4,0,7,2,5,1,6,3])]:
 lines=[]
 for f in sorted(Path('work',folder).glob('run*_pivots.txt')):lines.extend(f.read_text().splitlines()[1:])
 path=Path('work/4613_'+name+'_all_pivots.txt');path.write_text('0 '+str(len(lines))+'\n'+'\n'.join(lines)+'\n');cols=fresh_boundary_columns(source,perm);r=verify_full_monomial_units(cols,monomial_rows(),path,json.load(open('work/'+inventory+'.json'))['factors']);r['basis']=name;reports.append(r);Path('work/4613_boundary_unit_domains.json').write_text(json.dumps(reports,indent=2)+'\n');print('PASS_FULL_BOUNDARY_UNIT_DOMAIN',name,time.monotonic()-st,flush=True)
