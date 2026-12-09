from pathlib import Path
import sys,json
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
from diagonal_fixed_quotient_certificate import verify_fixed_quotients
source=fresh_diagonal_sources(Path.cwd());r=verify_fixed_quotients(source,{str(n):'work/4593_fixed_n'+str(n)for n in [1,-1,3]},json.load(open('work/4593_exact_fixed_diagonal_quotients.json')));Path('work/4596_fixed_literal_certificate.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
