from pathlib import Path
import json,gzip,sys,time
sys.path.insert(0,'code')
from diagonal_original_sources import fresh_diagonal_sources
from diagonal_quadratic_coefficient_finite_algebra import verify_quadratic_coefficient_finite_algebra
source=fresh_diagonal_sources(Path.cwd());reports=[]
for label in ['fzero_quadratic','imaginary','auxiliary_quadratic']:
 literal=json.loads(gzip.decompress(Path('work/4667_'+label+'_chart0/finite_algebra_literal.json.gz').read_bytes()));r=verify_quadratic_coefficient_finite_algebra(source,literal,12,10 if label=='fzero_quadratic' else 12);r['label']=label;reports.append(r);Path('work/4675_replay_quadratic_coefficient_algebras.json').write_text(json.dumps(reports,indent=2)+'\n')
