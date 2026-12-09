from pathlib import Path
import sys,json,gzip
sys.path.insert(0,'code');import exact_multivariate_hilbert as H
orig=H.quotient;rows=[]
def rec(data,ncols,K):
 co,free,piv=orig(data,ncols,K)
 def literal(v):return [str(v.real),str(v.imag),str(v.den)]
 rows.append({'ncols':ncols,'free_columns':free,'coordinates':{str(i):{str(j):literal(v)for j,v in row.items()}for i,row in co.items()}})
 print('RECORDED_QUOTIENT',ncols,len(free),flush=True);Path('work/4512_discriminant_growth_coordinate_maps.json.gz').write_bytes(gzip.compress((json.dumps({'degree_quotients':rows})+'\n').encode(),mtime=0));return co,free,piv
H.quotient=rec
source=Path('work/4501_discriminant_rational_growth.py').read_text().replace('4501_discriminant_rational_growth.json','4512_discriminant_rational_growth.json');exec(compile(source,'work/4512_actual_growth.py','exec'))
