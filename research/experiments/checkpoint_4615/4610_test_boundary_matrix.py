from pathlib import Path
import sys,json,time
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
from diagonal_boundary_matrix import fresh_boundary_columns,modular_boundary_minor
st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());rows=fresh_boundary_columns(source);assert len(rows)==1035
for linear in [[0]*8,[1]+[0]*7,[1,2,3,5,7,11,13,17]]:
 r=modular_boundary_minor(source,linear,1000000007,2);assert r['rank_GF']==330 and r['minor_determinant'];rr=modular_boundary_minor(source,linear,1000000007,2,r['selected_sources']);assert rr==r;print('RAW_BOUNDARY_POSITIVE_FULL330',linear,r['minor_determinant'],time.monotonic()-st,flush=True)
print('PASS_FRESH_RAW_BOUNDARY_MODULE',time.monotonic()-st,flush=True)
