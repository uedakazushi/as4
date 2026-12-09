from pathlib import Path
import sys,json
sys.path.insert(0,'code');from diagonal_two_basis_cover import verify_two_basis_cover
A=json.load(open('work/4604_boundary_zero_bad_inventory.json'));B=json.load(open('work/4607_boundary_zero_permuted_bad_inventory.json'))
for r in [A,B]:r['squarefree_D_degree']=r['D_degree']
r=verify_two_basis_cover(A,B);Path('work/4608_boundary_two_basis_cover.json').write_text(json.dumps(r,indent=2)+'\n');print({k:v for k,v in r.items()if k not in ['E_coefficients','common_factors']},flush=True);print('EXCEPTION_FACTORS',[(r['degree'],r['coefficients']if r['degree']<=2 else '')for r in r['common_factors']],flush=True)
