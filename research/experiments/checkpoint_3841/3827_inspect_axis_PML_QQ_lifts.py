from pathlib import Path
import re,json,sympy as S
from sympy.polys.modulargcd import _integer_rational_reconstruction
p=Path('work/3826_axis_selected_kernel.out');lines=p.read_text().splitlines();prime,nr,nc=map(int,lines[0].split());rows=[{}for _ in range(nr)];stats=[]
for line in lines[1:]:
 m=re.fullmatch(r'(\d+) (\d+) \[([^]]*)\]',line);assert m,line[:100];i,j=int(m[1]),int(m[2]);vv=list(map(int,m[3].split()))if m[3].strip()else[];rows[i][j]=vv
for i,row in enumerate(rows):
 allc=[c for pp in row.values()for c in pp if c];qq=[_integer_rational_reconstruction(int(c),int(prime),S.ZZ)for c in allc];counts={'row':i,'nonzero_entries':len(row),'maxdegree':max(len(pp)-1 for pp in row.values()),'nonzero_scalar_coefficients':len(allc),'failed_singleprime_RR':sum(c is None for c in qq),'target_polynomials':{str(j):row[j]for j in range(nc-3,nc)if j in row},'max_recovered_numerator_bits':max((abs(int(c.numerator)).bit_length()for c in qq if c is not None),default=0),'max_recovered_denominator_bits':max((int(c.denominator).bit_length()for c in qq if c is not None),default=0)};stats.append(counts);print(counts,flush=True)
Path('work/3827_axis_PML_lift_profile.json').write_text(json.dumps({'status':'GF_KERNEL_ONLY_SINGLEPRIME_LIFT_NOT_PROOF','prime':prime,'rows':stats},indent=2)+'\n')
