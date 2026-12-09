from pathlib import Path
import json,struct
D=json.loads(Path('work/3957_Pzero_M4_data.json').read_text());E=json.loads(Path('work/3958_Pzero_M4_closure.json').read_text());f=Path('work/3959_M4_blackbox.bin').open('wb');w=lambda x:f.write(struct.pack('<I',x));w(0x41533450);w(len(D['monomials']))
for ex in D['monomials']:
 for a in ex:w(a)
for key in ['free_columns','pivot_columns']:
 w(len(D[key]))
 for j in D[key]:w(j)
for key in ['quotient_free_indices','quotient_pivot_indices']:
 w(len(E[key]))
 for j in E[key]:w(j)
w(len(D['polynomials']))
for poly in D['polynomials']:
 w(len(poly))
 for ex,pa,num,den in poly:
  for e in ex+pa:w(e)
  f.write(struct.pack('<qQ',int(num),int(den)))
f.close();print('NATIVE_M4_DATA',Path('work/3959_M4_blackbox.bin').stat().st_size,'basis',E['quotient_basis_exponents'],'unit',E['quotient_unit'])
