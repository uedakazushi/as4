import sys
sys.path.insert(0,'code');sys.path.insert(0,'work')
from pathlib import Path
import sympy as s
from flint import fmpq
from exact_laurent_polynomial import LocalField,LocalPoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
params=s.symbols('x y z');G=LocalField(params,{0,1,2});x,y,z=G.context.gens()
def unit(co):return len(co.num)==1
text=Path('work/1855_primitive_fractionfree_gaussian.py').read_text();part=text[text.index('import math\nnormalization_count'):text.index('rows=[primitive_integer_row')];exec(part)
GG=GaussianMultivariateFunctionField(*params)
def image(v):return GaussianMultivariateFraction(GG,v.num,GG.polynomial_zero,v.den,False)
checks=0
for e in [(0,0,0),(2,1,0),(0,3,2),(4,2,1)]:
 for n in [1,7,12]:
  for den in [1,3,5]:
   mon=G.power(e);row={0:LocalPoly(G,mon*(x+y)*fmpq(2*n,den)),1:LocalPoly(G,mon*(z*z+1)*fmpq(3*n,den))};new=primitive_integer_row(dict(row),initial=True)
   # Primitive integer row should differ by exactly the declared coordinate unit.
   expected={0:LocalPoly(G,2*(x+y)),1:LocalPoly(G,3*(z*z+1))}
   assert new==expected
   scale=LocalPoly(G,mon*fmpq(n,den))
   for j in row:assert image(new[j])*image(scale)==image(row[j]);checks+=1
print('PASS primitive row normalization:72 independent Gaussian exact identities;only rational and declared coordinate units',checks,flush=True)
