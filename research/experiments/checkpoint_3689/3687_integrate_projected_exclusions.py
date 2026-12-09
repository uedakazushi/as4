from pathlib import Path
import json
slug='scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration';ip=Path('research_inputs/'+slug+'.json');d=json.loads(ip.read_text());d['expected_exclusion_factor_count']=18;d['expected_squarefree_x_exclusion_degree']=294;ip.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
p=Path('code/verify_'+slug+'.py');s=p.read_text();i=s.index('def enc8(c):');code='''# Factor the finite h exclusions, then project their zero set by exact cubic norms.
from flint import fmpz_poly
import math
h_factors={}
for z in excluded:
 q=B.context(z) if False else fmpq_mpoly(z,B.context);dc=q.to_dict();n=max(m[0]for m in dc);den=math.lcm(*[int(c.denominator)for c in dc.values()]);qz=fmpz_poly([int(dc.get((k,),0)*den)for k in range(n+1)]);unit,ff=qz.factor()
 for v,e in ff:
  if v[v.degree()]<0:v=-v
  h_factors[str(v)]=[int(c)for c in v.coeffs()]
PX=fmpz_poly([0,1]);Pzero=fmpz_poly([]);Pone=fmpz_poly([1]);columns=[[Pone,Pzero,Pzero]]
for j in range(max(len(v)for v in h_factors.values())+2):
 a,b,c=columns[-1];columns.append([c,a-PX*c,b])
def determinant3(A):
 out=Pzero
 for pm in itertools.permutations(range(3)):
  q=Pone
  for i,j in enumerate(pm):q*=A[i][j]
  out+=(-1)**sum(pm[i]>pm[j]for i in range(3)for j in range(i+1,3))*q
 return out
x_factors={};norm_records=[]
for cc in h_factors.values():
 M=[[Pzero for j in range(3)]for i in range(3)]
 for j in range(3):
  for k,c in enumerate(cc):
   for i in range(3):M[i][j]+=c*columns[k+j][i]
 n=determinant3(M);assert n;unit,ff=n.factor()
 for v,e in ff:
  if v[v.degree()]<0:v=-v
  x_factors[str(v)]=[int(c)for c in v.coeffs()]
 norm_records.append({'h_coefficients':cc,'norm_x_coefficients':[int(c)for c in n.coeffs()]})
x_factors['4*x^3+27']=[27,0,0,4]
# Normalize keys by coefficient vectors, so the cubic discriminant is not duplicated.
x_factors={tuple(v):v for v in x_factors.values()};x_degree=sum(len(v)-1 for v in x_factors.values())
assert len(x_factors)==inp['expected_exclusion_factor_count'] and x_degree==inp['expected_squarefree_x_exclusion_degree']
''';s=s[:i]+code+s[i:];s=s.replace("'excluded_max_degree':max(excluded.values())","'excluded_max_degree':max(excluded.values()),'h_irreducible_factor_coefficients':list(h_factors.values()),'cubic_norm_records':norm_records,'x_exclusion_factor_coefficients':list(x_factors.values()),'x_exclusion_factor_count':len(x_factors),'squarefree_x_exclusion_degree':x_degree");s=s.replace('q=B.context(z) if False else fmpq_mpoly(z,B.context)','q=fmpq_mpoly(z,B.context)');p.write_text(s)
