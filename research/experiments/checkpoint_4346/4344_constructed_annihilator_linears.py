from pathlib import Path
import json,time
from flint import fmpq,fmpq_mat
p=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_generic_constructed_Koszul.py');s=p.read_text();a=s.index('def run_branch');b=s.index('reports=[run_branch');body=s[a:b];body=body[:body.index('    C=')]+"    return locals()\n";ns={'__file__':str(p.resolve())};exec(compile(s[:a]+body,'known_constructed_coordinates_only','exec'),ns);branches=[ns['run_branch'](br)for br in ['rational','quadratic']];indices=[1,2,3,5,6,8];free=[0,1,3,4,5,6,8,9,11];weights=[0,1,2,0,2,2,1,1,0];outs=[]
for degree in [0,1,2]:
 equations=[]
 for br,d in zip(['rational','quadratic'],branches):
  B=d['B'];V=d['V'];x=d['x'];n=d['nn'];qq=-1/n**6 if br=='rational'else -n**6;functions=[]
  for j in indices:
   val=V[free[j]]/(x**weights[j]);assert not val.b and not val.a.b;v=val.a.a;assert not v.imag
   for power in range(degree+1):functions.append((qq**power)*v)
  den=B.polynomial_one
  for f in functions:den=den*f.den/den.gcd(f.den)
  polys=[f.real*(den/f.den)for f in functions];powers=sorted({m[0]for p in polys for m in p.to_dict()});equations.extend([[p.to_dict().get((k,),fmpq(0))for p in polys]for k in powers])
 M=fmpq_mat(equations);R,rk=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rk)];vecs=[]
 for j in range(M.ncols()):
  if j in piv:continue
  v=[fmpq(0)]*M.ncols();v[j]=fmpq(1)
  for i,k in enumerate(piv):v[k]=-R[i,j]
  assert all(not sum((M[i,k]*v[k]for k in range(M.ncols())),fmpq(0))for i in range(M.nrows()));vecs.append([str(c)for c in v])
 out={'degree_bound':degree,'even_U_indices':indices,'coefficient_order':'for each U index, q powers0..degree','kernel_dimension':len(vecs),'vectors':vecs};outs.append(out);print(out,flush=True)
 if len(vecs)>=2:break
Path('work/4344_constructed_annihilator_linears.json').write_text(json.dumps({'status':'CANDIDATE_NECESSARY_LINEARS_FROM_KNOWN_POINTS_ONLY_NOT_EXHAUSTION','records':outs},indent=2)+'\n')
