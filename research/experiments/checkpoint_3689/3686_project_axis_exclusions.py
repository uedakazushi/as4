from pathlib import Path
import json,itertools,time
from flint import fmpz_poly
st=time.monotonic();D=json.load(open('work/3685_factored_axis_exclusions.json'));X=fmpz_poly([0,1]);zero=fmpz_poly([]);one=fmpz_poly([1]);cols=[[one,zero,zero]]
for j in range(max(len(v)for v in D['irreducible_factors'].values())+2):
 a,b,c=cols[-1];cols.append([c,a-X*c,b])
def determinant(A):
 z=zero
 for pm in itertools.permutations(range(3)):
  q=one
  for i,j in enumerate(pm):q*=A[i][j]
  z+=(-1)**sum(pm[i]>pm[j]for i in range(3)for j in range(i+1,3))*q
 return z
factors={};records=[]
for hfactor,cc in D['irreducible_factors'].items():
 A=[[zero for j in range(3)]for i in range(3)]
 for j in range(3):
  for k,c in enumerate(cc):
   for i in range(3):A[i][j]+=c*cols[k+j][i]
 n=determinant(A);assert n;u,ff=n.factor();record=[]
 for q,e in ff:
  if q[q.degree()]<0:q=-q
  factors[str(q)]=[int(v)for v in q.coeffs()];record.append([str(q),e])
 records.append({'h_factor_coefficients':cc,'norm_coefficients':[int(v)for v in n.coeffs()],'x_factors':record})
q=fmpz_poly([27,0,0,4]);factors[str(q)]=[27,0,0,4]
R={'status':'EXACT_CUBIC_NORMS_OF_LOCALIZATION_FACTORS','method':'Multiplication matrices in Z[x][h]/(h^3+x*h-1), basis1,h,h²; exact3x3det and ZZ factorization. Polynomial keys in h-source report use FLINT default x name; coefficient vectors fix actual variable.','source_h_factor_count':D['factor_count'],'records':records,'x_exclusion_factors':factors,'x_exclusion_factor_count':len(factors),'total_distinct_x_degree':sum(len(v)-1 for v in factors.values()),'seconds':time.monotonic()-st};Path('work/3686_projected_axis_exclusions.json').write_text(json.dumps(R,indent=2)+'\n');print({k:R[k]for k in ['status','x_exclusion_factor_count','total_distinct_x_degree','seconds']},flush=True)
