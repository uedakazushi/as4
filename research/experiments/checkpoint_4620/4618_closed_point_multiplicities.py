from pathlib import Path
import gzip,json,time
from flint import fmpq,fmpq_mat,fmpq_poly
st=time.monotonic();reports=[]
for value in ['0','2','5/3','7','-2']:
 d=json.loads(gzip.decompress(Path('work/4617_closed_n'+value.replace('/','_')+'/finite_algebra_literal.json.gz').read_bytes()));M=[fmpq_mat([[fmpq(c)for c in row]for row in mat])for mat in d['multiplication_matrices']];E=fmpq_mat([[fmpq(c)for c in row]for row in d['Punit_idempotent']]);_,length=E.rref();expected=8 if value in ['5/3','7']else 12;found=False
 for coeff in [[1,2,3,5,7,11,13,17],[2,3,5,7,11,13,17,19],[3,1,4,1,5,9,2,6]]:
  for shift in [1,2,3,5]:
   L=shift*E
   for c,B in zip(coeff,M):L=L+c*(E*B)
   cp=L.charpoly();zero_mult=next(j for j,c in enumerate(cp.coeffs())if c)
   if zero_mult!=24-length:continue
   g=cp//(fmpq_poly([0,1])**zero_mult);co,fs=g.factor();geom=sum(f.degree()for f,e in fs)
   if geom!=expected:continue
   r={'n':value,'Punit_length':length,'Punit_geometric_points':int(geom),'linear_coefficients':coeff,'shift_on_Punit':shift,'factors':[{'coefficients':list(map(str,f.coeffs())),'residue_degree':int(f.degree()),'local_length':int(e)}for f,e in fs]};reports.append(r);found=True;print('GEOMETRIC_LOCAL_LENGTHS',value,[(f.degree(),e)for f,e in fs],time.monotonic()-st,flush=True);break
  if found:break
 assert found,('NO_SEPARATING_ELEMENT_YET',value);Path('work/4618_closed_point_multiplicities.json').write_text(json.dumps(reports,indent=2)+'\n')
