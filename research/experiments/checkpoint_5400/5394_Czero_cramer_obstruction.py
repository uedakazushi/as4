from pathlib import Path
import json,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=json.load(open('work/5393_Czero_quadratic_coefficient_minors.json'));c=fmpq_mpoly_ctx.get(tuple(s['variables']));H,y=c.gens();z=c.constant(0);M=[[fmpq_mpoly(q,c)for q in row]for row in s['matrix']]
def det(a):return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0])
records=[]
for ids in itertools.combinations(range(len(M)),3):
 a=[M[k][:3]for k in ids];d=det(a)
 if not d:continue
 num=[]
 for j in range(3):
  b=[row[:]for row in a]
  for k,i in enumerate(ids):b[k][j]=-M[i][3]
  num.append(det(b))
 rel=num[0]*num[2]-num[1]*num[1];sf=2*H*(3*H-y);sp=H**3-H*H*y+2;S2=sf*sf*num[0]+2*sf*sp*num[1]+sp*sp*num[2]
 print('ROWSET',ids,'DET',d.factor(),'UWV',rel.factor(),'S2',S2.factor(),flush=True);records.append({'rows':list(ids),'determinant':str(d),'U_V_W_numerators':list(map(str,num)),'rank1_square_constraint_numerator':str(rel),'P_unit_odd_square_numerator':str(S2)})
 if len(records)==3:break
Path('work/5394_Czero_cramer_obstruction.json').write_text(json.dumps({'variables':c.names(),'records':records},indent=2)+'\n')
