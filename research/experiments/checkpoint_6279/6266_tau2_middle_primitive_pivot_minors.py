from pathlib import Path
import json,gzip,itertools,math,time
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau','unused'))
def parse(t):
 p=fmpq_mpoly(t,pc);assert all(e[1:]==(0,0)for e in p.monoms());d={int(e[0]):c for e,c in p.to_dict().items()};return fmpq_poly([d.get(j,0)for j in range(max(d,default=-1)+1)])
A=[];gs=[]
for a in range(3):
 obj=json.load(gzip.open('work/6231_tau2_nine_integer_positive.target'+str(a)+'.literal.json.gz','rt'));D=parse(obj['common_denominator']);Ns=list(map(parse,obj['cleared_residual_source_numerators'][-6:]));g=D
 for n in Ns:g=g.gcd(n)
 row=[-n//g for n in Ns]+[D//g if j==a else fmpq_poly([])for j in range(3)]
 assert all(not(p%g)for p in Ns+[D]);A.append(row);gs.append(g)
def det3(cols):
 return sum(((-1 if sum(p[i]>p[j]for i in range(3)for j in range(i+1,3))%2 else 1)*A[0][cols[p[0]]]*A[1][cols[p[1]]]*A[2][cols[p[2]]]for p in itertools.permutations(range(3))),fmpq_poly([]))
reports=[];g=fmpq_poly([])
for cols in itertools.combinations(range(9),3):
 d=det3(cols)
 if d:
  g=g.gcd(d);reports.append({'dependent_columns':list(cols),'degree':d.degree(),'determinant':list(map(str,d.coeffs()))})
reports.sort(key=lambda r:(r['degree'],sum(len(c)for c in r['determinant']),r['dependent_columns']))
out={'status':'EXACT_PRIMITIVE_THREE_NECESSARY_ROW_PIVOT_MINOR_DIAGNOSTIC_NOT_CLOSED_NECESSITY_COVER','primitive_rows':[[list(map(str,p.coeffs()))for p in row]for row in A],'all_nonzero_3x3_minors':reports,'all_minor_gcd':list(map(str,g.coeffs())),'row_membership_scalar_cofactors':list(map(lambda p:list(map(str,p.coeffs())),gs)),'seconds':time.monotonic()-st}
Path('work/6266_tau2_middle_primitive_pivot_minors.json').write_text(json.dumps(out,indent=2)+'\n');print('PRIMITIVE_MIDDLE_ROW_DEGREES',[[p.degree()for p in row]for row in A],flush=True);print('ALL_MINOR_GCD',g,flush=True);print('BEST_MINORS',reports[:5],flush=True)
