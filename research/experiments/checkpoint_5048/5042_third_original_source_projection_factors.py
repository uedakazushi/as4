from pathlib import Path
import sys,json,time
sys.path.insert(0,str(Path('code').resolve()))
from flint import fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly
st=time.monotonic();src=json.load(open('work/5041_third_geometric_norm_inventory.json'));ctx=fmpq_mpoly_ctx.get(('h',));u=fmpq_poly([0,1]);out={}
def poly(s):
 d=fmpq_mpoly(s,ctx).to_dict();return fmpq_poly([d.get((i,),0)for i in range(max((k[0]for k in d),default=0)+1)])
def cubnorm(p):
 a,b,c=[fmpq_poly([p[3*i+j]for i in range(max(0,(p.degree()-j)//3+1))])for j in range(3)]
 n=a**3+u*b**3+u*u*c**3-3*u*a*b*c
 # determinant of multiplication by a+h*b+h^2*c on 1,h,h^2, h^3=u
 m=[[a,u*c,u*b],[b,a,u*c],[c,b,a]]
 det=m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]);assert n==det and n
 return n
for k,s in enumerate(src['original_h_denominators']):
 p=poly(s);n=cubnorm(p);out['original_denominator_'+str(k)]={'h_polynomial':s,'u_norm':str(n),'u_norm_factors':[[str(f),e]for f,e in n.factor()[1]]}
raw=src['original_P_recursive_norm'];assert raw['imag']=='0';pn=poly(raw['real']);pd=poly(raw['den']);pnu=cubnorm(pn);pdu=cubnorm(pd);g=pnu.gcd(pdu);pnu=pnu/g;pdu=pdu/g
out['original_P']={'numerator':str(pnu),'denominator':str(pdu),'numerator_factors':[[str(f),e]for f,e in pnu.factor()[1]],'denominator_factors':[[str(f),e]for f,e in pdu.factor()[1]]}
record={'status':'PASS_EXACT_ORIGINAL_H_TO_U_NORMS_AND_FACTORIZATIONS','norm_formula':'a(u)^3+u*b(u)^3+u^2*c(u)^3-3u*a(u)*b(u)*c(u), determinant on1,h,h² withh³=u','data':out,'seconds':time.monotonic()-st};Path('work/5042_third_original_source_projection_factors.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],len(out),record['seconds'],flush=True)
