from pathlib import Path
import json,time,math,sympy as S
from sympy import QQ
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp
from flint import fmpq_poly,fmpq,fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();s=json.load(open('work/6110_global_four_space.json'));cx=fmpq_mpoly_ctx.get(('z0','z1','z2','z3','k'));rows=[]
for text in s['candidate_further_linear_forms']:
 row=[{}for _ in range(4)]
 for ex,c in fmpq_mpoly(text,cx).to_dict().items():
  assert sum(ex[:4])==1;i=next(i for i in range(4)if ex[i]);row[i][int(ex[4])]=str(c)
 rows.append([fmpq_poly([fmpq(dd.get(e,'0'))for e in range(max(dd,default=-1)+1)])for dd in row])
k=S.Symbol('k');A=DomainMatrix.from_Matrix(S.Matrix([[sum(S.Rational(str(c))*k**e for e,c in enumerate(p.coeffs()))for p in row]for row in rows])).convert_to(QQ.poly_ring(k))
D,U,V=smith_normal_decomp(A);assert D==U*A*V
inv,den=V.inv_den();Ri=inv.to_Matrix()/QQ.poly_ring(k).to_sympy(den);Ti=V.to_Matrix()
R=[[fmpq_poly([fmpq(str(c))for c in reversed(S.Poly(Ri[i,j],k).all_coeffs())])for j in range(4)]for i in range(4)]
T=[[fmpq_poly([fmpq(str(c))for c in reversed(S.Poly(Ti[i,j],k).all_coeffs())])for j in range(4)]for i in range(4)]
zero=fmpq_poly([]);one=fmpq_poly([1]);steps=0
def profile(v):
 d=max(p.degree()for p in v);return d,max(j for j,p in enumerate(v)if p.degree()==d)
while True:
 profiles=[profile(row)for row in R[:2]];pair=next(((i,j)for i in range(2)for j in range(i)if profiles[i][1]==profiles[j][1]),None)
 if pair is None:break
 i,j=pair
 if profiles[i][0]<profiles[j][0]:i,j=j,i
 di,lp=profiles[i];dj,_=profiles[j];factor=fmpq_poly([0]*(di-dj)+[R[i][lp][di]/R[j][lp][dj]])
 R[i]=[a-factor*b for a,b in zip(R[i],R[j])]
 for h in range(4):T[h][j]+=factor*T[h][i]
 steps+=1;assert steps<10000
while True:
 columns=[[T[h][j]for h in range(4)]for j in range(2,4)];profiles=[profile(c)for c in columns];pair=next(((i,j)for i in range(2)for j in range(i)if profiles[i][1]==profiles[j][1]),None)
 if pair is None:break
 i,j=pair
 if profiles[i][0]<profiles[j][0]:i,j=j,i
 di,lp=profiles[i];dj,_=profiles[j];factor=fmpq_poly([0]*(di-dj)+[columns[i][lp][di]/columns[j][lp][dj]]);ii,jj=2+i,2+j
 for h in range(4):T[h][ii]-=factor*T[h][jj]
 R[jj]=[a+factor*b for a,b in zip(R[jj],R[ii])];steps+=1;assert steps<20000
for i in range(4):
 for j in range(4):assert sum((R[i][h]*T[h][j]for h in range(4)),zero)==(one if i==j else zero)
def expr(p):return str(sum(S.Rational(str(c))*k**e for e,c in enumerate(p.coeffs()))).replace('**','^')
B=[]
for row in R[:2]:
 D=math.lcm(*(int(c.denominator)for p in row for c in p.coeffs()));g=math.gcd(*(abs(int(c*D))for p in row for c in p.coeffs()));B.append([p*fmpq(D,g)for p in row])
kernel=[[T[i][j]for j in range(2,4)]for i in range(4)];D=math.lcm(*(int(c.denominator)for row in kernel for p in row for c in p.coeffs()));kernel=[[p*D for p in row]for row in kernel]
for row in rows+B:
 for j in range(2):assert not sum((row[i]*kernel[i][j]for i in range(4)),zero)
report={'status':'PASS_NATIVE_GLOBAL_RANK2_POLYNOMIAL_FRAME_NOT_YET_CLOSED_NECESSITY','primitive_two_linear_rows':[[expr(p)for p in row]for row in B],'global_two_kernel_matrix':[[expr(p)for p in row]for row in kernel],'R_matrix_coefficients':[[list(map(str,p.coeffs()))for p in row]for row in R],'inverse_T_matrix_coefficients':[[list(map(str,p.coeffs()))for p in row]for row in T],'smith_diagonal':[str(D.to_Matrix()[i,i])for i in range(2)]if False else [],'all16_polynomial_inverse_identities':True,'all_old_and_new_rows_times_kernel_zero':True,'row_degrees':[profile(row)[0]for row in B],'kernel_column_degrees':[profile([kernel[i][j]for i in range(4)])[0]for j in range(2)],'seconds':time.monotonic()-start}
Path('work/6111_global_two_frame.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'rowdegrees',report['row_degrees'],'kerneldegrees',report['kernel_column_degrees'],'seconds',report['seconds'],flush=True)
