from pathlib import Path
import json,time,sympy as S
from sympy import QQ
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp
start=time.monotonic();k=S.Symbol('k');s=json.load(open('work/6085_five_resonant_curve_linear_necessities.json'));rows=[[S.sympify(t.replace('^','**'))for t in r['primitive_polynomial_linear_coefficients']]for r in s['five_linear_forms']];A=DomainMatrix.from_Matrix(S.Matrix(rows)).convert_to(QQ.poly_ring(k));print('SATURATED_FIVE_FRAME_SMITH_START',flush=True);D,U,V=smith_normal_decomp(A);assert D==U*A*V;print('SMITH_COMPLETED','seconds',time.monotonic()-start,flush=True);inverse,den=V.inv_den();Vinverse=inverse.to_Matrix()/QQ.poly_ring(k).to_sympy(den);Vm=V.to_Matrix();assert S.simplify(Vinverse*Vm-S.eye(9))==S.zeros(9)
from flint import fmpq_poly,fmpq
R=[[fmpq_poly([fmpq(str(c))for c in reversed(S.Poly(Vinverse[i,j],k).all_coeffs())])for j in range(9)]for i in range(9)];T=[[fmpq_poly([fmpq(str(c))for c in reversed(S.Poly(Vm[i,j],k).all_coeffs())])for j in range(9)]for i in range(9)];zero=fmpq_poly([]);one=fmpq_poly([1]);steps=0

def profile(v):
 degree=max(p.degree()for p in v);return degree,max(j for j,p in enumerate(v)if p.degree()==degree)
while True:
 profiles=[profile(row)for row in R[:5]];pair=next(((i,j)for i in range(5)for j in range(i)if profiles[i][1]==profiles[j][1]),None)
 if pair is None:break
 i,j=pair
 if profiles[i][0]<profiles[j][0]:i,j=j,i
 di,lp=profiles[i];dj,_=profiles[j];factor=fmpq_poly([0]*(di-dj)+[R[i][lp][R[i][lp].degree()]/R[j][lp][R[j][lp].degree()]]);R[i]=[a-factor*b for a,b in zip(R[i],R[j])]
 for h in range(9):T[h][j]=T[h][j]+factor*T[h][i]
 steps+=1;assert steps<10000
while True:
 columns=[[T[h][j]for h in range(9)]for j in range(5,9)];profiles=[profile(c)for c in columns];pair=next(((i,j)for i in range(4)for j in range(i)if profiles[i][1]==profiles[j][1]),None)
 if pair is None:break
 i,j=pair
 if profiles[i][0]<profiles[j][0]:i,j=j,i
 di,lp=profiles[i];dj,_=profiles[j];factor=fmpq_poly([0]*(di-dj)+[columns[i][lp][columns[i][lp].degree()]/columns[j][lp][columns[j][lp].degree()]]);ii,jj=5+i,5+j
 for h in range(9):T[h][ii]=T[h][ii]-factor*T[h][jj]
 R[jj]=[a+factor*b for a,b in zip(R[jj],R[ii])];steps+=1;assert steps<20000
for i in range(9):
 for j in range(9):assert sum((R[i][h]*T[h][j]for h in range(9)),zero)==(one if i==j else zero)
def enc(p):return[list(map(str,p.coeffs()))]
report={'status':'PASS_NATIVE_UNIMODULAR_COMPLETION_AND_WEAK_POPOV_FRAME_ONLY_NOT_CLOSED_NECESSITY','smith_diagonal':[str(D.to_Matrix()[i,i])for i in range(5)],'row_frame_degrees':[profile(row)[0]for row in R[:5]],'kernel_column_degrees':[profile([T[h][j]for h in range(9)])[0]for j in range(5,9)],'R_matrix_coefficients':[[list(map(str,p.coeffs()))for p in row]for row in R],'inverse_T_matrix_coefficients':[[list(map(str,p.coeffs()))for p in row]for row in T],'all81_native_polynomial_inverse_identities':True,'weak_popov_steps':steps,'seconds':time.monotonic()-start,'scope':'Candidate saturated five-L row frame has polynomial unimodular9x9completion; globallyrank5, polynomial4-kernel. NeednativeNFrowspace equality and NEWoriginalP-linear membership certificates before anyclosednecessityclaim.'};Path('work/6105_saturated_five_linear_frame.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'rows',report['row_frame_degrees'],'kernel',report['kernel_column_degrees'],'seconds',report['seconds'],flush=True)
