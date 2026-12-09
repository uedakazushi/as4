"""Descend the full original twelve-phase source to QQ(i)(n,t).

J swaps (a,d),(b,c) and the two nil lines. With xi^2=t^2-4,
J-even phase directions and xi*J-odd directions descend after an actual
GL4 generator change. Neither normal nil nor ThreeL is imposed. Native100degree/40000bits,
100000terms/1000000products,120s stages/600s whole/2GiB. WIP only.
"""
import functools,itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from first_I_reflected_regular_points import ROOT,archive
from first_I_primitive_tower_rows import encode


def construct(component='GEN'):
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);nn,ss=sp.symbols('n s');K=Field(nn,ss);s=K(ss);n=K(nn);E=NativeQuadraticFunctionField(K,s*s-4);xi=E.generator;zero,one=K.zero,K.one;ez,eo=E.zero,E.one;ii=K('I');pairs4=list(itertools.combinations(range(4),2));pairs12=list(itertools.combinations(range(12),2));D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');jd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');J=sp.Matrix([[sp.cancel(sp.sympify(c).subs({'x':nn,'y':nn,'t':ss}))for c in row]for row in jd['reflection_T']]);Scols=[];signs=[]
    for sign in[1,-1]:
        vv=(J-sign*sp.eye(12)).nullspace();assert len(vv)==(5 if sign==1 else 7)
        for v in vv:
            den=sp.lcm([sp.denom(sp.cancel(a))for a in v]);v=v.applyfunc(lambda a:sp.cancel(a*den));Scols.append(v);signs.append(sign)
    S0=sp.Matrix.hstack(*Scols);assert(J*S0-S0*sp.diag(*signs)).applyfunc(sp.expand)==sp.zeros(12);Sdet=sp.factor(S0.det());assert Sdet!=0;print('GENERAL_J_PHASE_BASIS',str(Sdet),'seconds',time.monotonic()-start,flush=True);phase=[[E(K(S0[i,j]))*(eo if signs[j]==1 else xi)for j in range(12)]for i in range(12)];pc=fmpq_mpoly_ctx.get(('x','y','t'));qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
    def scalar(text):return sum((K(str(c))*n**int(m[0]+m[1])*s**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),zero)
    kernel=[[scalar(c)for c in row]for row in D['global_kernel_numerator']];Cold=[[[ez for a in range(12)]for b in range(12)]for j in range(12)]
    for k,(a,b)in enumerate(pairs12):
        for j in range(12):Cold[j][a][b]=sum((phase[m][j]*kernel[k][m]for m in range(12)),ez);Cold[j][b][a]=-Cold[j][a][b]
    # G has columns a+d,b+c,(a-d)/xi,(b-c)/xi; X=G inverse.
    X=[[eo/2,ez,ez,eo/2],[ez,eo/2,eo/2,ez],[xi/2,ez,ez,-xi/2],[ez,xi/2,-xi/2,ez]];U=[[ez]*6 for j in range(6)];U[0][0]=U[3][0]=eo;U[1][1]=eo;U[2][2]=eo;U[4][2]=-eo;U[5][3]=eo;U[2][3]=U[4][3]=E(n/2);U[0][4]=xi;U[3][4]=-xi;U[2][5]=U[4][5]=xi;Ui=[[ez]*6 for j in range(6)];Ui[0][0]=Ui[0][3]=eo/2;Ui[1][1]=eo;Ui[2][2]=eo/2;Ui[2][4]=-eo/2;Ui[3][5]=eo;Ui[4][0]=eo/(2*xi);Ui[4][3]=-eo/(2*xi);Ui[5][2]=Ui[5][4]=eo/(2*xi);Ui[5][5]=-E(n)/(2*xi);assert all(sum((Ui[i][k]*U[k][j]for k in range(6)),ez)==int(i==j)for i in range(6)for j in range(6));A=[[X[i][a]*X[j][b]-X[i][b]*X[j][a]for a,b in pairs4]for i,j in pairs4];T=[[ez]*12 for j in range(12)]
    for i in range(6):
        for j in range(6):T[i][j]=Ui[i][j];T[i+6][j+6]=A[i][j]
    print('GENERAL_ORIGINAL_C_PREPARED',time.monotonic()-start,flush=True)
    Cbase=[]
    for j in range(12):
        B=[[sum((T[a][k]*Cold[j][k][b]for k in range(12)if T[a][k]),ez)for b in range(12)]for a in range(12)];C=[[sum((B[a][k]*T[b][k]for k in range(12)if T[b][k]),ez)for b in range(12)]for a in range(12)];assert all(not c.b for row in C for c in row),'whole tensor C did not descend';Cbase.append([[c.a for c in row]for row in C])
    print('GENERAL_FULL_C_XI_DESCENT_CHECKED',time.monotonic()-start,flush=True)
    Fold=[[ez]*6 for j in range(16)];specs=[[(1,eo/2),(4,eo/2)],[(3,eo/2),(12,eo/2)],[(7,eo/2),(13,eo/2),(0,-eo)],[(11,eo/2),(14,eo/2)],[(15,eo),(2,-eo/2),(8,-eo/2)],[(5,eo),(10,eo),(0,E(n)),(2,E(n/2)),(8,E(n/2)),(6,E(s/2)),(9,E(s/2))]]
    for j,row in enumerate(specs):
        for a,c in row:Fold[a][j]=c
    Fnew=[[zero]*12 for j in range(16)]
    for a,b in itertools.product(range(4),repeat=2):
        transformed=[sum((X[a][c]*X[b][d]*Fold[4*c+d][j]for c,d in itertools.product(range(4),repeat=2)if X[a][c]and X[b][d]),ez)for j in range(6)]
        for j in range(6):
            z=sum((transformed[k]*U[k][j]for k in range(6)if U[k][j]),ez);assert not z.b;Fnew[4*a+b][j]=z.a
    for j,(a,b)in enumerate(pairs4,6):Fnew[4*a+b][j]=ii;Fnew[4*b+a][j]=-ii
    report={'status':'EXACT_FULL_ORIGINAL_J_DESCENT_WITHOUT_NORMAL_OR_THREEL_ASSUMPTION',
      'parameters':['n','s'],'xi_square':'s2-4',
      'original_J_phase_eigenbasis_det':str(Sdet),
      'original_J_phase_eigenbasis':[[str(c)for c in row]for row in S0.tolist()],
      'original_phase_to_descended_phase':[[encode(c)for c in row]for row in phase],
      'actual_generator_change_inverse':[[encode(c)for c in row]for row in X],
      'actual_symmetric_frame_change':[[encode(c)for c in row]for row in U],
      'actual_descended_frame':[[encode(c)for c in row]for row in Fnew],
      'actual_descended_C_basis':[[[encode(c)for c in row]for row in C]for C in Cbase],
      'all1728_C_coefficients_xi_odd_part_zero':True,
      'native_max_degree':K.max_degrees,'native_products':K.multiplications,
      'seconds':time.monotonic()-start}
    signal.alarm(0);assert time.monotonic()-start<120
    (ROOT/'work/first_I_diagonal_full_original_J_descended_source.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],'seconds',time.monotonic()-start,'native',K.max_degrees,'products',K.multiplications,flush=True);return report


if __name__=='__main__':construct()
