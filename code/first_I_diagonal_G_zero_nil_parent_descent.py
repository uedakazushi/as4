"""Actual inverse-transpose nil/parent descent on G0, discovery only."""
import json,signal,time
import sympy as sp
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction
from first_I_diagonal_G_zero_descended_plane import construct
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,Q,E,r,n,t,h,*_=construct();signal.alarm(120);eb=lambda c:NativeQuadraticFraction(E,Q(c),Q.zero);zero,one=E.zero,E.one;xi=E.generator
    Pinv=[[sp.Rational(1,2),0,0,sp.Rational(1,2)],[0,sp.Rational(1,2),sp.Rational(1,2),0],[sp.Rational(1,2),0,0,-sp.Rational(1,2)],[0,sp.Rational(1,2),-sp.Rational(1,2),0]]
    def first(v):return[sum((eb(Q(B(c)))*v[j]for j,c in enumerate(row)),zero)*(xi if i>=2 else one)for i,row in enumerate(Pinv)]
    perm=[2,3,0,1];off=[-(t*t-4),t*t-4,Q.one,-Q.one];G=[[Q.one if i==j else off[j]/(2-t)if i==perm[j]else Q.zero for j in range(4)]for i in range(4)];F=Field(*B.parameters)
    def returned(c):
        assert not c.b;a=c.a;return F(GaussianMultivariateFraction(F.native,a.real,a.imag,a.den))
    records=[];vectors=[]
    for sign in [1,-1]:
        up=[zero,one,(-eb(t)+sign*xi)/2,zero];eu=[one,zero,h-eb(Q(n)),(eb(t)+sign*xi)/(2*h)];u=first(up);e=first(eu);u=[c/u[1]for c in u];e=[c-e[1]*a for c,a in zip(e,u)];e=[c/e[0]for c in e];assert all(not c.b for c in u+e);u=[c.a for c in u];e=[c.a for c in e];u=[sum((G[i][j]*u[j]for j in range(4)),Q.zero)for i in range(4)];e=[sum((G[i][j]*e[j]for j in range(4)),Q.zero)for i in range(4)];u=[c/u[1]for c in u];e=[c-e[1]*a for c,a in zip(e,u)];e=[c/e[0]for c in e];u=list(map(returned,u));e=list(map(returned,e));vectors.append((u,e));records.append({'sign':sign,'nil':[encode(c)for c in u],'canonical_parent':[encode(c)for c in e]})
    report={'status':'EXACT_G_ZERO_BOTH_NIL_POINTS_AND_CANONICAL_PARENTS_DOUBLE_DESCENDED_TO_QQi_r_NO_AS_CLAIM','records':records,'accepted_prefix_degree':B.max_degrees,'accepted_r_degree':F.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_G_zero_nil_parent_descent.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'degree',F.max_degrees,'seconds',time.monotonic()-start,flush=True);return F,F(F.parameters[0]),vectors,report


if __name__=='__main__':run()
