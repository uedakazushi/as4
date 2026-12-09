"""Exact projective nil points and canonical parent planes after two GL4 changes."""
import json,signal,time
import sympy as sp
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_H_zero_descended_plane import construct
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,E,z,n,t,h,*_=construct();signal.alarm(120);zero,one=E.zero,E.one;xi=E.generator
    Pinv=[[sp.Rational(1,2),0,0,sp.Rational(1,2)],[0,sp.Rational(1,2),sp.Rational(1,2),0],[sp.Rational(1,2),0,0,-sp.Rational(1,2)],[0,sp.Rational(1,2),-sp.Rational(1,2),0]]
    # The tensors were acted on by G^tensor4. Their contraction points are
    # covectors and therefore transform by G^-transpose, not by G.
    # The harmless common factor2 in P^transpose=2Pinv is omitted.
    def first(v):return[sum((E(B(c))*v[j]for j,c in enumerate(row)),zero)*(xi if i>=2 else one)for i,row in enumerate(Pinv)]
    perm=[2,3,0,1];off=[-(t*t-4),t*t-4,B.one,-B.one];G=[[B.one if i==j else off[j]/(2-t)if i==perm[j]else B.zero for j in range(4)]for i in range(4)];ss=sp.Symbol('s');F=Field(ss)
    def returned(c):
        def even(p):
            assert all(int(m[0])%2==0 for m in p.to_dict());return F.context.from_dict({(int(m[0])//2,):v for m,v in p.to_dict().items()})
        return F(GaussianMultivariateFraction(F.native,even(c.real),even(c.imag),even(c.den)))
    records=[];vectors=[]
    for sign in [1,-1]:
        up=[zero,one,(-E(t)+sign*xi)/2,zero];eu=[one,zero,h-E(n),(E(t)+sign*xi)/(2*h)];u=first(up);e=first(eu);u=[c/u[1]for c in u];e=[c-e[1]*a for c,a in zip(e,u)];e=[c/e[0]for c in e];assert all(not c.b for c in u+e);u=[c.a for c in u];e=[c.a for c in e];u=[sum((G[i][j]*u[j]for j in range(4)),B.zero)for i in range(4)];e=[sum((G[i][j]*e[j]for j in range(4)),B.zero)for i in range(4)];u=[c/u[1]for c in u];e=[c-e[1]*a for c,a in zip(e,u)];e=[c/e[0]for c in e];u=list(map(returned,u));e=list(map(returned,e));vectors.append((u,e));records.append({'sign':sign,'nil':[encode(c)for c in u],'canonical_parent':[encode(c)for c in e]})
    report={'status':'EXACT_H_ZERO_BOTH_NIL_POINTS_AND_CANONICAL_PARENT_PLANES_DESCENDED_TO_QQi_s','records':records,'accepted_z_degree':B.max_degrees,'accepted_s_degree':F.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_H_zero_nil_parent_descent.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'s_degree',F.max_degrees,'seconds',time.monotonic()-start,flush=True);return F,F(ss),vectors,report


if __name__=='__main__':run()
