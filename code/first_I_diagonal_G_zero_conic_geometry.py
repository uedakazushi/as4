"""Positive all-closed G0 descended conic geometry, with no AS assertion."""
import itertools,json,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_G_zero_entire_plane_constant_descent import make
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,s,Ws,qs,mons,previous=make();signal.alarm(120)
    def poly(p):
        d=p.to_dict();return fmpq_poly([d.get((j,),0)for j in range(max((m[0]for m in d),default=-1)+1)])
    def onlyreal(c):assert not c.imag;return poly(c.real),poly(c.den)
    qpoly=[]
    for row in qs:
        assert all(not c.imag and c.den==B.context.constant(1)for c in row);qpoly.append([poly(c.real)for c in row])
    x=fmpq_poly([0,1]);allowed=x*(x-3)*(x+1)*(x*x-6*x+1);allowed/=allowed.leading_coefficient()
    cubics=[tuple(a.count(j)for j in range(3))for a in itertools.combinations_with_replacement(range(3),3)];lookup={m:j for j,m in enumerate(cubics)};M=[]
    for row in qpoly:
        for j in range(3):
            out=[fmpq_poly([])]*10
            for c,m in zip(row,mons):key=tuple(e+int(i==j)for i,e in enumerate(m));out[lookup[key]]+=c
            M.append(out)
    def bareiss(a):
        a=[r[:]for r in a];old=fmpq_poly([1]);sgn=1
        for j in range(len(a)-1):
            k=next((k for k in range(j,len(a))if a[k][j]),None)
            if k is None:return fmpq_poly([])
            if k!=j:a[j],a[k]=a[k],a[j];sgn=-sgn
            pivot=a[j][j]
            for i in range(j+1,len(a)):
                for k in range(j+1,len(a)):
                    v=pivot*a[i][k]-a[i][j]*a[j][k];q,r=divmod(v,old);assert not r;a[i][k]=q
                a[i][j]=fmpq_poly([])
            old=pivot
        return sgn*a[-1][-1]
    minors=[];weights=[];g=fmpq_poly([])
    for cols in itertools.combinations(range(10),6):
        det=bareiss([[row[j]for j in cols]for row in M])
        if not det:continue
        ng,a,b=g.xgcd(det);weights=[a*w for w in weights]+[b];g=ng;minors.append((cols,det))
        support=g//g.gcd(g.derivative())
        if not allowed%support:break
    print('G_CONIC_MACAULAY_GCD',g.factor(),flush=True)
    assert g and not allowed%(g//g.gcd(g.derivative()));assert sum((w*q for w,(_,q)in zip(weights,minors)),fmpq_poly([]))==g
    report={'status':'EXACT_ALL_CLOSED_G_ZERO_TWO_DESCENDED_CONICS_CI_LENGTH4_NO_AS_CLAIM','previous':previous,'base_domain':list(map(str,allowed.coeffs())),'Macaulay_matrix':[[list(map(str,q.coeffs()))for q in row]for row in M],'positive_six_minor_gcd':list(map(str,g.coeffs())),'positive_six_minor_witnesses':[{'columns':list(cols),'determinant':list(map(str,q.coeffs())),'Bezout_weight':list(map(str,w.coeffs()))}for (cols,q),w in zip(minors,weights)],'accepted_degree':B.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_G_zero_conic_geometry.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'minors',len(minors),'gcddegree',g.degree(),'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
