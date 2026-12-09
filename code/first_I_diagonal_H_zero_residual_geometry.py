"""Positive all-closed conic geometry and reduced Pzero section on H0."""
import itertools,json,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_H_zero_entire_plane_square_descent import make
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,s,Ws,qs,mons,p0,previous=make();signal.alarm(120)
    def poly(p):
        d=p.to_dict();return fmpq_poly([d.get((j,),0)for j in range(max((m[0]for m in d),default=-1)+1)])
    def onlyreal(c):assert not c.imag;return poly(c.real),poly(c.den)
    qpoly=[]
    for row in qs:
        assert all(not c.imag and c.den==B.context.constant(1)for c in row);qpoly.append([poly(c.real)for c in row])
    x=fmpq_poly([0,1]);allowed=x*(x-1)*(x+1)*(x+3)*(x*x+3*x+4);allowed/=allowed.leading_coefficient();d=s*s+s-1;Z=[d,-(s*s+4*s+1)/2,(8-21*s-18*s*s-5*s**3)/4];assert all(c*d==z for c,z in zip(p0,Z))
    for row in qs:assert not sum((c*Z[0]**m[0]*Z[1]**m[1]*Z[2]**m[2]for c,m in zip(row,mons)),B.zero)
    grad=[[sum((m[j]*c*Z[0]**(m[0]-int(j==0))*Z[1]**(m[1]-int(j==1))*Z[2]**(m[2]-int(j==2))for c,m in zip(row,mons)if m[j]),B.zero)for j in range(3)]for row in qs];cross=[grad[0][1]*grad[1][2]-grad[0][2]*grad[1][1],grad[0][2]*grad[1][0]-grad[0][0]*grad[1][2],grad[0][0]*grad[1][1]-grad[0][1]*grad[1][0]];fac=-s*(s+1)**2*(s*s+1)*(s*s+3*s+4)**2/8;assert cross==[fac*c for c in Z]
    # A positive Bezout identity proves the global section has no base point.
    zz=[onlyreal(c)[0]for c in Z];g,a,b=zz[0].xgcd(zz[1]);assert g.degree()==0;a/=g[0];b/=g[0];assert a*zz[0]+b*zz[1]==1;section_Bezout=[a,b]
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
    print('H_CONIC_MACAULAY_GCD',g.factor(),flush=True)
    assert g and not allowed%(g//g.gcd(g.derivative()));assert sum((w*q for w,(_,q)in zip(weights,minors)),fmpq_poly([]))==g
    report={'status':'ALL_CLOSED_H_ZERO_DESCENDED_CONICS_COMPLETE_INTERSECTION_LENGTH4_AND_PZERO_SECTION_REDUCED_EXCEPT_NZERO','previous':previous,'s_domain':list(map(str,allowed.coeffs())),'homogeneous_Pzero_section':[encode(c)for c in Z],'section_nonvanishing_positive_Bezout':[list(map(str,q.coeffs()))for q in section_Bezout],'section_gradient_cross_product_scalar':encode(fac),'gradient_cross_product_equals_scalar_times_section_exact':True,'reduced_section_locus':'s(s-1)(s+1)(s+3)(s2+3s+4)(s2+1)!=0;the extra s2+1=0 is exactly n0','cubic_Macaulay_matrix':[[list(map(str,q.coeffs()))for q in row]for row in M],'positive_six_minor_gcd':list(map(str,g.coeffs())),'positive_six_minor_witnesses':[{'columns':list(cols),'determinant':list(map(str,q.coeffs())),'Bezout_weight':list(map(str,w.coeffs()))}for (cols,q),w in zip(minors,weights)],'all_closed_geometry_logic':'rank6 makes the two conics a complete intersection of length4 at every basepoint;all original conic components lie in their rational span,and flatness plus identical length gives the original cover.Outside n0 the displayed reduced section splits off and the residual fiber has length3.','accepted_max_degree':B.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_H_zero_residual_geometry.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'six_minors',len(minors),'gcddegree',g.degree(),'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
