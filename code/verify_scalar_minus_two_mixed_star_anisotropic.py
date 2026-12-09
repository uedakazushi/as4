"""Uniform two-step Koszul filtration on the full anisotropic ternary star chart."""
import sympy as sp


def main():
    h,d,e = sp.symbols("h d e",nonzero=True)
    v,x,y,z = sp.eye(4).columnspace()
    def sym(a,b):
        return a*b.T+b*a.T
    def skew(a,b):
        return a*b.T-b*a.T
    f = [sym(v,j) for j in (x,y,z)]
    k = [skew(y,z),skew(z,x),skew(x,y)]
    Q = (h*h-1)*v*v.T+x*x.T+y*y.T+z*z.T
    forms = [f[0]-k[0]+h*skew(v,y), f[1]-k[1]-h*skew(v,x),
             f[2]-k[2],h*f[2]+Q,(d-1)*f[0]+e*f[1]+k[0],
             e*f[0]+((h*h+e*e)/d-1)*f[1]+k[1]]
    def left(a):
        return sp.Matrix.vstack(*[a.T*r for r in forms])
    def right(a):
        return sp.Matrix.vstack(*[a.T*r.T for r in forms])
    u,r,w = x+sp.I*z,x-sp.I*z,v-sp.I*y-h*z
    points = [[u],[r],[u,r],[r,w],[x,y,z]]
    c2 = [([0,1,4],[0,1,2],-d),([0,1,4],[0,1,2],-d),
          ([0,1,2,3,4],[0,1,2,4,5],4*sp.I*d),
          ([0,1,2,4,5],[0,1,2,4,5],4*d*h*h),
          ([0,1,2,3,4,5],[0,1,2,3,4,7],-2*h*h)]
    c3 = [([0,1,4],[0,1,2],-d),([0,1,4],[0,1,2],-d),
          ([0,1,4,7],[0,1,2,3],2*d),
          ([0,1,4,10],[0,1,2,3],-sp.I*d*d),
          ([0,1,2,3],[0,1,2,3],1)]
    for i,gens in enumerate(points):
        mats = [sp.Matrix.hstack(*[left(a) for a in gens]),
                sp.Matrix.vstack(*[right(a) for a in gens])]
        for m,(ii,jj,value) in zip(mats,(c2[i],c3[i])):
            assert sp.cancel(m.extract(ii,jj).det()-value)==0
            assert m.rank()==len(ii)
    def containment(source,x,targets):
        base=sp.Matrix.hstack(*[left(a) for a in source]) if source else sp.zeros(6,0)
        assert base.rank()==base.row_join(left(x)*sp.Matrix.hstack(*targets)).rank()
    containment([],u,[u])
    containment([],r,[r])
    containment([u],r,[r,w])
    containment([r],w,[z,e*x-d*y])
    containment([u,r],y,[x,y,z])
    print("PASS uniform star anisotropic plane ranks, five exact colon inclusions and all Laurent unit minors")


if __name__=="__main__":
    main()
