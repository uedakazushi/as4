"""Check both markings of the actual parent/phase on the common rational cover."""
import sympy as sp


def same(left,right):
    assert sp.cancel(left-right)==0


def main():
    g,h,lam,t,m,k,j = sp.symbols("g h a t m k j")
    c = (g*t+h/t)/2
    tau = (g*t-h/t)/2
    theta = tau*tau
    same(theta,c*c-g*h)
    W = 2/(1-c)
    def point(g0,h0,phase,root,anti):
        y = c+g0
        r = (y+anti)/(y-anti)
        s = (1+anti)/(1-anti)
        X = phase*(1-c)/g0
        d = X*((1+anti)*W-2)/2
        Z = r*X*((1-anti)*W-2)/2
        p = 4*theta/(g0*(2*c+g+h))-m
        alpha = (root*root-2*root-1)/(root*root-1)
        P = W*(X+alpha)/(X+1)
        L = p/P
        same(y*y-theta,g0*(2*c+g+h))
        same(3+m,1+r+1/r-p)
        same(p,L*P)
        same(X,(r*d-s*Z)/(r*(s-1)))
        same(W,(s+1)*(r*d-Z)/(r*(s-1)*X))
        return s,r,X,d,Z,p
    s,r,X,d,Z,p = point(g,h,lam,k,tau)
    ss,rr,XX,dd,ZZ,pp = point(h,g,1/lam,j,-tau)
    same(ss,1/s)
    same(rr,Z/d)
    same(dd,1/d)
    same(ZZ,r/d)
    same(XX,r*X/(d*Z))
    same(pp-p,4*theta*(g-h)/(g*h*(2*c+g+h)))
    same((r*rr-1)*(c+tau)*(c+g-tau)**2,2*tau*g*(h-g))
    same((d/r).subs(h,g),lam)
    print("PASS symmetric swap chart, both native phase graphs, Aa=1 diagonal and scale.")


if __name__=="__main__":
    main()
