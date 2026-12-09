#!/usr/bin/env python3
"""Universal polynomial identities for the rank-four invertible-K smoothing.

The geometric proof, open rank conditions and closure argument are in the
manuscript. This checks the stated rational curve by clearing its one
nonvanishing polynomial denominator. Dependencies: Python 3 and SymPy.
"""
from itertools import product
import json
import sympy as s


def zero(entries):
    for x in entries:
        assert s.expand(s.together(x).as_numer_denom()[0]) == 0


def main():
    t, a, b, c, e, h, d, p = s.symbols('t a b c e h d p')
    M = s.Matrix([[a, b], [b, c]])
    N = s.Matrix([[b, c], [c, e]])
    delta = a*c-b*b
    q = c*c-b*e
    u = 1-d*t
    alpha = u*delta+t*h*q
    beta = t**3-t*u*u*a+t*t*u*h*c-u**3*h*delta
    eta = d*u*u*h*delta+u*h*h*q-u*u*a+t*u*h*c+t*t
    L = s.diag(h*t*t, -u*t)-u*u*h*M
    Mn = alpha*L
    Pn = alpha*s.diag(h*t, -u)-u*eta*M
    kn = alpha*eta

    zero([beta+u*h*alpha-t*eta])
    zero(Mn-t*Pn-u*beta*M)
    zero([L.det()+u*h*beta])
    zero([Mn.det()+u*h*alpha**2*beta])
    zero([Mn.det()-alpha*beta**2+t*kn*beta])
    # P_t + k_t M_t / det(M_t) = diag(-t/u, 1/h).
    zero(u*h*Pn-eta*L-s.diag(-h*t*beta, u*beta))

    k0 = a/h-d*delta-h*q
    beta0 = -h*delta
    zero([beta.subs(t, 0)-beta0])
    zero(Mn.subs(t, 0)-beta0*M)
    zero(Pn.subs(t, 0)-beta0*(-k0*M/delta+s.diag(0, 1/h)))
    zero([kn.subs(t, 0)-beta0*k0])

    # Work with numerators over beta^2 for all 81 horizontal pairings.
    P3n = s.diag(Pn, p*beta)
    M3 = s.diag(M, 0)
    N3 = s.diag(N, 0)
    A = {}
    for i, j, k, l in product(range(3), repeat=4):
        A[i, j, k, l] = (
            t*P3n[i,j]*P3n[k,l]
            +u*beta*(P3n[i,j]*M3[k,l]+M3[i,j]*P3n[k,l])
            -d*u*beta**2*M3[i,j]*M3[k,l]
            +h*beta**2*N3[i,j]*N3[k,l])
    wedge = [(1,2),(2,0),(0,1)]
    KA = s.Matrix(3,3,lambda i,j:
        A[wedge[i][0],wedge[j][1],wedge[i][1],wedge[j][0]]
        -A[wedge[i][0],wedge[j][0],wedge[i][1],wedge[j][1]])
    Knum = s.diag(-p*Mn.adjugate(),kn)
    zero(KA-beta*Knum)

    # The apparent pole in H_t is canceled by the normalized complement.
    Qnum = s.diag(Mn,t*p*beta)
    for i,j,k,l in product(range(3),repeat=4):
        schur_n = (-u*beta**2*M3[i,j]*M3[k,l]
                   +t*h*beta**2*N3[i,j]*N3[k,l]
                   +Qnum[i,j]*Qnum[k,l])
        zero([schur_n-t*A[i,j,k,l]])
        endpoint = (P3n[i,j]*M3[k,l]*beta
                    +M3[i,j]*P3n[k,l]*beta
                    -d*beta**2*M3[i,j]*M3[k,l]
                    +h*beta**2*N3[i,j]*N3[k,l]).subs(t,0)
        zero([A[i,j,k,l].subs(t,0)-endpoint])

    print(json.dumps({
        'status':'PASS',
        'coefficient_field':'QQ(a,b,c,e,h,d,p,t)',
        'endpoint_denominator':'-h*(a*c-b^2)',
        'M_relation':'M_t=t*P0_t+(1-d*t)*M',
        'curvature_entries':9,
        'horizontal_schur_and_endpoint_identities':81,
        'schur_inverse_identity':True,
        'central_coefficients':'F,g,d,p fixed; lambda_t^2=p*k_t',
        'generic_binary_curvature':'alpha/t, alpha(0)=det(M)!=0',
        'closure_and_all_parameter_rank_claims':'proved in manuscript'
    },indent=2))


if __name__ == '__main__':
    main()
