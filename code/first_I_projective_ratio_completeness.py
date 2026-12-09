"""Actual homogeneous quadratic quotient resultant proves complete P1 roots.
Fresh original15 quotient identities are supplied by the Context constructor.
"""
from flint import nmod_mat,nmod_poly


def witness(pt,C):
    p=pt.p;quotients=[pt.univariate(r['raw_integer_quotient'])for r in C.tab['records']];assert len(quotients)==15 and all(q.degree()<=2 for q in quotients)
    found=None
    for s in range(17):
        a=[(j+1)**s for j in range(15)];b=[(j+2)**(s+1)for j in range(15)]
        qa=sum((v*q for v,q in zip(a,quotients)),nmod_poly([],p));qb=sum((v*q for v,q in zip(b,quotients)),nmod_poly([],p))
        M=nmod_mat([[int(qa[2]),int(qa[1]),int(qa[0]),0],[0,int(qa[2]),int(qa[1]),int(qa[0])],[int(qb[2]),int(qb[1]),int(qb[0]),0],[0,int(qb[2]),int(qb[1]),int(qb[0])]],p);det=int(M.det())
        if det:found={'integer_combinations':[a,b],'two_homogeneous_quadratic_coefficients_modp':[[int(q[i])for i in range(3)]for q in [qa,qb]],'homogeneous_resultant':det};break
    assert found,'no projective quadratic quotient resultant witness'
    texts=['(k+1)*u-1','(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1','k*((k+1)*tau-8*k-4)*u+8*k-2'];roots=[]
    for text in texts:
        q=pt.univariate(text);roots.append([-int(q[0])%p,int(q[1])]);assert any(roots[-1])
    for i in range(3):
        for j in range(i):assert(roots[i][0]*roots[j][1]-roots[j][0]*roots[i][1])%p,'projective root collision needs separate treatment'
    found.update(status='ALL_P1_RATIOS_ARE_THREE_DISTINCT_KNOWN_ROOTS',homogeneous_roots=roots,known_infinity_roots=[i for i,(N,D)in enumerate(roots)if not D],fresh_original_quotient_identities=C.fresh_quotients)
    return found
