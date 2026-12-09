"""Exclude X=-1 on the fixed infinity divisor, using the original fifteen quadrics."""
import gzip
import json
from math import prod

from flint import fmpq_mpoly_ctx,fmpz

import verify_first_I_unrestricted_beta_fixed_qminus_empty as product_source

fixed = product_source.fixed
R = fmpq_mpoly_ctx.get(("n","s","r","D","Z","w","k"))
n,s,r,D,Z,w,k = R.gens()
zero,one = R.constant(0),R.constant(1)
gates = (n,n-1,n+1,n-3,s,s-1,s+1,r,s-r,n*r-r*r-r-1,r-1,
         k,k-1,k+1,k*k+2*k-1,k*k-2*k-1,k-2)
variables = (n,s,r,w,k)
cert = fixed.inf.ROOT/"certificates/first_I_unrestricted_beta_fixed_xminusone_empty.json.gz"


def normalize(q):
    assert q
    for g in gates:
        while not q%g:
            q //= g
    return q/q.leading_coefficient()


def sources():
    nn,ss,rr,_,kk = fixed.inf.B.gens()
    def lift(q):
        return R.from_dict({(i,j,l,0,0,0,e):c for (i,j,l,_,e),c
                            in q.compose(nn,ss,rr,-1-rr,kk).to_dict().items()})
    den = 2*(s*s-1)
    point = (-(D+s*Z+s+1),(s*s-1)*(Z-1),den*w,den)
    def evaluate(row,monomials):
        return normalize(sum((lift(q)*prod(z**i for z,i in zip(point,m))
                              for q,m in zip(row,monomials)),zero))
    rows = [evaluate(row,fixed.fixed.PHASE) for row in fixed.inf.matrix()]
    gamma = evaluate(fixed.physical_gamma(),((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)))
    coeff = gamma.derivative(5)
    base = gamma.compose(n,s,r,D,Z,zero,k)
    assert gamma==coeff*w+base and normalize(coeff)==one
    result = []
    for q in rows:
        assert q.degrees()[5]<=1
        q = normalize(coeff*q.compose(n,s,r,D,Z,zero,k)+(w-base)*q.derivative(5))
        result.append(normalize(q.compose(n,s,r,r,r,w,k)))
    return result


def main():
    rows = sources()
    history = []
    with gzip.open(cert,"rt") as stream:
        data = json.load(stream)
    assert data["source_sha256"]==fixed.inf.cubic.DIGEST
    for op,*args in data["steps"]:
        if op=="source":
            i, = args
            assert 0<=i<len(rows)
            q = rows[i]
        elif op=="combine":
            q = zero
            for i,a in args:
                assert 0<=i<len(history)
                q += fmpz(a)*history[i]
        else:
            i,j = args
            assert 0<=i<len(history)
            if op=="multiply":
                assert 0<=j<len(variables)
                q = history[i]*variables[j]
            else:
                assert op=="divide" and 0<=j<=len(gates)
                q,remainder = divmod(history[i],(gates+(w,))[j])
                assert not remainder
        assert q
        history.append(fixed.inf.primitive(q))
    assert len(history)==1093 and history[-1]==-one
    print("PASS original L physical phase d=1,Z=r (equivalently X=-1) is empty.")


if __name__=="__main__":
    main()
