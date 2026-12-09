"""An intrinsic ratio and the other parent's e cannot vanish together."""
import resource
import signal

from flint import fmpq_mpoly_ctx
import verify_first_I_unrestricted_double_parent_E_empty as paired


def verify():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    paired.parent_identities()
    ring = fmpq_mpoly_ctx.get(('s','p','n','d'))
    s,p,n,d = ring.gens()
    one,zero = ring.constant(1),ring.constant(0)
    norm_n = (p*p+p+1)*(s*s-s+1)
    M_star = n*p*s-p*p-p*s-s*s
    N_star = n*p-p*p-p-1
    e = n*p*s*(1-p)-(s-1)*(p**3+s)+p**3*s*s-1
    assert e == (1-p)*(n*p*s-norm_n)
    units = (s,p,s-1,s+1,p-1,s-p,n,n-1,n+1,n-3,d,M_star,N_star,n*p*s-norm_n)
    # k=0, n is free, A=p u and C=−(p³+s)/(p u).
    def transform(row):
        return paired.descend(row,(n,one,p,-(p**3+s),zero),(0,1,1,-1,0),(0,0,0,-1,0),s,p)
    coordinates = (s*(1+p)*(d+s),(1-s*s)*(p*d-s),2*s*(1-s*s))
    equations = paired.minors(paired.original(),transform,coordinates,units)
    path = paired.ROOT/'certificates/first_I_unrestricted_mixed_parent_empty.json.gz'
    pin = '472481b784d980c0d347b177a9d9a91c531fa11ce8c55630663c2f0eb3dd1a21'
    counts = {'source':14,'divide':346,'multiply':137,'combine':335}
    assert paired.replay(path,pin,equations,units,counts,273) == -one
    print('PASS. A commuting marked parent forces both e factors nonzero: all 832 rational steps replayed.')


if __name__ == '__main__':
    verify()
