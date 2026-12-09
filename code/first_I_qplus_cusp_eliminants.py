"""Exact inner parent resultants on the cusp, by height-bounded CRT."""
import gzip
import hashlib
import json
import math
import signal

from flint import fmpz, fmpz_mpoly_ctx, nmod_mpoly_ctx

from verify_first_I_qplus_projection_square_contact import FILE,HASH


def sources():
    with gzip.open(FILE,'rt') as source:
        rows=json.load(source)
    assert hashlib.sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest()==HASH
    ctx=fmpz_mpoly_ctx.get(('n','t','l','k'))
    n,t,l,k=ctx.gens()
    forms=[]
    for row,t_order in zip(rows,(19,19,18)):
        coeffs={}
        for a,b,c,d,u,v in row:
            for j,val in enumerate((u,v)):
                index=a,3*b+2*c,d,j
                coeffs[index]=coeffs.get(index,0)+(-1)**c*val
        total=ctx.from_dict(coeffs)
        assert total.degrees()[1]<=100
        f,rem=divmod(total,t**t_order)
        assert not rem
        gcd=math.gcd(*(int(z) for z in f.coeffs()))
        f=f//gcd
        forms.append([(int(a),int(b),int(c),int(j),int(v)) for (a,b,c,j),v in f.to_dict().items()])
    return forms


def primes():
    z=2**61-1
    z-=(z-1)%8
    while True:
        if fmpz(z).is_prime():
            k=int(fmpz(2).sqrtmod(z))-1
            assert (k*k+2*k-1)%z==0
            yield z,k
        z-=8


def normalized_image(forms,index,p,kv):
    ctx=nmod_mpoly_ctx.get(('n','t','l'),p)
    n,t,l=ctx.gens()
    def image(terms):
        coeffs={}
        for a,b,c,j,z in terms:
            key=a,b,c
            coeffs[key]=(coeffs.get(key,0)+z*(kv if j else 1))%p
        return ctx.from_dict(coeffs)
    f,g=(image(forms[h]) for h in (1,index))
    assert f.degrees()[2]==8 and g.degrees()[2]==(8 if index==0 else 11)
    R=f.resultant(g,2)
    assert len(R)<43000
    factors=(t*t*n-t*t+t**4+1,t*n-t+t*t+1,t,t-1,t+1,t*t+1,t*t-t+1,t*t+t+1)
    powers=(4,6,64,6,7,4,1,6) if index==0 else (4,4,88,6,4,4,0,6)
    divisor=math.prod(fac**e for fac,e in zip(factors,powers))
    out,rem=divmod(R,divisor)
    assert not rem and out*divisor==R
    return {(int(a),int(b)):int(v) for (a,b,c),v in out.to_dict().items()}


def reconstruct(forms,index):
    d=8 if index==0 else 11
    norms=[sum(abs(w[4]) for w in f) for f in forms]
    # Multiplication after k^2=1-2k increases the product L1 bound by at most 3.
    determinant_bound=math.factorial(8+d)*3**(8+d)*norms[1]**d*norms[index]**8
    powers=(4,6,64,6,7,4,1,6) if index==0 else (4,4,88,6,4,4,0,6)
    divisor_bound=math.prod(a**b for a,b in zip((4,4,1,2,2,2,3,3),powers))
    modulus=1
    coeffs={}
    for count,(p,k) in enumerate(primes(),1):
        signal.alarm(120)
        k2=(-2-k)%p
        A=normalized_image(forms,index,p,k)
        B=normalized_image(forms,index,p,k2)
        inv=pow((k-k2)%p,-1,p)
        scale=pow(modulus,-1,p)
        new_mod=modulus*p
        for mon in coeffs.keys()|A.keys()|B.keys():
            alpha,beta=A.get(mon,0),B.get(mon,0)
            c1=(alpha-beta)*inv%p
            c0=(alpha-k*c1)%p
            previous=coeffs.get(mon,(0,0))
            updated=[]
            for z,old in zip((c0,c1),previous):
                w=old+modulus*((z-old)*scale%p)
                updated.append(w if w<=new_mod//2 else w-new_mod)
            coeffs[mon]=tuple(updated)
        modulus=new_mod
        size=sum(abs(a)+abs(b) for a,b in coeffs.values())
        if modulus>determinant_bound+divisor_bound*size:
            break
        assert count<32
    print('PASS exact inner resultant',index,'split primes',count,'modulus bits',modulus.bit_length(),flush=True)
    expected=(54,321) if index==0 else (88,474)
    assert tuple(max(key[j] for key in coeffs) for j in (0,1))==expected
    assert modulus.bit_length()<40000 and 2*len(coeffs)<100000
    return coeffs
