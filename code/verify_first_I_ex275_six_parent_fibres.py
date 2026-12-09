"""Exclude every positive-dimensional fixed-base fibre of the six canonical parent minors."""
from hashlib import sha256
from math import factorial, gcd
import gzip
import json
import resource
import signal

from flint import nmod_mpoly_ctx, nmod_poly
from first_I_reflected_regular_points import ROOT
from verify_first_I_ex271_parent_minors import DATA, PIN
from verify_first_I_qplus_structural269_all_sr_fibres import (
    PRIME, R, S, T, Z, modular_resultants, positive_slopes, split_primes,
)


def top_forms():
    raw=(ROOT/DATA).read_bytes()
    assert sha256(raw).hexdigest()==PIN
    forms=[]
    for row,d in zip(json.loads(gzip.decompress(raw)),(8,8,12),strict=True):
        assert max(i+l for i,j,h,l,a,b in row)==d
        terms=[(j-3,h-5,l,a,b) for i,j,h,l,a,b in row if i+l==d]
        assert min(min(j,h) for j,h,l,a,b in terms)>=0
        common=gcd(*(v for j,h,l,a,b in terms for v in (a,b)))
        forms.append([{(j,h,l):q//common for j,h,l,a,b in terms if (q:=(a,b)[ix])}
                      for ix in (0,1)])
    return forms


def normalized_resultants(forms):
    norms=[sum(abs(c) for c in a.values())+3*sum(abs(c) for c in b.values()) for a,b in forms]
    bound=max(factorial(8+d)*norms[0]**d*norms[i]**8 for i,d in ((1,8),(2,11)))
    assert bound.bit_length()==948
    residues=[{}, {}, {}, {}]
    modulus=1
    for prime in split_primes():
        images=modular_resultants(forms,prime)
        inv=pow(modulus,-1,prime)
        for old,new in zip(residues,images):
            for m in old.keys()|new.keys():
                v=old.get(m,0)
                old[m]=v+modulus*((new.get(m,0)-v)*inv%prime)
        modulus*=prime
        if modulus>2*bound:
            break
    source=[Z.from_dict({m:v if v<=modulus//2 else v-modulus for m,v in d.items()})
            for d in residues]
    result=[]
    for i,ex,degrees in ((0,(6,6,1,1,4,6),(103,52,0)),(2,(10,9,0,2,4,12),(130,68,0))):
        a,b=source[i:i+2]
        g=a.content().gcd(b.content())
        a,b=a//g,b//g
        for g,e in zip((S,S-1,S+1,R,R-1,S-R),ex):
            divisor=g**e
            assert not a%divisor and not b%divisor
            a,b=a//divisor,b//divisor
            assert a%g or b%g
        assert a.degrees()==b.degrees()==degrees
        result.append((a,b))
    return result


def check_boundary(forms):
    for point,target in ((0,3264),(1,771),(-1,45),('infinity',3417)):
        slopes=[]
        for pair in forms:
            terms=set()
            for g in pair:
                ds,dr,_=g.degrees()
                if point=='infinity':
                    terms.update((ds-i,dr-j,0) for i,j,_ in g.to_dict())
                elif point==0:
                    terms.update(g.to_dict())
                else:
                    terms.update(g.compose(S+point,R+1,T).to_dict())
            slopes.append(positive_slopes(terms))
        assert sum(min(a,b)*i*j for a,i in slopes[0] for b,j in slopes[1])==target


def reciprocal(forms):
    field=nmod_mpoly_ctx.get(('s','r','t'),PRIME)
    k=4079
    assert not (k*k+2*k-1)%PRIME
    im=[]
    for a,b in forms:
        terms=a.to_dict()
        for m,c in b.to_dict().items():
            terms[m]=terms.get(m,0)+k*c
        im.append(field.from_dict({m:int(c)%PRIME for m,c in terms.items()}))
    assert [g.degrees() for g in im]==[(103,52,0),(130,68,0)]
    h=im[0].resultant(im[1],1)
    assert h.degrees()==(10347,0,0)
    terms=h.to_dict()
    q=nmod_poly([int(terms.get((i,0,0),0)) for i in range(10348)],PRIME)
    x=nmod_poly([0,1],PRIME)
    val,rem=divmod(q,x**3264*(x-1)**771*(x+1)**45)
    assert not rem and val[0] and val.degree()==6267
    assert 103*68+130*52-3264-771-45-3417==6267
    assert val.gcd(val.reverse(degree=6267)).degree()==0


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    forms=normalized_resultants(top_forms())
    check_boundary(forms)
    reciprocal(forms)
    print('PASS all fixed-(s,r) fibres of the six canonical parent minors finite, reciprocal degree 6267')


if __name__=='__main__':
    main()
