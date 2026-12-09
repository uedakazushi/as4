"""Native positive-parent phase incidences and adapted-word tensors for the B2s difference chart."""
from functools import cache
from itertools import combinations, product

import sympy as sp
from flint import fmpq, fmpq_mpoly_ctx

from scalar_quarter_two_point_b2s_word_model import A,B,phases,word_model

I=sp.I
h,g,e=sp.symbols('h g e')


@cache
def marked_rows(mark):
    p,q,r=sp.symbols('p q r')
    other='w' if mark=='z' else 'z'
    word=word_model('difference')
    return {a+b:sp.expand(sum(v*(word[mark+k+a+b]-I*word[k+mark+a+b])
                             for k,v in zip('xy'+other,(p,q,r))))
            for a,b in product('xyzw',repeat=2)}


def recognize():
    p,q,r,m=sp.symbols('p q r m')
    for mark in 'zw':
        rows=marked_rows(mark)
        if mark=='z':
            sub={phases[0]:q,phases[2]:-p,phases[5]:m-I*phases[4]}
        else:
            sub={phases[1]:q,phases[3]:-p,phases[4]:m-I*phases[5]}
        labels=['xx','yy']+[a+b for a,b in combinations('xyzw',2)]
        contracted=[sp.expand((rows[w]+rows[w[::-1]]).subs(sub)) for w in labels]
        assert list(sp.groebner([f.subs({p:0,q:1}) for f in contracted],m,r,A,B,extension=I))==[1]
        G=sp.groebner([f.subs(p,1) for f in contracted],m,r,A,B,q,extension=I)
        sign=1 if mark=='z' else -1
        root=q-sign
        target=[m-sign*root*q**2,2*r-sign*(B-root**2),A-B*root+root**3]
        assert list(G)==list(sp.groebner(target,m,r,A,B,q,extension=I))


@cache
def matched_words(same_root):
    v=phases
    second=h if same_root else g
    b=B if same_root else h*h+h*g+g*g
    first_mix=h*(h+1)**2
    second_mix=-e*second*(second-1)**2
    fixed={A:b*h-h**3,B:b,v[0]:h+1,v[2]:-1,v[1]:e*(second-1),v[3]:-e,
           v[4]:(second_mix-I*first_mix)/2,v[5]:(first_mix-I*second_mix)/2}
    p,q,r=sp.symbols('p q r')
    rows={}
    for mark,local in [('z',(1,h+1,(b-h*h)/2)),('w',(1,second-1,(second**2-b)/2))]:
        for key,f in marked_rows(mark).items():
            rows[mark+key]=sp.expand(f.subs(dict(zip((p,q,r),local))).subs(fixed,simultaneous=True))
    pivots=[('wyz',6),('zyw',8),('wxz',7),('wxy',10)] if same_root else [
            ('wyz',6),('zxw',7),('zyw',8),('wxy',10)]
    solved=[]
    for key,j in pivots:
        f=rows[key]
        coefficient=f.coeff(v[j])
        assert coefficient and not coefficient.free_symbols
        value=sp.expand(v[j]-f/coefficient)
        solved.append((v[j],value))
        rows={w:sp.expand(q.subs(v[j],value)) for w,q in rows.items()}
    if same_root:
        assert not any(rows.values())
    else:
        residue=-I*v[9]*(g-h)*(g-h-2)**2/2
        assert rows['zxy']==sp.expand(residue)
        assert all(q==0 or q==sp.expand(residue) or q==sp.expand(-residue) for q in rows.values())
    for variable,f in reversed(solved):
        fixed[variable]=f.subs({k:fixed[k] for k,_ in solved if k in fixed},simultaneous=True).expand()

    names=[h,B if same_root else g,e,v[9],v[11]]
    R=fmpq_mpoly_ctx.get(tuple(map(str,names))+('ii',))
    def encode(f):
        entries={}
        for m,c in sp.Poly(f,*names,extension=I).terms():
            re,im=c.as_real_imag()
            if re:entries[m+(0,)]=fmpq(str(re))
            if im:entries[m+(1,)]=fmpq(str(im))
        return R.from_dict(entries)
    words={key:encode(f.subs(fixed,simultaneous=True).expand()) for key,f in word_model('difference').items()}
    return R,words


def pfaffian_function(R,pair):
    *_,i=R.gens()
    modulus=i*i+1
    @cache
    def pf(parts):
        if not parts:return R.constant(1)
        return sum(((-1)**(j+1)*pair(parts[0],parts[j])*pf(parts[1:j]+parts[j+1:])
                    for j in range(1,len(parts))),R.constant(0))%modulus
    return pf


def principal(R,words):
    labels=('xx','xz','xw','yy','yz','zw')
    def pair(a,b):
        return sum(words[l+r] for l in (a,a[::-1]) for r in (b,b[::-1]))
    return pfaffian_function(R,pair)(labels)


@cache
def equal_root_words():
    R,words=matched_words(True)
    h,b,e,x,y,i=R.gens()
    one=R.constant(1)
    partner=(b-h*h)/2
    transform={'u':{'z':one},'v':{'x':one,'y':h+1,'w':partner},
               's':{'w':one},'t':{'x':one,'y':h-1,'z':-partner}}
    adapted={}
    for seq in product('uvst',repeat=4):
        terms=product(*(transform[k].items() for k in seq))
        adapted[''.join(seq)]=sum((sp.prod(q[1] for q in term)*words[''.join(q[0] for q in term)]
                                   for term in terms),R.constant(0))%(i*i+1)
    return R,adapted,principal(R,words)
