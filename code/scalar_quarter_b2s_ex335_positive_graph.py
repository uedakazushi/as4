"""Rank-six Schur chart of a common marked root for the B2s difference projection."""
from functools import cache
from itertools import combinations
from scalar_quarter_b2s_ex335_positive_words import equal_root_words, pfaffian_function


@cache
def positive_graph():
    """Return R, 256 words, P, and fifteen Schur rows; R coordinates (h,B,e,t,Y,ii)."""
    R,adapted,principal=equal_root_words()
    h,b,e,t,y,i=R.gens()
    zero=R.constant(0)
    mod=i*i+1
    derivative=3*h*h-b
    def translate(q):
        return q.compose(h,b,e,t+i*derivative*(e-1)/4,y,i)%mod
    shifted={w:translate(q) for w,q in adapted.items()}
    shifted_p=translate(principal)
    assert not shifted_p.compose(h,b,e,zero,y,i)
    assert shifted['uvst']==2*(1-i)*t
    assert shifted['usut']==2*i and shifted['susv']==-2*e*i
    prefix=('us','ut','su','sv','uv','st')
    remaining=('vs','tu','vt','tv','vv','tt')
    raw_pf=pfaffian_function(R,lambda a,b:shifted[a+b])
    assert raw_pf(prefix)==8*e*t*(1-i)
    assert raw_pf(prefix+remaining[:2])==-8*e*(e*derivative**2-8*t*t)
    # The auxiliary t was X. Now X=t*derivative, e=8*t². Translate v11 to Y=uvvv.
    assert shifted['uvvv'].derivative(4)==-i
    intercept=shifted['uvvv'].compose(h,b,8*t*t,t*derivative,zero,i)%mod
    def recover(q):
        return q.compose(h,b,8*t*t,t*derivative,i*(y-intercept),i)%mod
    words={w:recover(q) for w,q in shifted.items()}
    assert words['uvvv']==y
    schur=[recover(raw_pf(prefix+p)) for p in combinations(remaining,2)]
    return R,words,recover(shifted_p),schur


def bulk_coordinates(R):
    h,b,e,t,y,i=R.gens()
    delta=8*t*t-4*i*t-1
    dnum=6*h*(8*t*t+1)-4*(8*t*t+4*i*t-1)
    nonzero=24*h*t*t-18*i*h*t-3*h-16*t*t-2
    return delta,3*h*h*delta-dnum,dnum,128*t**4*dnum*nonzero,nonzero


def cleared_substitution(p,index,num,den,power=None):
    """Homogeneous evaluation at num/den, with a common degree when supplied."""
    R=p.context()
    *_,i=R.gens()
    mod=i*i+1
    if power is None:
        power=max((m[index] for m in p.to_dict()),default=0)
    result=R.constant(0)
    for exp,cf in p.to_dict().items():
        m=list(exp)
        k=m[index]
        assert k<=power
        m[index]=0
        result=(result+R.from_dict({tuple(m):cf})*num**k*den**(power-k))%mod
    return result


def bulk_value(p,common_b=None,common_y=None):
    R=p.context()
    delta,bnum,_,ynum,_=bulk_coordinates(R)
    p=cleared_substitution(p,1,bnum,delta,common_b)
    return cleared_substitution(p,4,ynum,delta**3,common_y)


def exceptional_value(p,sign):
    R=p.context()
    h,b,e,t,y,i=R.gens()
    return p.compose(sign*4*i/3,-R.constant(4)/3,e,(i+sign)/4,y,i)%(i*i+1)
