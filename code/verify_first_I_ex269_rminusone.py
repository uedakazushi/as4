"""Verify two closed exclusions on the actual general qplus r=-1 parent."""
import gzip
import hashlib
import json
from math import gcd, lcm
from pathlib import Path
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT/'certificates'
RAW = 'first_I_diagonal_general_qplus_h_zero_closed_H_AS_empty_positive_thirteen_linear_weights_global_h_zero_H_AS_unit_monic_X_quadratic.json.gz'
H1 = 'first_I_diagonal_qplus_h_one_closed_H_b_equals_s_plus_one_all_AS_empty_actual_J_original_n_graph_twelve_QQ_unit_global_closed_H_phase_unit.json.gz'
WEIGHTS = 'first_I_ex269_rminusone_weights.json.gz'
C = fmpq_mpoly_ctx.get(('a','x','u','B','k','Y'))
a,x,u,B,k,Y = C.gens()
ONE,ZERO = C.constant(1),C.constant(0)
F=k*k+2*k-1


def load(name, sha):
    raw=(DIR/name).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==sha
    return json.loads(gzip.decompress(raw))


def checked(h):
    assert len(h)<100000
    assert all(v<=100 for v in h.degrees())
    assert all(max(int(abs(c.numerator)).bit_length(),int(c.denominator).bit_length())<=40000 for c in h.coeffs())
    return h


def exact(h,d):
    q,rem=divmod(h,d)
    assert not rem and checked(q*d)==h
    return q


def reduce_k(h):
    q,v=divmod(checked(h),F)
    assert checked(q*F)+v==h
    return v


def primitive(h):
    if not h:
        return h
    d=lcm(*(int(c.denominator) for c in h.coeffs()))
    p=h*d
    return p/gcd(*(int(c) for c in p.coeffs()))


def strip(h,units):
    h=primitive(reduce_k(h))
    for d in units:
        while h and not h%d:
            h=exact(h,d)
    return primitive(h)


# a=n+1, x=(s-1)/(s+1), u=ell/a before taking the simultaneous sign quotient.
RAW_UNITS=(a,a-1,a-2,a-4,x,1+x,1-x,u,1+x*u,a*(u*u-1)+4,
           4*x-a*u*(1-x*x),B,B-1)
# After splitting, x and u denote the former x^2 and x*u, respectively.
TRACE_UNITS=(a,a-1,a-2,a-4,x,1-x,u,1+u,a*(u*u-x)+4*x,
             4*x-a*u*(1-x),B,B-1)


def fraction(h,d):
    common=h.gcd(d)
    return exact(h,common),exact(d,common)


def parent(terms):
    if not terms:
        return ZERO,ONE
    degree=max(m[1] for m,v in terms)
    coeff={}
    for (nn,ss,rr,ll,kk),val in terms:
        ix=(nn,ss,ll,kk)
        coeff[ix]=coeff.get(ix,fmpq(0))+fmpq(val)*(-1)**rr
    h=sum((checked(v*(a-1)**nn*(1+x)**ss*(1-x)**(degree-ss)*(a*u)**ll*k**kk)
           for (nn,ss,ll,kk),v in coeff.items() if v),ZERO)
    return fraction(h,(1-x)**degree)


def coefficient(g,axis,d):
    return C.from_dict({m[:axis]+(0,)+m[axis+1:]:v for m,v in g.to_dict().items() if m[axis]==d})


def parity(h):
    for bit in (0,1):
        d={(aa,(xx+uu-bit)//2,uu,bb,hk):v for (aa,xx,uu,bb,hk,_),v in h.to_dict().items()
           if (xx+uu)%2==bit}
        if d:
            low=min(q-u0 for aa,q,u0,bb,hk in d)
            yield C.from_dict({(aa,q-u0-low,u0,bb,hk,0):v
                               for (aa,q,u0,bb,hk),v in d.items()})


def b2_source():
    data=load(RAW,'86c9a2798dd42b18055fcc65bb8dac8c30c276f0885a89a608d089981b89f19c')
    rows=data['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    assert rows['actual_phase2_monomials']==[[0,0,0,2],[0,0,1,1],[0,1,0,1],[0,1,1,0],
            [0,2,0,0],[1,0,0,1],[1,0,1,0],[1,1,0,0],[2,0,0,0]]
    const,lead=[],[]
    for row in rows['actual_original_physical_closed_Q']:
        assert all(not e['imag'] and e['den']==[[[0,0,0,0,0],'1']] for e in row)
        terms=[parent(e['real']) for e in row]
        den=max((d for n,d in terms),key=lambda p:p.degrees()[1])
        vals=[checked(n*exact(den,d)) for n,d in terms]
        g=vals[0]
        for h in vals[1:]:
            g=g.gcd(h)
        for unit in (a,x,1-x,1+x,u):
            while g and not g%unit:
                g=exact(g,unit)
                vals=[exact(h,unit) for h in vals]
        const.append(vals[0]-vals[2]+vals[4])
        lead.append(vals[1]-vals[3])
    assert lead[10]==256*k*x**2*(x-1)**3
    out=[]
    for i in (0,1,2,3,4):
        g=strip(const[i]*lead[10]-const[10]*lead[i], RAW_UNITS)
        for h in parity(g):
            h=strip(h,TRACE_UNITS)
            if h not in out and -h not in out:
                out.append(h)
    return out[:6]


def n_trace_source():
    data=load(H1,'a79332512994b3fe47903ee5e13a3e9c497b99838a6d8db409c3d2c63276de0c')
    src=data['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    out=[]
    xd=(1-x)*(1-B)*(1+x*u)
    xn=(1-x)*B-2*x*(1+u)*(1-B)-B*(1+x*u)*(1-B)
    graphs=[]
    for row in src['actual_h_one_all15_original_quadratics']:
        num,den=ZERO,ONE
        for (xx,yy,bb),rec in row:
            assert not rec['imag']
            h,d=parent(rec['real'])
            h1,d1=parent(rec['den'])
            t,v=fraction(checked(h*d1*xn**xx*(2*B)**bb*Y**yy),
                         checked(h1*d*xd**xx*(1-x)**bb))
            common=den.gcd(v)
            num=checked(num*exact(v,common)+t*exact(den,common))
            den=checked(den*exact(v,common))
        remainder=strip(den,RAW_UNITS)
        assert remainder and remainder.is_constant()
        graphs.append(strip(num,RAW_UNITS))
    ref=graphs[0]
    left=coefficient(ref,5,1)
    assert left==8*(B-1)**2*x*x*(1+x*u)**2
    for f in graphs[1:]:
        row=strip(coefficient(f,5,0)*left-coefficient(f,5,1)*coefficient(ref,5,0),RAW_UNITS)
        for h in parity(row):
            h=strip(h,(a,a-1,a-2,a-4,x,1-x,u,1+u,B-1,B))
            deg=int(h.degrees()[0])
            h=strip(sum((checked(coefficient(h,0,i)*(-4*x)**i*(1-x)**(deg-i))
                         for i in range(deg+1)),ZERO),(x,x-1,3*x+1,x+1,u,u-1,u+1,B,B-1))
            if h and h not in out and -h not in out:
                out.append(h)
    return out


def check_projection():
    # Under both exclusions of the n boundary, the preceding SR projection
    # uses only E_*; its formal degrees in the last resultant are 56,96.
    from flint import nmod_mpoly_ctx, nmod_poly
    from verify_first_I_qplus_gdim269_sr_projection import MOD, KV, SETS, determinant
    data=load(RAW,'86c9a2798dd42b18055fcc65bb8dac8c30c276f0885a89a608d089981b89f19c')
    packet=data['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    ring=nmod_mpoly_ctx.get(('n','ell'),MOD)
    n,ell=ring.gens()
    s0=11
    mat=[]
    for row in packet['actual_original_physical_closed_Q']:
        rr=[]
        for en in row:
            d={}
            for (i,j,h,t,e),q0 in en['real']:
                q=fmpq(q0)
                c=int(q.numerator)*pow(int(q.denominator),-1,MOD)*pow(s0,j,MOD)*(-1)**h*pow(KV,e,MOD)
                d[i,t]=(d.get((i,t),0)+c)%MOD
            rr.append(ring.from_dict(d))
        mat.append(rr)
    J=ell**2-(n-3)*(n+1)
    fs=[]
    for ids in SETS:
        value=determinant([mat[i] for i in ids],ring)
        g,rem=divmod(value,ell**2*J**2)
        assert not rem
        fs.append(g)
    assert [v.degrees()[1] for v in fs]==[8,8,11]
    t=nmod_poly([0,1],MOD)
    boundary=1-s0-pow(s0,-1,MOD)
    result=[]
    for g in fs[1:]:
        q=fs[0].resultant(g,1)
        co=q.to_dict()
        h=nmod_poly([int(co.get((i,0),0)) for i in range(int(q.degrees()[0])+1)],MOD)
        v,rem=divmod(h,(t+1)**4*(t-boundary)**4)
        assert not rem
        result.append(v)
    z,w=result
    assert (z.degree(),w.degree())==(56,88)
    assert int(z.resultant(w))*pow(int(z.leading_coefficient()),8,MOD)%MOD==31849
    print('PASS r=-1 projection onto s is finite, specialized determinant 31849')


def main():
    weights=json.loads(gzip.decompress((DIR/WEIGHTS).read_bytes()))
    for key,rows,target in [('B2',b2_source(),x),('trace',n_trace_source(),((1+u)*B*(B-1))**2)]:
        ws=[fmpq_mpoly(t,C) for t in weights[key]]
        assert len(ws)==len(rows)
        terms=[checked(w*h) for w,h in zip(ws,rows)]
        assert sum(map(len,ws+rows+terms))<100000
        assert not reduce_k(sum(terms,ZERO)-target)
        print('PASS r=-1',key,len(rows),'necessary equations',sum(map(len,ws)),'weight terms')
    check_projection()


if __name__=='__main__':
    main()
