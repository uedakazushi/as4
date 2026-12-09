#!/usr/bin/env python3
"""Certify finite original normalized support on the complete q+ r=-1 locus."""
import signal
import resource
from itertools import permutations
from flint import fmpq_mpoly_ctx, nmod_poly
import verify_first_I_ex269_rminusone as ex

A,Q,V,B,k,Y=ex.C.gens()
R=fmpq_mpoly_ctx.get(('v','B','k'))
v,b,kk=R.gens()
L=fmpq_mpoly_ctx.get(('z','k'))
z,k0=L.gens()
P=65537
KR=4079
M=[(0,0),(0,1),(0,2),(1,0),(1,1),(2,0)]
ROWS=[0,1,3,7,20]


def source():
    data=ex.load(ex.H1,'a79332512994b3fe47903ee5e13a3e9c497b99838a6d8db409c3d2c63276de0c')
    src=data['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    xd=(1-Q)*(1-B)*(1+Q*V)
    xn=(1-Q)*B-2*Q*(1+V)*(1-B)-B*(1+Q*V)*(1-B)
    forms={}
    for owner in range(15):
        num,den=ex.ZERO,ex.ONE
        for (xx,yy,bb),rec in src['actual_h_one_all15_original_quadratics'][owner]:
            assert not rec['imag'] and yy<=1
            h,d=ex.parent(rec['real'])
            h1,d1=ex.parent(rec['den'])
            nn,dd=ex.fraction(ex.checked(h*d1*xn**xx*(2*B)**bb*Y**yy),
                              ex.checked(h1*d*xd**xx*(1-Q)**bb))
            common=den.gcd(dd)
            num=ex.checked(num*ex.exact(dd,common)+nn*ex.exact(den,common))
            den=ex.checked(den*ex.exact(dd,common))
        assert den and ex.strip(den,ex.RAW_UNITS).is_constant()
        forms[owner]=ex.strip(num,ex.RAW_UNITS)
    ref0=ex.coefficient(forms[0],5,0)
    ref1=ex.coefficient(forms[0],5,1)
    assert ref1==8*(B-1)**2*Q**2*(1+Q*V)**2
    selected={}
    degrees=[]
    for owner in range(1,15):
        g=forms[owner]
        without_y=ex.strip(ex.coefficient(g,5,0)*ref1-ex.coefficient(g,5,1)*ref0,ex.RAW_UNITS)
        traces=list(ex.parity(without_y))
        assert len(traces)==2
        for bit,trace in enumerate(traces):
            j=2*(owner-1)+bit
            h=ex.strip(trace,(A,A-1,A-2,A-4,Q,Q-1,V,V+1,B,B-1))
            # Q,V now mean q=c^2,v=c*ell/(n+1). Put t=A/q and divide by q^2.
            # A common Laurent power of the true unit t may also be removed.
            source=h.to_dict()
            low=min(2-q for (_,q,_,_,_,_) in source)
            mons={(aa+q-2,2-q-low) for aa,q,u,bb,e,yy in source}
            assert min(i for i,j0 in mons)>=0 and min(j0 for i,j0 in mons)>=0
            degrees.append(max(i+j0 for i,j0 in mons))
            if j not in ROWS:continue
            assert low==0
            entries=[{} for _ in M]
            for (aa,q,u,bb,e,yy),c in source.items():
                assert not yy and e in (0,1)
                d=entries[M.index((aa+q-2,2-q))]
                assert (u,bb,e) not in d
                d[u,bb,e]=c
            selected[j]=[R.from_dict(d) for d in entries]
    assert max(degrees)==4 and all(degrees[j]==2 for j in ROWS)
    return [selected[j] for j in ROWS]


def slice_matrix(rows,axis,t):
    return [[L.from_dict(_slice_entry(h,axis,t)) for h in row] for row in rows]


def _slice_entry(h,axis,t):
    out={}
    for (i,j,k),c in h.to_dict().items():
        a,other=(i,j) if axis==0 else (j,i)
        out[a,k]=out.get((a,k),0)+c*t**other
    return out


def project(p):
    q,r=divmod(p,k0**2+2*k0-1)
    assert q*(k0**2+2*k0-1)+r==p
    return r


def cofactors(matrix):
    part={0:L.constant(1)}
    for row in matrix:
        nxt={}
        for mask,p in part.items():
            for j,h in enumerate(row):
                if mask&(1<<j):continue
                ix=mask|(1<<j)
                sign=(-1)**((mask>>(j+1)).bit_count())
                nxt[ix]=nxt.get(ix,L.constant(0))+sign*p*h
        part={ix:project(p) for ix,p in nxt.items()}
    return [(-1)**j*part[63^(1<<j)] for j in range(6)]


def field_image(p):
    coeffs=[0]*(int(p.degrees()[0])+1)
    for (j,e),c in p.to_dict().items():
        coeffs[j]=(coeffs[j]+int(c.p)*pow(int(c.q),-1,P)*KR**int(e))%P
    return nmod_poly(coeffs,P)


def curve_pair(rows):
    bounds=[]
    for axis in [0,1]:
        bounds.append([max(sum(int(row[c].degrees()[axis]) for row,c in zip(rows,cols))
                           for cols in permutations([i for i in range(6) if i!=j]))
                       for j in range(6)])
    assert bounds==[[20,18,17,19,17,19],[26,24,23,25,23,24]]
    result=[]
    for axis in (0,1):
        # Raw cofactor products have degree <=52 in B and <=40 in v.
        # More than this many distinct complementary values prove each divisibility.
        count=53 if axis==0 else 41
        g1=(z+1)**7 if axis==0 else z**4*(z-1)**2
        g2=z+1 if axis==0 else (z-1)**2*(z-2)
        for t in range(3,3+count):
            sm=slice_matrix(rows,axis,t)
            us=[ex.exact(p,g1) for p in cofactors(sm)]
            pair=[ex.exact(project(us[0]*us[2]-us[1]**2),g2),
                  ex.exact(project(us[0]*us[4]-us[1]*us[3]),g2)]
            assert all(int(h.degrees()[0])<= (22,34)[axis] for h in pair)
            if t==3:
                f,g=map(field_image,pair)
                assert f.degree()==g.degree()==(22,34)[axis]
                res=int(f.resultant(g))
                assert res
                result.append(res)
    return result


def fiber(rows):
    common=2*v*(b-1)+b
    third=ex.exact(rows[2][0],(b-2)*common)
    assert not third.degrees()[0] and not third.degrees()[1] and third
    d=rows[4][0].degrees()[0]
    graph=sum((c*(-b)**i*(2*(b-1))**(d-i)*b**j*kk**e
               for (i,j,e),c in rows[4][0].to_dict().items()),R.constant(0))
    final=ex.exact(graph,b**2*(b-1)**2*(b-2)**3)
    assert final and not final.degrees()[0] and not final.degrees()[1]
    return str(third),str(final)


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    rows=source()
    constants=fiber(rows)
    values=curve_pair(rows)
    print('PASS r=-1: at most 1496 (v,B) pairs; <=2 n per fixed (s,v,B);'
          ' <=47872 normalized candidates per k including both lifts of c and u. Slice resultants',values,'constant gates',constants)


if __name__=='__main__':
    main()
