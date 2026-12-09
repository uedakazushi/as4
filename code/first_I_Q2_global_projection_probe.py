#!/usr/bin/env python3
"""Finite discovery for the global Q2 locus after13 accepted unit pivots.

This is not a characteristic-zero rank certificate. Preserve the five
non-S21 irreducible k factors and the actual full-degree matrix recipes.
180 seconds, at most40 trial combinations per finite field witness.
"""
import json, random, signal, time
from flint import fmpz_mpoly, fmpz_poly, nmod_poly, nmod_mat
from sympy import primerange
from first_I_reflected_regular_points import ROOT, archive
from first_I_uniform_cubic_rank import Units
from exact_parameter_fraction import PC


def run():
    start=time.monotonic();out=ROOT/'work/first_I_Q2_global_projection_probe';out.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('180-second global Q2 discovery cap')
    signal.signal(signal.SIGALRM,expired);signal.alarm(180)
    C=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate'];I=C['schur_input']
    U=Units(I['S21_unit_atoms']);H=fmpz_mpoly(C['component_projection']['records'][1]['component'],PC)
    R=fmpz_poly(C['component_projection']['records'][1]['common_resultant_gcd']);factors=[]
    for g,e in R.factor()[1]:
        q=PC.from_dict({(i,0):int(c)for i,c in enumerate(g.coeffs())if c})
        if U.test(q)is None:factors.append(g)
    assert sorted(g.degree()for g in factors)==[4,4,8,16,18]
    polys=[fmpz_mpoly(r['polynomial'],PC)for r in I['primitive_two_minors']]
    def specialize(P,k,p):
        d=int(P.degrees()[1]);a=[0]*(d+1)
        for(i,j),c in P.to_dict().items():a[int(j)]=(a[int(j)]+int(c)*pow(k,int(i),p))%p
        return nmod_poly(a,p)
    rows=[]
    for fi,g in enumerate(factors):
        found=None
        for p in primerange(1009,3000):
            if not int(g.leading_coefficient())%p:continue
            roots=sorted(-int(h[0])*pow(int(h[1]),-1,p)%p for h,e in nmod_poly(g.coeffs(),p).factor()[1]if h.degree()==1)
            for k in roots:
                if not k:continue
                h=specialize(H,k,p);pp=[specialize(P,k,p)for P in polys];common=h
                for q in pp:common=common.gcd(q)
                unit_product=nmod_poly([1],p)
                for q in U.atoms:unit_product*=specialize(q,k,p)
                residual=common
                while residual.degree()>0:
                    d=residual.gcd(unit_product)
                    if d.degree()<=0:break
                    residual//=d
                report={'field_index':fi,'field_polynomial':list(map(int,g.coeffs())),'degree':g.degree(),
                        'prime':int(p),'k':k,'common_tau_gcd':list(map(int,common.coeffs())),
                        'S21_saturated_common_tau_gcd':list(map(int,residual.coeffs()))}
                if common.degree()==0:
                    rng=random.Random(500+fi);m=int(H.degrees()[1]);n=max(int(P.degrees()[1])for P in polys)
                    for trial in range(40):
                        coefficients=[rng.randrange(-3,4)for P in polys]
                        q=sum((a*b for a,b in zip(coefficients,pp)),nmod_poly([],p));S=nmod_mat(m+n,m+n,p)
                        for poly,count,offset in [(h,n,0),(q,m,n)]:
                            for shift in range(count):
                                for j,c in enumerate(poly.coeffs()):S[offset+shift,j+shift]=int(c)
                        d=int(S.det())
                        if d:
                            report.update(full_degree_Sylvester_size=m+n,positive_minor_combination=coefficients,
                                          nonzero_determinant=d);break
                found=report;break
            if found:break
        assert found,('no bounded split prime',fi)
        rows.append(found)
        print('GLOBAL_Q2_PROJECTION_FINITE',fi,g.degree(),'gcd',len(found['common_tau_gcd'])-1,
              'S21_residual',len(found['S21_saturated_common_tau_gcd'])-1,
              'det',found.get('nonzero_determinant'),'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0)
    report={'status':'FINITE_GLOBAL_Q2_PROJECTION_DISCOVERY_ONLY','records':rows,
            'H':str(H),'minor_count':len(polys),'seconds':time.monotonic()-start,
            'warning':'No fresh source replay or exact char0 projection proof in this discovery command.'}
    (out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    return report


if __name__=='__main__':run()
