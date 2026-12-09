#!/usr/bin/env python3
"""Global S21 Q2 rank15: exact projection and five unit-factor removals.

Fresh13 positive pivots/16 Schur minors/resultants are replayed by the
accepted two-curve verifier. The new proof does not use a curve equation.
Over each of the five remaining irreducible k fields, exact pseudo-division
removes only a declared S21 factor. Full-degree Sylvester determinants of
positive minor combinations are nonzero field elements, witnessed modulo p.
"""
import argparse, hashlib, json, random, signal, time
from flint import fmpz_mpoly, fmpz_poly, nmod_mat, nmod_poly
from first_I_reflected_regular_points import ROOT, archive
from first_I_uniform_cubic_rank import Units
from verify_first_I_Q2_reflected_uniform_rank import compute as old_compute
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_Q2_global_uniform_rank.json.gz'


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second global Q2 rank stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    base=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')
    assert old_compute(base['certificate'])==base
    C=base['certificate'];I=C['schur_input'];U=Units(I['S21_unit_atoms'])
    H=fmpz_mpoly(C['component_projection']['records'][1]['component'],PC)
    R=fmpz_poly(C['component_projection']['records'][1]['common_resultant_gcd'])
    factors=[]
    for g,e in R.factor()[1]:
        q=PC.from_dict({(i,0):int(c)for i,c in enumerate(g.coeffs())if c})
        if U.test(q)is None:factors.append(g)
    assert sorted(g.degree()for g in factors)==[4,4,8,16,18]
    first=fmpz_poly(C['component_projection']['records'][0]['common_resultant_gcd'])
    assert all(f.coeffs()in [[0,1],[-1,1]] for f,e in first.factor()[1])
    polys=[fmpz_mpoly(r['polynomial'],PC)for r in I['primitive_two_minors']]
    k,t=PC.gens()
    chosen=['(k+5)*tau-6*k+6','(5*k+1)*tau+6*k-6',
            'k^2-k*tau+2*k+1','tau-4','tau-2']
    probes=archive('research_inputs/first_I_Q2_global_projection_discovery.json.gz')['records']
    def specialize(P,kval,p):
        d=int(P.degrees()[1]);a=[0]*(d+1)
        for(i,j),c in P.to_dict().items():a[int(j)]=(a[int(j)]+int(c)*pow(kval,int(i),p))%p
        return nmod_poly(a,p)
    records=[]
    for fi,(g,Ltext,probe)in enumerate(zip(factors,chosen,probes)):
        assert list(map(int,g.coeffs()))==probe['field_polynomial']
        assert int(g.leading_coefficient())==1 or int(g.leading_coefficient())>0
        # Work integrally modulo g using pseudo-remainders; all extra powers
        # of lc(g) are nonzero rational constants and are tracked explicitly.
        G=PC.from_dict({(i,0):int(c)for i,c in enumerate(g.coeffs())if c})
        def reduce(P):
            # Rational remainder in k, then one common integer clear.
            from flint import fmpq_poly
            groups={}
            for(i,j),c in P.to_dict().items():groups.setdefault(int(j),{})[int(i)]=int(c)
            result={};den=1;pending=[]
            for j,dd in groups.items():
                q=fmpq_poly([dd.get(i,0)for i in range(max(dd)+1)])%fmpq_poly(g.coeffs())
                for i,c in enumerate(q.coeffs()):
                    if c:pending.append(((i,j),c));den=__import__('math').lcm(den,int(c.denominator))
            for e,c in pending:result[e]=int(c*den)
            return PC.from_dict(result),den
        # Reduction must keep a scalar for each polynomial. Use an integral
        # representative with a single fixed modulus-lc scale per operation.
        def prem_k(P):
            d=max(0,int(P.degrees()[0])-g.degree()+1)if P else 0
            scale=int(g.leading_coefficient())**d
            q,den=reduce(P)
            assert scale%den==0
            return q*(scale//den),scale
        L=fmpz_mpoly(Ltext,PC);assert U.test(L)is not None
        aa=PC.from_dict({(i,0):c for(i,j),c in L.to_dict().items()if j==1})
        bb=PC.from_dict({(i,0):c for(i,j),c in L.to_dict().items()if j==0})
        # All five leading coefficients have degree <=1, so they are units in K.
        au=fmpz_poly([int(aa.to_dict().get((i,0),0))for i in range(int(aa.degrees()[0])+1)])
        assert au.gcd(g).degree()==0
        current=H;identities=[]
        for step in range(8):
            m=int(current.degrees()[1])
            if m==0:break
            # Exact pseudo-division before reduction; m<=7 and finite inputs.
            rem=current;quot=PC.constant(0)
            for j in range(m,0,-1):
                coeff=PC.from_dict({(i,0):c for(i,h),c in rem.to_dict().items()if h==j})
                quot=aa*quot+coeff*t**(j-1)
                rem=aa*rem-coeff*t**(j-1)*L
            assert aa**m*current==L*quot+rem
            reduced,scale=prem_k(rem)
            if reduced:break
            new,qscale=prem_k(quot)
            assert new
            check,_=prem_k(qscale*aa**m*current-L*new)
            assert not check
            damaged,_=prem_k(qscale*aa**m*current-L*(new+1))
            assert damaged,'changed actual quotient accepted'
            identities.append({'input':str(current),'leading_power':m,'quotient':str(new),
                               'constant_clear':qscale,'exact_remainder_mod_g_zero':True})
            current=new
        assert identities,'declared S21 factor was not an exact field factor'
        p,kval=probe['prime'],probe['k'];assert int(g(kval))%p==0 and int(g.leading_coefficient())%p
        assert int(aa(kval,0))%p
        q0=specialize(current,kval,p);pp=[specialize(P,kval,p)for P in polys]
        common=q0
        for P in pp:common=common.gcd(P)
        assert common.degree()==0,('residual common roots',fi,list(common.coeffs()))
        rng=random.Random(900+fi);found=None
        for trial in range(40):
            coefficients=[rng.randrange(-3,4)for P in polys]
            P=sum((a*b for a,b in zip(coefficients,polys)),PC.constant(0));m=int(current.degrees()[1]);n=int(P.degrees()[1])
            assert 0<=m+n<=32
            q1=specialize(P,kval,p);S=nmod_mat(m+n,m+n,p)
            for poly,count,offset in [(q0,n,0),(q1,m,n)]:
                for shift in range(count):
                    for j,c in enumerate(poly.coeffs()):S[offset+shift,j+shift]=int(c)
            value=int(S.det())
            if value:
                found={'coefficients':coefficients,'formal_tau_degrees':[m,n],
                       'Sylvester_size':m+n,'prime':p,'k':kval,'determinant':value};break
        assert found,('40-combination full-degree determinant cap',fi)
        records.append({'field_polynomial':list(map(int,g.coeffs())),'degree':g.degree(),
                        'S21_linear_factor':Ltext,'exact_pseudodivision_steps':identities,
                        'residual':str(current),'positive_minor_combination':found})
        print('PASS_GLOBAL_Q2_PROJECTION_FIELD',g.degree(),'removed_S21_power',len(identities),
              'determinant',found['determinant'],'seconds',time.monotonic()-start,flush=True)
    pins=['certificates/first_I_Q2_reflected_uniform_rank.json.gz',
          'research_inputs/first_I_Q2_global_projection_discovery.json.gz',
          'code/verify_first_I_Q2_reflected_uniform_rank.py','code/first_I_uniform_cubic_rank.py',
          'code/exact_parameter_fraction.py']
    report={'status':'ORIGINAL_Q2_RANK15_AT_EVERY_S21_PARAMETER_IN_THE_WHOLE_PLANE',
        'records':records,'fresh_accepted_source_and_all13_positive_pivots_16_minors_resultants':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'proof_logic':[
          'Rank<15 forces all16 Schur minors zero;the first minor has two components. Exact projection on its first component allows only S21-excluded k0/1.',
          'On its second component,all selected resultants force one of the five irreducible k factors4/4/8/16/18,after removing only S21 k units.',
          'In each characteristic-zero field K,the component polynomial factors as a power of its declared S21-linear factor times the exact checked residual,up to nonzero constants and leading coefficients. The S21 factor is invertible at every allowed parameter.',
          'A positive constant combination of actual Schur minors has full-degree Sylvester determinant with the residual nonzero at a good finite k point. This determinant is an integer polynomial whose reduction is evaluated without truncating formal tau degrees. Gauss lemma implies it is nonzero in K,hence a unit at every embedding.',
          'Therefore no residual root can be a common root of the actual minors. No curve equation is used in this new projection step. Global rank is at least15 and at most the15 original columns.'],
        'limits':['This is a global Q2 rank theorem on S21,not global Q3 rank117,A0 necessity or AS exclusion.','Other charts and full AS4 remain open.']}
    signal.alarm(0);assert time.monotonic()-start<600
    out=ROOT/'work/first_I_Q2_global_uniform_rank_verify';out.mkdir(exist_ok=True)
    (out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],'seconds',time.monotonic()-start,flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'global Q2 rank certificate mismatch'
