#!/usr/bin/env python3
"""Complete exact G7/F15,F38 intersections. No A0 or AS conclusion.

Resultants are accompanied by the actual linear subresultant, direct
integer cleared substitutions, and original/reflected S21 unit witnesses.
"""
import argparse,hashlib,json,math,time
from pathlib import Path
import sympy as sp
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpz_poly,nmod_poly
from first_I_reflected_regular_points import ROOT,archive,Point,pencil_gates
from first_I_unit_lift_probe import generate

def compute(scratch):
    start=time.monotonic();ctx=fmpz_mpoly_ctx.get(('k','tau'));x=fmpz_poly([0,1]);Z=fmpz_poly([]);O=fmpz_poly([1]);sx,st=sp.symbols('k tau')
    pole=archive('research_inputs/first_I_A0_scalar_factors.json')['factors'][13];assert pole['bidegree']==[7,4];H=fmpz_mpoly(pole['polynomial'],ctx)
    units=generate(scratch/'units')['S21_factors'];out=[]
    def univariate(expr):
        p=sp.Poly(expr,sx,domain=sp.ZZ);return fmpz_poly(list(reversed([int(v)for v in p.all_coeffs()])))
    for curve in (15,38):
        text=archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1]
        F=fmpz_mpoly(text,ctx);D=int(F.degrees()[0]);Fr=ctx.from_dict({(D-int(a),int(b)):c for(a,b),c in F.to_dict().items()})
        Rm=Fr.resultant(H,'tau');assert all(not b for a,b in Rm.to_dict());R=fmpz_poly([int(Rm.to_dict().get((i,0),0))for i in range(int(Rm.degrees()[0])+1)]);content,fs=R.factor();fs=list(fs)
        assert int(content)*math.prod((h**e for h,e in fs),start=O)==R
        main=[h for h,e in fs if h.degree()>1];assert len(main)==1;g=main[0]
        assert g.degree()=={15:61,38:154}[curve]and g.gcd(g.derivative()).degree()==0
        assert all(h==g and e==1 or h in [x,x-1,x+1]for h,e in fs)
        # The PRS is computed over ZZ[k], not from finite-point ranks.
        PF=sp.Poly(sp.sympify(str(Fr).replace('^','**'),locals={'k':sx,'tau':st}),st,domain=sp.ZZ[sx])
        PH=sp.Poly(sp.sympify(str(H).replace('^','**'),locals={'k':sx,'tau':st}),st,domain=sp.ZZ[sx])
        prs=sp.subresultants(PF,PH);L=next(p for p in prs if p.degree()==1)
        B=univariate(L.nth(1));A=-univariate(L.nth(0));c=A.gcd(B);assert c.gcd(g).degree()==0;A//=c;B//=c
        assert B.gcd(g).degree()==0
        # Leading coefficients cannot vanish in the actual main field.
        for P in [Fr,H]:
            dt=int(P.degrees()[1]);lead=sum((int(coef)*x**int(i)for(i,j),coef in P.to_dict().items()if j==dt),Z);assert lead.gcd(g).degree()==0
            # Verify each actual original equation, with polynomial clears
            # only. This avoids an expensive dense NF power evaluation.
            aa=[A**j for j in range(dt+1)];bb=[B**j for j in range(dt+1)]
            cleared=sum((int(coef)*x**int(i)*aa[int(j)]*bb[dt-int(j)]for(i,j),coef in P.to_dict().items()),Z)
            q,rem=divmod(cleared,g);assert not rem and q*g==cleared
        witness=None
        for prime in [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
            roots=sorted(-int(h[0])*pow(int(h[1]),-1,prime)%prime for h,e in nmod_poly(g.coeffs(),prime).factor()[1]if h.degree()==1)
            for k in roots:
                if not k or not int(B(k))%prime:continue
                tau=int(A(k))*pow(int(B(k)),-1,prime)%prime;p=Point(k,tau,prime);op=Point(pow(k,-1,prime),tau,prime)
                try:
                    for u in units:p.nonzero(u,'reflected_S21');op.nonzero(u,'original_S21')
                except AssertionError:continue
                witness={'prime':prime,'reflected_point':[k,tau],'original_point':[op.k,tau]};break
            if witness:break
        assert witness,'S21 witness budget exhausted'
        p=Point(*witness['reflected_point'],witness['prime'])
        try:
            gate=pencil_gates(p,archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz'),archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz'),archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz'),projective=True)
            post={'status':'NONZERO_POST_A0_PENCIL_WITNESS','sylvester':gate['sylvester_determinant']}
        except AssertionError:post={'status':'NOT_ESTABLISHED_AT_THIS_WITNESS'}
        out.append({'original_curve':curve,'raw_resultant':list(map(int,R.coeffs())),'integer_content':str(content),
            'factors':[{'polynomial':list(map(int,h.coeffs())),'degree':h.degree(),'multiplicity':int(e)}for h,e in fs],
            'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),
            'full_linear_subresultant_and_both_cleared_equations':True,'denominator_unit':True,
            'all_embeddings_original_and_reflected_S21':True,'witness':witness,'post_A0_exploration':post})
        print('EXACT_G7_INTERSECTION',curve,'degree',g.degree(),'seconds',time.monotonic()-start,flush=True)
    assert sum(next(v['degree']for v in r['factors']if v['degree']>1)for r in out)==215
    pins=['research_inputs/first_I_A0_scalar_factors.json','certificates/first_I_A0_source_diagnostic.json']
    return {'status':'ALL215_G7_INTERSECTION_COEFFICIENT_PAIRS_ENUMERATED_NOT_AS_CLASSIFIED','pole':pole['polynomial'],
        'records':out,'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
        'limits':['A0 membership and AS exclusion on these fields are not proved here.','C4 determinant, Q ranks and other proof divisors are separate.']}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();scratch=ROOT/'work/first_I_G7_intersection_verify';scratch.mkdir(parents=True,exist_ok=True)
    result=compute(scratch);path=ROOT/'research_inputs/first_I_G7_scalar_pole_intersections.json'
    if args.generate:
        assert not path.exists(),'do not overwrite a fixed expected input';path.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==archive(str(path.relative_to(ROOT))),'G7 full intersection replay mismatch'
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],flush=True)
