#!/usr/bin/env python3
"""Exact rational-graph intersections for the rank2 D4 pencil degeneration."""
import argparse,hashlib,json,math,time
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpz_poly,nmod_poly
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_unit_lift_probe import generate

PATH='research_inputs/first_I_D4_intersections.json'

def compute(scratch):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True);ctx=fmpz_mpoly_ctx.get(('k','tau'));k,t=ctx.gens();x=fmpz_poly([0,1]);A=x**4+2*x**3-6*x*x+2*x+1;B=x**3+x;assert A.gcd(B).degree()==0;H=k**4-k**3*t+2*k**3-6*k*k-k*t+2*k+1;units=generate(scratch/'units')['S21_factors'];records=[]
    for curve,degree in[(15,34),(38,73)]:
        F=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],ctx);dk=int(F.degrees()[0]);F=ctx.from_dict({(dk-int(a),int(b)):c for(a,b),c in F.to_dict().items()});dt=int(F.degrees()[1]);R=F.resultant(H,'tau');assert all(not b for a,b in R.to_dict());R=fmpz_poly([int(R.to_dict().get((i,0),0))for i in range(int(R.degrees()[0])+1)]);direct=sum((int(c)*x**int(a)*A**int(b)*B**(dt-int(b))for(a,b),c in F.to_dict().items()),fmpz_poly([]));assert direct==R or direct==-R;content,fs=R.factor();assert int(content)*math.prod((g**e for g,e in fs),start=fmpz_poly([1]))==R
        assert all(list(map(int,g.coeffs()))in[[0,1],[1,1],[-1,1]]for g,e in fs if g.degree()==1),'retain any other rational fibre';big=[(g,e)for g,e in fs if g.degree()>1];assert len(big)==1;g,ex=big[0];assert g.degree()==degree and ex==1 and g.gcd(B).degree()==0;qq,rem=divmod(direct,g);assert not rem and qq*g==direct
        found=None
        for p in[1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
            for h,e in nmod_poly(g.coeffs(),p).factor()[1]:
                if h.degree()!=1:continue
                kval=-int(h[0])*pow(int(h[1]),-1,p)%p
                if not kval or not int(B(kval))%p:continue
                tau=int(A(kval))%p*pow(int(B(kval))%p,-1,p)%p;pt=Point(kval,tau,p);op=Point(pow(kval,-1,p),tau,p)
                if all(pt.scalar(u)and op.scalar(u)for u in units):found=pt,op;break
            if found:break
        assert found;pt,op=found;assert pt.scalar(str(H))==0 and pt.scalar(str(F))==0;bad=Point(pt.k,(pt.tau+1)%pt.p,pt.p);assert bad.scalar(str(H))
        records.append({'curve':curve,'field_degree':degree,'field_polynomial':list(map(int,g.coeffs())),'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),'raw_resultant':list(map(int,R.coeffs())),'integer_content':str(content),'factors':[{'polynomial':list(map(int,h.coeffs())),'degree':h.degree(),'exponent':int(e)}for h,e in fs],'direct_original_F_and_D4_cleared_exact':True,'all_discarded_factors_k_zero_or_plusminus_one':True,'all_embeddings_both_S21':True,'actual_changed_tau_rejected':True,'witness':{'prime':pt.p,'reflected_point':[pt.k,pt.tau],'original_point':[op.k,op.tau]}});print('D4_EXACT_INTERSECTION_FIELD',degree,'witness',pt.p,pt.k,pt.tau,'seconds',time.monotonic()-start,flush=True)
    assert time.monotonic()-start<600
    return {'status':'ALL107_D4_CLOSED_COEFFICIENT_PAIRS_ENUMERATED_NOT_AS_CLASSIFIED','D4':str(H),'records':records,'pinned_source_sha256':hashlib.sha256((ROOT/'certificates/first_I_A0_source_diagnostic.json').read_bytes()).hexdigest(),'limits':['The pencil has rank2 generically on D4;H4 five-dimensional kernels cannot be reused.','AS exclusion remains a separate obligation.']}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();scratch=ROOT/'work/first_I_D4_intersections';r=compute(scratch)
    if args.generate:assert not(ROOT/PATH).exists(),'do not overwrite fixed input';(ROOT/PATH).write_text(json.dumps(r,indent=2)+'\n')
    else:assert r==archive(PATH),'D4 intersection replay mismatch'
    (scratch/'report.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],flush=True)
