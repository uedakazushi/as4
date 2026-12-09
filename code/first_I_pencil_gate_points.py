#!/usr/bin/env python3
"""Discover actual pencil-gcd behavior at the remaining pair-resultant gates."""
import json,time
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpz_poly,nmod_poly
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_unit_lift_probe import generate

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_pencil_gate_points';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat unchanged point-discovery stage';inp=archive('research_inputs/first_I_pencil_quotient_discovery.json.gz')['all15_quotient_probe'];pc=fmpz_mpoly_ctx.get(('k','tau'));uc=fmpz_mpoly_ctx.get(('k','tau','u'));common=fmpz_mpoly(inp['common_gate_polynomial'],pc);c,fs=common.factor();units=generate(scratch/'units')['S21_factors'];records=[]
    for H,ex in fs:
        assert ex==1;label='H4'if tuple(H.degrees())==(4,3)else'H6';assert tuple(H.degrees())in[(4,3),(6,4)]
        for curve in[15,38]:
            F=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],pc);dk=int(F.degrees()[0]);F=pc.from_dict({(dk-int(a),int(b)):v for(a,b),v in F.to_dict().items()});rr=F.resultant(H,'tau');R=fmpz_poly([int(rr.to_dict().get((i,0),0))for i in range(int(rr.degrees()[0])+1)]);co,ff=R.factor();group={'label':label,'curve':curve,'H':str(H),'F_reflected':str(F),'resultant':list(map(int,R.coeffs())),'content':str(co),'factors':[{'polynomial':list(map(int,g.coeffs())),'degree':g.degree(),'exponent':int(e)}for g,e in ff]};print('PENCIL_GATE_RESULTANT',label,curve,[(g.degree(),int(e))for g,e in ff],flush=True)
            for g,e in ff:
                if g.degree()==1:continue
                found=None
                for prime in[1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
                    roots=sorted(-int(h[0])*pow(int(h[1]),-1,prime)%prime for h,j in nmod_poly(g.coeffs(),prime).factor()[1]if h.degree()==1)
                    for k in roots:
                        def at(poly):
                            dd={}
                            for(a,b),v in poly.to_dict().items():dd[int(b)]=(dd.get(int(b),0)+int(v)*pow(k,int(a),prime))%prime
                            return nmod_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)],prime)
                        a=at(F);b=at(H);gcd=a.gcd(b)
                        if gcd.degree()!=1:continue
                        t=-int(gcd[0])*pow(int(gcd[1]),-1,prime)%prime;p=Point(k,t,prime);op=Point(pow(k,-1,prime),t,prime)
                        if all(p.scalar(u)and op.scalar(u)for u in units):found=(prime,k,t);break
                    if found:break
                assert found;prime,k,t=found;p=Point(k,t,prime)
                def qvalue(text):
                    dd=[0,0,0]
                    for(a,b,u),v in fmpz_mpoly(text,uc).to_dict().items():dd[int(u)]=(dd[int(u)]+int(v)*pow(k,int(a),prime)*pow(t,int(b),prime))%prime
                    return nmod_poly(dd,prime)
                qs=[qvalue(r['primitive_quotient'])for r in inp['records']];qg=qs[0]
                for q in qs[1:]:qg=qg.gcd(q)
                contents=[p.scalar(r['parameter_content'])for r in inp['records']];data={'field_polynomial':list(map(int,g.coeffs())),'field_degree':g.degree(),'witness':{'prime':prime,'reflected_point':[k,t]},'all15_parameter_contents_nonzero':all(contents),'first_quotient_degree':qs[0].degree(),'all15_quotient_gcd_degree':qg.degree(),'all15_quotient_gcd':list(map(int,qg.coeffs()))};good=None
                if qg.degree()==0:
                    for i,qa in enumerate(qs):
                        if qa.degree()!=2:continue
                        candidates=[([int(j==h)for j in range(15)],qb)for h,qb in enumerate(qs)]
                        candidates += [([int(j==h)+int(j==l)for j in range(15)],qs[h]+qs[l])for h in range(15)for l in range(h+1,15)]
                        for weights,qb in candidates:
                            if qb.degree()==2 and qa.gcd(qb).degree()==0:good={'first_index':i,'second_integer_weights':weights};break
                        if good:break
                data['coprime_pair_discovered']=good;group.setdefault('field_records',[]).append(data);print('PENCIL_GATE_POINT',label,curve,g.degree(),found,'q0deg',qs[0].degree(),'gcd',qg.degree(),'contents',all(contents),'pair',good,flush=True)
            records.append(group)
    r={'status':'FINITE_FIELD_GATE_BEHAVIOR_ONLY_NOT_AS_CLASSIFICATION','records':records};(scratch/'report.json').write_text(json.dumps(r,indent=2)+'\n');print('PENCIL_GATE_POINT_DISCOVERY_SECONDS',time.monotonic()-start,flush=True);return r

if __name__=='__main__':run()
