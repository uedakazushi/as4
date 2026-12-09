#!/usr/bin/env python3
"""All source quotient identities and the global H8 isolated-point exclusion."""
import argparse,hashlib,json,math,time
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpz_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_pencil_boundary_field import fresh_quotients,SOURCE
from first_I_uniform_cubic_rank import Units,generate
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_pencil_exception_support.json.gz'

def compute(projection):
    start=time.monotonic();scratch=ROOT/'work/first_I_pencil_exception_support_verify';scratch.mkdir(parents=True,exist_ok=True);geom,tab,fresh=fresh_quotients();frozen=archive('research_inputs/first_I_pencil_quotient_discovery.json.gz');ctx=fmpz_mpoly_ctx.get(('k','tau'));uc=fmpz_mpoly_ctx.get(('k','tau','u'));S21=generate(scratch/'units')['S21_factors'];D4='k^4-k^3*tau+2*k^3-6*k^2-k*tau+2*k+1';units=Units(S21);contents=Units(S21+[D4]);Q=[fmpz_mpoly(r['primitive_quotient'],uc)for r in tab['records']];assert all(int(q.degrees()[2])==2 for q in Q);common=fmpz_mpoly(projection['common_H4_H6'],ctx);H8=fmpz_mpoly(projection['H8'],ctx)
    for r in tab['records']:
        c=fmpz_mpoly(r['parameter_content'],uc);assert all(not e[2]for e in c.to_dict());cc=ctx.from_dict({e[:2]:v for e,v in c.to_dict().items()});assert contents.test(cc)is not None,'uncovered source quotient content'
    pair_records={r['second_quotient_index']:r for r in frozen['all15_quotient_probe']['pair_resultants']};stripped={};inner_controls=0
    for j in range(1,15):
        R=Q[0].resultant(Q[j],'u');assert all(not e[2]for e in R.to_dict());R=ctx.from_dict({e[:2]:c for e,c in R.to_dict().items()});rec=pair_records[j];assert R==fmpz_mpoly(rec['full_resultant'],ctx);P=fmpz_mpoly(rec['after_S21_unit_factors'],ctx);unit,rem=divmod(R,P);assert not rem and unit*P==R and units.test(unit)is not None;stripped[j]=P
        for kval,tval,prime in[(4,3,1009),(7,3,1013)]:
            pt=Point(kval,tval,prime);a=pt.univariate(str(Q[0]));b=pt.univariate(str(Q[j]));syl=[[int(a[2]),int(a[1]),int(a[0]),0],[0,int(a[2]),int(a[1]),int(a[0])],[int(b[2]),int(b[1]),int(b[0]),0],[0,int(b[2]),int(b[1]),int(b[0])]];value=int(nmod_mat(syl,prime).det());assert value==int(R(kval,tval))%prime and value!=(int(R(kval,tval))+1)%prime;inner_controls+=1
    fac=next(r for r in frozen['two_quotient_probe']['factorizations']if r['label']=='primitive_pair_resultant');product=ctx.constant(int(fac['content']))
    for r in fac['factors']:product*=fmpz_mpoly(r['polynomial'],ctx)**r['exponent']
    assert product==fmpz_mpoly(pair_records[1]['full_resultant'],ctx);H4=fmpz_mpoly(next(r['polynomial']for r in fac['factors']if r['degrees']==[4,3]),ctx);H6=fmpz_mpoly(next(r['polynomial']for r in fac['factors']if r['degrees']==[6,4]),ctx);assert common==H4*H6 and str(H8)==next(r['polynomial']for r in fac['factors']if r['degrees']==[8,3]);cofactor,rem=divmod(stripped[1],common*H8);assert not rem and units.test(cofactor)is not None
    outer_controls=0
    def resultant_check(P,stored):
        nonlocal outer_controls
        R=H8.resultant(P,'tau');assert R and all(not b for a,b in R.to_dict());r=fmpz_poly([int(R.to_dict().get((i,0),0))for i in range(int(R.degrees()[0])+1)]);assert list(map(int,r.coeffs()))==stored;m,n=int(H8.degrees()[1]),int(P.degrees()[1]);N=m+n;assert N<=32
        for prime,kval in[(1009,3),(1013,7)]:
            S=nmod_mat(N,N,prime)
            for poly,count,offset in[(H8,n,0),(P,m,n)]:
                for shift in range(count):
                    for(a,b),c in poly.to_dict().items():S[offset+shift,int(b)+shift]=(int(S[offset+shift,int(b)+shift])+int(c)*pow(kval,int(a),prime))%prime
            value=int(S.det());expected=((-1)**(m*n))*int(r(kval))%prime;assert value==expected and value!=(expected+1)%prime;outer_controls+=1
        return r
    g=fmpz_poly([])
    for rec in projection['cofactor_projections']:
        j=rec['second_quotient_index'];q=fmpz_mpoly(rec['common_gate_cofactor'],ctx);assert stripped[j]==common*q and stripped[j]!=common*(q+1);r=resultant_check(q,rec['projected_resultant']);assert r.degree()==rec['resultant_degree'];g=g.gcd(r);assert g.degree()==rec['common_gcd_degree']
    assert list(map(int,g.coeffs()))==projection['common_projection_gcd'];content,fs=g.factor();assert [(list(map(int,p.coeffs())),int(e))for p,e in fs]==[([0,1],2),([1,1],1),([-1,1],3)]
    for rec in projection['curve_projections']:
        curve=rec['curve'];F=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],ctx);dk=int(F.degrees()[0]);F=ctx.from_dict({(dk-int(a),int(b)):c for(a,b),c in F.to_dict().items()});r=resultant_check(F,rec['curve_resultant']);assert list(map(int,g.gcd(r).coeffs()))==rec['common_gcd']
    assert time.monotonic()-start<600;pins=[SOURCE,'research_inputs/first_I_pencil_quotient_discovery.json.gz'];report={'status':'ALL_S21_PRIMITIVE_PENCIL_QUOTIENT_COMMON_PROJECTIVE_ROOTS_SUPPORTED_ON_H4_OR_H6','projection_certificate':projection,'fresh_all15_original_quotient_identities_and_missing_marker_checks':fresh,'fresh_all14_binary_quadratic_resultants':True,'source_quotient_contents_units_after_inverting_S21_and_D4':True,'H8_isolated_rank_failure_projection_gcd':list(map(int,g.coeffs())),'independent_resultant_determinant_controls':inner_controls+outer_controls,'actual_changed_resultant_and_cofactor_rejected':True,'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},'proof_logic':['A common projective root of all15 binary quadratic quotients forces all14 pair resultants to vanish,including leading-degenerate fibres and the root at infinity.','The first pair resultant factors into S21 units and H4*H6*H8. Away from H4/H6,the common-root condition forces H8=0 and all12 specified H4*H6-divided cofactors to vanish.','Exact tau-resultants of H8 with these cofactors have gcd k^2*(k+1)*(k-1)^3. Thus no S21 parameter lies on that residual common-root locus. This excludes isolated points,not merely a common curve factor.','All raw quotient contents have only S21 and D4 factors. Consequently,away from D4,H4,H6,no additional original-pencil ratio root exists beyond the three known factors.','On the two reflected curves,the D4/H4/H6 closed fields have all517 pairs AS-excluded by the earlier complete closed theorems.'],'limits':['Known-root collisions/infinity charts and original-source marker identity units are separate gates.','This does not prove cubic rank117 or full AS4 classification;AS-excluded target count remains4735.']};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args()
    if args.generate:r=compute(json.loads((ROOT/'work/first_I_pencil_H8_elimination/report.json').read_text()));write_new_archive(ROOT/CERT,r)
    else:r=archive(CERT);assert compute(r['projection_certificate'])==r,'pencil exception support replay mismatch'
