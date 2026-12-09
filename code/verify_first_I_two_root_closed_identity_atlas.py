#!/usr/bin/env python3
"""First-ratio weight poles removed;second-ratio poles reduced to two curves.

Fresh original quadratic pullbacks and16 low-degree rows,old65 positive
rows,two actual kernel minors,and all exact identity-pole resultants.
"""
import argparse,hashlib,json,math,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_three_root_marker_powers import primitive,groups,embed,PC as QC
from first_I_three_roots_unit_frames import inputs
from first_I_two_marker_identity_atlas import integer,univariate
from replay_first_I_single_flag_exceptions import replay
from exact_parameter_fraction import PC
from first_I_uniform_cubic_rank import Units
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_two_root_closed_identity_atlas.json.gz'
DISC='research_inputs/first_I_two_marker_identity_atlas_discovery.json.gz'

def compute(candidate):
    start=time.monotonic();scratch=ROOT/'work/first_I_two_root_closed_identity_atlas_verify';scratch.mkdir(parents=True,exist_ok=True);_,gates,U=inputs(scratch)
    old_fresh=replay(scratch/'old_three_identities');old_fresh.pop('seconds');assert old_fresh==archive('certificates/first_I_reflected_curve_exclusion.json')['fresh_single_flag_identities']
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');literal=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz');new=archive('research_inputs/first_I_marker_powers_discovery.json.gz');new_records={r['root_index']:r for r in new['records']if r['status']=='EXACT_GENERIC_MARKER_POWER_ALL_ROWS'}
    ad=fmpq_mpoly_ctx.get(('m0','m1')+tuple('s'+str(i)for i in range(6))+('k','tau'));Z=QC.constant(0);O=QC.constant(1);final=[];controls=0;resultant_cache={}
    def resultant(H,P):
        nonlocal controls
        key=str(H),str(P)
        if key in resultant_cache:return resultant_cache[key]
        m,n=int(H.degrees()[1]),int(P.degrees()[1]);assert m+n<=32
        r=univariate(H.resultant(P,'tau'))
        for prime,kval in[(1009,3),(1013,7)]:
            S=nmod_mat(m+n,m+n,prime)
            for poly,count,offset in[(H,n,0),(P,m,n)]:
                for shift in range(count):
                    for(a,b),c in poly.to_dict().items():S[offset+shift,int(b)+shift]=(int(S[offset+shift,int(b)+shift])+int(c)*pow(kval,int(a),prime))%prime
            assert int(S.det())==((-1)**(m*n))*int(r(kval))%prime;controls+=1
        resultant_cache[key]=r;return r
    for entry in candidate['records']:
        ri=entry['root'];assert ri in[0,1];rec=new_records[ri];n=3;degree=[3,2][ri];assert rec['degree']==degree
        wc=fmpq_mpoly_ctx.get(('v0','v1','v2','k','tau'));im=[fmpq_mpoly(s,wc)for s in literal['records'][ri]['kernel_images']];F=[]
        for p in im:
            dd=groups(p,n);F.append([dd.get(tuple(int(i==j)for i in range(n)),Z)for j in range(n)])
        marker,gM=primitive(im[1],n);assert gM and str(gM)==rec['raw_marker_content'];assert [[list(map(int,m)),str(c)]for m,c in sorted(marker.items())]==rec['primitive_marker_coefficients']
        Q=[];qcontents=[]
        for j in rec['source_Q_indices']:
            raw=fmpq_mpoly(geom['adapted_quadrics'][j],ad).compose(*(im+list(wc.gens()[-2:])));q,c=primitive(raw,n);assert q and c;Q.append(q);qcontents.append(str(c))
        assert qcontents==rec['source_Q_contents'];assert [[ [list(map(int,m)),str(c)]for m,c in sorted(q.items())]for q in Q]==rec['primitive_quadrics']
        co=[(fmpq_mpoly(c['numerator'],QC),fmpq_mpoly(c['denominator'],QC))for c in rec['weights']];count=3 if degree==3 else 1;assert len(co)==len(Q)*count;D=O
        for a,b in co:assert b;D=D*b//D.gcd(b)
        assert str(D)==rec['common_denominator'];result={}
        for j,q in enumerate(Q):
            for h in range(count):
                a,b=co[j*count+h];w=a*(D//b)
                for m,c in q.items():ex=tuple(e+int(degree==3 and i==h)for i,e in enumerate(m));result[ex]=result.get(ex,Z)+w*c
        M=sum((embed(c,n,wc)*wc.from_dict({m+(0,0):1})for m,c in marker.items()),wc.constant(0));target=groups(M**degree,n);mons=set(target)|set(result);assert len(mons)==rec['full_variable_rows'];assert all(result.get(m,Z)==D*target.get(m,Z)for m in mons),'fresh full new marker-power identity failed'
        m,c=next(iter(Q[0].items()));ex=tuple(e+int(degree==3 and i==0)for i,e in enumerate(m));assert result.get(ex,Z)+(D//co[0][1])*c!=D*target.get(ex,Z),'changed actual marker-power weight accepted'
        # Old sufficient poles are regenerated from the freshly checked
        # raw source and target contents and every actual old weight.
        oldrec=old_fresh['records'][ri];oldtexts=[oldrec['raw_P_normalizer'],oldrec['raw_m1_normalizer']]+[r['parameter_content']for r in oldrec['used_quadric_contents']]+[c['d']for c in literal['records'][ri]['degree4_coefficients']]
        def poles(texts):
            answer=set()
            for text in texts:
                q=integer(fmpq_mpoly(text,QC));assert q;part,res=U.strip(q);constant,ff=res.factor();assert constant
                for f,e in ff:assert e>0;answer.add(str(f))
            return answer
        assert poles(oldtexts)==set(entry['old_pole_factors']);assert poles([str(D)]+qcontents)==set(entry['new_pole_factors'])
        rows=entry['spanning_minor']['rows'];assert len(rows)==n and len(set(rows))==n
        def det(A):
            if len(A)==1:return A[0][0]
            return sum(((-1)**j*A[0][j]*det([row[:j]+row[j+1:]for row in A[1:]])for j in range(len(A))),Z)
        minor=det([F[i]for i in rows]);assert str(minor)==entry['spanning_minor']['minor'];B=fmpz_mpoly(entry['kernel_frame_chart'],PC);extended=Units(list(map(str,U.atoms))+[str(B)]);assert extended.test(integer(minor))is not None
        curves={}
        for curve in[15,38]:
            C=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],PC);d=int(C.degrees()[0]);curves[curve]=PC.from_dict({(d-a,b):c for(a,b),c in C.to_dict().items()})
        expected_pairs={(h,p)for h in entry['old_pole_factors']for p in entry['new_pole_factors']};assert {(r['old_factor'],r['new_factor'])for r in entry['pairs']}==expected_pairs
        common=[]
        for pair in entry['pairs']:
            H=fmpz_mpoly(pair['old_factor'],PC);P=fmpz_mpoly(pair['new_factor'],PC)
            if pair.get('common_curve_factor'):
                assert H==P and not pair['curves'];common.append(str(H));continue
            R=resultant(H,P);assert [r['curve']for r in pair['curves']]==[15,38]
            for check in pair['curves']:
                RF=resultant(H,curves[check['curve']]);g=R.gcd(RF);assert list(map(int,g.coeffs()))==check['projection_gcd'];gg=PC.from_dict({(a,0):int(c)for a,c in enumerate(g.coeffs())if c});assert U.test(gg)==check['known_unit_test']and check['known_unit_test']is not None
        assert not common if ri==0 else sorted(list(map(int,fmpz_mpoly(p,PC).degrees()))for p in common)==[[2,1],[9,5]]
        final.append({'root':ri,'fresh_marker_power':degree,'full_new_identity_rows':len(mons),'old_quartic_identity_fresh':True,'kernel_chart':str(B),'actual_spanning_minor_rows':rows,'noncommon_old_new_pole_pairs_excluded_on_both_reflected_curves':len(entry['pairs'])-len(common),'remaining_common_pole_components':common});print('PASS_ALL_CLOSED_IDENTITY_ATLAS_ROOT',ri,'seconds',time.monotonic()-start,flush=True)
    assert [r['root']for r in final]==[0,1]
    pins=['research_inputs/first_I_marker_powers_discovery.json.gz','research_inputs/first_I_old_kernel_minors_discovery.json.gz','research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz','research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz','certificates/first_I_reflected_curve_exclusion.json','certificates/first_I_three_root_projective_uniform_ranks.json.gz','code/first_I_three_roots_unit_frames.py','code/first_I_two_marker_identity_atlas.py']
    report={'status':'FIRST_RATIO_WEIGHT_POLES_REMOVED_SECOND_RATIO_REDUCED_TO_TWO_COMMON_COMPONENTS_ON_REFLECTED_CURVES','certificate':candidate,'fresh_low_degree_marker_power_identities':final,'fresh_independent_Sylvester_controls':controls,'all_exact_resultant_count':len(resultant_cache),'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'proof_logic':['At the first two roots,the chosen kernel frame spans whenever the declared localization units and its explicit B polynomial are nonzero. This follows from the freshly recomputed nminor,not from generic column rank alone.','The accepted oldquartic P*m1 identity is freshly replayed on all variable rows. All sufficient old poles are factored from the actual source and target normalizations and weight denominators.','New explicit m1^3 andm1^2 identities are freshly recomputed from original adapted quadrics and kernel pullbacks on all10 and6 variable rows. Their sufficient poles are exactly the checked new denominator/source factors.','If neither identity is regular,an old pole H and a new pole C must vanish together. Every noncommon pair has exact tau-resultants with each reflected curve whose common k-gcd is a declared unit. Only two common components (2,1) and(9,5) remain for the second root;none remain for the first. No leading coefficient is inverted in this elimination.','Away from the explicit frame chart and,for the second root,the two common components,one identity is regular at each closed point. The old identity forces P*m1=0;the new identity forces m1=0. Thus no point with P and m1 both nonzero exists there.'],'limits':['Kernel frame chart polynomials (11,5),(17,9),the second roots common components (2,1),(9,5),and the third ratio branch still remain.','This strictly reduces weight-pole conditions but does not complete both reflected curves or AS4. Known AS count4735 remains unchanged.']}
    assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args()
    if args.generate:r=compute(archive(DISC));write_new_archive(ROOT/CERT,r)
    else:r=archive(CERT);assert compute(r['certificate'])==r,'two-root all-closed identity-atlas replay mismatch'
