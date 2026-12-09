#!/usr/bin/env python3
"""Specific generic residual membership extends via a REGULAR433-column frame.

No uniform upper bound433 on the entire Q4 matrix is used. Accepted written
dependencies are the generic residual division and four literal identities.
Finite-field calculations prove units/nonzero minors, never upper bounds.
"""
import argparse,hashlib,json,time
from flint import nmod_mat,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive,Point,pencil_gates,coordinate_identities
from first_I_degree4_rank_syzygies import sources,matrix_at,MONS,MI,minor_record
from first_I_unit_lift_probe import generate
from first_I_quadratic_scalar_norms import WITNESSES
from replay_first_I_single_flag_exceptions import replay

SPEC='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json'

def compute(scratch,additional_cases=()):
    start=time.monotonic();spec,data=sources(scratch/'raw');r=archive(spec['archive_sources'][4]['archive']);literal=archive(spec['archive_sources'][7]['archive']);witness=archive(spec['archive_sources'][5]['archive'])
    priority=r['variable_priority'];key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)))
    LM=[max((tuple(m)for m,s in f),key=key)for f in r['generators']]
    reducers={}
    for j,lm in enumerate(LM[:37]):
        for m in MONS[4]:
            if m not in reducers and all(a<=b for a,b in zip(lm,m)):reducers[m]=j,tuple(b-a for a,b in zip(lm,m))
    assert len(reducers)==429 and len(set(LM[37:]))==4 and not any(m in reducers for m in LM[37:])
    assert len(literal['completed_relations'])==4
    generic=Point(8,9,1009);C=[[generic.fraction(c,'generic_C')for c in q['quartic_coefficients']]for q in literal['completed_relations']]
    assert int(nmod_mat(C,1009).det())==674
    cases=[]
    for q in archive('research_inputs/first_I_G7_scalar_pole_intersections.json')['records']:
        g=next(h['polynomial']for h in q['factors']if h['degree']>1);cases.append(('G7',q['original_curve'],g,q['witness']))
    for q in archive('research_inputs/first_I_quadratic_scalar_pole_norms.json'):
        pole,curve=q['pole'],q['original_curve'];prime,k,t=WITNESSES[pole,curve];g=next(h['polynomial']for h in q['factors']if h['degree']>3)
        cases.append((pole,curve,g,{'prime':prime,'reflected_point':[k,t]}))
    cases.extend(additional_cases)
    units=generate(scratch/'units')['S21_factors'];eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');exc=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    old=replay(scratch/'old_char0');old.pop('seconds');out=[];points=[]
    for pole,curve,g,at in cases:
        p=Point(*at['reflected_point'],at['prime']);P=p.p;assert int(fmpz_poly(g)(p.k))%P==0;points.append(p)
        op=Point(pow(p.k,-1,P),p.tau,P)
        for u in units:p.nonzero(u,'reflected_S21');op.nonzero(u,'original_S21')
        G=[]
        for j,f in enumerate(r['generators'][:37]):
            dd={tuple(m):p.scalar(s)for m,s in f};lc=p.nonzero(dict((tuple(m),s)for m,s in f)[LM[j]],'first37_leading'+str(j));il=pow(lc,-1,P)
            G.append({m:c*il%P for m,c in dd.items()if c})
        columns=[]
        for m in sorted(reducers,key=key,reverse=True):
            j,shift=reducers[m];columns.append({tuple(a+b for a,b in zip(mm,shift)):c for mm,c in G[j].items()})
        lower_dens=0
        for relation in literal['completed_relations']:
            dd={}
            for j,shift,c in relation['lower_generator_coefficients']:
                assert 0<=j<37 and sum(shift)+sum(LM[j])==4;co=p.fraction(c,'actual_lower_denominator');lower_dens+=1
                for mm,v in G[j].items():
                    m=tuple(a+b for a,b in zip(mm,shift));dd[m]=(dd.get(m,0)+co*v)%P
            columns.append({m:c for m,c in dd.items()if c})
        assert len(columns)==433
        Z=nmod_mat([[dd.get(m,0)for dd in columns]for m in MONS[4]],P);minor=minor_record(Z,P);assert minor['rank']==433
        raw=matrix_at(data,p.k,p.tau,P,717);Q2=nmod_mat(45,15,P);C3=nmod_mat(165,135,P)
        for j in range(15):
            for row in data[45*j]:
                mm=list(MONS[4][row]);mm[0]-=2;co=int(raw[row,45*j]);Q2[MI[2][tuple(mm)],j]=co
                for v in range(9):m=mm[:];m[v]+=1;C3[MI[3][tuple(m)],9*j+v]=co
        q2=minor_record(Q2,P);q3=minor_record(C3,P);assert q2['rank']==15 and q3['rank']==117
        D=p.nonzero(witness['common_denominator'],'original_Pf_witness_D')
        co=[p.scalar(s)for s in spec['A0']['linear_coefficients']];T=[sum(int(raw[i,708+j])*co[j]for j in range(9))%P for i in range(495)]
        ns=[p.scalar(s)for s in witness['cleared_Pf_numerators_for_PA0']];ids=witness['original_Pf_source_indices'];assert len(ids)==len(ns)==33 and set(ids)==set(range(675,708))
        V=[(D*T[i]-sum(n*int(raw[i,j])for n,j in zip(ns,ids)))%P for i in range(495)]
        assert nmod_mat([row+[V[i]]for i,row in enumerate(Z.tolist())],P).rank()==433
        L,dim=Z.transpose().nullspace();assert dim==62;bad=next(i for i in range(495)if L[i,0]);changed=V[:];changed[bad]=(changed[bad]+1)%P
        assert nmod_mat([row+[changed[i]]for i,row in enumerate(Z.tolist())],P).rank()==434
        base=scratch/'raw/work';model=json.loads((base/'5889_double_surface_conditional_model.json').read_text());sr=json.loads((base/'5894_double_surface_conditional_source_report.json').read_text())
        for u in model['parameter_contents']+sr['extra_parameter_contents']+[model['embedding_common_denominator']]:p.nonzero(u,'original_normalization')
        for rec in old['records']:
            for u in rec['used_quadric_contents']:p.nonzero(u['parameter_content'],'old_primitive_content')
        gate=pencil_gates(p,eight,geom,exc,projective=True)
        out.append({'pole':pole,'original_curve':curve,'field_degree':len(g)-1,'prime':P,'reflected_point':[p.k,p.tau],
                    'regular_frame_minor':minor,'original_Q2_minor':q2,'original_Q3_minor':q3,
                    'actual_lower_denominators_nonzero':lower_dens,'original_Pf_D':D,
                    'actual_V_point_augmented_rank433':True,'actual_V_plus_one_augmented_rank434':{'row':bad,'rejected':True},'single_A0_pencil':gate})
        print('PASS_REGULAR_FRAME_SPECIFIC_RESIDUAL',pole,curve,'degree',len(g)-1,'seconds',time.monotonic()-start,flush=True)
    total=430+sum(len(g)-1 for pole,curve,g,at in additional_cases)
    assert sum(q['field_degree']for q in out)==total
    rows=json.loads((scratch/'raw/work/5900_conditional_parameter_module.json').read_text())['targets'];coord=coordinate_identities(model,rows,eight,geom,points)
    pins=[SPEC,'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_GENERIC_ORIGINAL_EXCLUSION.tex',
          'research_inputs/first_I_G7_scalar_pole_intersections.json','research_inputs/first_I_quadratic_scalar_pole_norms.json']+[spec['archive_sources'][i]['archive']for i in [4,5,7]]
    if additional_cases:pins.append('research_inputs/first_I_G18_scalar_pole_intersections.json')
    result={'status':f'ALL{total}_QUARTIC_POLE_CLOSED_COEFFICIENT_PAIRS_NON_AS_BY_REGULAR_SPECIFIC_RESIDUAL_FRAME',
            'selected_triangular_columns':429,'regular_lower_combination_columns':4,'generic_C_determinant_mod1009':674,
            'records':out,'fresh_old_all65_char0_rows':old,'fresh_original_coordinates_and_G6':coord,
            'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
            'accepted_written_dependencies':['The generic residual division uses only the429 chosen first37 multiples and4 unshifted quartics.','Four all495-row identities identify the regular lower combinations with C times the monic quartics; det(C) is generically nonzero.','The cubic truncated Buchberger proof identifies first37 generators with the original Q ideal through degree3.','The post-A0 closed fixed-G6 exclusion retains its written proof and audit status.'],
            'new_argument':'Specific generic residual V belongs to the433-column regular frame. Polynomial minors give rank[frame,V]<=433 throughout its regular locus. Each recorded field has a nonzero433 minor and unit original Pf witness D, hence PA0 belongs to the original Q+Pf ideal there. This is NOT a uniform upper bound on the entire Q4 matrix.',
            'limits':['No new native43804 coefficient certificate is adopted here.','Generic dependencies retain their independent audit status; no fresh generic residual all495 char0 rerun is asserted.','Counts coefficient pairs, not AS isomorphism classes; full AS4 classification is open.']}
    return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();scratch=ROOT/'work/first_I_regular_quartic_frame';result=compute(scratch);path=ROOT/'certificates/first_I_regular_quartic_frame.json'
    if args.generate:assert not path.exists(),'do not overwrite fixed evidence';path.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==archive(str(path.relative_to(ROOT))),'regular specific-residual frame evidence mismatch'
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],flush=True)
