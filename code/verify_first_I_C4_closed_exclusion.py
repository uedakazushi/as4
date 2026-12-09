#!/usr/bin/env python3
"""Exclude the new C4 determinant gate by the specific polynomial rank466."""
import argparse,hashlib,json,time
from flint import nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point,pencil_gates,coordinate_identities
from first_I_degree4_rank_syzygies import sources,matrix_at,MONS,MI,minor_record
from first_I_G24_cubic_chart import construct
from first_I_other_curves_rank_bound import extra_pfaffians
from first_I_unit_lift_probe import generate
from replay_first_I_single_flag_exceptions import replay

def compute(scratch):
    start=time.monotonic();generic=archive('certificates/first_I_extra_Pf_generic_membership.json.gz');assert generic['all62_rows_each_extra_exact_QQ']and generic['exact_parameter_cross_products']==124
    G,LM,reducers,P,K,U,g,chart=construct(scratch/'polynomial_chart');spec,data=sources(scratch/'raw');units=generate(scratch/'units')['S21_factors'];cases=archive('research_inputs/first_I_C4_closed_intersections.json')['records'];old=replay(scratch/'old_char0');old.pop('seconds');extra=extra_pfaffians(scratch/'raw');points=[];records=[]
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');exc=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz');base=scratch/'raw/work';model=json.loads((base/'5889_double_surface_conditional_model.json').read_text());sr=json.loads((base/'5894_double_surface_conditional_source_report.json').read_text())
    for rec in cases:
        w=rec['witness'];prime=w['prime'];k,tau=w['reflected_point']
        p=Point(k,tau,prime);points.append(p);op=Point(pow(k,-1,prime),tau,prime)
        for u in units:p.nonzero(u,'reflected_S21');op.nonzero(u,'original_S21')
        gv=[{m:int(c(k,tau))%prime for m,c in f.items()}for f in G];kv={j:{m:int(c(k,tau))%prime for m,c in f.items()}for j,f in K.items()};uv={j:int(u(k,tau))%prime for j,u in U.items()};columns=[]
        for m,(j,shift)in reducers.items():
            f=gv[j]if j<=15 else kv[j];columns.append({tuple(a+b for a,b in zip(mm,shift)):c for mm,c in f.items()})
        assert len(columns)==429
        for i,vi,j,vj in chart['four_S_sources']:
            dd={}
            for h,v,scale in[(i,vi,uv[j]),(j,vj,-uv[i])]:
                for mm,c in kv[h].items():at=list(mm);at[v]+=1;at=tuple(at);dd[at]=(dd.get(at,0)+scale*c)%prime
            columns.append(dd)
        raw=matrix_at(data,k,tau,prime,717)
        for j in range(675,708):columns.append({m:int(raw[i,j])for i,m in enumerate(MONS[4])if raw[i,j]})
        columns.extend(p.poly(text,tuple('w'+str(i)for i in range(9))).to_dict()for text in extra);assert len(columns)==468
        M=nmod_mat([[f.get(m,0)for f in columns]for m in MONS[4]],prime);zrank=nmod_mat([row[:433]for row in M.tolist()],prime).rank();oldrank=nmod_mat([row[:466]for row in M.tolist()],prime).rank();minor=minor_record(M,prime);assert minor['rank']==466,('closed augmented lower rank not466',rec['field_degree'],minor['rank'])
        Q2=nmod_mat(45,15,prime);C3=nmod_mat(165,135,prime)
        for j in range(15):
            for row in data[45*j]:
                mm=list(MONS[4][row]);mm[0]-=2;co=int(raw[row,45*j]);Q2[MI[2][tuple(mm)],j]=co
                for v in range(9):m=mm[:];m[v]+=1;C3[MI[3][tuple(m)],9*j+v]=co
        q2=minor_record(Q2,prime);q3=minor_record(C3,prime);assert q2['rank']==15 and q3['rank']==117
        co=[p.scalar(text)for text in spec['A0']['linear_coefficients']];T=[sum(int(raw[i,708+j])*co[j]for j in range(9))%prime for i in range(495)];assert nmod_mat([row+[T[i]]for i,row in enumerate(M.tolist())],prime).rank()==466
        left,dim=M.transpose().nullspace();assert dim==29;bad=next(i for i in range(495)if left[i,0]);changed=T[:];changed[bad]=(changed[bad]+1)%prime;assert nmod_mat([row+[changed[i]]for i,row in enumerate(M.tolist())],prime).rank()==467
        witness=archive(spec['archive_sources'][5]['archive']);oldD=p.nonzero(witness['common_denominator'],'C4_original_Pf_D');assert op.scalar(witness['common_denominator'])==0;literal=archive(spec['archive_sources'][7]['archive']);C=nmod_mat([[p.fraction(c,'C4_coefficient')for c in row['quartic_coefficients']]for row in literal['completed_relations']],prime);assert int(C.det())==0,'C4 gate not exercised'
        for u in model['parameter_contents']+sr['extra_parameter_contents']+[model['embedding_common_denominator']]:p.nonzero(u,'original_normalization')
        for r in old['records']:
            for u in r['used_quadric_contents']:p.nonzero(u['parameter_content'],'old_primitive_content')
        gate=pencil_gates(p,eight,geom,exc,projective=True)
        records.append({'original_curve':rec['curve'],'field_degree':rec['field_degree'],'prime':prime,'reflected_point':[k,tau],
                        'polynomial_augmented468_frame_minor':minor,'original_Q2_minor':q2,'original_Q3_minor':q3,'old_C4_determinant_zero':True,'original_Pf_D_unit':oldD,'reflected_Pf_D_zero':True,'polynomial433_frame_rank':zrank,'old_frame_plus33_rank':oldrank,'actual_PA0_augmented_rank466':True,'actual_PA0_plus_one_rank467':{'row':bad,'rejected':True},'single_A0_pencil':gate})
        print('PASS_C4_DETERMINANT_CLOSED_FIELD',rec['field_degree'],'point',k,tau,'minor',minor['determinant_modp'],'seconds',time.monotonic()-start,flush=True)
    assert sum(r['field_degree']for r in records)==1002
    rows=json.loads((base/'5900_conditional_parameter_module.json').read_text())['targets'];coord=coordinate_identities(model,rows,eight,geom,points);pins=['certificates/first_I_extra_Pf_generic_membership.json.gz','research_inputs/first_I_C4_closed_intersections.json','research_inputs/first_I_quartic_frame_determinant.json','research/proofs/FIRST_I_G24_REGULAR_CUBIC_FRAME.tex']
    return {'status':'ALL1002_C4_DETERMINANT_CLOSED_COEFFICIENT_PAIRS_NON_AS','records':records,'exact_polynomial_cubic_chart':chart,'fresh_old_all65_char0_rows':old,'fresh_original_coordinates_and_G6':coord,
            'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
            'proof_logic':['Generic all124 quotient identities prove only two extra-Pf containments. With the existing generic PA0 containment,the specific polynomial matrixZprime433,old33,extra2,PA0 has rank<=466. All467 minors vanish as polynomial identities.','At each closed field,a nonzero466 minor of the468-column matrix extends PA0 membership even though the old four-quartic coefficient matrixC is singular.','Uniform cubic upper117 plus nonzero117 lower minors extends polynomialP,K and rawquadratic membership. All frame columns belong to the original necessary degree4 ideal.','The old P localization then gives A0. Retained all-closed pencil/G6 recognition and actual generator reflection exclude AS regularity for every embedding and both Nakayama signs.'],
            'limits':['No whole-Q4 upper433 asserted.','Generic cubic/four-identity and residual dependencies keep their independent audit statuses.','Other rank/pencil residuals and full AS4 coverage remain open.']}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();scratch=ROOT/'work/first_I_C4_closed_exclusion';r=compute(scratch);path=ROOT/'certificates/first_I_C4_closed_exclusion.json'
    if a.generate:assert not path.exists(),'do not overwrite fixed evidence';path.write_text(json.dumps(r,indent=2)+'\n')
    else:assert r==archive(str(path.relative_to(ROOT))),'C4 closed exclusion replay mismatch'
    (scratch/'report.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],flush=True)
