#!/usr/bin/env python3
"""G24 uses polynomial cubic regularization before the433-column frame.

Cubic rank upper117 is the accepted written dependency. No finite-field
upper433 on all Q4 and no closed inversion of the old cubic leads is used.
"""
import argparse,hashlib,json,time
from flint import nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point,pencil_gates,coordinate_identities
from first_I_degree4_rank_syzygies import sources,matrix_at,MONS,MI,minor_record
from first_I_G24_cubic_chart import construct
from first_I_unit_lift_probe import generate
from replay_first_I_single_flag_exceptions import replay

def compute(scratch):
    start=time.monotonic();G,LM,reducers,P,K,U,g,chart=construct(scratch/'polynomial_chart');spec,data=sources(scratch/'raw');witness=archive(spec['archive_sources'][5]['archive']);cases=archive('research_inputs/first_I_G24_scalar_pole_intersections.json')['records'];units=generate(scratch/'units')['S21_factors']
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');exc=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz');old=replay(scratch/'old_char0');old.pop('seconds');out=[];points=[]
    for rec in cases:
        p=Point(*rec['witness']['reflected_point'],rec['witness']['prime']);points.append(p);prime=p.p;curve=rec['original_curve'];degree=next(f['degree']for f in rec['factors']if f['degree']>1);assert degree=={15:227,38:563}[curve]
        op=Point(pow(p.k,-1,prime),p.tau,prime)
        for u in units:p.nonzero(u,'reflected_S21');op.nonzero(u,'original_S21')
        assert int(g(p.k,p.tau))%prime;uv={j:int(u(p.k,p.tau))%prime for j,u in U.items()};assert all(uv.values())
        gv=[{m:int(c(p.k,p.tau))%prime for m,c in f.items()}for f in G];kv={j:{m:int(c(p.k,p.tau))%prime for m,c in f.items()}for j,f in K.items()};columns=[];old_columns=[]
        for m,(j,shift)in reducers.items():
            f=gv[j]if j<15 or j==15 else kv[j]
            columns.append({tuple(a+b for a,b in zip(mm,shift)):c for mm,c in f.items()})
            old_columns.append({tuple(a+b for a,b in zip(mm,shift)):c for mm,c in gv[j].items()})
        assert len(columns)==429
        for i,vi,j,vj in chart['four_S_sources']:
            dd={}
            for h,v,scale in [(i,vi,uv[j]),(j,vj,-uv[i])]:
                for mm,c in kv[h].items():
                    at=list(mm);at[v]+=1;at=tuple(at);dd[at]=(dd.get(at,0)+scale*c)%prime
            columns.append(dd)
        Z=nmod_mat([[f.get(m,0)for f in columns]for m in MONS[4]],prime);minor=minor_record(Z,prime);assert minor['rank']==433
        oldrank=nmod_mat([[f.get(m,0)for f in old_columns]for m in MONS[4]],prime).rank();assert oldrank==364
        assert not gv[15][LM[15]],'old monic cubic pole not exercised'
        raw=matrix_at(data,p.k,p.tau,prime,717);Q2=nmod_mat(45,15,prime);C3=nmod_mat(165,135,prime)
        for j in range(15):
            for row in data[45*j]:
                mm=list(MONS[4][row]);mm[0]-=2;co=int(raw[row,45*j]);Q2[MI[2][tuple(mm)],j]=co
                for v in range(9):m=mm[:];m[v]+=1;C3[MI[3][tuple(m)],9*j+v]=co
        q2=minor_record(Q2,prime);q3=minor_record(C3,prime);assert q2['rank']==15 and q3['rank']==117
        D=p.nonzero(witness['common_denominator'],'original_Pf_D');co=[p.scalar(s)for s in spec['A0']['linear_coefficients']];T=[sum(int(raw[i,708+j])*co[j]for j in range(9))%prime for i in range(495)];ns=[p.scalar(s)for s in witness['cleared_Pf_numerators_for_PA0']];ids=witness['original_Pf_source_indices'];assert len(ids)==len(ns)==33 and set(ids)==set(range(675,708));V=[(D*T[i]-sum(n*int(raw[i,j])for n,j in zip(ns,ids)))%prime for i in range(495)]
        assert nmod_mat([row+[V[i]]for i,row in enumerate(Z.tolist())],prime).rank()==433
        L,dim=Z.transpose().nullspace();assert dim==62;bad=next(i for i in range(495)if L[i,0]);changed=V[:];changed[bad]=(changed[bad]+1)%prime;assert nmod_mat([row+[changed[i]]for i,row in enumerate(Z.tolist())],prime).rank()==434
        base=scratch/'raw/work';model=json.loads((base/'5889_double_surface_conditional_model.json').read_text());sr=json.loads((base/'5894_double_surface_conditional_source_report.json').read_text())
        for u in model['parameter_contents']+sr['extra_parameter_contents']+[model['embedding_common_denominator']]:p.nonzero(u,'original_normalization')
        for r in old['records']:
            for u in r['used_quadric_contents']:p.nonzero(u['parameter_content'],'old_primitive_content')
        gate=pencil_gates(p,eight,geom,exc,projective=True)
        out.append({'original_curve':curve,'field_degree':degree,'prime':prime,'reflected_point':[p.k,p.tau],
                    'new_polynomial_frame_minor':minor,'original_Q2_minor':q2,'original_Q3_minor':q3,'old_cleared429_frame_rank364':oldrank,
                    'old_G15_leading_zero':True,'new_g_unit':int(g(p.k,p.tau))%prime,'new_u_units':{str(j):v for j,v in uv.items()},'original_Pf_D':D,
                    'actual_original_V_augmented_rank433':True,'actual_V_plus_one_rank434':{'row':bad,'rejected':True},'single_A0_pencil':gate})
        print('PASS_G24_NEW_REGULAR_CUBIC_FRAME',curve,'all',degree,'NON_AS','seconds',time.monotonic()-start,flush=True)
    assert sum(r['field_degree']for r in out)==790
    rows=json.loads((scratch/'raw/work/5900_conditional_parameter_module.json').read_text())['targets'];coord=coordinate_identities(model,rows,eight,geom,points)
    pins=['research_inputs/first_I_G24_scalar_pole_intersections.json','research_inputs/first_I_A0_scalar_factors.json',
          'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_GENERIC_ORIGINAL_EXCLUSION.tex']+[spec['archive_sources'][i]['archive']for i in [4,5,7]]
    return {'status':'ALL790_G24_CLOSED_COEFFICIENT_PAIRS_NON_AS_BY_POLYNOMIAL_CUBIC_REGULARIZATION',
            'exact_parameter_cubic_chart':chart,'records':out,'fresh_old_all65_char0_rows':old,'fresh_original_coordinates_and_G6':coord,
            'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
            'new_proof_steps':['Uniform original cubic rank upper117 plus a nonzero117 minor extends EVERY polynomial generic cubic member to each target field. This applies to P and all exact K_j.','For each selected cubic-variable group G15 is present. Replacing its monic generators by P,K_j preserves the generic selected429 span.','Literal B_l minus its S source uses only selected429 columns. Replacing S(i,j) by u_j*w_a*K_i-u_i*w_b*K_j changes it only by a nonzero generic scalar and selected P*w columns.','Hence the generic residual belongs to the NEW433 polynomial frame. Its nonzero433 minor extends this specific membership, and its columns belong to the original Q4 by the cubic lemma. OriginalD is a unit, giving A0 and the retained closed G6 exclusion.'],
            'limits':['No uniform Q4 rank433 asserted.','Generic cubic/residual/four literal identity dependencies retain independent audit statuses.','Other rank/pencil/Pf proof poles and full AS4 classification remain open.']}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();scratch=ROOT/'work/first_I_G24_regular_cubic_frame';result=compute(scratch);path=ROOT/'certificates/first_I_G24_regular_cubic_frame.json'
    if a.generate:assert not path.exists(),'do not overwrite fixed evidence';path.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==archive(str(path.relative_to(ROOT))),'G24 cubic regularization replay mismatch'
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],flush=True)
