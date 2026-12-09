#!/usr/bin/env python3
"""Fresh original-source proof of the two-step H4 marker exclusion."""
import argparse,hashlib,itertools,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_pencil_boundary_field import SOURCE
from verify_first_I_H4_F15_kernel_membership import source_bindings
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_H4_two_step_marker.json.gz'

def compute(candidate):
    start=time.monotonic();fresh=source_bindings();profile=archive('research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz')['normalized_source_profile'];geom=archive(SOURCE);a=candidate['linear_source_certificate'];b=candidate['three_kernel_certificate'];pc=fmpq_mpoly_ctx.get(('k','tau'));H=fmpq_mpoly(profile['H4'],pc);wc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(5))+('k','tau'));v=wc.gens()[:5];wk,wt=wc.gens()[-2:]
    def embed(c):return wc.from_dict({(0,)*5+e:x for e,x in c.to_dict().items()})
    def groups(f,n):
        dd={}
        for e,c in f.to_dict().items():dd.setdefault(e[:n],{})[e[n:]]=c
        return {m:pc.from_dict(d)for m,d in dd.items()}
    marker=[fmpq_mpoly(s,pc)for s in profile['kernel_coefficients'][1]];common=pc.constant(0)
    for c in marker:common=common.gcd(c)
    constants=[c//common for c in marker];assert str(common)==a['marker_common_factor']and list(map(str,constants))==a['marker_constants']and all(c.total_degree()==0 for c in constants)
    images=list(v);images[0]=v[0]-sum((embed(c//constants[0])*v[j]for j,c in enumerate(constants)if j),wc.constant(0));assert list(map(str,images))==a['old_v_images'];assert sum((embed(c)*x for c,x in zip(marker,images)),wc.constant(0))==embed(common*constants[0])*v[0]
    Q=[]
    for r in profile['quadrics']:q=wc.from_dict({tuple(m)+tuple(e):c for m,s in r['coefficients']for e,c in fmpq_mpoly(s,pc).to_dict().items()});Q.append(q.compose(*(images+[wk,wt])))
    assert list(map(str,Q))==a['transformed_primitive_quadrics'];ell=[[fmpq_mpoly(s,pc)for s in row]for row in a['new_linears']]
    for row,proof in zip(ell,a['positive_relations']):
        weights=[fmpq_mpoly(s,pc)for s in proof['original_Q_weights']];g=fmpq_mpoly(proof['linear_content'],pc);full=sum((embed(w)*q for w,q in zip(weights,Q)),wc.constant(0))-v[0]*embed(g)*sum((embed(c)*x for c,x in zip(row,v)),wc.constant(0));assert all(not(c%H)for c in groups(full,5).values())
        changed=full-v[0]**2*embed(g);assert any(c%H for c in groups(changed,5).values()),'changed new linear not rejected'
    delta=ell[0][1]*ell[1][2]-ell[0][2]*ell[1][1];F=[[pc.constant(0)for h in range(3)]for j in range(5)];free=[0,3,4]
    for h,j in enumerate(free):F[j][h]=delta;F[1][h]=-(ell[0][j]*ell[1][2]-ell[0][2]*ell[1][j]);F[2][h]=-(ell[0][1]*ell[1][j]-ell[0][j]*ell[1][1])
    for h in range(3):
        g=pc.constant(0)
        for j in range(5):F[j][h]%=H;g=g.gcd(F[j][h])
        assert str(g)==b['kernel_column_contents'][h]and g
        for j in range(5):F[j][h]//=g
    assert [[str(c)for c in row]for row in F]==b['new_three_kernel_coefficients']
    for row in ell:
        for h in range(3):assert not(sum((c*F[j][h]for j,c in enumerate(row)),pc.constant(0))%H)
    zc=fmpq_mpoly_ctx.get(('z0','z1','z2','k','tau'));z=zc.gens()[:3];zk,zt=zc.gens()[-2:]
    def zembed(c):return zc.from_dict({(0,)*3+e:x for e,x in c.to_dict().items()})
    Fimages=[sum((zembed(c)*x for c,x in zip(row,z)),zc.constant(0))for row in F];quotients=[[fmpq_mpoly(s,pc)for s in row]for row in b['seven_linear_quotients']]
    for q,row in zip(Q,quotients):
        raw=q.compose(*(Fimages+[zk,zt]));expected=z[0]*sum((zembed(c)*x for c,x in zip(row,z)),zc.constant(0));assert all(not(c%H)for c in groups(raw-expected,3).values());assert any(c%H for c in groups(raw-expected-z[0]*z[1],3).values())
    records=[];cases=[r for r in archive('research_inputs/first_I_pencil_gate_intersections.json')['records']if r['gate']=='H4']
    for rec in cases:
        p=Point(*rec['witness']['reflected_point'],rec['witness']['prime']);p.nonzero(str(common*constants[0]),'old_marker_parameter_scale');p.nonzero(str(delta),'new_two_linear_minor');p.nonzero(str(F[0][0]),'new_marker_scale');assert not F[0][1]and not F[0][2]
        for r in profile['quadrics']:p.nonzero(r['parameter_content'],'original_primitive_quadric_content')
        for proof in a['positive_relations']:p.nonzero(proof['linear_content'],'positive_linear_relation_content')
        for c in b['kernel_column_contents']:p.nonzero(c,'new_kernel_column_content')
        assert nmod_mat([[p.scalar(s)for s in row]for row in profile['kernel_coefficients']],p.p).rank()==5
        root=p.univariate('k*((k+1)*tau-8*k-4)*u+8*k-2');u=-int(root[0])*pow(int(root[1]),-1,p.p)%p.p;assert nmod_mat([[int(p.univariate(s)(u))for s in row]for row in geom['matrix_E6x8']],p.p).rank()==3
        assert nmod_mat([[p.scalar(str(c))for c in row]for row in F],p.p).rank()==3;rows=b['rank3_unit_witnesses'][[r['curve']for r in cases].index(rec['curve'])]['minor_rows'];det=int(nmod_mat([[p.scalar(str(c))for c in quotients[i]]for i in rows],p.p).det());assert det
        records.append({'curve':rec['curve'],'field_degree':rec['field_degree'],'witness':rec['witness'],'old_pencil_rank':3,'old_kernel_rank':5,'new_kernel_rank':3,'linear_quotient_minor_rows':rows,'linear_quotient_minor_value':det,'new_marker_scale':p.scalar(str(F[0][0]))})
    assert sorted(r['field_degree']for r in records)==[59,154]and time.monotonic()-start<600
    pins=['research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz','research_inputs/first_I_pencil_gate_intersections.json',SOURCE]
    report={'status':'BOTH_H4_FIVE_KERNELS_HAVE_NO_ORIGINAL_QUADRIC_SOLUTION_WITH_M1_NONZERO','certificate':candidate,'fresh_original_source_bindings':fresh,'two_original_positive_quadric_marker_linear_relations_exact':True,'all6_new_kernel_components_exact_mod_H4':True,'all7_original_quadric_new_marker_factor_identities_exact':True,'actual_new_linear_and_quotient_changes_rejected':True,'records':records,'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},'proof_logic':['The original five-column kernel spans the entire rank3 pencil kernel in both fields. A constant change aligns m1 with a unit multiple of v0.','Two positive combinations of the original restricted quadrics equal v0 times a unit times a new linear,modulo H4. Thus on the marker-nonzero patch both linears vanish.','A Cramer three-column frame spans their common kernel,with v0 a unit multiple of z0. Every original restricted quadric has the factor z0 exactly modulo H4.','The seven linear quotients have a nonzero3minor in each irreducible number field. On z0 nonzero they force all three variables zero,a contradiction. Finite ranks supply only nonzero minors;all zero identities are proved over QQ[k,tau].'],'limits':['Original A0 and the other ratio roots must be combined separately before full AS exclusion.','No global AS4 completion or unbounded computation is claimed.']};scratch=ROOT/'work/first_I_H4_two_step_marker_verify';scratch.mkdir(parents=True,exist_ok=True);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args()
    if args.generate:
        candidate={'linear_source_certificate':json.loads((ROOT/'work/first_I_H4_marker_linear_relations/discovery.json').read_text()),'three_kernel_certificate':json.loads((ROOT/'work/first_I_H4_three_kernel_marker/discovery.json').read_text())};r=compute(candidate);write_new_archive(ROOT/CERT,r)
    else:r=archive(CERT);assert compute(r['certificate'])==r,'H4 two-step marker replay mismatch'
