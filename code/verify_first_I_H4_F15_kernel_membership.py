#!/usr/bin/env python3
"""Fresh polynomial source bindings and all70 independent integer NF rows."""
import argparse,hashlib,json,math,time
from flint import fmpq,fmpz,fmpq_poly,fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_pencil_boundary_field import SOURCE
from first_I_H4_primitive_field_input import prepare
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_H4_F15_kernel_membership.json.gz'

def source_bindings():
    inp=archive('research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz');profile=inp['normalized_source_profile'];geom=archive(SOURCE);pc=fmpq_mpoly_ctx.get(('k','tau'));uc=fmpq_mpoly_ctx.get(('k','tau','u'));H=fmpq_mpoly(profile['H4'],pc);k,t=pc.gens();un=2-8*k;ud=k*((k+1)*t-8*k-4);N=[[fmpq_mpoly(s,pc)for s in row]for row in profile['kernel_coefficients']]
    for row in geom['matrix_E6x8']:
        E=[]
        for s in row:
            dd=fmpq_mpoly(s,uc).to_dict();E.append(pc.from_dict({e[:2]:c for e,c in dd.items()if e[2]==0})*ud+pc.from_dict({e[:2]:c for e,c in dd.items()if e[2]==1})*un)
        for h in range(5):value=sum((E[i]*N[i][h]for i in range(8)),pc.constant(0));q,r=divmod(value,H);assert not r and q*H==value
    rec=next(r for r in archive('research_inputs/first_I_pencil_gate_intersections.json')['records']if r['gate']=='H4'and r['curve']==15);p=Point(*rec['witness']['reflected_point'],rec['witness']['prime']);assert nmod_mat([[p.scalar(s)for s in row]for row in profile['kernel_coefficients']],p.p).rank()==5
    root=p.univariate('k*((k+1)*tau-8*k-4)*u+8*k-2');u=-int(root[0])*pow(int(root[1]),-1,p.p)%p.p;assert nmod_mat([[int(p.univariate(s)(u))for s in row]for row in geom['matrix_E6x8']],p.p).rank()==3
    ad=fmpq_mpoly_ctx.get(('m0','m1')+tuple('s'+str(i)for i in range(6))+('k','tau'));wc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(5))+('k','tau'));v=wc.gens()[:5];wk,wt=wc.gens()[-2:]
    def embed(q):return wc.from_dict({(0,)*5+e:c for e,c in q.to_dict().items()})
    images=[sum((embed(c)*x for c,x in zip(row,v)),wc.constant(0))for row in N]
    def normalized(r):return wc.from_dict({tuple(m)+tuple(e):c for m,s in r['coefficients']for e,c in fmpq_mpoly(s,pc).to_dict().items()})
    for r in profile['quadrics']:
        raw=fmpq_mpoly(geom['adapted_quadrics'][int(r['label'][1:])],ad).compose(*(images+[wk,wt]));assert raw==embed(fmpq_mpoly(r['parameter_content'],pc))*normalized(r);p.nonzero(r['parameter_content'],'H4_used_primitive_quadric')
    raw=fmpq_mpoly(geom['adapted_P'],ad).compose(*(images+[wk,wt]))*images[1];r=profile['target'];expected=embed(fmpq_mpoly(r['parameter_content'],pc))*normalized(r);assert raw==expected and raw;assert raw+v[0]**4!=expected;p.nonzero(r['parameter_content'],'H4_target_content')
    return {'all30_original_kernel_components_exact_mod_H4':True,'all7_raw_quadric_normalizations_exact':True,'raw_P_times_m1_normalization_exact':True,'actual_changed_raw_target_rejected':True,'kernel_rank_at_field_witness':5}

def weights_from_native():
    base=ROOT/'work/first_I_H4_primitive_field_F15';meta=json.loads((base/'native_input.json').read_text());status=json.loads((base/'native/native_status.json').read_text());assert status['status']=='EXACT_ORIGINAL_FIELD_ALL_ROWS'and status['rows']==70;values=[]
    for j,line in enumerate((base/'native/coordinates.tsv').read_text().splitlines()):i,s=line.split('\t');assert int(i)==j;values.append(str(fmpq(s)))
    assert len(values)==59*59
    return {'selected_sources':meta['selected_sources'],'weights':[values[i*59:(i+1)*59]for i in range(59)],'input_source_sha256':meta['source_input_sha256'],'native_digits':status['digits'],'native_rows':70}

def compute(candidate):
    start=time.monotonic();bindings=source_bindings();scratch=ROOT/'work/first_I_H4_F15_kernel_independent_verify';data=prepare(15,scratch,export_native=False,write_full=False);raw=(json.dumps(data)+'\n').encode();assert hashlib.sha256(raw).hexdigest()==candidate['input_source_sha256'],'fresh original/pseudo input changed';g=fmpz_poly(data['field_polynomial']);Z=fmpz_poly([]);cols=candidate['selected_sources'];W=[fmpq_poly(list(map(fmpq,row)))for row in candidate['weights']];assert len(cols)==len(W)==59;D=fmpz(1)
    for w in W:D=D.lcm(w.denom())
    assert D and D.bit_length()<=200000;IW=[fmpz_poly(w.numer())*(D//w.denom())for w in W];result=[Z for i in range(70)]
    for source,w in zip(cols,IW):
        for i,coeff in data['sources'][source].items():result[int(i)]+=fmpz_poly(coeff)*w
    for i,coeff in data['target'].items():result[int(i)]-=fmpz_poly(coeff)*D
    for i,r in enumerate(result):q,rem=divmod(r,g);assert not rem and q*g==r,('independent failed field row',i)
    outside=69;q,rem=divmod(result[outside]-D,g);assert rem,'changed unselected row not rejected';assert time.monotonic()-start<600
    pins=['research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz','research_inputs/first_I_pencil_gate_intersections.json',SOURCE]
    report={'status':'H4_F15_FIVE_KERNEL_P_TIMES_M1_POSITIVE_MEMBERSHIP_ALL70_ROWS','certificate':candidate,'fresh_polynomial_source_bindings':bindings,'fresh_integer_field_all70_rows':True,'actual_changed_unselected_target_row_rejected':outside,'integer_common_denominator_bits':int(D.bit_length()),'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},'proof_logic':['The polynomial5-column frame spans the rank3 pencil kernel on the H4 field by30 exact kernel identities and a nonzero5-column minor.','All raw Q and P*m1 pullbacks are checked before content normalization;used contents are field units.','Pseudo-reduction multiplies each polynomial by a unit power of the H4 tau-leading coefficient. Homogenizing by the unitB^2 and rational constants gives the native integer columns.','Every one of70 original integer field equations is independently multiplied and divided by the original nonmonic g. Hence rawP*m1 belongs to the original restricted Q ideal.'],'limits':['This proves the field59 kernel lemma only. Full A0/ratio/G6 exclusion and the field154 case remain separate obligations.']};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args()
    if a.generate:assert not(ROOT/CERT).exists(),'do not replace fixed certificate';r=compute(weights_from_native());write_new_archive(ROOT/CERT,r)
    else:old=archive(CERT);r=compute(old['certificate']);assert r==old,'H4 F15 fresh source membership replay mismatch'
