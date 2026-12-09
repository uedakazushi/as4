#!/usr/bin/env python3
"""Fresh actual-source and all10-row replay of the L21 replacement identity."""
import argparse,hashlib,itertools,json,time
from flint import fmpz_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_L21_second_kernel_positive_cubic import build,A,B
from first_I_tau24_A0_probe import Z,ONE
from fixed_certificate_archive import write_new_archive

DISC='research_inputs/first_I_L21_second_kernel_positive_cubic.json.gz'
CERT='certificates/first_I_L21_second_kernel_positive_cubic.json.gz'


def compute():
    start=time.monotonic();frozen=archive(DISC)
    for path,digest in frozen['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest
    geom,frame,colscales,Q,qscales,P,pscale=build()
    def encode(q):return [[list(m),list(map(int,c.coeffs()))]for m,c in sorted(q.items())]
    assert [[list(map(int,c.coeffs()))for c in row]for row in frame]==frozen['kernel_columns']and colscales==frozen['kernel_column_scalings']
    assert qscales==frozen['quadric_scalings']and[encode(q)for q in Q]==frozen['primitive_quadrics']and encode(P)==frozen['raw_target_P']and pscale==frozen['target_scaling']
    point=frozen['point_minor_selection'];k,prime=point['k'],point['prime'];assert int(B(k))%prime and(int(A(k))-point['tau']*int(B(k)))%prime==0
    mons=[tuple(ix.count(j)for j in range(3))for ix in itertools.combinations_with_replacement(range(3),3)];columns=[]
    for i,j in frozen['selected_positive_source_labels']:
        assert 0<=i<15 and 0<=j<3 and Q[i];columns.append({tuple(a+int(h==j)for h,a in enumerate(m)):c for m,c in Q[i].items()})
    assert len(columns)==9
    D=fmpz_poly(frozen['identity_denominator']);Y=list(map(fmpz_poly,frozen['positive_integer_weights']));assert D and len(Y)==9
    for m in mons:assert D*P.get(m,Z)==sum((y*q.get(m,Z)for y,q in zip(Y,columns)),Z),'all10 exact integer cubic source identities'
    rows=point['rows'];assert len(rows)==9
    delta=int(nmod_mat([[int(q.get(mons[i],Z)(k))%prime for q in columns]for i in rows],prime).det());assert delta
    nr=point['kernel_minor_rows'];assert len(nr)==3
    def determinant(M):
        if not M:return ONE
        return sum(((-1)**j*M[0][j]*determinant([r[:j]+r[j+1:]for r in M[1:]])for j in range(len(M))),Z)
    frame_minor=determinant([frame[i]for i in nr]);assert frame_minor and int(frame_minor(k))%prime
    controls=[{'role':'new_positive_P_denominator','polynomial':list(map(int,D.coeffs()))},
        {'role':'actual_primitive_second_kernel_minor','polynomial':list(map(int,frame_minor.coeffs()))}]
    for i in sorted({i for i,j in frozen['selected_positive_source_labels']}):
        g=fmpz_poly(qscales[i]['content']);assert g;controls.append({'role':'used_actual_quadric_content_'+str(i),'polynomial':list(map(int,g.coeffs()))})
    result={'status':'L21_SECOND_ROOT_ACTUAL_P_POSITIVE_CUBIC_WITH_EXPLICIT_CLOSED_CONTROLS',
        'all_actual_kernel_source_quadric_target_normalizations_fresh':True,'all10_integer_coefficient_identities_exact':True,
        'zero_restricted_quadric_indices':[i for i,q in enumerate(Q)if not q],
        'selected_positive_source_labels':frozen['selected_positive_source_labels'],'point_source9_minor':delta,
        'actual_primitive_frame_minor_rows':nr,'polynomial_controls':controls,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in[DISC,'code/first_I_L21_second_kernel_positive_cubic.py']},
        'proof_logic':[
            'All primitive kernel columns are rebuilt from the actual old second-root images with whole-column graph/integer clears and exact content removal. Every entry of the actual homogeneous pencil times these columns is checked zero overQ(k).',
            'All15 actual original adapted quadrics and actualP are substituted into this primitive polynomial frame with whole-polynomial graph denominator clears. All primitive source contents and the unnormalized target are matched exactly. Restricted zero sources,including the oldQ10,are kept as exact zeros.',
            'The selected9 quadratic-times-variable columns satisfy the displayed actualP membership on every10 cubic monomials as integer polynomial identities. The original Q10 normalization is never inverted.',
            'When the declared frame minor,positive denominator,used source contents and graph denominator are units,and the intrinsic second-root kernel dimension is3,the primitive columns span that full kernel and the positive identity forces actualP=0 in every originalQ-zero point. Every other closed pole is explicitly retained.'],
        'limits':['Closed zero sets of these controls and the original A0/post gates remain to be excluded.','Other charts and fullAS4 remain open.']}
    scratch=ROOT/'work/first_I_L21_second_kernel_positive_cubic_verify';scratch.mkdir(exist_ok=True);(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'L21 second-root positive-cubic replay mismatch'
