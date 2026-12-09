#!/usr/bin/env python3
"""Exact small E fibre k^2+1=0,tau=-2,including merged ratio roots.

Discovery native lifts retain30s/degree8/100000term gates. Replay uses
only fresh original inputs,exact affine flags,and full identity products.
"""
import argparse,hashlib,json,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive,Point,a0_gates,coordinate_identities
from first_I_degree4_rank_syzygies import sources
from first_I_pencil_boundary_field import Field,fresh_quotients
from first_I_tau24_small_closed_pencils import trim,gcd,divrem,rref_kernel,native_lift
from first_I_L2_small_closed_pencils import NumberFieldPolys
from first_I_number_field_affine_marker_flags import flags
from first_I_number_field_source_pf import evaluator
from replay_first_I_single_flag_exceptions import replay
from fixed_certificate_archive import write_new_archive

INPUT='research_inputs/first_I_E_minus2_collision_discovery.json.gz'
CERT='certificates/first_I_E_minus2_collision.json.gz'


def compute(discover=False):
    start=time.monotonic();scratch=ROOT/'work/first_I_E_minus2_collision';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second minus2 collision')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    if discover:assert not(scratch/'discovery.json').exists(),'do not repeat completed/stopped collision discovery'
    saved=None if discover else archive(INPUT)
    spec,data=sources(scratch/'raw');raw=scratch/'raw/work';model=json.loads((raw/'5889_double_surface_conditional_model.json').read_text());extra=json.loads((raw/'5894_double_surface_conditional_source_report.json').read_text())
    geom,tab,fresh=fresh_quotients();eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');rows=json.loads((raw/'5900_conditional_parameter_module.json').read_text())['targets']
    F=Field({'field_polynomial':[1,0,1],'tau_numerator':[-2],'tau_denominator':[1]});pt=Point(469,1007,1009);assert not pt.scalar('k^2+1')
    S21=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms']
    for text in S21+model['parameter_contents']+extra['extra_parameter_contents']+[model['embedding_common_denominator'],geom['coordinate_D']]:pt.nonzero(text,'actual minus2 source unit')
    a0=a0_gates(pt,model,archive(spec['archive_sources'][4]['archive']),archive(spec['archive_sources'][7]['archive']),archive(spec['archive_sources'][5]['archive']))
    print('MINUS2_COLLISION_ORIGINAL_A0_PASS',a0,'seconds',time.monotonic()-start,flush=True)
    old=replay(scratch/'all65');old.pop('seconds');assert old==archive('certificates/first_I_reflected_curve_exclusion.json')['fresh_single_flag_identities']
    for s in old['generic_structure']['cleared_relation_normalizers']:pt.nonzero(s,'original positive pencil normalizer')
    def dec(c):return fmpq_poly(list(map(fmpq,c)))%F.G
    def univ(text):
        p=fmpq_mpoly(text,F.qc);D=max(0,int(p.degrees()[1]));iv=F.inv(F.power(F.B,D));return trim([F.mul(c,iv)for c in F.homogeneous(text,D)])
    E=[[univ(s)for s in row]for row in geom['matrix_E6x8']];roots=[]
    def addroot(N,D,label):
        assert N or D;N,D=(F.mul(N,F.inv(D)),F.one)if D else(F.one,F.zero)
        old=next((q for q in roots if q['N']==N and q['D']==D),None)
        if old:old['origins'].append(label)
        else:roots.append({'N':N,'D':D,'origins':[label]})
    for ri,s in enumerate(['(k+1)*u-1','(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1','k*((k+1)*tau-8*k-4)*u+8*k-2']):
        f=univ(s);assert f and len(f)<=2;addroot(-f[0],f[1]if len(f)>1 else F.zero,'known_'+str(ri))
    gg=[]
    for q in tab['records']:gg=gcd(gg,univ(q['raw_integer_quotient']),F)
    assert gg;remaining=gg[:]
    for root in roots:
        if not root['D']:continue
        while len(remaining)>1:
            q,r=divrem(remaining,[-root['N'],F.one],F)
            if r:break
            remaining=q
    assert len(remaining)<=2
    if len(remaining)==2:addroot(-remaining[0],remaining[1],'extra_maximal_minor_gcd')
    addroot(F.one,F.zero,'infinity');reports=[];pf=evaluator(F,data)
    allowed={'EXACT_INTRINSIC_KERNEL_FORCES_REQUIRED_MARKER_ZERO','EXACT_POSITIVE_AFFINE_CONSTANT_CONTRADICTION','ACTUAL_QUADRIC_NONZERO_AT_NECESSARY_POINT','ACTUAL_P_ZERO_AT_NECESSARY_POINT','ACTUAL_ORIGINAL_PF_NONZERO_AT_NECESSARY_POINT'}
    for ri,root in enumerate(roots):
        N,D=root['N'],root['D'];ER=[[(F.mul(q[0],D)if q else F.zero)+(F.mul(q[1],N)if len(q)>1 else F.zero)for q in row]for row in E];frame,piv,free=rref_kernel(ER,F)
        proof=flags(F,frame,1 if D else 0,geom,eight,pf,start+600);result={'N':F.encode(N),'D':F.encode(D),'origins':root['origins'],'pencil_pivot_columns':piv,'free_columns':free,'kernel':[[F.encode(c)for c in row]for row in frame],'affine_flag_proof':proof}
        if proof['status']=='EXACT_POSITIVE_AFFINE_CONSTANT_CONTRADICTION':assert any(all(not dec(c)for c in rel['coefficients'][:-1])and dec(rel['coefficients'][-1])for rel in proof['stages'][-1]['verified_positive_affine_relations'])
        if proof['status']=='UNRESOLVED_POSITIVE_AFFINE_FLAG_STALL':
            nf=proof['final_free_variables'];P=NumberFieldPolys(F,nf+1);images=[{tuple(m)+(0,):dec(c)for m,c in q}for q in proof['final_affine_images']];names=('m0','m1')+tuple('s'+str(j)for j in range(6))
            Q=[P.text(s,names,images)for s in geom['adapted_quadrics']];PP=P.text(geom['adapted_P'],names,images);z=tuple([0]*nf+[1]);I=[q for q in Q if q]+[P.add(P.mul(PP,{z:F.one}),P.scalar(-F.one))]
            old8=[P.text(s,names,images)for s in geom['original_eight_images']];old9=[P.text(s,tuple('u'+str(j)for j in range(8)),old8)for s in eight['images']]
            for s in model['border_Phi']:
                q=P.text(s,tuple('w'+str(j)for j in range(9)),old9)
                if q:I.append(q)
            if discover:lift=native_lift(I,P,scratch/f'root{ri}_allPf',tuple('z'+str(j)for j in range(nf+1)))
            else:lift=saved['roots'][ri]['actual_Q_P_Pf_unit_identity']
            assert lift['status']=='EXACT_AFFINE_UNIT_IDENTITY'and lift['inputs']==[P.encode(q)for q in I]
            W=[{tuple(m):dec(c)for m,c in q}for q in lift['weights']];assert len(W)==len(I);total={}
            for q,w in zip(I,W):total=P.add(total,P.mul(q,w))
            assert total==P.scalar(F.one),'all coefficients of actual minus2 Q/P/Pf unit identity';result['actual_Q_P_Pf_unit_identity']=lift
        else:assert proof['status']in allowed,('unresolved minus2 collision root',ri,proof['status'])
        reports.append(result);print('MINUS2_COLLISION_ROOT',ri,'n',len(free),proof['status'],'seconds',time.monotonic()-start,flush=True)
    result={'status':'BOTH_K2_PLUS1_TAU_MINUS2_COEFFICIENT_PAIRS_ALL_PROJECTIVE_KERNELS_NON_AS','field_polynomial':[1,0,1],'tau':-2,'A0_gates':a0,
      'roots':reports,'quotient_gcd':[F.encode(c)for c in gg],'remaining_factor':[F.encode(c)for c in remaining],'fresh_all65':old,'fresh_quotients':fresh,
      'fresh_source_sha256':spec['fresh_source_sha256'],'fresh_coordinates_and_G6':coordinate_identities(model,rows,eight,geom,[pt])}
    signal.alarm(0);assert time.monotonic()-start<600
    if discover:(scratch/'discovery.json').write_text(json.dumps(result,indent=2)+'\n');write_new_archive(ROOT/INPUT,result)
    else:assert result==saved,'fresh minus2 collision discovery replay mismatch'
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--discover',action='store_true');ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute(a.discover)
    if a.generate:write_new_archive(ROOT/CERT,r)
    elif not a.discover:assert r==archive(CERT),'minus2 collision fixed replay mismatch'
