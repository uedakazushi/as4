#!/usr/bin/env python3
"""Exact marker flags at all actual new-D4 control zeros,600seconds whole."""
import hashlib,json,math,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_pencil_boundary_field import Field
from first_I_degree4_rank_syzygies import sources,MONS
from first_I_tau24_small_closed_pencils import trim,gcd,divrem,rref_kernel
from first_I_number_field_affine_marker_flags import flags


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_D4_critical_affine_flags';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat completed/stopped D4 flags'
    def expired(a,b):raise TimeoutError('600-second D4 critical affine flags')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    inputs=archive('research_inputs/first_I_D4_closed_control_discovery.json.gz');cert=archive('certificates/first_I_D4_closed_exclusion.json.gz')['certificate'];pencil=cert['positive_pencil'];minor=cert['pencil_minors'];spec,data=sources(scratch/'raw')
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');records=[]
    try:
        for index,r in enumerate(inputs['records']):
            if not r['zero_new_D4_controls']:continue
            F=Field(dict(r,tau_numerator=[1,2,-6,2,1],tau_denominator=[0,1,0,1]));cache={};tau=F.mul(F.A,F.inv(F.B));kp={};tp={}
            for q in pencil['source_quadric_scalings']:assert fmpq_poly(list(map(fmpq,q['polynomial_content'])))%F.G,'new D4 source primitive normalization zero'
            def univ(text):
                p=fmpq_mpoly(text,F.qc);assert p.degrees()[1]<=0;return trim(F.homogeneous(text,0))
            E=[[univ(s)for s in row]for row in pencil['new_matrix_E6x8']];roots=[]
            def addroot(N,D,label):
                assert N or D
                N,D=(F.mul(N,F.inv(D)),F.one)if D else(F.one,F.zero)
                old=next((q for q in roots if q['N']==N and q['D']==D),None)
                if old:old['origins'].append(label)
                else:roots.append({'N':N,'D':D,'origins':[label]})
            for i,s in enumerate(minor['known_primitive_ratio_factors']):
                f=univ(s);assert f and len(f)<=2;addroot(-f[0],f[1]if len(f)>1 else F.zero,'known_'+str(i))
            gg=[]
            for q in minor['records']:gg=gcd(gg,univ(q['quotient']),F)
            if not gg:records.append({'field_index':index,'degree':r['degree'],'status':'UNRESOLVED_GENERIC_PENCIL_RANK_DROP','roots':[]});continue
            extra=gg[:]
            for root in roots:
                if not root['D']:continue
                while len(extra)>1:
                    q,rem=divrem(extra,[-root['N'],F.one],F)
                    if rem:break
                    extra=q
            if len(extra)>2:records.append({'field_index':index,'degree':r['degree'],'status':'UNRESOLVED_NONLINEAR_ADDITIONAL_RATIO_FIELD','extra_factor':[F.encode(c)for c in extra]});continue
            if len(extra)==2:addroot(-extra[0],extra[1],'extra_maximal_minor_gcd')
            addroot(F.one,F.zero,'infinity');out={'field_index':index,'degree':r['degree'],'field_polynomial':r['field_polynomial'],'status':'EXACT_ALL_CRITICAL_RATIOS_AND_INFINITY_LISTED','quotient_gcd':[F.encode(c)for c in gg],'extra_factor':[F.encode(c)for c in extra],'roots':[]}
            def pf_values(point):
                powers=[[F.power(c,j)for j in range(5)]for c in point];mv={}
                def coefficient(ts):
                    if ts not in cache:
                        v=F.zero
                        for a,b,c in ts:
                            if a not in kp:kp[a]=F.power(F.k,a)
                            if b not in tp:tp[b]=F.power(tau,b)
                            v=(v+c*F.mul(kp[a],tp[b]))%F.G
                        cache[ts]=v
                    return cache[ts]
                for j,q in enumerate(data[675:708],675):
                    value=F.zero
                    for at,ts in q.items():
                        if at not in mv:
                            v=F.one
                            for i,a in enumerate(MONS[4][at]):
                                if a:v=F.mul(v,powers[i][a])
                            mv[at]=v
                        value=(value+F.mul(coefficient(ts),mv[at]))%F.G
                    if value:return {'nonzero_index':j,'value':value}
                return {'nonzero_index':None,'value':F.zero}
            for ri,root in enumerate(roots):
                N,D=root['N'],root['D'];Er=[[(F.mul(q[0],D)if q else F.zero)+(F.mul(q[1],N)if len(q)>1 else F.zero)for q in row]for row in E];frame,piv,free=rref_kernel(Er,F)
                marker=1 if D else 0;proof=flags(F,frame,marker,geom,eight,pf_values,start+600)
                out['roots'].append({'N':F.encode(N),'D':F.encode(D),'origins':root['origins'],'pencil_pivot_columns':piv,'free_columns':free,'kernel':[[F.encode(c)for c in row]for row in frame],'affine_flag_proof':proof})
                (scratch/f'field{index}.json').write_text(json.dumps(out,indent=2)+'\n')
                print('D4_NF_AFFINE_FLAG',index,'degree',r['degree'],'root',ri,'n',len(free),proof['status'],'seconds',time.monotonic()-start,flush=True)
            records.append(out);(scratch/'progress.json').write_text(json.dumps({'records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
    except BaseException as e:
        (scratch/'report.json').write_text(json.dumps({'status':'BOUNDED_D4_AFFINE_FLAGS_STOP','error':str(e),'records':records,'seconds':time.monotonic()-start},indent=2)+'\n');raise
    pins=['research_inputs/first_I_D4_closed_control_discovery.json.gz','code/first_I_number_field_affine_marker_flags.py','code/first_I_D4_critical_affine_flags.py','certificates/first_I_D4_closed_exclusion.json.gz']
    report={'status':'BOUNDED_D4_CRITICAL_AFFINE_FLAGS_DISCOVERY','records':records,'fresh_original_source_sha256':spec['fresh_source_sha256'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'seconds':time.monotonic()-start}
    signal.alarm(0);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
