#!/usr/bin/env python3
"""Bounded exact collision-curve graph field,positive-left A0 and NF flags.
Discovery only;unresolved flags stay explicit. Whole600s,no native lift here.
"""
import argparse,json,signal,time
from flint import fmpz_poly,fmpz_mpoly,fmpq_mpoly,nmod_poly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,Point
from first_I_E_pair_intersection import build
from first_I_positive_left_regular_frame_gate import gate
from first_I_E_regular_field import Context
from first_I_degree4_rank_syzygies import sources
from first_I_pencil_boundary_field import Field
from first_I_tau24_small_closed_pencils import trim,gcd,divrem,rref_kernel
from first_I_number_field_affine_marker_flags import flags
from first_I_number_field_source_pf import evaluator


def run(row,col):
    assert row in[9,10];start=time.monotonic();scratch=ROOT/f'work/first_I_collision_curve_{row}_{col}_probe';scratch.mkdir(exist_ok=True);assert not(scratch/'report.json').exists(),'preserve bounded collision discovery'
    def expired(a,b):raise TimeoutError('600-second exact collision field')
    def alarm():signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
    alarm();report={'status':'COLLISION_CURVE_FIELD_WIP','pair':[row,col],'fields':[]}
    try:
        elimination=build(row,col);alarm();report['elimination']=elimination;H,R=[fmpz_mpoly(s,PC)for s in elimination['equations']];C=Context(scratch);extra=json.loads((scratch/'raw/work/5894_double_surface_conditional_source_report.json').read_text());units=C.S21+C.model['parameter_contents']+extra['extra_parameter_contents']+[C.model['embedding_common_denominator'],C.a0w['common_denominator'],C.geom['coordinate_D']]+C.old['generic_structure']['cleared_relation_normalizers']
        A=fmpz_poly([1,-1]if row==9 else[2,-2]);B=fmpz_poly([0,1]if row==9 else[0,1,1]);z=fmpz_poly([]);x=fmpz_poly([0,1]);spec,data=sources(scratch/'source')
        allowed={'EXACT_INTRINSIC_KERNEL_FORCES_REQUIRED_MARKER_ZERO','EXACT_POSITIVE_AFFINE_CONSTANT_CONTRADICTION','ACTUAL_QUADRIC_NONZERO_AT_NECESSARY_POINT','ACTUAL_P_ZERO_AT_NECESSARY_POINT','ACTUAL_ORIGINAL_PF_NONZERO_AT_NECESSARY_POINT'}
        for factor in elimination['factors']:
            g=fmpz_poly(factor['field_polynomial'])
            if g in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]:continue
            assert g.degree()<=46 and B.gcd(g).degree()==0
            record={'field_polynomial':list(map(int,g.coeffs())),'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),'roots':[]};report['fields'].append(record)
            for P in[H,R]:
                D=int(P.degrees()[1]);value=sum((int(c)*x**a*A**b*B**(D-b)for(a,b),c in P.to_dict().items()),z);q,r=divmod(value,g);assert not r and q*g==value
            F=Field(record);pt=None;failures=[]
            for p in[1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
                for k,_ in nmod_poly(g.coeffs(),p).roots():
                    k=int(k)
                    if not k or not int(B(k))%p:continue
                    tau=int(A(k))*pow(int(B(k)),-1,p)%p;candidate=Point(k,tau,p);op=Point(pow(k,-1,p),tau,p)
                    bad=[s for s in units if not candidate.scalar(s)]+[s for s in C.S21 if not op.scalar(s)]
                    if bad:failures.append({'point':[p,k,tau],'zero_actual_source_units':bad});continue
                    try:a0=gate(candidate,C)
                    except AssertionError as ex:failures.append({'point':[p,k,tau],'positive_left_frame_error':str(ex)});continue
                    pt=candidate;break
                if pt:break
            assert pt is not None,failures;record['actual_A0_witness']=[pt.p,pt.k,pt.tau];record['actual_positive_left_A0_gate']=a0;C.points.append(pt)
            def univ(text):
                q=fmpq_mpoly(text,F.qc);D=max(0,int(q.degrees()[1]));iv=F.inv(F.power(F.B,D));return trim([F.mul(c,iv)for c in F.homogeneous(text,D)])
            E=[[univ(s)for s in row]for row in C.geom['matrix_E6x8']];roots=[]
            def addroot(N,D,label):
                assert N or D;N,D=(F.mul(N,F.inv(D)),F.one)if D else(F.one,F.zero)
                old=next((r for r in roots if r['N']==N and r['D']==D),None)
                if old:old['origins'].append(label)
                else:roots.append({'N':N,'D':D,'origins':[label]})
            for ri,s in enumerate(['(k+1)*u-1','(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1','k*((k+1)*tau-8*k-4)*u+8*k-2']):
                f=univ(s);assert f and len(f)<=2;addroot(-f[0],f[1]if len(f)>1 else F.zero,'known_'+str(ri))
            gg=[]
            for q in C.tab['records']:gg=gcd(gg,univ(q['raw_integer_quotient']),F)
            assert gg,'all actual maximal minors vanish';remaining=gg[:]
            for root in roots:
                if not root['D']:continue
                while len(remaining)>1:
                    q,r=divrem(remaining,[-root['N'],F.one],F)
                    if r:break
                    remaining=q
            assert len(remaining)<=2,'quadratic extra ratio field remains'
            if len(remaining)==2:addroot(-remaining[0],remaining[1],'extra_maximal_minor_gcd')
            addroot(F.one,F.zero,'infinity');record['actual_quotient_gcd']=[F.encode(c)for c in gg];record['remaining_extra_factor']=[F.encode(c)for c in remaining];pf=evaluator(F,data)
            for ri,root in enumerate(roots):
                N,D=root['N'],root['D'];ER=[[(F.mul(q[0],D)if q else F.zero)+(F.mul(q[1],N)if len(q)>1 else F.zero)for q in line]for line in E];frame,piv,free=rref_kernel(ER,F);proof=flags(F,frame,1 if D else 0,C.geom,C.eight,pf,start+600)
                rec={'N':F.encode(N),'D':F.encode(D),'origins':root['origins'],'pencil_pivots':piv,'free_columns':free,'actual_kernel':[[F.encode(c)for c in line]for line in frame],'positive_affine_flags':proof};record['roots'].append(rec)
                print('COLLISION_GRAPH_EXACT_ROOT',row,col,'field',g.degree(),'root',ri,'origins',root['origins'],'kernel',len(free),proof['status'],'seconds',time.monotonic()-start,flush=True)
            record['status']='ALL_PROJECTIVE_KERNELS_EXCLUDED'if all(r['positive_affine_flags']['status']in allowed for r in record['roots'])else'UNRESOLVED_POSITIVE_AFFINE_ROOTS'
            (scratch/'progress.json').write_text(json.dumps(report,indent=2)+'\n')
        report['fresh_original_source_coordinates_G6']=C.finish();report['status']='ALL_GRAPH_FIELDS_EXACT_FLAGS_EXCLUDED_DISCOVERY'if all(f['status']=='ALL_PROJECTIVE_KERNELS_EXCLUDED'for f in report['fields'])else'EXACT_A0_AND_PENCIL_WITH_UNRESOLVED_AFFINE_ROOTS';return report
    except BaseException as ex:report.update(status='BOUNDED_COLLISION_GRAPH_STOP',error=str(ex));raise
    finally:signal.alarm(0);report['seconds']=time.monotonic()-start;(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('row',type=int,choices=[9,10]);ap.add_argument('col',type=int,choices=range(14));a=ap.parse_args();run(a.row,a.col)
