#!/usr/bin/env python3
"""All C4 reciprocal self-cell618 points, by a NEW specific positive frame.
Whole600s,native120s,input32/40/512,output1240/20000,direct24000/40000.
The unproved full-plane Q4 bound and the vanishing oldC4 determinant are unused.
"""
import argparse,hashlib,itertools,json,signal,subprocess,time
from flint import fmpz_poly,fmpz_mpoly,nmod_mat
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context
from first_I_C4_self_reciprocal_reduction import run as reciprocal_input
from first_I_intrinsic_cubic_kernel import witness
from first_I_double_cubic_generic_exclusion import Division
from first_I_degree4_rank_syzygies import sources,matrix_at,MONS,MI,minor_record
from first_I_graph_positive_quartic_basis import table
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_C4_self_reciprocal_all_closed.json.gz'
PAIR='certificates/first_I_C4_selected_positive_quartic_pair.json.gz'


def compute():
    started=time.monotonic();scratch=ROOT/'work/first_I_C4_self_reciprocal_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second C4 self-cell stage')
    def alarm():signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-started))))
    alarm();progress={'status':'C4_SELF_RECIPROCAL_WIP'}
    try:
        elimination=build(27,27);alarm();polys=[fmpz_poly(a['field_polynomial'])for a in elimination['factors']if a['degree']>1];assert len(polys)==1 and polys[0].degree()==618;g=polys[0]
        assert all(fmpz_poly(a['field_polynomial'])in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]for a in elimination['factors']if a['degree']==1)
        folder=scratch/'field309';info=reciprocal_input(folder);alarm();gz=fmpz_poly(info['z_field_polynomial']);assert gz.degree()==309 and info['original_field_polynomial']==list(map(int,g.coeffs()))
        Qs=[fmpz_mpoly(s,PC)for s in info['z_equations']];x=fmpz_poly([0,1]);Z=fmpz_poly([])
        for Q in Qs:
            leading=sum((int(c)*x**a for(a,b),c in Q.to_dict().items()if b==17),Z);assert leading.gcd(gz).degree()==0
        C=Context(scratch);print('C4_RECIPROCAL_NATIVE_BEGIN','seconds',time.monotonic()-started,flush=True)
        proc=subprocess.run([str(C.binary),str(folder)],env=C.env,capture_output=True,text=True,check=True,timeout=min(120,600-(time.monotonic()-started)));(folder/'native.out').write_text(proc.stdout+proc.stderr)
        co=[]
        for line in(folder/'cofactors.txt').read_text().splitlines():
            a=list(map(int,line.split()));assert a[0]==len(a)-1;co.append(fmpz_poly(a[1:]))
        rawB,rawA=co;assert rawB.gcd(gz).degree()==0;common=rawA.gcd(rawB);assert common.gcd(gz).degree()==0;A,B=rawA//common,rawB//common
        assert B.gcd(gz).degree()==0
        direct=[]
        ap=[A**b for b in range(18)];bp=[B**b for b in range(18)]
        for Q in Qs:
            cc=[Z for b in range(18)]
            for(a,b),c in Q.to_dict().items():cc[b]+=int(c)*x**a
            value=sum((cc[b]*ap[b]*bp[17-b]for b in range(18)),Z)
            assert value.degree()<=24000 and max((abs(int(c)).bit_length()for c in value.coeffs()),default=0)<=40000
            quotient,rem=divmod(value,gz);assert not rem and quotient*gz==value;direct.append(int(value.degree()))
        fixed=archive(PAIR);assert fixed['pair']==[17,5]and fixed['field_degree']==618 and fixed['all66_standard_coefficients_exact']
        p,k,tau=fixed['unit_witness'];pt=Point(k,tau,p);op=Point(pow(k,-1,p),tau,p);z=(k+pow(k,-1,p))%p
        assert int(g(k))%p==int(gz(z))%p==0 and int(B(z))%p and(int(A(z))-tau*int(B(z)))%p==0
        # Verify native cofactor signs using the actual fresh32x32 matrix.
        S=nmod_mat(32,32,p)
        for line in(folder/'input.txt').read_text().splitlines()[1:]:
            rr,cc,a,c=map(int,line.split());S[rr,cc]=(int(S[rr,cc])+c*pow(z,a,p))%p
        assert S.rank()==31
        for h,Q in enumerate(co):
            det=int(nmod_mat([[S[rr,cc]for cc in range(32)if cc!=h]for rr in range(31)],p).det());assert int(Q(z))%p==((-1)**(31+h))*det%p
        assert not pt.scalar(elimination['equations'][0])and not pt.scalar(elimination['equations'][1])
        for u in C.units:pt.nonzero(u,'actual_source_and_post_unit')
        for u in C.S21:pt.nonzero(u,'S21');op.nonzero(u,'reflected_S21')
        # The old C4 determinant MUST vanish; prove the new specific frame.
        engine=Division(C.candidate);G=[{m:pt.fraction(c.encode(),'all41_actual_denominators')for m,c in q.items()}for q in engine.G]
        Crows=[[pt.fraction(c,'old_C_entries')for c in rec['quartic_coefficients']]for rec in C.literal['completed_relations']]
        assert int(nmod_mat(Crows,p).rank())==3 and not int(nmod_mat(Crows,p).det())
        for rec in C.literal['completed_relations']:
            for j,shift,c in rec['lower_generator_coefficients']:pt.fraction(c,'positive_old_lower_denominators')
        inventory=archive('research_inputs/first_I_A0_scalar_factors.json');factors=[pt.nonzero(q['polynomial'],'all19_actual_factors')for q in inventory['factors']]
        def vfpoint(c):
            value=pt.scalar(c['core'])
            for a,e in zip(factors,c['valuations']):value=value*pow(a,e,p)%p
            return value
        row=[vfpoint(c)for c in fixed['four_RREF_coefficients']];assert row==fixed['selected_four_RREF_coefficients_modp']
        selected=[];rank=0
        for i,c in enumerate(Crows):
            newrank=int(nmod_mat([Crows[j]for j in selected]+[c],p).rank())
            if newrank>rank:selected.append(i);rank=newrank
        assert rank==3 and int(nmod_mat([Crows[i]for i in selected]+[row],p).rank())==4
        T=table(G[:37],4,engine.key);assert sum(s is not None for s in T[2])==429
        # Original quadratic/cubic lower minors prove specialization of the
        # accepted first37 positive spans, independently of the oldC4 gate.
        spec,data=sources(scratch/'source');M=matrix_at(data,k,tau,p,675);Q2=nmod_mat(45,15,p);Q3=nmod_mat(165,135,p)
        for j in range(15):
            for at in data[45*j]:
                m=list(MONS[4][at]);m[0]-=2;value=int(M[at,45*j]);Q2[MI[2][tuple(m)],j]=value
                for h in range(9):n=m[:];n[h]+=1;Q3[MI[3][tuple(n)],9*j+h]=value
        m2,m3=minor_record(Q2,p),minor_record(Q3,p);assert m2['rank']==15 and m3['rank']==117
        D=pt.nonzero(C.a0w['common_denominator'],'original_Pf_witness_D')
        intrinsic=witness(pt,C.geom);assert intrinsic['status']=='ALL_THREE_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES'
        # This is the needed open residual set, not the previously closed mixed grid.
        atlas=archive('certificates/first_I_global_AS_coefficient_support.json.gz');postvalues=[]
        for q in atlas['finite_residual_factored_polynomial'][14:27]:
            postvalues.append(pt.nonzero(q,'W_unit'));ref=next(a['reciprocal_primitive_factor']for a in atlas['primitive_reciprocal_factors']if a['polynomial']==q);postvalues.append(pt.nonzero(ref,'reflected_W_unit'))
        excluded=archive('certificates/first_I_critical_Q2_reflected_L8_all_closed.json.gz')
        # These two quadratic k-polynomials and their conjugates already
        # constitute the four points excluded in revision68.
        for small in [fmpz_poly([-1,4,3]),fmpz_poly([-3,-4,1])]:assert g.gcd(small).degree()==0
        C.points.append(pt);fresh=C.finish()
        pins=['code/first_I_C4_self_reciprocal_reduction.py','code/verify_first_I_C4_selected_positive_quartic_pair.py',PAIR,'code/first_I_sylvester_cofactors.cpp','code/first_I_E_pair_intersection.py','code/first_I_E_regular_field.py','certificates/first_I_global_AS_coefficient_support.json.gz','certificates/first_I_critical_Q2_reflected_L8_all_closed.json.gz','research/proofs/FIRST_I_REGULAR_QUARTIC_FRAME.tex']
        result={'status':'ALL618_C4_RECIPROCAL_SELF_COEFFICIENT_PAIRS_NON_AS_BY_NEW_SPECIFIC_POSITIVE_FRAME', 'elimination':elimination,'reciprocal_reduction':info,
            'z_tau_numerator':list(map(int,A.coeffs())),'z_tau_denominator':list(map(int,B.coeffs())),'all_original_z_equation_cleared_degrees':direct,
            'native_input_sha256':hashlib.sha256((folder/'input.txt').read_bytes()).hexdigest(),'two_raw_native_cofactors_sha256':hashlib.sha256((folder/'cofactors.txt').read_bytes()).hexdigest(),
            'unit_witness':[p,k,tau],'z_witness':z,'native_matrix_rank':31,'old_C4_rank':3,'positive_old_frame_rows':selected,'new_selected_S_pair':[17,5],'new_four_dimensional_frame_determinant':int(nmod_mat([Crows[i]for i in selected]+[row],p).det()),
            'original_Q2_minor':m2,'original_Q3_minor':m3,'original_Pf_D':D,'intrinsic_cubic_minors':intrinsic,'all_post_and_reflected_post_values':postvalues,'fresh_original_source_and_coordinates_G6':fresh,
            'distinct_new_pairs':618,'disjoint_from_revision68_four_points':True,'remaining_upper_bound':13238,
            'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
            'accepted_written_dependencies':['Generic original Pf residual V belongs to the429 first37 multiples plus four monic quartics; no all-plane Q4 upper bound is used.','The four old positive lower-combination identities,first37 positive spans and cubic standard representations retain their existing written proofs and separate audit status.','The selected S(17,5) certificate freshly proves all495 coefficients via exact triangular division and all66 standard rows; it is separately re-executed by its required command.','A new regular433-column frame transports the specific residual by polynomial minors; D is a unit and P is invertible on the selected chart,so A0 is necessary.','All65 post-A0 positive identities,actual local cubic lower9/9/16 and the universal point/line upper bounds give both marker vanishings; original coordinates then yield fixedG6 NON-AS.'],
            'limits':['Only the C4 reciprocal self-cell is closed; other critical cells,other charts,AS sufficiency and all isomorphisms remain open.','The full-plane sharpQ4 rank bound is still unproved. No oldC4 inverse,finite-field rank upper bound or generic-to-closed membership without a regular frame is used.']}
        signal.alarm(0);assert time.monotonic()-started<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-started,flush=True);return result
    except BaseException as e:
        signal.alarm(0);progress.update(status='BOUNDED_C4_SELF_RECIPROCAL_STOP',error=str(e),seconds=time.monotonic()-started);(scratch/('stopped_'+str(time.time_ns())+'.json')).write_text(json.dumps(progress,indent=2)+'\n');raise

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'C4 self-cell fixed replay mismatch'
