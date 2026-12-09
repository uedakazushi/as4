#!/usr/bin/env python3
"""Twelve closed fields at the six remaining curve supports,using original bounds.

Existing32/40/512-bit Sylvester backend;120s per native call,600s stage.
All closed kernel cubic ranks use local Cramer frames and the point/line
upper bound,not arbitrary old polynomial kernel bases or quartic weights.
"""
import argparse,hashlib,json,os,signal,subprocess,time
from pathlib import Path
from flint import fmpz_poly,fmpz_mpoly,nmod_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point,prepare,a0_gates,coordinate_identities
from first_I_three_roots_unit_frames import inputs
from first_I_intrinsic_cubic_kernel import witness as cubic_witness
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_remaining_support_fields.json.gz'
RAW='research_inputs/first_I_remaining_support_resultants.json.gz'

def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_remaining_support_fields_verify';scratch.mkdir(parents=True,exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second second-root closed-field stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);_,gates,U=inputs(scratch);S21=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms'];spec=prepare(scratch/'raw');model=json.loads((scratch/'raw/work/5889_double_surface_conditional_model.json').read_text());sources=json.loads((scratch/'raw/work/5894_double_surface_conditional_source_report.json').read_text());candidate=archive(spec['archive_sources'][4]['archive']);literal=archive(spec['archive_sources'][7]['archive']);a0w=archive(spec['archive_sources'][5]['archive']);geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');unittexts=list(map(str,U.atoms))+model['parameter_contents']+sources['extra_parameter_contents']+[model['embedding_common_denominator']];env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'cofactor';subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_sylvester_cofactors.cpp'),lib,'-lgmp','-o',str(binary)],env=env,check=True,timeout=30);records=[];points=[];x=fmpz_poly([0,1]);Z=fmpz_poly([])
    for index,raw in enumerate(archive(RAW)['records']):
        H=fmpz_mpoly(raw['polynomial'],PC);F=fmpz_mpoly(raw['F_reflected'],PC);R=H.resultant(F,'tau');rr=fmpz_poly([int(R.to_dict().get((a,0),0))for a in range(int(R.degrees()[0])+1)]);assert list(map(int,rr.coeffs()))==raw['resultant'];content,ff=rr.factor();assert str(content)==raw['integer_content']and [{'polynomial':list(map(int,g.coeffs())),'degree':g.degree(),'exponent':int(e)}for g,e in ff]==[{k:v for k,v in r.items()if k!='known_localization_unit'}for r in raw['factors']];main=[g for g,e in ff if g.degree()>1];assert len(main)==1;g=main[0];assert g.degree()==[115,282,167,408,41,106,122,305,160,396,210,511][index]
        assert all(g0 in[x,x-1,x+1]for g0,e in ff if g0.degree()==1),'uncovered linear parameter factor'
        m,n=int(F.degrees()[1]),int(H.degrees()[1]);N=m+n;assert N<=32
        leading=[]
        for P in[F,H]:
            dt=int(P.degrees()[1]);p=sum((int(c)*x**int(a)for(a,b),c in P.to_dict().items()if b==dt),Z);assert p.gcd(g).degree()==0;leading.append(p)
        entries=[]
        for P,count,offset in[(F,n,0),(H,m,n)]:
            for shift in range(count):entries.extend((offset+shift,int(b)+shift,int(a),int(c))for(a,b),c in P.to_dict().items())
        found=None;failure=[]
        for prime in[1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
            if int(g.leading_coefficient())%prime==0:continue
            roots=sorted(-int(h[0])*pow(int(h[1]),-1,prime)%prime for h,e in nmod_poly(g.coeffs(),prime).factor()[1]if h.degree()==1)
            for kval in roots:
                if not kval or not all(int(p(kval))%prime for p in leading):continue
                S=nmod_mat(N,N,prime)
                for i,j,a,c in entries:S[i,j]=(int(S[i,j])+c*pow(kval,a,prime))%prime
                right,dim=S.nullspace();left,ldim=S.transpose().nullspace()
                if dim!=1 or ldim!=1 or not right[0,0]:continue
                tau=int(right[1,0])*pow(int(right[0,0]),-1,prime)%prime;pt=Point(kval,tau,prime);op=Point(pow(kval,-1,prime),tau,prime)
                if pt.scalar(str(F))or pt.scalar(str(H))or not all(pt.scalar(s)for s in unittexts)or not all(op.scalar(s)for s in S21):continue
                cw=cubic_witness(pt,geom)
                if cw['status']not in['ALL_THREE_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES','SELECTED_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES']:failure.append({'prime':prime,'point':[kval,tau],'cubic':cw});continue
                try:a0=a0_gates(pt,model,candidate,literal,a0w)
                except AssertionError:continue
                found={'prime':prime,'k':kval,'tau':tau,'adjugate_column':next(i for i in range(N)if left[i,0]),'intrinsic_cubic_lower_bounds':cw,'A0_gates':a0};break
            if found:break
        assert found,('bounded closed-field witness search failed',index,failure)
        directory=scratch/f'field{index}';directory.mkdir(exist_ok=True);(directory/'input.txt').write_text(f'{N} {found["adjugate_column"]} {len(entries)}\n'+''.join(f'{i} {j} {a} {c}\n'for i,j,a,c in entries));print('SECOND_ROOT_FIELD_NATIVE_BEGIN',index,'degree',g.degree(),'point',[found['k'],found['tau']],'seconds',time.monotonic()-start,flush=True)
        proc=subprocess.run([str(binary),str(directory)],env=env,capture_output=True,text=True,check=True,timeout=min(120,600-(time.monotonic()-start)));(directory/'replay.out').write_text(proc.stdout+proc.stderr);co=[]
        for line in(directory/'cofactors.txt').read_text().splitlines():a=list(map(int,line.split()));assert a[0]==len(a)-1;co.append(fmpz_poly(a[1:]))
        assert len(co)==2;rawB,rawA=co;assert rawB.gcd(g).degree()==0;common=rawA.gcd(rawB);assert common.gcd(g).degree()==0;A,B=rawA//common,rawB//common;assert B.gcd(g).degree()==0;p,kval,tau=found['prime'],found['k'],found['tau'];assert int(g(kval))%p==0 and int(B(kval))%p and(int(A(kval))-tau*int(B(kval)))%p==0
        S=nmod_mat(N,N,p)
        for i,j,a,c in entries:S[i,j]=(int(S[i,j])+c*pow(kval,a,p))%p
        assert S.rank()==N-1
        for h,C in enumerate(co):
            d=int(nmod_mat([[S[i,j]for j in range(N)if j!=h]for i in range(N)if i!=found['adjugate_column']],p).det());assert int(C(kval))%p==((-1)**(found['adjugate_column']+h))*d%p
        direct=[]
        for P in[F,H]:
            dt=int(P.degrees()[1]);ap=[A**j for j in range(dt+1)];bp=[B**j for j in range(dt+1)];ab=[ap[j]*bp[dt-j]for j in range(dt+1)];cc=[Z for j in range(dt+1)]
            for(a,b),c in P.to_dict().items():cc[int(b)]+=int(c)*x**int(a)
            value=sum((cc[j]*ab[j]for j in range(dt+1)),Z);assert value.degree()<=24000 and max((abs(int(c)).bit_length()for c in value.coeffs()),default=0)<=40000,'existing direct-equation gates';q,rem=divmod(value,g);assert not rem and q*g==value;direct.append(value.degree())
        point=Point(kval,tau,p);points.append(point);records.append({'pole_degrees':raw['degrees'],'curve':raw['curve'],'field_degree':g.degree(),'field_polynomial':list(map(int,g.coeffs())),'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),'all_original_cleared_equations':direct,'cofactor_input_sha256':hashlib.sha256((directory/'input.txt').read_bytes()).hexdigest(),'two_raw_cofactors_sha256':hashlib.sha256((directory/'cofactors.txt').read_bytes()).hexdigest(),'sylvester_size':N,'witness':found,'all_localization_and_original_source_scalars_nonzero':True,'all_three_kernel_exclusions':['cubic9','cubic9','cubic16']});(scratch/'partial.json').write_text(json.dumps({'records':records},indent=2)+'\n');print('SECOND_ROOT_FIELD_ALL_KERNELS_EXCLUDED',index,g.degree(),'seconds',time.monotonic()-start,flush=True)
    assert sum(r['field_degree']for r in records)==2823
    for i,a in enumerate(records):
        for b in records[:i]:assert fmpz_poly(a['field_polynomial']).gcd(fmpz_poly(b['field_polynomial'])).degree()==0
    rows=json.loads((scratch/'raw/work/5900_conditional_parameter_module.json').read_text())['targets'];eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');coords=coordinate_identities(model,rows,eight,geom,points)
    pins=[RAW,'research_inputs/first_I_remaining_curve_supports.json.gz','certificates/first_I_intrinsic_cubic_bound.json.gz','certificates/first_I_three_root_projective_uniform_ranks.json.gz','certificates/first_I_Q2_reflected_uniform_rank.json.gz','certificates/first_I_Q3_reflected_uniform_rank.json.gz','code/first_I_sylvester_cofactors.cpp','code/first_I_intrinsic_cubic_kernel.py','code/first_I_three_roots_unit_frames.py']
    report={'status':'ALL2823_REMAINING_SIX_SUPPORT_COEFFICIENT_PAIRS_NON_AS','records':records,'fresh_original_coordinate_and_G6_identities':coords,'fresh_original_source_sha256':spec['fresh_source_sha256'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'proof_logic':['All twelve original resultants and irreducible factors are recomputed in char0;only S21 k0,+/-1 factors are discarded. Exact Sylvester cofactors give unique tau=A/B;both original equations are checked on every integer coefficient.','All actual localization and source scalars,A0 witness denominators and quarticC determinants are nonzero elements of each irreducible coefficient field. Uniform Q2/Q3 rank theorems and accepted original positive identities restore A0.','Every root uses a locally chosen rational Cramer kernel frame with a nonzero pencil minor in the field. The intrinsic point/line cubic augmented upper bounds9/9/16 hold at every closed parameter. Each source bound is attained by its explicit nonzero residue minor,so P belongs to the quadratic ideal in every kernel.','The global primitive quotient theorem excludes other ratios. The marker-zero part lies in the fixedG6 subspace,verified by fresh original coordinate identities. All2823 pairs,all labelled roots and both signs are therefore NON-AS.'],'limits':['This is twelve finite coefficient fields;whole-curve gluing and full AS4 remain separate.','Disjointness from the prior27-field5083-pair count is recorded at proof integration.']}
    signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'remaining support field replay mismatch'
