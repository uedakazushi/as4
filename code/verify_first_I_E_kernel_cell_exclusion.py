#!/usr/bin/env python3
"""Other five kernel-frame E cells, with intrinsic local Cramer kernels.

Whole600s; existing Sylvester32/40/512-bit gates and120s native cap.
Nonzero residues certify lower bounds/units in the irreducible field only;
the upper bounds and positive identities remain explicit proof dependencies.
"""
import argparse,hashlib,json,os,signal,subprocess,time
from pathlib import Path
from flint import fmpz_poly,fmpz_mpoly,nmod_poly,nmod_mat
from first_I_E_pair_intersection import build
from first_I_reflected_regular_points import ROOT,archive,Point,prepare,a0_gates,coordinate_identities
from first_I_three_roots_unit_frames import inputs
from first_I_intrinsic_cubic_kernel import witness
from first_I_pencil_boundary_field import fresh_quotients
from replay_first_I_single_flag_exceptions import replay
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

DEGREES={(14,18):130,(14,23):33,(18,18):180,(18,23):52,(23,23):12}


def compute(left_index,right_index):
    degree=DEGREES[left_index,right_index]
    start=time.monotonic();scratch=ROOT/f'work/first_I_E_kernel_cell_{left_index}_{right_index}_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second kernel E-cell exclusion')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    elimination=build(left_index,right_index);signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
    H,R=[fmpz_mpoly(s,PC) for s in elimination['equations']]
    ff=elimination['factors'];x=fmpz_poly([0,1]);Z=fmpz_poly([])
    main=[fmpz_poly(a['field_polynomial']) for a in ff if a['degree']>1]
    assert len(main)==1 and main[0].degree()==degree;g=main[0]
    assert all(fmpz_poly(a['field_polynomial'])in[x,x-1,x+1]for a in ff if a['degree']==1)
    _,gates,U=inputs(scratch);spec=prepare(scratch/'raw');raw=scratch/'raw/work'
    model=json.loads((raw/'5889_double_surface_conditional_model.json').read_text())
    extra=json.loads((raw/'5894_double_surface_conditional_source_report.json').read_text())
    candidate=archive(spec['archive_sources'][4]['archive']);literal=archive(spec['archive_sources'][7]['archive']);a0w=archive(spec['archive_sources'][5]['archive'])
    geom,tab,quotient_report=fresh_quotients()
    old=replay(scratch/'all65');old.pop('seconds')
    assert old==archive('certificates/first_I_reflected_curve_exclusion.json')['fresh_single_flag_identities']
    S21=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms']
    unittexts=list(map(str,U.atoms))+model['parameter_contents']+extra['extra_parameter_contents']+[model['embedding_common_denominator']]
    m,n=int(H.degrees()[1]),int(R.degrees()[1]);N=m+n;assert 2<=N<=32
    leading=[]
    for P in[H,R]:
        d=int(P.degrees()[1]);p=sum((int(c)*x**int(a)for(a,b),c in P.to_dict().items()if b==d),Z)
        assert p.gcd(g).degree()==0;leading.append(p)
    entries=[]
    for P,count,offset in[(H,n,0),(R,m,n)]:
        for shift in range(count):entries.extend((offset+shift,int(b)+shift,int(a),int(c))for(a,b),c in P.to_dict().items())
    found=None;failures=[]
    for prime in[1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
        if not int(g.leading_coefficient())%prime:continue
        roots=sorted(-int(h[0])*pow(int(h[1]),-1,prime)%prime for h,e in nmod_poly(g.coeffs(),prime).factor()[1]if h.degree()==1)
        for kval in roots:
            if not kval or not all(int(a(kval))%prime for a in leading):continue
            S=nmod_mat(N,N,prime)
            for i,j,a,c in entries:S[i,j]=(int(S[i,j])+c*pow(kval,a,prime))%prime
            right,dim=S.nullspace();left,ldim=S.transpose().nullspace()
            if dim!=1 or ldim!=1 or not right[0,0]:continue
            tau=int(right[1,0])*pow(int(right[0,0]),-1,prime)%prime;pt=Point(kval,tau,prime);op=Point(pow(kval,-1,prime),tau,prime)
            if pt.scalar(str(H))or pt.scalar(str(R))or not all(pt.scalar(s)for s in unittexts)or not all(op.scalar(s)for s in S21):continue
            cw=witness(pt,geom)
            if cw['status']!='ALL_THREE_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES':failures.append({'prime':prime,'k':kval,'tau':tau,'cubic':cw});continue
            try:a0=a0_gates(pt,model,candidate,literal,a0w)
            except AssertionError:continue
            found={'prime':prime,'k':kval,'tau':tau,'adjugate_column':next(i for i in range(N)if left[i,0]),'intrinsic_cubic_lower_bounds':cw,'A0_gates':a0};break
        if found:break
    assert found,('bounded kernel E-cell finite witness search failed',failures)
    print('E_KERNEL_CELL_FINITE_LOWER_BOUNDS',left_index,right_index,found['prime'],found['k'],found['tau'],'seconds',time.monotonic()-start,flush=True)
    env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'cofactor'
    subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_sylvester_cofactors.cpp'),lib,'-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    directory=scratch/f'field{degree}';directory.mkdir(exist_ok=True)
    (directory/'input.txt').write_text(f'{N} {found["adjugate_column"]} {len(entries)}\n'+''.join(f'{i} {j} {a} {c}\n'for i,j,a,c in entries))
    proc=subprocess.run([str(binary),str(directory)],env=env,capture_output=True,text=True,check=True,timeout=min(120,600-(time.monotonic()-start)))
    (directory/'native.out').write_text(proc.stdout+proc.stderr);co=[]
    for line in(directory/'cofactors.txt').read_text().splitlines():
        a=list(map(int,line.split()));assert a[0]==len(a)-1;co.append(fmpz_poly(a[1:]))
    assert len(co)==2;rawB,rawA=co;assert rawB.gcd(g).degree()==0
    common=rawA.gcd(rawB);assert common.gcd(g).degree()==0;A,B=rawA//common,rawB//common;assert B.gcd(g).degree()==0
    p,kval,tau=found['prime'],found['k'],found['tau'];assert int(g(kval))%p==0 and int(B(kval))%p and(int(A(kval))-tau*int(B(kval)))%p==0
    S=nmod_mat(N,N,p)
    for i,j,a,c in entries:S[i,j]=(int(S[i,j])+c*pow(kval,a,p))%p
    assert S.rank()==N-1
    for h,C in enumerate(co):
        d=int(nmod_mat([[S[i,j]for j in range(N)if j!=h]for i in range(N)if i!=found['adjugate_column']],p).det())
        assert int(C(kval))%p==((-1)**(found['adjugate_column']+h))*d%p
    direct=[]
    for P in[H,R]:
        dt=int(P.degrees()[1]);ap=[A**j for j in range(dt+1)];bp=[B**j for j in range(dt+1)];cc=[Z for j in range(dt+1)]
        for(a,b),c in P.to_dict().items():cc[int(b)]+=int(c)*x**int(a)
        value=sum((cc[j]*ap[j]*bp[dt-j]for j in range(dt+1)),Z)
        assert value.degree()<=24000 and max((abs(int(c)).bit_length()for c in value.coeffs()),default=0)<=40000
        quotient,rem=divmod(value,g);assert not rem and quotient*g==value;direct.append(value.degree())
    pt=Point(kval,tau,p);rows=json.loads((raw/'5900_conditional_parameter_module.json').read_text())['targets'];eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    coords=coordinate_identities(model,rows,eight,geom,[pt])
    pins=['certificates/first_I_global_AS_coefficient_support.json.gz','certificates/first_I_intrinsic_cubic_bound.json.gz','certificates/first_I_three_root_projective_uniform_ranks.json.gz','certificates/first_I_pencil_exception_support.json.gz','certificates/first_I_reflected_curve_exclusion.json','code/first_I_E_pair_intersection.py','code/first_I_sylvester_cofactors.cpp','code/first_I_intrinsic_cubic_kernel.py','code/first_I_three_roots_unit_frames.py']
    result={'status':f'ALL{degree}_E_KERNEL_CELL_{left_index}_{right_index}_S21_COEFFICIENT_PAIRS_NON_AS','elimination':elimination,
      'field_polynomial':list(map(int,g.coeffs())),'field_degree':degree,'pair':[left_index,right_index],'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),
      'all_original_cleared_equation_degrees':direct,'witness':found,'all_localization_and_original_source_scalars_nonzero':True,
      'sylvester_size':N,'cofactor_input_sha256':hashlib.sha256((directory/'input.txt').read_bytes()).hexdigest(),'two_raw_cofactors_sha256':hashlib.sha256((directory/'cofactors.txt').read_bytes()).hexdigest(),
      'fresh_all65_positive_identities':old,'fresh_all_quotient_identities':quotient_report,'fresh_original_coordinates_and_G6':coords,'fresh_original_source_sha256':spec['fresh_source_sha256'],
      'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
      'proof_logic':['The complete resultant has only k0,+/-1 and one irreducible factor of the recorded degree. Leading coefficients are units at that factor. A nonzero adjugate entry proves a unique tau;both original integer cleared equations are exactly divisible by the field polynomial.',
        'All actual A0 and source gates are nonzero in this irreducible field,as certified by specified nonzero residues with every evaluated denominator a unit. Accepted original positive identities restore A0. This does not use the unproved global sharp quartic bound.',
        'Old polynomial kernel frames are not used. Locally chosen Cramer kernels have pencil ranks5/5/4 and actual cubic minors9/9/16. The universal common point/line supplies the augmented cubic upper bounds,so P belongs to each quadratic kernel ideal in characteristic zero.',
        'The global primitive quotient theorem covers all projective ratios on the verified gate open. The marker-zero part is the fixedG6 image. Thus both labels and both Nakayama signs at all embeddings of the recorded field are AS-excluded.'],
      'limits':['One explicit finite E cell only;the other E cells and all other charts remain open.','No disjointness from earlier exclusion censuses and no fullAS4 completion claimed.']}
    signal.alarm(0);assert time.monotonic()-start<600
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('i',type=int);ap.add_argument('j',type=int);ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute(a.i,a.j);CERT=f'certificates/first_I_E_kernel_cell_{a.i}_{a.j}_v2.json.gz'
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'kernel E-cell exclusion fixed replay mismatch'
