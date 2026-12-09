#!/usr/bin/env python3
"""Global S21/T cubic rank117, resolving the two-minor finite intersections.

Three exact coefficient fields28/56/58, existing bounded Sylvester backend,
unique tau from integer cofactors, both original equations checked on every
coefficient, and an actual22-minor nonzero in each field. No curve F is used
in this additional global step; accepted two integer grid minors are fresh.
"""
import argparse, hashlib, json, os, signal, subprocess, time
from pathlib import Path
from flint import fmpz_poly, fmpz_mpoly, nmod_poly, nmod_mat
from sympy import primerange
from first_I_reflected_regular_points import ROOT, archive, Point
from first_I_Q3_S_polynomial_input import build
from first_I_cyclotomic_closed_point_lift import pivots
from verify_first_I_Q3_reflected_uniform_rank import compute as old_compute
from first_I_uniform_cubic_rank import generate
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_Q3_global_uniform_rank.json.gz'


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second global Q3 rank stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    old=archive('certificates/first_I_Q3_reflected_uniform_rank.json.gz')
    assert old_compute(old['certificate'])==old
    signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
    scratch=ROOT/'work/first_I_Q3_global_uniform_rank_verify';scratch.mkdir(exist_ok=True)
    inp=archive('research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz');M,scaling=build(inp)
    units=generate(scratch/'S21')['S21_factors']+inp['fixed_factor_polynomials']
    R=fmpz_mpoly(old['certificate']['minors'][1]['residual'],PC)
    R//=int(old['certificate']['minors'][1]['residual_integer_content'])
    env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0'
    env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','')
    binary=scratch/'cofactor'
    subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',
                    str(ROOT/'code/first_I_sylvester_cofactors.cpp'),lib,'-lgmp','-o',str(binary)],
                   env=env,check=True,timeout=30)
    x=fmpz_poly([0,1]);Z=fmpz_poly([]);records=[]
    for fi,entry in enumerate(old['certificate']['projection']['records']):
        H=fmpz_mpoly(entry['component'],PC);resultant=H.resultant(R,'tau')
        rr=fmpz_poly([int(resultant.to_dict().get((a,0),0))for a in range(int(resultant.degrees()[0])+1)])
        assert list(map(int,rr.coeffs()))==entry['alternate1_resultant']
        _,ff=rr.factor();main=[g for g,e in ff if g.degree()>1]
        assert len(main)==1;g=main[0];assert g.degree()==[28,56,58][fi]
        assert all(g0==x for g0,e in ff if g0.degree()==1)
        leading=[]
        for P in [H,R]:
            d=int(P.degrees()[1]);a=sum((int(c)*x**int(i)for(i,j),c in P.to_dict().items()if j==d),Z)
            assert a.gcd(g).degree()==0;leading.append(a)
        m,n=int(H.degrees()[1]),int(R.degrees()[1]);N=m+n;assert N<=32
        entries=[]
        for P,count,offset in [(H,n,0),(R,m,n)]:
            for shift in range(count):entries.extend((offset+shift,int(j)+shift,int(i),int(c))for(i,j),c in P.to_dict().items())
        found=None
        for p in primerange(1009,3000):
            if not int(g.leading_coefficient())%p:continue
            roots=sorted(-int(h[0])*pow(int(h[1]),-1,p)%p for h,e in nmod_poly(g.coeffs(),p).factor()[1]if h.degree()==1)
            for kval in roots:
                if not kval or not all(int(a(kval))%p for a in leading):continue
                S=nmod_mat(N,N,p)
                for i,j,a,c in entries:S[i,j]=(int(S[i,j])+c*pow(kval,a,p))%p
                right,dim=S.nullspace();left,ldim=S.transpose().nullspace()
                if dim!=1 or ldim!=1 or not right[0,0]:continue
                tau=int(right[1,0])*pow(int(right[0,0]),-1,p)%p;point=Point(kval,tau,p)
                if point.scalar(str(H)) or point.scalar(str(R)) or not all(point.scalar(s)for s in units):continue
                mm=nmod_mat([[point.scalar(str(q))for q in row]for row in M],p)
                cols=pivots(mm)
                if len(cols)!=22:continue
                value=int(nmod_mat([[mm[i,j]for j in cols]for i in range(22)],p).det());assert value
                found={'prime':int(p),'k':kval,'tau':tau,'adjugate_column':next(i for i in range(N)if left[i,0]),
                       'actual_M22_minor_columns':cols,'actual_M22_minor_determinant':value};break
            if found:break
        assert found,('bounded actual global rank witness search failed',fi)
        directory=scratch/f'field{fi}';directory.mkdir(exist_ok=True)
        (directory/'input.txt').write_text(f'{N} {found["adjugate_column"]} {len(entries)}\n'+
                                         ''.join(f'{i} {j} {a} {c}\n'for i,j,a,c in entries))
        proc=subprocess.run([str(binary),str(directory)],env=env,capture_output=True,text=True,check=True,
                            timeout=min(120,600-(time.monotonic()-start)))
        (directory/'native.out').write_text(proc.stdout+proc.stderr);co=[]
        for line in (directory/'cofactors.txt').read_text().splitlines():
            a=list(map(int,line.split()));assert a[0]==len(a)-1;co.append(fmpz_poly(a[1:]))
        assert len(co)==2;rawB,rawA=co;assert rawB.gcd(g).degree()==0
        common=rawA.gcd(rawB);assert common.gcd(g).degree()==0
        A,B=rawA//common,rawB//common;assert B.gcd(g).degree()==0
        p,kval,tau=found['prime'],found['k'],found['tau']
        assert int(B(kval))%p and (int(A(kval))-tau*int(B(kval)))%p==0
        S=nmod_mat(N,N,p)
        for i,j,a,c in entries:S[i,j]=(int(S[i,j])+c*pow(kval,a,p))%p
        assert S.rank()==N-1
        for h,C in enumerate(co):
            d=int(nmod_mat([[S[i,j]for j in range(N)if j!=h]for i in range(N)if i!=found['adjugate_column']],p).det())
            assert int(C(kval))%p==((-1)**(found['adjugate_column']+h))*d%p
        direct=[]
        for P in [H,R]:
            dt=int(P.degrees()[1]);ap=[A**j for j in range(dt+1)];bp=[B**j for j in range(dt+1)]
            cc=[Z for j in range(dt+1)]
            for(i,j),c in P.to_dict().items():cc[int(j)]+=int(c)*x**int(i)
            value=sum((cc[j]*ap[j]*bp[dt-j]for j in range(dt+1)),Z)
            assert value.degree()<=24000 and max((abs(int(c)).bit_length()for c in value.coeffs()),default=0)<=40000
            quotient,rem=divmod(value,g);assert not rem and quotient*g==value;direct.append(value.degree())
        records.append({'component':str(H),'field_degree':g.degree(),'field_polynomial':list(map(int,g.coeffs())),
                        'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),
                        'all_original_cleared_equation_degrees':direct,'witness':found,
                        'cofactor_input_sha256':hashlib.sha256((directory/'input.txt').read_bytes()).hexdigest(),
                        'two_raw_cofactors_sha256':hashlib.sha256((directory/'cofactors.txt').read_bytes()).hexdigest(),
                        'sylvester_size':N})
        print('PASS_GLOBAL_Q3_FINITE_INTERSECTION',g.degree(),'minor',found['actual_M22_minor_determinant'],
              'seconds',time.monotonic()-start,flush=True)
    pins=['certificates/first_I_Q3_reflected_uniform_rank.json.gz','certificates/first_I_Q2_global_uniform_rank.json.gz',
          'certificates/first_I_Q3_cubic_rank_reduction.json.gz','research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz',
          'code/first_I_sylvester_cofactors.cpp','code/first_I_Q3_S_polynomial_input.py',
          'code/first_I_Q3_grid_minor.py','code/first_I_bivariate_det_grid.cpp']
    report={'status':'ORIGINAL_CUBIC_RANK117_AT_EVERY_S21_T_NONZERO_PARAMETER_IN_THE_WHOLE_PLANE',
            'records':records,'two_exact_grid_minors_fresh':True,
            'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
            'proof_logic':[
              'The two exactly reconstructed integer minors show that rank(M)<22 forces one first residual component and the second residual to vanish.',
              'Their three exact resultants have only k0 and irreducible factors28/56/58. k0 is S21-excluded;all other intersections have unique tau from exact integer Sylvester cofactors and both original cleared equations on every coefficient.',
              'An actual22-minor of the original scaled matrix has a nonzero residue at a good prime of each irreducible field. All actual S21/T denominators,B and g leading coefficients are units at that prime,so the determinant is nonzero in the field and every embedding.',
              'Thus rank(M)=22 at every S21/T closed parameter,without a curve equation. The accepted global cubic rank formula95+rank(M),combined with the new global Q2 rank15,gives rank(C3)=117.'],
            'limits':['This removes the curve restriction from the cubic rank theorem;T=0 and other original A0/AS-exclusion gates remain.','Full AS4 classification is open.']}
    signal.alarm(0);assert time.monotonic()-start<600
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],'seconds',time.monotonic()-start,flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'global cubic rank certificate mismatch'
