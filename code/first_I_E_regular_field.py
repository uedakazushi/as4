"""Exact finite E-field replay, with shared fresh original sources.

No field is accepted without both original equations, all actual A0 units,
and local intrinsic cubic minors. Existing native32/40/512 gates are kept.
"""
import hashlib,json,os,subprocess,time
from pathlib import Path
from flint import fmpz_poly,fmpz_mpoly,nmod_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point,prepare,a0_gates,coordinate_identities
from first_I_three_roots_unit_frames import inputs
from first_I_intrinsic_cubic_kernel import witness
from first_I_pencil_boundary_field import fresh_quotients
from replay_first_I_single_flag_exceptions import replay


class Context:
    def __init__(self,scratch):
        self.scratch=scratch;scratch.mkdir(exist_ok=True)
        _,_,U=inputs(scratch);self.spec=prepare(scratch/'raw');raw=scratch/'raw/work'
        self.model=json.loads((raw/'5889_double_surface_conditional_model.json').read_text());extra=json.loads((raw/'5894_double_surface_conditional_source_report.json').read_text())
        self.candidate=archive(self.spec['archive_sources'][4]['archive']);self.literal=archive(self.spec['archive_sources'][7]['archive']);self.a0w=archive(self.spec['archive_sources'][5]['archive'])
        self.geom,self.tab,self.fresh_quotients=fresh_quotients();self.old=replay(scratch/'all65');self.old.pop('seconds')
        assert self.old==archive('certificates/first_I_reflected_curve_exclusion.json')['fresh_single_flag_identities']
        self.S21=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms']
        self.units=list(map(str,U.atoms))+self.model['parameter_contents']+extra['extra_parameter_contents']+[self.model['embedding_common_denominator']]
        self.rows=json.loads((raw/'5900_conditional_parameter_module.json').read_text())['targets'];self.eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');self.points=[]
        self.env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';self.env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+self.env.get('LD_LIBRARY_PATH','');self.binary=scratch/'cofactor'
        subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_sylvester_cofactors.cpp'),lib,'-lgmp','-o',str(self.binary)],env=self.env,check=True,timeout=30)

    def finish(self):
        return {'fresh_original_source_sha256':self.spec['fresh_source_sha256'],'fresh_all65_positive_identities':self.old,'fresh_all_quotient_identities':self.fresh_quotients,
          'fresh_original_coordinates_and_G6':coordinate_identities(self.model,self.rows,self.eight,self.geom,self.points)}


def replay_field(H,R,g,folder,C,deadline):
    folder.mkdir(exist_ok=True);x=fmpz_poly([0,1]);Z=fmpz_poly([]);leading=[]
    assert g.degree()<=1240 and time.monotonic()<deadline
    for P in[H,R]:
        d=int(P.degrees()[1]);p=sum((int(c)*x**int(a)for(a,b),c in P.to_dict().items()if b==d),Z)
        if p.gcd(g).degree()>0:return {'status':'UNRESOLVED_LEADING_TAU_COEFFICIENT','field_polynomial':list(map(int,g.coeffs()))}
        leading.append(p)
    m,n=int(H.degrees()[1]),int(R.degrees()[1]);N=m+n;assert 2<=N<=32
    entries=[]
    for P,count,offset in[(H,n,0),(R,m,n)]:
        for shift in range(count):entries.extend((offset+shift,int(b)+shift,int(a),int(c))for(a,b),c in P.to_dict().items())
    found=None;failures=[]
    for prime in[1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
        if not int(g.leading_coefficient())%prime:continue
        roots=sorted(-int(h[0])*pow(int(h[1]),-1,prime)%prime for h,e in nmod_poly(g.coeffs(),prime).factor()[1]if h.degree()==1)
        for kval in roots:
            assert time.monotonic()<deadline
            if not kval or not all(int(a(kval))%prime for a in leading):continue
            S=nmod_mat(N,N,prime)
            for rr,cc,a,c in entries:S[rr,cc]=(int(S[rr,cc])+c*pow(kval,a,prime))%prime
            right,dim=S.nullspace();left,ldim=S.transpose().nullspace()
            if dim!=1 or ldim!=1 or not right[0,0]:continue
            tau=int(right[1,0])*pow(int(right[0,0]),-1,prime)%prime;pt=Point(kval,tau,prime);op=Point(pow(kval,-1,prime),tau,prime)
            if pt.scalar(str(H))or pt.scalar(str(R)):continue
            bad=[s for s in C.units if not pt.scalar(s)]
            if bad:failures.append({'prime':prime,'k':kval,'tau':tau,'zero_units':bad});continue
            if not all(op.scalar(s)for s in C.S21):continue
            cw=witness(pt,C.geom)
            if cw['status']!='ALL_THREE_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES':failures.append({'prime':prime,'k':kval,'tau':tau,'cubic':cw});continue
            try:a0=a0_gates(pt,C.model,C.candidate,C.literal,C.a0w)
            except AssertionError as e:failures.append({'prime':prime,'k':kval,'tau':tau,'a0_error':str(e)[:300]});continue
            found={'prime':prime,'k':kval,'tau':tau,'adjugate_column':next(rr for rr in range(N)if left[rr,0]),'intrinsic_cubic_lower_bounds':cw,'A0_gates':a0};break
        if found:break
    if found is None:return {'status':'UNRESOLVED_FINITE_WITNESS_SEARCH','field_polynomial':list(map(int,g.coeffs())),'failures':failures}
    (folder/'input.txt').write_text(f'{N} {found["adjugate_column"]} {len(entries)}\n'+''.join(f'{rr} {cc} {a} {c}\n'for rr,cc,a,c in entries))
    proc=subprocess.run([str(C.binary),str(folder)],env=C.env,capture_output=True,text=True,check=True,timeout=min(120,deadline-time.monotonic()))
    (folder/'native.out').write_text(proc.stdout+proc.stderr);co=[]
    for line in(folder/'cofactors.txt').read_text().splitlines():
        a=list(map(int,line.split()));assert a[0]==len(a)-1;co.append(fmpz_poly(a[1:]))
    assert len(co)==2;rawB,rawA=co;assert rawB.gcd(g).degree()==0
    common=rawA.gcd(rawB);assert common.gcd(g).degree()==0;A,B=rawA//common,rawB//common;assert B.gcd(g).degree()==0
    p,kval,tau=found['prime'],found['k'],found['tau'];assert int(g(kval))%p==0 and int(B(kval))%p and(int(A(kval))-tau*int(B(kval)))%p==0
    S=nmod_mat(N,N,p)
    for rr,cc,a,c in entries:S[rr,cc]=(int(S[rr,cc])+c*pow(kval,a,p))%p
    assert S.rank()==N-1
    for h,Q in enumerate(co):
        d=int(nmod_mat([[S[rr,cc]for cc in range(N)if cc!=h]for rr in range(N)if rr!=found['adjugate_column']],p).det())
        assert int(Q(kval))%p==((-1)**(found['adjugate_column']+h))*d%p
    direct=[]
    for P in[H,R]:
        dt=int(P.degrees()[1]);ap=[A**b for b in range(dt+1)];bp=[B**b for b in range(dt+1)];cc=[Z for b in range(dt+1)]
        for(a,b),c in P.to_dict().items():cc[int(b)]+=int(c)*x**int(a)
        value=sum((cc[b]*ap[b]*bp[dt-b]for b in range(dt+1)),Z)
        assert value.degree()<=24000 and max((abs(int(c)).bit_length()for c in value.coeffs()),default=0)<=40000
        quotient,rem=divmod(value,g);assert not rem and quotient*g==value;direct.append(value.degree())
    C.points.append(Point(kval,tau,p))
    return {'status':'ALL_EMBEDDINGS_INTRINSIC_CUBIC_NON_AS','field_polynomial':list(map(int,g.coeffs())),'degree':int(g.degree()),
      'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),'all_original_cleared_equation_degrees':direct,'witness':found,
      'sylvester_size':N,'cofactor_input_sha256':hashlib.sha256((folder/'input.txt').read_bytes()).hexdigest(),'two_raw_cofactors_sha256':hashlib.sha256((folder/'cofactors.txt').read_bytes()).hexdigest(),
      'all_actual_A0_source_and_localization_scalars_nonzero':True}
