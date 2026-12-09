from pathlib import Path
import json,hashlib,time,sys
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_infinite_class_complete';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['recognition_proof', 'recognition_certificate', 'family_input', 'quadric_input', 'filtration_input', 'filtration_helper', 'arithmetic_helper', 'necessity_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
sys.path.insert(0,str(ROOT/'code'))

def verify_branch(branch):
    from pathlib import Path
    import sys,json,itertools,time,sympy as sp
    sys.path.insert(0,'code')
    from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
    from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
    begin=time.monotonic();nv=sp.Symbol('dummy');B=GaussianMultivariateFunctionField(nv);H=NativeQuadraticFunctionField(B,7)
    def lh(c):return NativeQuadraticFraction(H,c,B.zero)
    J=NativeQuadraticFunctionField(H,3)
    def lj(c):return NativeQuadraticFraction(J,c,H.zero)
    F=NativeQuadraticFunctionField(J,2)
    def lf(c):return NativeQuadraticFraction(F,c,J.zero)
    def lbF(c):return lf(lj(lh(c)))
    alpha=lf(lj(H.generator));beta=lf(J.generator);gamma=F.generator;im=lbF(B(sp.I));t=alpha;nn=(-alpha+beta)/2;f=F.zero if branch==0 else F.one;e=im*beta*gamma/3 if branch==0 else im*alpha*beta/7;w=F.one if branch==0 else-1/t;s=(e-t*f)/2;r=w-2*e;zero=F.zero;one=F.one
    assert not(3*e*e+2*w*w-2*t*f*w-(t*t-6)*f*f)
    assert not((t*t-7)*w*w+t*(2*t*t-5)*f*w+(t**4-7*t*t+9)*f*f)
    V=[-2*s*t+(3-t*t)*f-t*r,3*s+2*t*f+r,(6-t*t)*f,-9*s-4*t*f-r,s,f,-7*s/2-t*f-r/2,s*t+(t*t-1)*f/2+t*r/2,7*s/2+2*t*f+r/2,s*t+(t*t/2+1)*f,-6*s*t+3*(1-t*t)*f-t*r,r]
    D=json.load(open(ROOT/inp['family_input']));pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex')
    def evalt(q):
     out=zero
     for m,c in q.to_dict().items():
      if m[0]or m[1]:continue
      out+=F(sp.Rational(str(c)))*t**int(m[2])
     return out
    class_f=f;class_w=w;class_e=e
    C=[[zero]*12 for _ in range(12)]
    for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
     co=sum((evalt(fmpq_mpoly(q,pc))*v for q,v in zip(row,V)),zero);C[i][j]=co;C[j][i]=-co
    frame=[[zero]*12 for _ in range(16)]
    for col,terms in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(6,t/2),(9,t/2)]]):
     for row,c in terms:frame[row][col]=c
    im=lbF(B(sp.I))
    for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=im;frame[4*j+i][col]=-im
    R=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(6)]for i in range(16)]
    nm=0
    for candidate_prime in sp.primerange(1009,10000):
     if candidate_prime%4!=1:continue
     prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(7,prime,all_roots=True);jmroots=sp.sqrt_mod(3,prime,all_roots=True);emroots=sp.sqrt_mod(2,prime,all_roots=True)
     if imroots and dmroots and jmroots and emroots:break
    assert emroots and dmroots and jmroots;imod=int(imroots[0]);dm=int(dmroots[0]);jm=int(jmroots[0]);em=int(emroots[0])
    def sb(c):
     def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(nm,int(m[0]),prime)for m,a in q.to_dict().items())%prime
     return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
    def sh(c):return(sb(c.a)+dm*sb(c.b))%prime
    def sj(c):return(sh(c.a)+jm*sh(c.b))%prime
    def sample(c):return(sj(c.a)+em*sj(c.b))%prime
    assert not(nn*nn+t*nn+1)
    print('EXACT_U_SEVEN_R_READY',branch,time.monotonic()-begin,flush=True)
    def matnull(rows,ncols):
     a=[r[:]for r in rows];piv=[];rr=0
     for col in range(ncols):
      choices=[j for j in range(rr,len(a))if sample(a[j][col])]
      if not choices:continue
      j=choices[0];a[rr],a[j]=a[j],a[rr];iv=one/a[rr][col];a[rr]=[v*iv for v in a[rr]]
      for j in range(len(a)):
       if j==rr:continue
       co=a[j][col]
       if co:a[j]=[u-co*v for u,v in zip(a[j],a[rr])]
      piv.append(col);rr+=1
      if rr==len(a):break
     assert all(not c for row in a[rr:]for c in row),'ExactRankReconstruction'
     out=[]
     for j in range(ncols):
      if j in piv:continue
      row=[zero]*ncols;row[j]=one
      for k,i in enumerate(piv):row[i]=-a[k][j]
      assert all(not sum((v*w for v,w in zip(row,raw)),zero)for raw in rows)
      out.append(row)
     return out
    up=[zero,one,nn,zero];um=[zero,one,1/nn,zero]
    def multmatrix(v):return[[sum((R[4*i+j][col]*v[j]for j in range(4)),zero)for i in range(4)]for col in range(6)]
    mu=multmatrix(up);leftann=matnull(list(map(list,zip(*mu))),6);assert len(leftann)==3
    constraints=[[sum((v[col]*sum((R[4*i+k][col]*um[i]for i in range(4)),zero)for col in range(6)),zero)for k in range(4)]for v in leftann];plane=matnull(constraints,4);assert len(plane)==3;assert all(not row[1]and not row[2]for row in constraints);rr=next(row for row in constraints if row[0]or row[3]);use_d_chart=not bool(rr[3]);rho=-rr[3]/rr[0]if use_d_chart else-rr[0]/rr[3];assert all(not(row[0]*rho+row[3])if use_d_chart else not(row[0]+row[3]*rho)for row in constraints)
    print('EXACT_T_ONE_NIL_COLON_PLANE_READY',time.monotonic()-begin,flush=True)
    def eb(c):
     def ep(q):return[[int(m[0]),str(v)]for m,v in q.to_dict().items()]
     return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
    def enc4(c):return list(map(eb,comps(c)))

    zero_m=(0,0)
    def add(a,b):
     out=dict(a)
     for m,c in b.items():
      z=out.get(m,zero)+c
      if z:out[m]=z
      elif m in out:del out[m]
     return out
    def mul(a,b):
     out={}
     for ma,ca in a.items():
      for mb,cb in b.items():
       m=tuple(a+b for a,b in zip(ma,mb));z=out.get(m,zero)+ca*cb
       if z:out[m]=z
       elif m in out:del out[m]
     return out
    def sc(a,c):return{m:v*c for m,v in a.items()if v*c}
    point=[{zero_m:rho if use_d_chart else one},{(1,0):one},{(0,1):one},{zero_m:one if use_d_chart else rho}];M=[[{}for j in range(6)]for i in range(4)]
    for i in range(4):
     for j in range(6):
      for k in range(4):
       if R[4*i+k][j]:M[i][j]=add(M[i][j],sc(point[k],R[4*i+k][j]))
    def comps(c):
     if isinstance(c,NativeQuadraticFraction):return comps(c.a)+comps(c.b)
     return[c]
    def primitive(q):
     den=B.polynomial_one
     for c in q.values():
      for b in comps(c):den=den*(b.den//den.gcd(b.den))
     common=B.polynomial_zero
     for c in q.values():
      for b in comps(c):common=common.gcd(b.real*(den//b.den));common=common.gcd(b.imag*(den//b.den))
     if not common:return q
     scale=lbF(GaussianMultivariateFraction(B,den,B.polynomial_zero,common));return sc(q,scale)
    wedge={():{zero_m:one}}
    for i in range(4):
     out={}
     for cc in itertools.combinations(range(6),i+1):
      q={}
      for k,j in enumerate(cc):
       if wedge.get(cc[:k]+cc[k+1:])and M[i][j]:q=add(q,sc(mul(wedge[cc[:k]+cc[k+1:]],M[i][j]),F(-1 if(i+k)%2 else 1)))
      if q:out[cc]=q
     wedge=out;print('EXACT_T_AXIS_POINT_EXTERIOR_ROW',i+1,len(wedge),time.monotonic()-begin,flush=True)
    polys=[primitive(q)for q in wedge.values()];mons=sorted({m for q in polys for m in q},key=lambda m:(-sum(m),-m[0],-m[1]));EE,rank=nmod_mat([[sample(q.get(m,zero))for m in mons]for q in polys],prime).transpose().rref();selected=[next(j for j in range(EE.ncols())if EE[k,j])for k in range(rank)];print('PLANE_POINT_RANK',rank,'MONS',len(mons),'SELECTED',selected,flush=True);rows=[dict(polys[j])for j in selected]
    def cost(c):return sum(len(q.to_dict())for b in comps(c)for q in[b.real,b.imag,b.den])
    pivots=[]
    for k in range(rank):
     m=next(m for m in mons if any(q.get(m)for q in rows[k:]));i=min((j for j in range(k,rank)if rows[j].get(m)),key=lambda j:cost(rows[j][m]));rows[k],rows[i]=rows[i],rows[k];iv=one/rows[k][m];rows[k]={mm:c*iv for mm,c in rows[k].items()};pivots.append(m)
     for j in range(k+1,rank):
      co=rows[j].get(m)
      if not co:continue
      for mm,c in rows[k].items():
       z=rows[j].get(mm,zero)-co*c
       if z:rows[j][mm]=z
       elif mm in rows[j]:del rows[j][mm]
     print('T_AXIS_PLANE_POINT_ELIM',k,m,time.monotonic()-begin,flush=True)
    line=next(q for q in rows if q.get((1,0))and all(sum(m)<=1 for m in q));ell0=-line.get((0,0),zero)/line[(1,0)];ell1=-line.get((0,1),zero)/line[(1,0)];quad=next(q for q in rows if q.get((0,2))and all(sum(m)<=2 for m in q)and not q.get((2,0))and not q.get((1,1)));lead=quad[(0,2)];bq=(quad.get((0,1),zero)+quad.get((1,0),zero)*ell1)/lead;cq=(quad.get((0,0),zero)+quad.get((1,0),zero)*ell0)/lead
    Q=NativeQuadraticFunctionField(F,bq*bq-4*cq)
    def lq(c):return NativeQuadraticFraction(Q,c,F.zero)
    qq=(-lq(bq)+Q.generator)/2;psi0=[lq(rho)if use_d_chart else Q.one,lq(ell0)+lq(ell1)*qq,qq,Q.one if use_d_chart else lq(rho)]
    for k,q in enumerate(polys):assert not sum((lq(c)*psi0[1]**m[0]*psi0[2]**m[1]for m,c in q.items()),Q.zero)
    print('PASS_EXACT_T_AXIS_ORIGINAL15_POINT_MINORS_ON_AUXILIARY_QUADRATIC',time.monotonic()-begin,flush=True)

    print('AUXILIARY_POINT_DISCRIMINANT_ZERO',not bool(Q.square),flush=True)
    for candidate_prime in sp.primerange(1009,10000):
     if candidate_prime%4!=1:continue
     prime=int(candidate_prime);imroots=sp.sqrt_mod(-1,prime,all_roots=True);dmroots=sp.sqrt_mod(7,prime,all_roots=True);jmroots=sp.sqrt_mod(3,prime,all_roots=True);emroots=sp.sqrt_mod(2,prime,all_roots=True)
     if not(imroots and dmroots and jmroots and emroots):continue
     imod=int(imroots[0]);dm=int(dmroots[0]);jm=int(jmroots[0]);em=int(emroots[0]);qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True)
     if qroots:break
    assert qroots;qm=int(qroots[0]);sampleF=sample
    def sampleQ(c):return(sampleF(c.a)+qm*sampleF(c.b))%prime
    normal=psi0[0]+psi0[3];assert normal.norm();psi0=[c/normal for c in psi0]
    RQ=[[lq(c)for c in row]for row in R]
    def nextpoint(v,number):
     MM=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for k in range(6)]for i in range(4)];EE,rank=nmod_mat([[sampleQ(c)for c in row]for row in MM],prime).rref();assert rank==3;cols=[next(j for j in range(6)if EE[k,j])for k in range(3)];out=[]
     for deleted in range(4):
      rows=[j for j in range(4)if j!=deleted];val=Q.zero
      for pm in itertools.permutations(range(3)):
       co=Q((-1)**(deleted+sum(pm[i]>pm[j]for i in range(3)for j in range(i+1,3))))
       for i,j in enumerate(pm):co*=MM[rows[i]][cols[j]]
       val+=co
      out.append(val)
     normal=out[0]+out[3];assert normal.norm();out=[c/normal for c in out];assert all(not sum((out[i]*MM[i][j]for i in range(4)),Q.zero)for j in range(6));print('EXACT_T_AXIS_POINT_KERNEL',number,time.monotonic()-begin,flush=True);return out
    psi1=nextpoint(psi0,0);psi2=nextpoint(psi1,1);assert psi2==[c.conjugate()for c in psi0];psi3=[c.conjugate()for c in psi1];assert nextpoint(psi2,2)==psi3 and nextpoint(psi3,3)==psi0
    points=[[lq(c)for c in v]for v in[up,um]]+[psi0,psi1,psi2,psi3]
    print('PASS_EXACT_T_AXIS_ORIGINAL_FOUR_CYCLE',time.monotonic()-begin,flush=True)
    FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),F.zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),F.zero)for j in range(16)]for i in range(16)];wd=[lq(c)for row in W for c in row]
    ref=json.load(open(ROOT/inp['filtration_input']));subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
    from apolar_native_quadratic_filtration import certify
    result=certify(wd,Q,sampleQ,prime,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert len(norms)==197
    import functools
    @functools.lru_cache(None)
    def principal_pf(ix):
     if not ix:return F.one
     return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*principal_pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
    P=principal_pf(tuple(range(6)));pn=P.norm().norm().norm();assert pn



    assert len(norms)==inp['expected_norm_count']==197
    assert not P+class_e*(t*class_f+class_w)*(t*(2*t*t-5)*class_f-(t*t+2)*class_w)
    assert not P-(9*class_e if branch==0 else-432*class_e/7)
    assert not class_f if branch==0 else not(t*class_w+1)
    for word in itertools.product(range(4),repeat=4):
     lw=word[1:]+word[:1]
     assert not W[4*word[0]+word[1]][4*word[2]+word[3]]+im*W[4*lw[0]+lw[1]][4*lw[2]+lw[3]]
    frame_minus=[[(-val if j>=6 else val)for j,val in enumerate(row)]for row in frame]
    Rminus=[[sum((frame_minus[i][j]*C[j][kk]for j in range(12)),F.zero)for kk in range(6)]for i in range(16)]
    assert all(Rminus[4*i+j][kk]==R[4*j+i][kk]for i in range(4)for j in range(4)for kk in range(6))
    residue_report=None
    if not Q.square:
     fp=[[c.a for c in row]for row in points];fs={int(j):[fp[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};res=certify([c.a for c in wd],F,sampleF,prime,fs,fp,table,int(ref['full']));rnorm=res.pop('pivot_norms');assert len(rnorm)==197
     residue_report={'status':'PASS_DIRECT_COEFFICIENT_FIELD_RESIDUE_KOSZUL_CERTIFICATE','norm_count':197,'points':[list(map(enc4,row))for row in fp],'norms':list(map(enc4,rnorm))}
    assert (not Q.square)==(branch==1)
    import gzip,hashlib
    def enc8(c):return[enc4(c.a),enc4(c.b)]
    lpath=ROOT/'certificates'/(SLUG+'_branch'+str(branch)+'_literal.json.gz');lit={'scope':'u7 f0orfinitebranch, flexiblepointplane andcommonnormalizationa+d; coefficientsrecursive8component','points':[[enc8(c)for c in row]for row in points],'pivot_norms':[enc4(c)for c in norms],'principal_Pf_norm':eb(pn),'direct_residue_certificate':residue_report};lpath.write_bytes(gzip.compress(json.dumps(lit,separators=(',',':')).encode(),mtime=0))
    branch_report={'branch':branch,'status':'PASS_EXACT_U_SEVEN_FIXED_BRANCH_KOSZUL','norm_count':197,'auxiliary_discriminant_zero':not bool(Q.square),'direct_field_residue_replayed':residue_report is not None,'original_cyclic256':True,'opposite_R_wordtranspose':True,'Pfactor_identity':True,'class_invariant':'[0:1]'if branch==0 else'[1:-1]','literal_data':str(lpath.relative_to(ROOT)),'literal_sha256':hashlib.sha256(lpath.read_bytes()).hexdigest(),'seconds':time.monotonic()-begin};print(branch_report['status'],branch,branch_report['seconds'],flush=True)

    return branch_report

def verify_original_Pone():
    from pathlib import Path
    import json,itertools,functools,os,subprocess,time
    from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
    cas_start=time.monotonic();D=json.load(open(ROOT/inp['family_input']));Qd=json.load(open(ROOT/inp['quadric_input']));pc=fmpq_mpoly_ctx.get(('x','y','t'));ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(9))+('a',));u=ctx.gens()[:9];a=ctx.gens()[9];zero=ctx.constant(0);one=ctx.constant(1);free=[0,1,3,4,5,6,8,9,11]
    def par(ss):return sum((c*a**int(m[2])for m,c in fmpq_mpoly(ss,pc).to_dict().items()if not m[0]and not m[1]),zero)
    L=[[par(c)for c in row]for row in D['linear_rows']];G=[[fmpq(0)]*3 for _ in range(12)];G[0][0]=fmpq(-1,2);G[7][0]=fmpq(1,4);G[2][1]=fmpq(3,2);G[10][2]=1
    E=[u[free.index(j)]if j in free else zero for j in range(12)];LV=[sum((c*vv for c,vv in zip(row,E)),zero)for row in L];v=[E[j]-sum((G[j][k]*LV[k]for k in range(3)),zero)for j in range(12)];assert all(not sum((c*vv for c,vv in zip(row,v)),zero)for row in L)
    C=[[zero]*12 for _ in range(12)]
    for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
     q=sum((par(ss)*v[k]for k,ss in enumerate(row)if ss!='0'),zero);C[i][j]=q;C[j][i]=-q
    @functools.cache
    def pf(ix):
     if not ix:return one
     return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
    src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));Q=[]
    for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]:
     q=zero
     for m,c in fmpq_mpoly(ss,src).to_dict().items():
      if m[12]or m[13]:continue
      z=ctx.constant(c)*a**int(m[14])
      for j in range(12):
       if m[j]:z*=v[j]**int(m[j])
      q+=z
     Q.append(q)
    P=pf(tuple(range(6)));polys=Q+[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)]+[P-1];script='ring r=(0,a),('+','.join('u'+str(j)for j in range(9))+'),dp;\nminpoly=a^2-7;\nshort=0;\noption(redSB);\nideal I='+','.join(map(str,polys))+';\nideal G=slimgb(I);\nif(size(reduce(I,G))!=0){print("ERROR_SOURCE_REDUCTIONS");quit;}\nprint("EXACT_U_SEVEN_DIM="+string(dim(G)));\nprint("EXACT_U_SEVEN_LENGTH="+string(vdim(G)));\nprint("EXACT_U_SEVEN_DONE");quit;\n';path=Path('work/scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_infinite_class_complete_Pone.sing');path.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=90);print(run.stdout,run.stderr,flush=True);assert run.returncode==0 and'?'not in run.stdout and'error'not in run.stdout.lower()and'EXACT_U_SEVEN_DONE'in run.stdout;assert 'EXACT_U_SEVEN_DIM=0\n'in run.stdout and'EXACT_U_SEVEN_LENGTH=36\n'in run.stdout
    cas_seconds=time.monotonic()-cas_start

    return cas_seconds

reports=[verify_branch(branch)for branch in [0,1]]
cas_seconds=verify_original_Pone()
report={'status':'PASS_U_SEVEN_FULL_PROJECTIVE_CLASS_COMPLETE','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'branches':reports,'strict_QQsqrt7_Pone_length':36,'projective_original_candidates':12,'all12_Koszul_AS':True,'projective_scheme_reduced':True,'iso_classes_per_scalar_Nak_sign':2,'total_stratum_AS_iso_classes':4,'graded_automorphism_group':'Gm','class_invariants':['[0:1]','[1:-1]'],'auxiliary_nilpotent_residue_independently_verified':True,'all_closed_t_axis_AS_classification_complete':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
