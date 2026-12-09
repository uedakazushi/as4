from pathlib import Path
import json,hashlib,time,sys,ast,math,functools
import sympy as sp
from flint import fmpq_poly,fmpq
AUDIT_ROOT=Path(__file__).resolve().parents[1]
AUDIT_SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_closed_AS_open_minor_cover'
auditstart=time.monotonic();auditip=AUDIT_ROOT/'research_inputs'/(AUDIT_SLUG+'.json');auditinp=json.loads(auditip.read_text())
for key in auditinp['pinned_paths']:assert hashlib.sha256((AUDIT_ROOT/auditinp[key]).read_bytes()).hexdigest()==auditinp[key+'_sha256']
"""Exact generic constructed branches on xy=1; no ambient exhaustion claim."""
from pathlib import Path
import json,hashlib,time
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_generic_constructed_Koszul'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');newinp=json.loads(ip.read_text())
for k in newinp['pinned_paths']:assert hashlib.sha256((ROOT/newinp[k]).read_bytes()).hexdigest()==newinp[k+'_sha256']
def run_branch(branch):
    from pathlib import Path
    import sys,json,itertools,time,sympy as sp,functools,gzip
    sys.path.insert(0,'code')
    from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
    from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
    begin=time.monotonic();nv=sp.Symbol('n');B=GaussianMultivariateFunctionField(nv);nn=B(nv)
    H=NativeQuadraticFunctionField(B,B(2))
    def lh(c):return NativeQuadraticFraction(H,c,B.zero)
    rows=newinp['parameterizations']
    if branch=='bad':rec=next(r for r in rows if r['branch']=='quadratic' and r['s']!='-1/(hh**3 + 5)')
    else:rec=next(r for r in rows if r['branch']==branch and (branch=='rational'or r['s']=='-1/(hh**3 + 5)'))
    def expr(q):return sp.sympify(q).subs(sp.Symbol('hh'),nv)
    hb=B(expr(rec['h']));sb0=B(expr(rec['s']));fb2=B(expr(rec['f_square']));xb=1/hb if branch=='rational'else -hb*hb;yb=hb if branch=='rational'else -1/(hb*hb)
    F=NativeQuadraticFunctionField(H,lh(fb2))
    def lf(c):return NativeQuadraticFraction(F,c,H.zero)
    def base(c):return lf(lh(B(c)))
    h=lf(lh(hb));ss=lf(lh(sb0));ff=F.generator;x=lf(lh(xb));y=lf(lh(yb));t=F.zero;zero=F.zero;one=F.one;im=base(sp.I)
    D=json.loads((ROOT/newinp['family_input']).read_text());auxctx=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'))
    def evq(poly,vals):
     out=zero
     for m,c in poly.to_dict().items():
      if any(m[j]and not vals[j]for j in range(len(vals))):continue
      z=base(sp.Rational(str(c)))
      for v,e in zip(vals,m):
       if e:z*=v**int(e)
      out+=z
     return out
    vals=[h,ss,ff,x,y,t];den=evq(fmpq_mpoly(D['auxiliary_denominator'],auxctx),vals);assert den
    uu,v7,v9=[evq(fmpq_mpoly(q,auxctx),vals)/den for q in D['auxiliary_numerators']]
    V=[zero]*12;V[4]=ss;V[5]=ff;V[7]=v7;V[9]=v9;V[1]=2*h*((y-2*h)*ss-t*ff+uu);V[3]=(y-2*h)*ss-2*uu;V[6]=t*ff-uu;V[8]=h*uu;V[11]=one
    pc=fmpq_mpoly_ctx.get(('x','y','t'));evalt=lambda q:evq(q,[x,y,t])
    for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
     co=[evalt(fmpq_mpoly(q,pc))for q in row];V[j]=-sum((co[k]*V[k]for k in range(12)if k!=j),zero)/co[j]
    qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'))
    for q in D['quadrics']:assert not evq(fmpq_mpoly(q,qc),[ss,ff,h,y,t])
    C=[[zero]*12 for _ in range(12)]
    for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
     co=sum((evalt(fmpq_mpoly(q,pc))*v for q,v in zip(row,V)),zero);C[i][j]=co;C[j][i]=-co
    @functools.cache
    def initpf(ix):
     if not ix:return one
     return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*initpf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
    if branch=='bad':
     assert not initpf(tuple(range(6)))
     return {'branch':'excluded_quadratic','original_principal_Pfaffian_zero':True}
    assert initpf(tuple(range(6)))
    for i,j in itertools.combinations(range(6,12),2):assert not initpf(tuple(range(6))+(i,j))
    frame=[[zero]*12 for _ in range(16)]
    for col,terms in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,x),(2,y/2),(8,y/2),(6,t/2),(9,t/2)]]):
     for row,c in terms:frame[row][col]=c
    for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=im;frame[4*j+i][col]=-im
    R=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(6)]for i in range(16)]
    prime=1009;imod=469;dm=int(sp.sqrt_mod(2,prime));nm=0;em=0

    def sb(c):
     def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(nm,int(m[0]),prime)for m,a in q.to_dict().items())%prime
     return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
    def sh(c):return(sb(c.a)+dm*sb(c.b))%prime
    def sample(c):return(sh(c.a)+em*sh(c.b))%prime
    for nm in range(2,70):
     try:
      sq=sh(F.square);es=sp.sqrt_mod(sq,prime,all_roots=True)
      if not sq or not es:continue
      em=int(es[0])
      if not sample(initpf(tuple(range(6)))):continue
      break
     except (ValueError,ZeroDivisionError):continue
    else:raise ValueError('no regular sampling point')
    assert dm*dm%prime==2 and em*em%prime==sh(F.square)
    print('XY_ONE_EXACT_ORIGINAL_RELATIONS_READY',branch,'sample',nm,dm,em,time.monotonic()-begin,flush=True)
    inp=json.loads((ROOT/newinp['old_filtration_input']).read_text())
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
    up=[zero,one,im,zero];um=[zero,one,-im,zero]
    def multmatrix(v):return[[sum((R[4*i+j][col]*v[j]for j in range(4)),zero)for i in range(4)]for col in range(6)]
    mu=multmatrix(up);leftann=matnull(list(map(list,zip(*mu))),6);assert len(leftann)==3
    constraints=[[sum((v[col]*sum((R[4*i+k][col]*um[i]for i in range(4)),zero)for col in range(6)),zero)for k in range(4)]for v in leftann];plane=matnull(constraints,4);assert len(plane)==3;assert all(not row[1]and not row[2]for row in constraints);rr=next(row for row in constraints if row[3]);rho=-rr[0]/rr[3];assert all(not(row[0]+row[3]*rho)for row in constraints)
    print('EXACT_T_AXIS_NIL_COLON_PLANE_READY',time.monotonic()-begin,flush=True)
    def eb(c):
     def ep(q):return[[int(m[0]),str(v)]for m,v in q.to_dict().items()]
     return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
    def enc4(c):return list(map(eb,[c.a.a,c.a.b,c.b.a,c.b.b]))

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
    point=[{zero_m:one},{(1,0):one},{(0,1):one},{zero_m:rho}];M=[[{}for j in range(6)]for i in range(4)]
    for i in range(4):
     for j in range(6):
      for k in range(4):
       if R[4*i+k][j]:M[i][j]=add(M[i][j],sc(point[k],R[4*i+k][j]))
    def comps(c):return[c.a.a,c.a.b,c.b.a,c.b.b]
    def primitive(q):
     den=B.polynomial_one
     for c in q.values():
      for b in comps(c):den=den*(b.den//den.gcd(b.den))
     common=B.polynomial_zero
     for c in q.values():
      for b in comps(c):common=common.gcd(b.real*(den//b.den));common=common.gcd(b.imag*(den//b.den))
     if not common:return q
     scale=lf(H(GaussianMultivariateFraction(B,den,B.polynomial_zero,common)));return sc(q,scale)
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
    qq=(-lq(bq)+Q.generator)/2;psi0=[Q.one,lq(ell0)+lq(ell1)*qq,qq,lq(rho)]
    for k,q in enumerate(polys):assert not sum((lq(c)*psi0[1]**m[0]*psi0[2]**m[1]for m,c in q.items()),Q.zero)
    print('PASS_EXACT_T_AXIS_ORIGINAL15_POINT_MINORS_ON_AUXILIARY_QUADRATIC',time.monotonic()-begin,flush=True)

    found=False
    for nm in range(2,100):
     try:
      roots=sp.sqrt_mod(sh(F.square),prime,all_roots=True)
      if not roots:continue
      for em in map(int,roots):
       if not sample(initpf(tuple(range(6)))):continue
       qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True)
       if qroots:qm=int(qroots[0]);found=True;break
      if found:break
     except (ValueError,ZeroDivisionError):continue
    assert found
    sampleF=sample
    print('RESAMPLED_FULL_AUXILIARY_TOWER',nm,em,qm,flush=True)
    def sampleQ(c):return(sampleF(c.a)+qm*sampleF(c.b))%prime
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
     assert out[0].norm();out=[c/out[0]for c in out];assert all(not sum((out[i]*MM[i][j]for i in range(4)),Q.zero)for j in range(6));print('EXACT_T_AXIS_POINT_KERNEL',number,time.monotonic()-begin,flush=True);return out
    psi1=nextpoint(psi0,0);psi2=nextpoint(psi1,1);assert psi2==[c.conjugate()for c in psi0];psi3=[c.conjugate()for c in psi1];assert nextpoint(psi2,2)==psi3 and nextpoint(psi3,3)==psi0
    points=[[lq(c)for c in v]for v in[up,um]]+[psi0,psi1,psi2,psi3];assert len({tuple(sampleQ(c)for c in v)for v in points})==6
    print('PASS_EXACT_T_AXIS_ORIGINAL_FOUR_CYCLE',time.monotonic()-begin,flush=True)
    FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),F.zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),F.zero)for j in range(16)]for i in range(16)];wd=[lq(c)for row in W for c in row]
    ref=json.load(open(ROOT/inp['filtration_input']));subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}

    from apolar_semilocal_quadratic_filtration import certify,NonUnitPivotError
    nfactors=json.loads((ROOT/auditinp['parent_n_factor_data']).read_text())['records'];factors=next(r['factors']for r in nfactors if r['branch']==branch);target=[r for r in factors if set(r['reasons'])<={'inverse_norm_absolute_numerator','inverse_norm_absolute_denominator','regular_inverse_norm_coefficient'}]
    targetG=B.polynomial_one
    for rec in target:targetG*=fmpq_mpoly(rec['polynomial'],B.context)
    assert targetG.degrees()[0]==(156 if branch=='rational'else 201)
    def regB(v):assert v.den.gcd(targetG).is_constant()
    def regH(v):regB(v.a);regB(v.b)
    def regF(v):regH(v.a);regH(v.b)
    regB(H.square);regH(F.square);regF(Q.square)
    for row in C+frame+R:
     for v in row:regF(v)
    for v in V:regF(v)
    for row in points:
     for v in row:regF(v.a);regF(v.b)
    z=initpf(tuple(range(6))).norm().norm();assert(z.real*z.real+z.imag*z.imag).gcd(targetG).is_constant()and z.den.gcd(targetG).is_constant()
    accepted=0;rejected=0
    def unit(v):
     nonlocal accepted,rejected
     z=v.norm().norm();bad=(z.real*z.real+z.imag*z.imag).gcd(targetG)
     if not bad.is_constant():
      rejected+=1
      if rejected<=10:print('SEMILOCAL_XY_ONE_REJECTED',branch,rejected,bad.degrees(),time.monotonic()-begin,flush=True)
      raise NonUnitPivotError('nonunit target minor')
     assert z.den.gcd(targetG).is_constant();accepted+=1
    result=certify(wd,Q,sampleQ,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms');assert len(norms)==accepted==197
    for word in itertools.product(range(4),repeat=4):
     lw=word[1:]+word[:1];assert not W[word[0]*4+word[1]][word[2]*4+word[3]]+im*W[lw[0]*4+lw[1]][lw[2]*4+lw[3]]
    report={'status':'PASS_SEMILOCAL_GENERIC_CURVE_CONSTRUCTED_AS_MINOR_CHART','branch':branch,'n_factor_count':len(target),'n_target_degree':int(targetG.degrees()[0]),'accepted_norms':accepted,'rejected_nonunit_minors':rejected,'all_source_and_point_coefficients_regular':True,'all_inverse_norms_unit_at_all_target_roots':True,'filtration':result,'seconds':time.monotonic()-begin}
    literal={'points':[[enc4(c.a)+enc4(c.b)for c in row]for row in points],'pivot_norms':[enc4(c)for c in norms],'target_n_factors':[r['polynomial']for r in target]}
    expected=json.loads(gzip.decompress((ROOT/auditinp[branch+'_literal']).read_bytes()));assert literal==expected
    assert rejected==auditinp['expected_rejected'][branch] and targetG.degrees()[0]==auditinp['expected_target_degrees'][branch]
    remainingG=B.polynomial_one
    for rec in factors:
     if rec not in target:remainingG*=fmpq_mpoly(rec['polynomial'],B.context)
    assert targetG.gcd(remainingG).is_constant()
    report['all_literal_points_norms_and_targets_match']=True;report['target_and_remaining_factors_coprime']=True
    return report

reports=[run_branch(branch)for branch in ['rational','quadratic']]
old=json.loads((ROOT/auditinp['parent_n_factor_data']).read_text());remaining=json.loads(json.dumps(old))
for branch in remaining['records']:
 branch['factors']=[f for f in branch['factors']if not set(f['reasons'])<={'inverse_norm_absolute_numerator','inverse_norm_absolute_denominator','regular_inverse_norm_coefficient'}];branch['factor_count']=len(branch['factors']);branch['total_squarefree_degree']=sum(f['degree']for f in branch['factors'])
expected=json.loads((ROOT/auditinp['remaining_n_data']).read_text());assert remaining['records']==expected['records']
parent_source=(ROOT/auditinp['parent_open_verifier']).read_text();tree=ast.parse(parent_source);node=next(v for v in tree.body if isinstance(v,ast.FunctionDef)and v.name=='descend');ns={'time':time,'sp':sp,'math':math,'functools':functools,'fmpq_poly':fmpq_poly,'fmpq':fmpq,'actual':remaining};exec(compile(ast.get_source_segment(parent_source,node),'pinned_pure_resultant_descent_no_parent_tail','exec'),ns);small=ns['descend']();expectedq=json.loads((ROOT/auditinp['smaller_q_data']).read_text());assert small['factors']==expectedq['factors']and small['maps']==expectedq['n_to_q_factor_maps'];assert len(small['factors'])==8 and small['degree']==9 and small['point']==2
polynomial=lambda coeffs:fmpq_poly([fmpq(c)for c in coeffs])
def product(records):
 out=fmpq_poly([1])
 for rec in records:out*=polynomial(rec['coefficients'])
 return out
prior=json.loads((ROOT/auditinp['parent_q_factor_data']).read_text());oldOmega=product(prior['factors']);newOmega=product(small['factors']);assert oldOmega.degree()==128 and newOmega.degree()==9 and not oldOmega%newOmega and(oldOmega//newOmega).degree()==119 and newOmega(2)
for coeffs in [[0,1],[1,1],[fmpq(1,9),1],[fmpq(1,4),1],[25,1],[-1,0,1],[1,34,1]]:assert not newOmega%polynomial(coeffs)
report={'status':'PASS_SMALLER_EFFECTIVE_ALL_CLOSED_XY_ONE_CONSTRUCTED_AS_OPEN','scope':auditinp['scope'],'input_sha256':hashlib.sha256(auditip.read_bytes()).hexdigest(),'branches':reports,'removed_n_factor_count':19,'removed_n_degrees':[156,201],'remaining_n_factor_counts':[7,9],'remaining_n_degrees':[16,22],'old_q_factor_count':27,'old_Omega_degree':128,'new_q_factor_count':8,'new_Omega_degree':9,'removed_q_degree':119,'new_Omega_nonzero_at':2,'all_resultants_verified':16,'constructed_Punit_points':8,'constructed_classes_per_Nak_sign':4,'graded_automorphism_group':'Gm','ambient_exhaustion_proved':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-auditstart}
(ROOT/'certificates'/(AUDIT_SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
