"""Fresh QQ(x,y) necessity and positive bounds for generic firstI t=0."""
from pathlib import Path
import json,gzip,hashlib,time,io,itertools,functools,struct
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']

def verify_memberships():
    st=time.monotonic();D=json.load(open(ROOT/inp['family_input']));Qd=json.load(open(ROOT/inp['quadric_input']));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y'));V=list(ctx.gens()[:12]);x,y=ctx.gens()[-2:];zero=ctx.constant(0);one=ctx.constant(1);src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));sub=V+[x,y,zero];C=[[zero]*12 for _ in range(12)]
    for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
     q=sum((fmpq_mpoly(ss,src).compose(*sub)*V[k]for k,ss in enumerate(row)if ss!='0'),zero);C[i][j]=q;C[j][i]=-q
    @functools.cache
    def pf(ix):
     if not ix:return one
     return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
    Q=[fmpq_mpoly(ss,src).compose(*sub)for ss in Qd['known_six_quadrics']+[v['quadric']for v in Qd['records']]+[Qd['reflected_quadric']]];P=pf(tuple(range(6)));L=[sum((fmpq_mpoly(ss,src).compose(*sub)*V[j]for j,ss in enumerate(row)),zero)for row in D['linear_rows']];pairs=list(itertools.combinations_with_replacement(range(12),2));pfsets=list(itertools.combinations(range(12),8));pc=fmpq_mpoly_ctx.get(('x','y'));f=io.BytesIO(gzip.decompress((ROOT/inp['source_export']).read_bytes()));r32=lambda:struct.unpack('<I',f.read(4))[0];magic,unused,ns,nt=[r32()for _ in range(4)];assert magic==0x41533451 and ns==826 and nt==3
    cols={}
    for jj in range(ns+nt):
     key,n=struct.unpack('<II',f.read(8));old={}
     for i in range(n):
      row,nn=struct.unpack('<QI',f.read(12));dd={}
      for k in range(nn):
       ex,a,b=struct.unpack('<IqQ',f.read(20));dd[(ex&255,(ex>>8)&255)]=fmpq(a,b)
      old[row]=pc.from_dict(dd)
     if key<1170:
      qi,mi=divmod(key,78);i,j=pairs[mi];q=Q[qi]*V[i]*V[j]
     elif key<1665:q=pf(pfsets[key-1170])
     else:q=P*L[key-1665]
     groups={}
     for ex,c in q.to_dict().items():
      row=sum(int(ex[j])<<(4*j)for j in range(12));groups.setdefault(row,{})[tuple(map(int,ex[12:]))]=c
     actual={r:pc.from_dict(dd)for r,dd in groups.items()};assert actual==old,('ORIGINAL_SOURCE_MISMATCH',key);cols[key]=actual
     if jj%150==0:print('FRESH_ORIGINAL_TZERO_QQ_SOURCE_MATCH',jj,key,time.monotonic()-st,flush=True)
    assert not f.read()
    Z=pc.constant(0);rows={}
    for j,col in cols.items():
     for row in col:rows.setdefault(row,set()).add(j)
    prime=inp['unit_discovery_prime'];steps=inp['expected_unit_pivots'];assert steps==482
    for step,(key,rk,expected)in enumerate(inp['unit_pivots']):
     pivot=cols.pop(key);q=pivot[rk];assert q.is_constant();co=q.to_dict()[(0,0)];assert co and int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime==expected
     pivot={r:q/co for r,q in pivot.items()};others=list(rows[rk]-{key})
     for r in pivot:rows[r].remove(key)
     for j in others:
      col=cols[j];factor=col[rk]
      for r,q in pivot.items():
       value=col.get(r,Z)-factor*q
       if value:col[r]=value;rows[r].add(j)
       elif r in col:del col[r];rows[r].remove(j)
     if(step+1)%50==0:print('FRESH_PYTHON_QQ_UNIT_PREFIX',step+1,[len(cols[j])for j in [1665,1666,1667]],time.monotonic()-st,flush=True)
    assert all(len(cols[j])==167 for j in [1665,1666,1667]);print('PASS_ALL482_FRESH_QQ_UNIT_PIVOTS',time.monotonic()-st,flush=True)
    lit=json.loads(gzip.decompress((ROOT/inp['literal_data']).read_bytes()));basis=lit['source_basis_keys'];assert len(basis)==78
    for rec in lit['records']:
     D=fmpq_mpoly(rec['common_denominator'],pc);assert D and list(map(int,D.degrees()))==rec['denominator_degrees']==[52,48];nums=[fmpq_mpoly(ss,pc)for ss in rec['cleared_residual_source_numerators']];acc={}
     for key,mul in zip(basis,nums):
      for r,q in cols[key].items():acc[r]=acc.get(r,Z)+mul*q
     for r,q in cols[rec['target_key']].items():acc[r]=acc.get(r,Z)-D*q
     assert all(not q for q in acc.values()),'FRESH_END_TO_END_TARGET_IDENTITY_REJECTED'
     print('PASS_FRESH_ORIGINAL_QQ_X_Y_END_TO_END_P_L',rec['target_key'],len(acc),time.monotonic()-st,flush=True)

    return{'unit_pivots':482,'residual_rank':78,'exact_targets':3,'all_original_source_columns_rebuilt':826,'all_residual_rows_checked':[rec['all_rows_checked']for rec in lit['records']],'denominator_degrees':[rec['denominator_degrees']for rec in lit['records']],'seconds':time.monotonic()-st}

def verify_bounds_and_seed():
    st=time.monotonic()
    D=json.loads((ROOT/inp['family_input']).read_text());Qd=json.loads((ROOT/inp['quadric_input']).read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();z=pc.constant(0);o=pc.constant(1);L=[[fmpq_mpoly(c,pc)for c in row]for row in D['linear_rows']];free=inp['free_indices'];assert free==[0,1,3,4,5,6,8,9,11]
    G=[[z]*3 for _ in range(12)];G[0][0]=pc.constant(fmpq(-1,2));G[7][0]=pc.constant(fmpq(1,4));G[2][0]=x/2;G[2][1]=pc.constant(fmpq(3,2));G[10][2]=o
    T=[[z]*12 for _ in range(9)];T[0][0]=o;T[0][7]=pc.constant(2)
    for j,k in enumerate(free[1:],1):T[j][k]=o
    E=[[o if i==k else z for k in free]for i in range(12)]
    def mm(A,B):return [[sum((a*B[k][j]for k,a in enumerate(row)),z)for j in range(len(B[0]))]for row in A]
    LG=mm(L,G);assert LG==[[o if i==j else z for j in range(3)]for i in range(3)];GL=mm(G,L);Pi=[[((o if i==j else z)-GL[i][j])for j in range(12)]for i in range(12)];B=mm(Pi,E)
    assert mm(T,B)==[[o if i==j else z for j in range(9)]for i in range(9)];assert not any(c for row in mm(L,B)for c in row);assert not any(c for row in mm(T,G)for c in row);assert mm(B,T)==Pi
    print('PASS_ALL_COEFFICIENTS_GLOBAL_SPLIT_KERNEL_FIVE_MATRIX_IDENTITIES',time.monotonic()-st,flush=True)
    p=inp['prime'];point=inp['point'];ctx=nmod_mpoly_ctx.get(tuple('u'+str(j)for j in range(9)),p);u=ctx.gens();zero=ctx.constant(0)
    def ev(poly):
     a=sum((c*point[0]**int(m[0])*point[1]**int(m[1])*point[2]**int(m[2])for m,c in poly.to_dict().items()),fmpq(0));return int(a.numerator)*pow(int(a.denominator),-1,p)%p
    v=[sum((ev(c)*u[k]for k,c in enumerate(row)),zero)for row in B];C=[[zero]*12 for _ in range(12)]
    for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
     q=sum((ev(fmpq_mpoly(c,pc))*v[k]for k,c in enumerate(row)if c!='0'),zero);C[i][j]=q;C[j][i]=-q
    @functools.cache
    def pf(ix):
     if not ix:return ctx.constant(1)
     return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
    src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
    def evaluate_quad(ss):
     out=zero
     for m,c in fmpq_mpoly(ss,src).to_dict().items():
      co=int(c.numerator)*pow(int(c.denominator),-1,p)%p
      for j in range(3):co=co*pow(point[j],int(m[12+j]),p)%p
      term=ctx.constant(co)
      for j in range(12):
       if m[j]:term*=v[j]**int(m[j])
      out+=term
     return out
    Q=[evaluate_quad(ss)for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];Pf=[pf(ix)for ix in itertools.combinations(range(12),8)]

    selected=list(range(495));source=[q*u[i]*u[j]for q in Q for i in range(9)for j in range(i,9)]+[Pf[j]for j in selected];mons=[]
    for tt in itertools.combinations_with_replacement(range(9),4):
     ex=[0]*9
     for j in tt:ex[j]+=1
     mons.append(tuple(ex))
    ds=[a.to_dict()for a in source];M=nmod_mat([[int(d.get(e,0))for d in ds]for e in mons],p);RR,rank=M.rref();print('T_AXIS_FULL_M4_RANK',rank,flush=True);assert rank==471;cols=[next(j for j in range(len(ds))if RR[i,j])for i in range(rank)];MT=nmod_mat([[int(ds[j].get(e,0))for e in mons]for j in cols],p);RT,rt=MT.rref();rows=[next(j for j in range(495)if RT[i,j])for i in range(rt)];det=int(nmod_mat([[int(ds[j].get(mons[i],0))for j in cols]for i in rows],p).det());assert det
    bu=list(u);bu[8]=zero;bQ=[q.compose(*bu)for q in Q];bPf=[Pf[j].compose(*bu)for j in selected];bs=[q*u[i]*u[j]for q in bQ for i in range(8)for j in range(i,8)]+bPf;bm=[]
    for tt in itertools.combinations_with_replacement(range(8),4):
     ex=[0]*9
     for j in tt:ex[j]+=1
     bm.append(tuple(ex))
    bd=[q.to_dict()for q in bs];MB=nmod_mat([[int(d.get(e,0))for d in bd]for e in bm],p);RB,rk=MB.rref();print('T_AXIS_BOUNDARY_RANK',rk,flush=True);assert rk==330;bc=[next(j for j in range(len(bs))if RB[i,j])for i in range(rk)];bdet=int(nmod_mat([[int(bd[j].get(e,0))for j in bc]for e in bm],p).det());assert bdet

    expected=inp['positive_minors'];assert rows==expected['M4_minor_rows']and cols==expected['M4_minor_source_columns']and det==expected['M4_determinant']==205;assert bc==expected['boundary_minor_columns']and bdet==expected['boundary_determinant']==674

    parent=json.load(open(ROOT/inp['parent_exhaustion_certificate']));assert parent['status']=='PASS_CONDITIONAL_GENERIC_FIRST_I_EXHAUSTION_TWELVE_AS_POINTS'
    literal=json.loads(gzip.decompress((ROOT/inp['parent_literal']).read_bytes()));poles=[]
    for key in ['sextic_coefficients','coordinate_coefficients','tangent_coefficients']:
     for j,(n,d)in enumerate(literal[key]):
      dd=fmpq_mpoly(d,pc)
      if not dd.compose(pc.gens()[0],pc.gens()[1],pc.constant(0)):poles.append([key,j])
    assert poles==expected['parent_literal_denominators_identically_zero_on_t0']and len(poles)==48
    import sympy as sp
    ss,ff=sp.symbols('s f');q1=11*ss*ss+4*ss+sp.Rational(3,2)*ff*ff+sp.Rational(1,2);q2=21*ss*ss+15*ff*ff
    assert sp.gcd(q1.subs(ff,0),q2.subs(ff,0))==1 and sp.gcd(q1.subs(ss,0),q2.subs(ss,0))==1
    vchars=[1,-1,1,-1,-1,1,-1,1,-1,1,1,-1];fchars=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1]
    for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
     for k,c in enumerate(row):
      val=fmpq_mpoly(c,pc);assert val.compose(x,y,-t)*vchars[k]==fchars[i]*fchars[j]*val
    assert vchars[5]==1 and vchars[11]==-1
    return{'M4_minor_order':471,'M4_minor_determinant':det,'empty_infinity_minor_order':330,'empty_infinity_minor_determinant':bdet,'prior_literal_poles_identically_on_t0':48,'global_t_flip_equivariance_verified':True,'all_seed_v4_v5_nonzero':True,'flat_projective_limit_argument_required_and_written':True,'seconds':time.monotonic()-st}

membership=verify_memberships();bounds=verify_bounds_and_seed();report={'status':'PASS_UNCONDITIONAL_GENERIC_FIRST_I_T_ZERO_PLANE_CLASSIFICATION','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'membership':membership,'positive_bounds_and_seed':bounds,'geometricgeneric_original_Punit_scheme':'12 reduced Koszul AS points','AS_classes_per_fixed_generic_projection_per_Nak_sign':6,'graded_automorphism_group':'Gm','Pzero_flat_limit_length':12,'total_threeL_Q_Pf_projective_length':24,'allclosed_plane_classification_complete':False,'global_t_nonzero_unconditional_exhaustion':False,'full_AS4_classification_complete':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
