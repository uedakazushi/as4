from pathlib import Path
import json,gzip,itertools,time,sys,math
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from exact_gaussian_rational_function import GaussianRationalFunctionField,GaussianFraction
st=time.monotonic();s=json.load(open(sys.argv[1]));fixed_k=fmpq(sys.argv[2]);outprefix=sys.argv[3];ctx=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(5))+('k',));pc=fmpq_mpoly_ctx.get(('k','tau'));K=GaussianRationalFunctionField(None);z=K.zero;one=K.one;P0=fmpq_poly([]);P1=fmpq_poly([1])
def F(n,d=P1):return GaussianFraction(K,n,P0,d)
def enc(a):assert not a.imag;return{'n':list(map(str,a.real.coeffs())),'d':list(map(str,a.den.coeffs()))}
def groups(text):
 dd={}
 for ex,c in fmpq_mpoly(text,ctx).to_dict().items():dd.setdefault(tuple(map(int,ex[:5])),{})[int(ex[5])]=c
 return{e:F(fmpq_poly([d.get(j,0)for j in range(max(d)+1)]))for e,d in dd.items()}
def evparam(text):
 out=fmpq(0)
 for ex,c in fmpq_mpoly(text,pc).to_dict().items():out+=c*fixed_k**int(ex[0])*fmpq(2)**int(ex[1])
 return fmpq_poly([out])

Q=list(map(groups,s['quadrics']));top=list(map(groups,s['original12_final_kernel_images']));E=[[p.get(tuple(int(a==j)for a in range(5)),z)for j in range(5)]for p in top];d0=E[0][0]
assert d0 and all(E[i][j]==(d0 if i==j else z)for i in range(5)for j in range(5))
plane=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz','rt'))['plane12'];Pi=[[F(evparam(v['n']),evparam(v['d']))for v in row]for row in plane];A=Pi[:5]
for i in range(12):
 for j in range(3):assert sum((E[i][a]*A[a][j]for a in range(5)),z)==d0*Pi[i][j],'PARENT_PLANE_NOT_CONTAINED_IN_FULL_FIVE_KERNEL'
def rref(rows,ncols,track=False):
 rows=[row[:]for row in rows];T=[[one if i==j else z for j in range(len(rows))]for i in range(len(rows))]if track else None;rank=0;piv=[]
 for j in range(ncols):
  candidates=[i for i in range(rank,len(rows))if rows[i][j]]
  if not candidates:continue
  hit=min(candidates,key=lambda i:rows[i][j].real.degree()+rows[i][j].den.degree());rows[rank],rows[hit]=rows[hit],rows[rank]
  if track:T[rank],T[hit]=T[hit],T[rank]
  iv=one/rows[rank][j];rows[rank]=[v*iv for v in rows[rank]]
  if track:T[rank]=[v*iv for v in T[rank]]
  for i in range(len(rows)):
   if i!=rank and rows[i][j]:
    c=rows[i][j];rows[i]=[a-c*b for a,b in zip(rows[i],rows[rank])]
    if track:T[i]=[a-c*b for a,b in zip(T[i],T[rank])]
  piv.append(j);rank+=1
  if rank==len(rows):break
 return rows[:rank],piv,(T[:rank]if track else None)
def determinant(M):
 M=[r[:]for r in M];out=one
 for j in range(len(M)):
  hit=next((i for i in range(j,len(M))if M[i][j]),None)
  if hit is None:return z
  if hit!=j:M[j],M[hit]=M[hit],M[j];out=-out
  pivot=M[j][j];out*=pivot
  for i in range(j+1,len(M)):
   if M[i][j]:
    c=M[i][j]/pivot
    for a in range(j+1,len(M)):M[i][a]-=c*M[j][a]
    M[i][j]=z
 return out
columns=[[A[i][j]for i in range(5)]for j in range(3)]
for j in [0,2,1,3,4]:
 if len(columns)==5:break
 v=[one if i==j else z for i in range(5)];M=[[c[i]for c in columns+[v]]for i in range(5)]
 if len(rref(M,len(M[0]))[1])>len(columns):columns.append(v)
D=[[c[i]for c in columns]for i in range(5)];detD=determinant(D);assert detD
mons=sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),2)});where={e:j for j,e in enumerate(mons)}
def transform(Q,M):
 sym=[]
 for e in mons:
  ij=[j for j,v in enumerate(e)for _ in range(v)];a,b=ij;row=[z]*15
  for j in range(5):
   for k in range(5):
    ex=tuple(int(i==j)+int(i==k)for i in range(5));at=where[ex];row[at]=row[at]+M[a][j]*M[b][k]
  sym.append(row)
 return[[sum((p.get(e,z)*sym[j][a]for j,e in enumerate(mons)),z)for a in range(15)]for p in Q]
Qnew=transform(Q,D);R,piv,T=rref(Qnew,15,True);rank=len(piv);assert 8<=rank<=9,('UNEXPECTED_GENERIC_QUADRIC_RANK',rank);free=[j for j in range(15)if j not in piv]
def target_mon(i,j):
 e=tuple(int(a==i)+int(a==j)for a in range(5));v=[z]*15;v[where[e]]=one;return v
def normal(v,R=R,piv=piv):
 v=v[:];coeff=[]
 for row,p in zip(R,piv):
  c=v[p];coeff.append(c)
  if c:v=[a-c*b for a,b in zip(v,row)]
 return v,coeff
L=[]
for i in range(3):
 M=[];rhs=[]
 for j in range(2):
  c=normal(target_mon(i,3+j))[0];a=normal(target_mon(3,3+j))[0];b=normal(target_mon(4,3+j))[0]
  for f in free:M.append([a[f],b[f]]);rhs.append(c[f])
 _,rows,_=rref([[M[i][j]for i in range(len(M))]for j in range(2)],len(M));assert len(rows)==2,'GRAPH_UNDERDETERMINED'
 a,b=rows[:2];det=M[a][0]*M[b][1]-M[a][1]*M[b][0];assert det
 ll=[(rhs[a]*M[b][1]-rhs[b]*M[a][1])/det,(M[a][0]*rhs[b]-M[b][0]*rhs[a])/det]
 assert all(M[j][0]*ll[0]+M[j][1]*ll[1]==rhs[j]for j in range(len(M))),'GRAPH_CROSS_PRODUCT_NOT_IN_Q_SPAN';L.append(ll)
print('PASS_GENERIC_PLANE_GRAPH_LINEAR_EQUATIONS','Qrank',rank,'seconds',time.monotonic()-st,flush=True)
shift=[[one if i==j else z for j in range(5)]for i in range(5)]
for i in range(3):
 for j in range(2):shift[i][3+j]=L[i][j]
B=[[sum((D[i][a]*shift[a][j]for a in range(5)),z)for j in range(5)]for i in range(5)];assert determinant(B)==detD
Qsplit=transform(Q,B);RR,pp,TT=rref(Qsplit,15,True);assert len(pp)==rank
for i,row in enumerate(RR):
 for m in range(15):assert sum((TT[i][j]*Qsplit[j][m]for j in range(15)),z)==row[m],'RREF_PROVENANCE_IDENTITY_FAILED'
def membership(v):
 rem,coef=normal(v,RR,pp);assert not any(rem),'NECESSARY_QUADRIC_MEMBERSHIP_FAILED'
 cc=[sum((coef[i]*TT[i][j]for i in range(rank)),z)for j in range(15)]
 assert all(sum((cc[j]*Qsplit[j][m]for j in range(15)),z)==v[m]for m in range(15)),'ORIGINAL_Q_MEMBERSHIP_REBUILD_FAILED'
 return cc
cross=[]
for i in range(3):
 for j in range(2):cross.append({'A_index':i,'B_index':j,'original_Q_coefficients':list(map(enc,membership(target_mon(i,3+j))))})
planeindices=[j for j,e in enumerate(mons)if not(e[3]or e[4])];lineindices=[j for j,e in enumerate(mons)if not any(e[:3])];planeprojections=[];lineprojections=[]
for row in Qsplit:
 planeprojections.append([v if j in planeindices else z for j,v in enumerate(row)]);lineprojections.append([v if j in lineindices else z for j,v in enumerate(row)])
rp=len(rref(planeprojections,15)[1]);rl=len(rref(lineprojections,15)[1]);assert rl==1 and rank==6+rp+rl
for row in planeprojections+lineprojections:
 if any(row):membership(row)
line=next(row for row in lineprojections if any(row));line_mons=[tuple([0,0,0,2,0]),tuple([0,0,0,1,1]),tuple([0,0,0,0,2])];abc=[line[where[e]]for e in line_mons];den=P1
for a in abc:den=den//den.gcd(a.den)*a.den
nums=[a.real*(den//a.den)for a in abc];common=P0
for p in nums:common=common.gcd(p)
assert common;nums=[p//common for p in nums];clear=math.lcm(*(int(c.denominator)for p in nums for c in p.coeffs()));nums=[p*clear for p in nums];content=math.gcd(*(abs(int(c))for p in nums for c in p.coeffs()));nums=[p/content for p in nums]
line_target=[z]*15
for e,p in zip(line_mons,nums):line_target[where[e]]=F(p)
line_membership=membership(line_target);a,b,c=nums;disc=b*b-4*a*c;assert disc
unit,factors=(-disc).factor();sq_num=math.isqrt(int(unit.numerator));sq_den=math.isqrt(int(unit.denominator));assert sq_num*sq_num==unit.numerator and sq_den*sq_den==unit.denominator
square=fmpq_poly([fmpq(sq_num,sq_den)])
for f,e in factors:assert int(e)%2==0;square*=f**(int(e)//2)
assert square*square==-disc
new_domain=P1
def addunit(p):
 global new_domain
 assert p;new_domain=new_domain//new_domain.gcd(p)*p
for row in B:
 for v in row:addunit(v.den)
addunit(detD.real);addunit(detD.den)
for rec in cross:
 for v in rec['original_Q_coefficients']:addunit(fmpq_poly(list(map(fmpq,v['d']))))
for v in line_membership:addunit(v.den)
rad=new_domain//new_domain.gcd(new_domain.derivative());rad/=rad.leading_coefficient()
extra_top=[[sum((E[i][a]*B[a][3+j]for a in range(5)),z)for j in range(2)]for i in range(12)]
out={'status':'PASS_GENERIC_TAU2_ORIGINAL_FIVE_SPACE_SPLITS_PARENT_PLANE_OR_QUADRATIC_EXTRA_LINE_ON_EXPLICIT_UNIT_BASE','coefficient_field':'QQ(k),tau2','original_Q_rank':rank,'all12_parent_plane_containment_identities':True,'full_five_original_free_block':enc(d0),'plane_plus_extra_line_GL5':[[enc(v)for v in row]for row in B],'GL5_determinant':enc(detD),'graph_A_equals_L_B':[[enc(v)for v in row]for row in L],'six_cross_product_membership_identities':cross,'plane_conic_space_rank':rp,'extra_line_quadric_space_rank':rl,'all_Q_components_pure_plane_and_line_in_Q_span':True,'primitive_extra_line_quadric_ABC':[list(map(str,p.coeffs()))for p in nums],'extra_line_quadric_original_Q_membership':list(map(enc,line_membership)),'minus_discriminant_exact_square':list(map(str,square.coeffs())),'extra_line_original12_embedding':[[enc(v)for v in row]for row in extra_top],'new_split_unit_domain_radical':list(map(str,rad.coeffs())),'new_split_unit_domain_factors':[{'coefficients':list(map(str,f.coeffs())),'multiplicity':int(e)}for f,e in rad.factor()[1]],'scope':'ALL originalcandidates onOLDnecessaryD/K/contentunitbase ANDdisplayednewGL/membershipdenunitbase lieknownNONASplaneor2-rootline. Sixcross/linequadidentities rebuilt fromoriginal15Q withrationalκcoeffs, allclearden polynomialidentities. Extra-lineASgrowthstillpending; noentireτ2classification/closedexceptioncoverage. NoCAS/finite-sampleproof.','seconds':time.monotonic()-st}
Path(outprefix+'_split.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k in ['status','original_Q_rank','plane_conic_space_rank','primitive_extra_line_quadric_ABC','minus_discriminant_exact_square','new_split_unit_domain_factors','seconds']},flush=True)

globalfamilies=json.load(open('work/6251_tau2_global_extra_families.json'))['families'];rootreports=[];roots=[]
def value_at(poly):
 out=fmpq(0)
 for co in reversed(poly):out=out*fixed_k+fmpq(co)
 return out
def enccomplex(v):return {'real':list(map(str,v.real.coeffs())),'imag':list(map(str,v.imag.coeffs())),'den':list(map(str,v.den.coeffs()))}
for family in globalfamilies:
 ZZ=[GaussianFraction(K,fmpq_poly([value_at(v[0])]),fmpq_poly([value_at(v[1])]),P1,False)for v in family['all_original12_top_coordinates_gaussian_polynomials']]
 RR,piv,_=rref([row+[v]for row,v in zip(extra_top,ZZ)],2);assert piv==[0,1];coords=[RR[j][2]for j in range(2)]
 assert all(sum((row[j]*coords[j]for j in range(2)),z)==v for row,v in zip(extra_top,ZZ)),'GLOBAL_FAMILY_NOT_ON_FIXED_EXTRA_LINE'
 aa,bb,cc=map(F,nums);u,v=coords;assert aa*u*u+bb*u*v+cc*v*v==z,'GLOBAL_FAMILY_NOT_ROOT_OF_FIXED_LINE_QUADRIC'
 roots.append(coords);rootreports.append({'branch':family['branch_sign'],'line_coordinates':list(map(enccomplex,coords))})
(u,v),(U,V)=roots;assert u*V-U*v,'TWO_GLOBAL_FAMILY_POINTS_COINCIDE'
coef=[v*V,-(v*U+u*V),u*U];abc=list(map(F,nums));hit=next(j for j in range(3)if coef[j]);scalar=abc[hit]/coef[hit];assert scalar and all(a==scalar*c for a,c in zip(abc,coef)),'FIXED_BINARY_FACTORIZATION_NOT_EXHAUSTIVE'
report={'status':'PASS_FIXED_TAU2_AXIS_ALL_ORIGINAL_PUNIT_CANDIDATES_IN_PARENT_PLANE_OR_TWO_GLOBAL_NON_AS_FAMILIES','k':str(fixed_k),'tau':'2','full_original_necessity_kernel_dimension':5,'all12_plane_containment_checked':True,'all6_cross_product_originalQ_memberships':True,'global_extra_family_roots':rootreports,'two_distinct_global_family_roots_exhaust_binary_quadric':True,'all_original_candidates_NONAS_by_plane768_and_globalfamilies779':True,'split_report':out,'scope':'Fixed coefficient only; needs fresh original all1360x3 identities plus small9to6and6to5 all495/126 integer necessity proofs. Parent768 plane and779globalfamilies prove ASabsence, no allclosed tau2 exhaustion asserted.','seconds':time.monotonic()-st}
Path(outprefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'k',fixed_k,'seconds',report['seconds'],flush=True)
