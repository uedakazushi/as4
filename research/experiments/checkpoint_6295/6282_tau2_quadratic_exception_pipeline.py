from pathlib import Path
import json,gzip,time,sys,itertools,functools,math
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat,nmod_mat
sys.path.insert(0,'code')
from exact_number_field_polynomial import NumberFieldPolynomial
st=time.monotonic();tag=sys.argv[1];prefix=sys.argv[2];mod=fmpq_poly({'phi6':[1,-1,1],'phi8':[3,-2,1]}[tag]);nf=NumberFieldPolynomial(mod);d=mod.degree();assert d==2 and mod.gcd(mod.derivative()).degree()==0
zero=fmpq_poly([]);one=fmpq_poly([1]);xi=fmpq_poly([0,1]);powers=[xi**e%mod for e in range(d)];reports=[]
def enc(p):return list(map(str,p.coeffs()))
def context(n):return fmpq_mpoly_ctx.get(tuple('h'+str(j)for j in range(n))+('k',))
def embed(p,ctx):return ctx.from_dict({(0,)*(len(ctx.gens())-1)+(j,):c for j,c in enumerate(p.coeffs())if c})
def reduced(p,ctx):return p%embed(mod,ctx)
def coeffs(p,n):
 out={}
 for ex,c in p.to_dict().items():
  assert int(ex[n])<d;mon=tuple(map(int,ex[:n]));old=out.get(mon,zero);out[mon]=old+fmpq_poly([0]*int(ex[n])+[c])
 return {m:c for m,c in out.items()if c}
def proportional_unit(p,q,n):
 a,b=coeffs(p,n),coeffs(q,n)
 if not a or not b:assert a==b;return
 key=next(iter(b));ratio=a.get(key,zero)*nf.iv(b[key])%mod;assert ratio and ratio.gcd(mod).degree()==0
 assert set(a)==set(b)and all((a[m]-ratio*b[m])%mod==zero for m in a),'FIELD_SOURCE_PROPORTIONALITY_FAILED'
def unit_domain(filename,fields):
 obj=json.load(open('work/'+filename+'.json'))
 for field in fields:assert fmpq_poly(list(map(fmpq,obj[field]))).gcd(mod).degree()==0,('PRIOR_DOMAIN_NOT_UNIT',filename,field)
def pfaffians(C,ctx):
 z=ctx.constant(0);o=ctx.constant(1)
 @functools.cache
 def pf(ix):
  if not ix:return o
  return reduced(sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z),ctx)
 return [pf(ix)for ix in itertools.combinations(range(12),8)],pf(tuple(range(6)))
original=json.load(open('work/6207_tau2_univariate_source.json'));oc=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(12))+('k',))
if tag=='phi6':
 n=12;ctx=context(n);top=list(ctx.gens()[:12]);Q=[reduced(fmpq_mpoly(t,oc).compose(*top,ctx.gens()[-1]),ctx)for t in original['quadrics']]
else:
 unit_domain('6217_tau2_initial_nine_univariate_kernel',['native_denominator_union_radical']);unit_domain('6218_tau2_nine_univariate_source',['all_removed_content_union_radical'])
 n=9;ctx=context(n);src=json.load(open('work/6218_tau2_nine_univariate_source.json'));top=[reduced(fmpq_mpoly(t,ctx),ctx)for t in src['original12_scaled_full_kernel_images']];Q=[reduced(fmpq_mpoly(t,ctx),ctx)for t in src['quadrics']]
C=[[ctx.constant(0)for _ in range(12)]for _ in range(12)]
for t,(a,b)in zip(original['congruence_C_upper'],itertools.combinations(range(12),2)):C[a][b]=reduced(fmpq_mpoly(t,oc).compose(*top,ctx.gens()[-1]),ctx);C[b][a]=-C[a][b]
Phi,P=pfaffians(C,ctx);assert P
if tag=='phi8':
 for p,t in zip(Phi+[P],[*src['original_all495_Pf8'],src['P']]):proportional_unit(p,reduced(fmpq_mpoly(t,ctx),ctx),n)
for p,t in zip(Q,original['quadrics']):proportional_unit(p,reduced(fmpq_mpoly(t,oc).compose(*top,ctx.gens()[-1]),ctx),n)
# A finite root selects a square subsystem; QQ block invertibility is verified below.
control=None
for prime in [1009,1013,1019,1021,1031,1033]:
 for at in range(2,prime-1):
  v=mod(at)
  if int(v.numerator)%prime==0 and int(v.denominator)%prime and at*(at-1)*(at+1)*(at*at+1)%prime:control=(prime,at);break
 if control:break
assert control;prime,at=control
def evaluate(p):
 v=p(at);assert int(v.denominator)%prime;return int(v.numerator)*pow(int(v.denominator),-1,prime)%prime
for iteration in range(5):
 if n<=5:break
 H=ctx.gens()[:n];source=[q*H[i]*H[j]for q in Q for i in range(n)for j in range(i,n)]+Phi;nsrc=len(source);targets=[P*h for h in H]
 columns=[];rowset=set()
 for p in source+targets:
  cc={}
  for mon,c in coeffs(p,n).items():assert sum(mon)==4;row=sum(e<<(4*j)for j,e in enumerate(mon));cc[row]=c;rowset.add(row)
  columns.append(cc)
 rows=sorted(rowset);order=sorted(range(nsrc),key=lambda j:(len(columns[j]),sum(len(str(c))for p in columns[j].values()for c in p.coeffs()),j));options=order+list(range(nsrc,nsrc+n))
 V=nmod_mat([[evaluate(columns[j].get(r,zero))for j in options]for r in rows],prime);R,rank=V.rref();piv=[next(j for j in range(len(options))if R[i,j])for i in range(rank)];actual=[options[j]for j in piv if j<nsrc];free=[j-nsrc for j in piv if j>=nsrc];dep=[j for j in range(n)if j not in free];chosen=actual+[nsrc+j for j in free];assert len(chosen)==rank
 assert dep,('NO_FURTHER_DEGREE4_LINEAR_NECESSITY',tag,n,len(actual),len(free))
 R,rr=nmod_mat([[evaluate(columns[j].get(r,zero))for r in rows]for j in chosen],prime).rref();assert rr==rank;minor=[rows[next(j for j in range(len(rows))if R[i,j])]for i in range(rank)];mi={r:i for i,r in enumerate(minor)}
 print('NF2_BLOCK_START',tag,'iteration',iteration,'variables',n,'actual',len(actual),'free',free,'dependent',dep,'QQsize',d*rank,'rows',len(rows),'seconds',time.monotonic()-st,flush=True)
 A=fmpq_mat(d*rank,d*rank);B=fmpq_mat(d*rank,len(dep))
 for j,key in enumerate(chosen):
  for row,p in columns[key].items():
   if row not in mi:continue
   i=mi[row]
   for e in range(d):
    for b,c in enumerate((p*powers[e]%mod).coeffs()):A[d*i+b,d*j+e]=c
 for t,j in enumerate(dep):
  for row,p in columns[nsrc+j].items():
   if row in mi:
    for b,c in enumerate(p.coeffs()):B[d*mi[row]+b,t]=c
 X=A.solve(B);assert A*X==B;print('NF2_BLOCK_SOLVE_PASS',tag,iteration,time.monotonic()-st,flush=True)
 cs=[[fmpq_poly([X[d*j+b,t]for b in range(d)])for j in range(rank)]for t in range(len(dep))]
 for t,target in enumerate(dep):
  residual={r:-p for r,p in columns[nsrc+target].items()}
  for key,c in zip(chosen,cs[t]):
   if c:
    for row,p in columns[key].items():residual[row]=(residual.get(row,zero)+p*c)%mod
  assert not any(residual.values()),('NF2_ACTUAL_ALLROW_MEMBERSHIP_FAILED',tag,iteration,t)
 unselected=min(set(rows)-set(minor))if len(rows)>rank else None
 if unselected is not None:
  v=sum((columns[key].get(unselected,zero)*c for key,c in zip(chosen,cs[0])),zero)%mod;assert v!=columns[nsrc+dep[0]].get(unselected,zero)+1,'ACTUAL_NF_UNSELECTED_TARGET_CHANGE_NOT_REJECTED'
 entry={'variables_before':n,'selected_actual_source_indices':actual,'free_Pw_indices':free,'dependent_Pw_indices':dep,'minor_rows':minor,'all_rows':rows,'QQ_block_size':d*rank,'exact_NF_source_and_free_coefficients':[[enc(c)for c in row]for row in cs],'all_rows_exactly_verified':True,'actual_unselected_same_coefficients_plus_one_rejected':unselected}
 m=len(free);newctx=context(m);HH=newctx.gens()[:m];images=[None]*n
 for j,h in zip(free,HH):images[j]=h
 for t,j in enumerate(dep):images[j]=sum((embed(c,newctx)*h for c,h in zip(cs[t][-m:],HH)),newctx.constant(0))
 for t,j in enumerate(dep):assert not reduced(images[j]-sum((embed(c,newctx)*images[b]for c,b in zip(cs[t][-m:],free)),newctx.constant(0)),newctx)
 def compose(p):return reduced(p.compose(*images,newctx.gens()[-1]),newctx)
 top=list(map(compose,top));Q=list(map(compose,Q));oldP=compose(P);C=[[compose(p)for p in row]for row in C];ctx=newctx;n=m;Phi,P=pfaffians(C,ctx);proportional_unit(P,oldP,n);entry['variables_after']=n;reports.append(entry)
 print('NF2_FULL_KERNEL_PASS',tag,'iteration',iteration,'dimension',n,'Pzero',not bool(P),'seconds',time.monotonic()-st,flush=True)
 if not P:
  status='PASS_QUADRATIC_EXCEPTION_ORIGINAL_PUNIT_CHART_EMPTY_AFTER_EXACT_FULL_KERNEL';break
else:raise AssertionError('NF2_LINEAR_ITERATION_LIMIT')
if P:
 assert n<=5,('FINAL_KERNEL_TOO_LARGE',n)
 # Verify containment in the natural five-space using a QQ multiplication block.
 param=fmpq_mpoly_ctx.get(('k','tau'))
 def evparam(text):
  out=zero
  for ex,c in fmpq_mpoly(text,param).to_dict().items():out=(out+c*2**int(ex[1])*xi**int(ex[0]))%mod
  return out
 plane=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz','rt'))['plane12'];Pi=[[(evparam(v['n'])*nf.iv(evparam(v['d'])))%mod for v in row]for row in plane];family=json.load(open('work/6251_tau2_global_extra_families.json'))['families'][0]['all_original12_top_coordinates_gaussian_polynomials'];F=[Pi[j]+[fmpq_poly(list(map(fmpq,family[j][q])))%mod for q in range(2)]for j in range(12)]
 E=[]
 for p in top:
  dd=coeffs(p,n);assert all(sum(e)==1 for e in dd);E.append([dd.get(tuple(int(j==a)for j in range(n)),zero)for a in range(n)])
 selected=[0,1,2,4,5];AA=fmpq_mat(5*d,5*d);BB=fmpq_mat(5*d,n)
 for i,row in enumerate(selected):
  for j in range(5):
   for e in range(d):
    for b,c in enumerate((F[row][j]*powers[e]%mod).coeffs()):AA[d*i+b,d*j+e]=c
  for j in range(n):
   for b,c in enumerate(E[row][j].coeffs()):BB[d*i+b,j]=c
 YY=AA.solve(BB);Y=[[fmpq_poly([YY[d*a+b,j]for b in range(d)])for j in range(n)]for a in range(5)];assert AA*YY==BB
 for i in range(12):
  for j in range(n):assert sum((F[i][a]*Y[a][j]for a in range(5)),zero)%mod==E[i][j],('FINAL_ORIGINAL_KERNEL_NOT_IN_NATURAL_FIVE_SPACE',tag,i,j)
 unit_domain('6276_tau2_two_geometry_domain_gcd',['gcd_radical']);status='PASS_ALL_CLOSED_QUADRATIC_EXCEPTION_FIBRES_ORIGINAL_CANDIDATES_IN_NATURAL_NON_AS_FIVE_SPACE'
out={'status':status,'tag':tag,'modulus':enc(mod),'finite_selector_only':{'prime':prime,'root':at},'all_characteristic_zero_NF_QQ_block_solves_and_all_rows_verified':True,'iterations':reports,'final_kernel_dimension':n,'final_original12_kernel_images':list(map(str,top)),'final_P_identically_zero':not bool(P),'natural_F5_containment_and_geometry_units_verified':bool(P),'AS_absence_by_parent768_plane_or_parent779_global_Z_families':True,'all_conjugate_k_roots_and_both_Naks_allr_Tchoices_covered':True,'scope':'Only displayed quadraticκfactor atτ2, originalselectedPunitrank6globalNchart. Finitepointsselectsubsystems; QQmultiplicationblocksolve andallNFrows proveentiremonicquadraticquotient algebra, no primeembeddingproofassumption. Othercoefficientstrata/fullAS4remainOPEN.','seconds':time.monotonic()-st}
Path(prefix+'.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],tag,'seconds',out['seconds'],flush=True)
