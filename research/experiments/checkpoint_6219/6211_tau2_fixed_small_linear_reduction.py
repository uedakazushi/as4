from pathlib import Path
import json,time,itertools,math,sys,gzip
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq,nmod_mat,fmpq_mat
start=time.monotonic();path=sys.argv[1]if len(sys.argv)>1 else'work/6154_axis_five_model.json';prefix=sys.argv[2]if len(sys.argv)>2 else'work/6155_axis_small_reduction';s=json.load(open(path));nvar=len(s['free_original_coordinate_indices']);ctx=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(nvar)));top=[fmpq_mpoly(t,ctx)for t in s['original12_kernel_images']];Q=[fmpq_mpoly(t,ctx)for t in s['quadrics']];Phi=[fmpq_mpoly(t,ctx)for t in s['original_all495_Pf8']];P=fmpq_mpoly(s['P'],ctx);iterations=[]
def primitive(p):
 if not p:return p
 p*=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));return p/math.gcd(*(abs(int(c))for c in p.to_dict().values()))
for iteration in range(4):
 H=ctx.gens();source=[q*H[i]*H[j]for q in Q for i in range(nvar)for j in range(i,nvar)]+Phi;targets=[P*h for h in H];ns=len(source);mons=sorted({tuple(w.count(i)for i in range(nvar))for w in itertools.combinations_with_replacement(range(nvar),4)})
 def vec(p):
  dd=p.to_dict();assert all(c.denominator==1 for c in dd.values());return[int(dd.get(m,0))for m in mons]
 V=list(map(vec,source+targets));prime=1000000007;order=sorted(range(ns),key=lambda j:(sum(bool(c)for c in V[j]),sum(abs(c).bit_length()for c in V[j]),j));R,rank=nmod_mat([[V[j][i]%prime for j in order+list(range(ns,ns+nvar))]for i in range(len(mons))],prime).rref();piv=[next(j for j in range(ns+nvar)if R[i,j])for i in range(rank)];ids=[order[j]for j in piv if j<ns];free=[j-ns for j in piv if j>=ns];dependent=[j for j in range(nvar)if j not in free];chosen=ids+[ns+j for j in free]
 if not dependent:break
 RR,rr=nmod_mat([[c%prime for c in V[j]]for j in chosen],prime).rref();assert rr==rank;rows=[next(j for j in range(len(mons))if RR[i,j])for i in range(rank)];M=fmpq_mat([[V[j][i]for j in chosen]for i in rows]);rhs=fmpq_mat([[V[ns+j][i]for j in dependent]for i in rows]);solution=M.solve(rhs);identities=[]
 for a,j in enumerate(dependent):
  functions=[solution[i,a]for i in range(rank)];D=math.lcm(*(int(c.denominator)for c in functions));N=[int(c*D)for c in functions]
  for i in range(len(mons)):assert D*V[ns+j][i]==sum(co*V[b][i]for co,b in zip(N,chosen)),('AXIS_SMALL_ALLROWS_FAILED',iteration,j,i)
  identities.append({'dependent_coordinate':j,'combined_source_indices':chosen,'actual_source_indices':ids,'free_Pw_indices':free,'integer_denominator':str(D),'integer_numerators':list(map(str,N)),'all_degree4_rows_verified':len(mons)})
 record={'iteration':iteration,'variables_before':nvar,'original_source_count':ns,'selected_actual_source_count':len(ids),'combined_basis_size':rank,'free_Pw_indices':free,'dependent_Pw_indices':dependent,'identities':identities};iterations.append(record);print('PASS_AXIS_SMALL_ALLROWS','iteration',iteration,'before',nvar,'after',len(free),'allrows',len(mons),'seconds',time.monotonic()-start,flush=True)
 assert free,'EMPTY_PUNIT_CANDIDATE_ALL_COORDINATES_ZERO'
 new=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(len(free))));G=new.gens();images=[None]*nvar
 for i,j in enumerate(free):images[j]=G[i]
 for a,j in enumerate(dependent):images[j]=sum((solution[len(ids)+i,a]*G[i]for i in range(len(free))),new.constant(0))
 Q=[primitive(p.compose(*images))for p in Q];Phi=[primitive(p.compose(*images))for p in Phi];P=primitive(P.compose(*images));assert P;top=[p.compose(*images)for p in top];ctx=new;nvar=len(free)
 if nvar<=2:break
pc=fmpq_mpoly_ctx.get(('k','tau'));k=fmpq(s['k']);tau=fmpq(s['tau']);plane=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz','rt'))['plane12'];planechecks=[];inplane=True
for j,row in enumerate(plane):
 residual=top[j]
 for entry,b in zip(row,[4,5,11]):
  den=fmpq_mpoly(entry['d'],pc)(k,tau);assert den;co=fmpq_mpoly(entry['n'],pc)(k,tau)/den;residual-=co*top[b]
 planechecks.append({'row':j,'residual':str(residual),'zero':not bool(residual)});inplane&=not bool(residual)
report={'status':'PASS_NATIVE_TAU2_FIXED_ORIGINAL_CANDIDATES_FORCED_IN_PARENT_NON_AS_PLANE'if inplane else'PASS_NATIVE_TAU2_FIXED_SMALL_LINEAR_REDUCTIONS_PLANE_PENDING','k':s['k'],'tau':s['tau'],'iterations':iterations,'final_coordinate_count':nvar,'quadrics':list(map(str,Q)),'original_all495_Pf8':list(map(str,Phi)),'P':str(P),'original12_final_kernel_images':list(map(str,top)),'all12_parent_plane_coordinate_identities':planechecks,'all_plane_denominators_nonzero':True,'original_Punit_rank6_candidates_non_AS_by_parent768':inplane,'scope':'Char0QQ positiveexactsourceidentities, selectedminorsonlydiscovery andALLdegree4rowintegerschecked. CombinedfreePw movedtoLHS beforePunitlinearnecessities; entirekernels haveunitdependentblocks. All12originaltopcoordinateplaneidentities literalQQ, tau=2!=4. Needsfreshsource/largeall1360rowwitness/actualnegative/permanentproof beforeformalregistration.','seconds':time.monotonic()-start}
Path(prefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'finaldim',nvar,'seconds',report['seconds'],flush=True)
