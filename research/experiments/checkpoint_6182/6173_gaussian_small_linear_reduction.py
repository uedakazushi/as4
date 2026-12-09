from pathlib import Path
import json,time,itertools,math,gzip
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq,nmod_mat,fmpq_mat,fmpq_poly
st=time.monotonic();s=json.load(open('work/6172_gaussian_seven_model.json'));nvar=len(s['free_original_coordinate_indices']);ctx=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(nvar))+('i',));Q=[fmpq_mpoly(t,ctx)for t in s['quadrics']];Phi=[fmpq_mpoly(t,ctx)for t in s['original_all495_Pf8']];P=fmpq_mpoly(s['P'],ctx);top=[fmpq_mpoly(t,ctx)for t in s['original12_kernel_images']];iterations=[]
def reduce(p):
 d={}
 for ex,c in p.to_dict().items():
  key=tuple(map(int,ex[:-1]))+(int(ex[-1])%2,);d[key]=d.get(key,fmpq(0))+c*(-1)**(int(ex[-1])//2%2)
 return p.context().from_dict(d)
def primitive(p):
 p=reduce(p)
 if not p:return p
 p*=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));return p/math.gcd(*(abs(int(c))for c in p.to_dict().values()))
for iteration in range(4):
 H=ctx.gens()[:-1];source=[q*H[i]*H[j]for q in Q for i in range(nvar)for j in range(i,nvar)]+Phi;targets=[P*h for h in H];ns=len(source);mons=sorted({tuple(w.count(i)for i in range(nvar))for w in itertools.combinations_with_replacement(range(nvar),4)})
 def vec(p):
  d={}
  for ex,c in p.to_dict().items():assert c.denominator==1 and sum(ex[:-1])==4 and ex[-1] in[0,1];d.setdefault(tuple(ex[:-1]),[0,0])[int(ex[-1])]+=int(c)
  return[d.get(m,[0,0])for m in mons]
 V=list(map(vec,source+targets));prime=1000000009;root=430477711;ev=lambda ab:(ab[0]+root*ab[1])%prime
 order=sorted(range(ns),key=lambda j:(sum(any(ab)for ab in V[j]),sum(abs(c).bit_length()for ab in V[j]for c in ab),j))
 R,rank=nmod_mat([[ev(V[j][i])for j in order+list(range(ns,ns+nvar))]for i in range(len(mons))],prime).rref();piv=[next(j for j in range(ns+nvar)if R[i,j])for i in range(rank)];ids=[order[j]for j in piv if j<ns];free=[j-ns for j in piv if j>=ns];dep=[j for j in range(nvar)if j not in free];chosen=ids+[ns+j for j in free]
 if not dep:
  print('NO_FURTHER_GAUSSIAN_LINEAR_NECESSITIES_FOUND',nvar,rank,flush=True);break
 RR,rr=nmod_mat([[ev(ab)for ab in V[j]]for j in chosen],prime).rref();assert rr==rank;rows=[next(j for j in range(len(mons))if RR[i,j])for i in range(rank)]
 M=fmpq_mat(2*rank,2*rank);rhs=fmpq_mat(2*rank,len(dep))
 for a,r in enumerate(rows):
  for b,j in enumerate(chosen):
   re,im=V[j][r];M[2*a,2*b]=re;M[2*a,2*b+1]=-im;M[2*a+1,2*b]=im;M[2*a+1,2*b+1]=re
  for b,j in enumerate(dep):rhs[2*a,b]=V[ns+j][r][0];rhs[2*a+1,b]=V[ns+j][r][1]
 print('GAUSSIAN_SMALL_EXACT_DOUBLED_SOLVE_BEGIN',iteration,'n',rank,'nt',len(dep),'seconds',time.monotonic()-st,flush=True)
 sol=M.solve(rhs);identities=[]
 for a,j in enumerate(dep):
  cs=[(sol[2*b,a],sol[2*b+1,a])for b in range(rank)];D=math.lcm(*(int(v.denominator)for ab in cs for v in ab));N=[(int(re*D),int(im*D))for re,im in cs]
  for r in range(len(mons)):
   re=im=0
   for (nr,ni),b in zip(N,chosen):
    fr,fi=V[b][r];re+=nr*fr-ni*fi;im+=nr*fi+ni*fr
   assert [re,im]==[D*c for c in V[ns+j][r]],('SMALL_GAUSSIAN_ALL_ROWS_REJECT',iteration,j,r)
  identities.append({'dependent_coordinate':j,'combined_source_indices':chosen,'actual_source_indices':ids,'free_Pw_indices':free,'positive_integer_denominator':str(D),'Gaussian_integer_numerators':[[str(re),str(im)]for re,im in N],'all_degree4_rows_verified':len(mons)})
 iterations.append({'iteration':iteration,'variables_before':nvar,'original_source_count':ns,'selected_actual_source_count':len(ids),'combined_basis_size':rank,'free_Pw_indices':free,'dependent_Pw_indices':dep,'identities':identities})
 print('PASS_GAUSSIAN_SMALL_ALL_INTEGER_ROWS',iteration,'before',nvar,'after',len(free),'rows',len(mons),'seconds',time.monotonic()-st,flush=True);assert free
 new=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(len(free)))+('i',));G=new.gens()[:-1];ii=new.gens()[-1];images=[None]*nvar
 for a,j in enumerate(free):images[j]=G[a]
 for a,j in enumerate(dep):images[j]=sum(((sol[2*(len(ids)+b),a]+ii*sol[2*(len(ids)+b)+1,a])*G[b]for b in range(len(free))),new.constant(0))
 Q=[primitive(p.compose(*images,ii))for p in Q];Phi=[primitive(p.compose(*images,ii))for p in Phi];P=primitive(P.compose(*images,ii));assert P;top=[reduce(p.compose(*images,ii))for p in top];ctx=new;nvar=len(free)
 if nvar<=2:break
pc=fmpq_mpoly_ctx.get(('k','tau'));mod=fmpq_poly([1,0,1]);kk=fmpq_poly([0,1])
def evparam(text):
 p=fmpq_mpoly(text,pc);v=fmpq_poly([])
 for ex,c in p.to_dict().items():v=(v+c*kk**int(ex[0])*fmpq(2)**int(ex[1]))%mod
 return v
plane=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz','rt'))['plane12'];checks=[];ii=ctx.gens()[-1]
for j,row in enumerate(plane):
 residual=top[j]
 for e,b in zip(row,[4,5,11]):
  den=evparam(e['d']);assert den;inv=fmpq_poly([den[0],-den[1]])/(den[0]**2+den[1]**2);co=evparam(e['n'])*inv%mod;residual-=reduce((co[0]+co[1]*ii)*top[b])
 residual=reduce(residual);checks.append({'row':j,'residual':str(residual),'zero':not bool(residual)})
out={'status':'PASS_GAUSSIAN_SMALL_NECESSARY_LINEAR_REDUCTIONS_ALL_INTEGER_ROWS','coefficient_field':'QQ(i),i²=-1,k=i,tau2; both embeddings','iterations':iterations,'final_coordinate_count':nvar,'original12_final_kernel_images':list(map(str,top)),'quadrics':list(map(str,Q)),'original_all495_Pf8':list(map(str,Phi)),'P':str(P),'all12_parent_plane_coordinate_checks':checks,'all_candidates_forced_in_parent_plane':all(c['zero']for c in checks),'scope':'Every additional necessity proven by all homogeneous degree4 real/imag integer coefficient rows; freePw movedLEFT; fullkernels unitdependentblocks. No candidate count or AS assertion yet.','seconds':time.monotonic()-st}
Path('work/6173_gaussian_small_reduction.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'finaldim',nvar,'inplane',out['all_candidates_forced_in_parent_plane'],'seconds',out['seconds'],flush=True)
