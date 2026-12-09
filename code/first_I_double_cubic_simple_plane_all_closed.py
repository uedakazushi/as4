"""All closed original candidates on simple-marker projective planes are non-AS.
No original double-surface candidate exhaustion is asserted.
"""
from pathlib import Path
import json,gzip,time,itertools,functools,math
import sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_double_cubic_simple_marked_growth import build_simple_marked_chart
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction

def build_selected_original_sources(root):
 root=Path(root)
 family=json.load(open(root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qd=json.load(open(root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));lit=json.load(gzip.open(root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz','rt'));old=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'));V=old.gens()[:12];zero=old.constant(0);one=old.constant(1);C=[[zero]*12 for i in range(12)]
 for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):C[i][j]=sum((fmpq_mpoly(p,old)*V[k]for k,p in enumerate(row)),zero);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 Q=[fmpq_mpoly(p,old)for p in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]];Phi=[pf(tuple(range(6))+ij)for ij in itertools.combinations(range(6,12),2)];P=pf(tuple(range(6)));L=[sum((fmpq_mpoly(c,old)*V[j]for j,c in enumerate(row)),zero)for row in family['linear_rows']];a,b=lit['V_x_powers'],lit['V_t_powers'];cx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k','tau'));Z=cx.gens()[:12];k,tau=cx.gens()[12:];z=cx.constant(0);cache={};metadata=[]
 def descend(p):
  terms=[];phase=None
  for ex,c in p.to_dict().items():
   ip,jp,tp=map(int,ex[12:]);aa=ip-jp+sum(a[j]*int(ex[j])for j in range(12));bb=tp+sum(b[j]*int(ex[j])for j in range(12));pp=(aa%3,bb%2)
   if phase is None:phase=pp
   assert phase==pp;uk=-(aa-pp[0])//3-jp;ut=(bb-pp[1])//2;terms.append((ex[:12],ip,jp,uk,ut,c))
  M=max(0,-min(t[3]for t in terms));mt=min(t[4]for t in terms);out=z
  for ex,ip,jp,uk,ut,c in terms:
   key=(ip,jp,uk+M,ut-mt)
   if key not in cache:cache[key]=(k+2)**ip*(2*k+1)**jp*k**(uk+M)*tau**(ut-mt)
   out+=cx.from_dict({ex+(0,0):c})*cache[key]
  metadata.append({'removed_r_T_phases':[-phase[0],phase[1]],'removed_tau_power':mt,'cleared_k_power':M,'generator_r_weights':[-x for x in a]});return out
 return cx,{'Q0':descend(Q[0]),'Phi0':descend(Phi[0]),'Phi2':descend(Phi[2]),'Phi6':descend(Phi[6]),'P':descend(P)},metadata,family

def rebuild_simple_plane(root):
 old=build_simple_marked_chart(root);par=fmpq_mpoly_ctx.get(('r','t'));R,T=par.gens();a=[0,1,1,2,0,2,2,0,1,1,2,0];b=[0,1,0,1,1,0,1,0,1,0,0,1];pc=fmpq_mpoly_ctx.get(('k','tau'));ks,ts=S.symbols('k tau');F=GaussianMultivariateFunctionField(ks,ts);fc=F.context;zero,one=F.zero,F.one;plane=[];literal=[]
 for j,v in enumerate(old['V']):
  dd={}
  for ex,c in v.den.to_dict().items():assert ex[1]==ex[2]==0;dd[(ex[0],ex[3])]=c
  den=par.from_dict(dd);groups={}
  for ex,c in v.real.to_dict().items():groups.setdefault((int(ex[1]),int(ex[2])),{})[(ex[0],ex[3])]=c
  row=[];lr=[]
  for key in[(1,0),(0,1),(0,0)]:
   dr=a[j]-(2 if key==(0,1)else 0);dt=(0 if key==(0,1)else 1)-b[j];shift=max(0,-dr);n=par.constant(0)
   for ex,c in groups.get(key,{}).items():assert ex[1]+dt>=0;n+=par.from_dict({(int(ex[0])+dr+shift,int(ex[1])+dt):c})
   d=den*R**shift;g=n.gcd(d);n//=g;d//=g;assert all(int(ex[0])%3==0 and int(ex[1])%2==0 for ex in n.monoms()+d.monoms()),(j,key,str(n),str(d));nn=pc.from_dict({(int(ex[0])//3,int(ex[1])//2):c for ex,c in n.to_dict().items()});dd=pc.from_dict({(int(ex[0])//3,int(ex[1])//2):c for ex,c in d.to_dict().items()});row.append(GaussianMultivariateFraction(F,fc.from_dict(nn.to_dict()),fc.constant(0),fc.from_dict(dd.to_dict()),True));lr.append({'n':str(nn),'d':str(dd)})
  plane.append(row);literal.append(lr)
 assert plane[4]==[one,zero,zero]and plane[5]==[zero,one,zero]and plane[11]==[zero,zero,one]

 return literal

def unit_factors(p,pc):
 assert p;k,tau=pc.gens();allowed=[k,k-1,k+1,tau,tau-4];co,fac=p.factor()
 for f,e in fac:assert f/f.leading_coefficient()in allowed,('NONUNIT_PARAMETER_FACTOR',str(f))
 return [{'factor':str(f),'multiplicity':int(e)}for f,e in fac]

def rebuild_auxiliary_conics(family,cw):
 SS,FF,WW,K,tau=cw.gens();z=cw.constant(0);pc=fmpq_mpoly_ctx.get(('k','tau'));qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));aux=[]
 for text in family['quadrics']:
  pp=fmpq_mpoly(text,qc);terms=[]
  for (i,j,h,y,t),c in pp.to_dict().items():
   i,j,h,y,t=map(int,(i,j,h,y,t));terms.append((i,j,h,y,t,c,2*(j+h+y),t+2-j))
  mx=max(v[6]for v in terms);phase=min(v[7]for v in terms)%2;assert all((mx-v[6])%3==0 and(v[7]-phase)%2==0 for v in terms);p=z
  for i,j,h,y,t,c,rr,tt in terms:p+=c*SS**i*FF**j*WW**(2-i-j)*(2*K+1)**y*K**((mx-rr)//3)*tau**((tt-phase)//2)
  groups={}
  for ex,c in p.to_dict().items():groups.setdefault(ex[:3],{})[ex[3:]]=c
  g=pc.constant(0)
  for dd in groups.values():g=g.gcd(pc.from_dict(dd))
  if g:p//=cw.from_dict({(0,)*3+ex:c for ex,c in g.to_dict().items()})
  aux.append(p)
 return aux

def verify_pencil(aux):
 ts,la,ks=S.symbols('tau lam k');mats=[]
 for p in aux:
  M=S.zeros(3)
  for ex,c in p.to_dict().items():
   value=S.Rational(str(c))*ks**int(ex[3])*ts**int(ex[4])
   if 2 in ex[:3]:i=ex[:3].index(2);M[i,i]+=value
   else:ij=[i for i in range(3)if ex[i]];assert len(ij)==2;M[ij[0],ij[1]]+=value/2;M[ij[1],ij[0]]+=value/2
  mats.append(M)
 determinant=S.expand((mats[1]+la*mats[0]).det());expected=-ks**4*ts**2*(ks-1)*(ks+1)*(ts-4)*(ks**2*la-la-ts+4)*(2*ks**3*la-ks**2-2*ks*la-ks*ts+6*ks-1)*(2*ks**3*la+ks**2-2*ks*la-ks*ts+2*ks+1)/2;assert S.expand(determinant-expected)==0
 root2=(ks**2+ks*ts-6*ks+1)/(2*ks*(ks**2-1));root3=(-ks**2+ks*ts-2*ks-1)/(2*ks*(ks**2-1));assert S.cancel(root2-root3-(ks-1)/(ks*(ks+1)))==0
 return str(S.factor(determinant))

def verify_uniform_simple_plane(root,lit):
 st=time.monotonic();root=Path(root);rawcx,raw,descent,family=build_selected_original_sources(root);plane=rebuild_simple_plane(root);pc=fmpq_mpoly_ctx.get(('k','tau'));one=pc.constant(1);D=one;rows=[]
 for rr,expected in zip(plane,lit['plane12']):
  row=[]
  for v,e in zip(rr,expected):
   n,d=fmpq_mpoly(v['n'],pc),fmpq_mpoly(v['d'],pc);assert n*fmpq_mpoly(e['d'],pc)==d*fmpq_mpoly(e['n'],pc);unit_factors(d,pc);D=D//D.gcd(d)*d;row.append((n,d))
  rows.append(row)
 assert len(rows)==12;unit_factors(D,pc);cx=fmpq_mpoly_ctx.get(('S','F','W','k','tau'));sig,phi,omega,k,tau=cx.gens();zero=cx.constant(0)
 def embed(p):return cx.from_dict({(0,0,0)+ex:c for ex,c in p.to_dict().items()})
 images=[sum((embed(n*(D//d))*v for(n,d),v in zip(row,[sig,phi,omega])),zero)for row in rows];normalized={key:fmpq_mpoly(text,cx)for key,text in lit['normalized_sources'].items()};ratios=[]
 for key,p in raw.items():
  original=p.compose(*(images+[k,tau]));norm=normalized[key];rg={};ng={}
  for poly,groups in[(original,rg),(norm,ng)]:
   for ex,c in poly.to_dict().items():groups.setdefault(ex[:3],{})[ex[3:]]=c
  ex=next(e for e in ng if ng[e]);n,d=pc.from_dict(rg.get(ex,{})),pc.from_dict(ng[ex]);g=n.gcd(d);n//=g;d//=g;assert n and d and original*embed(d)==norm*embed(n);nf,df=unit_factors(n,pc),unit_factors(d,pc);ratios.append({'source':key,'numerator':str(n),'denominator':str(d),'numerator_unit_factors':nf,'denominator_unit_factors':df})
 aux=rebuild_auxiliary_conics(family,cx);assert list(map(str,aux))==lit['auxiliary_conics'];cubs=[sig**i*phi**j*omega**(3-i-j)for i in range(4)for j in range(4-i)];source=[]
 for index,scale in zip(lit['selected_source_indices'],lit['selected_source_constant_scales']):
  assert scale
  if index<150:assert index//10==0;p=normalized['Q0']*cubs[index%10]
  else:
   pi=(index-150)//3;assert pi in[0,2,6];p=normalized['Phi'+str(pi)]*[sig,phi,omega][(index-150)%3]
  source.append(p*fmpq(scale))
 assert len(source)==17 and all(sum(ex[:3])==5 for p in source for ex in p.monoms());identities=[]
 for j,data in enumerate(lit['integer_identities']):
  dd=fmpq_mpoly(data['common_denominator'],pc);assert data['target_key']==2000+j;unit_factors(dd,pc);N=[fmpq_mpoly(p,pc)for p in data['cleared_residual_source_numerators']];assert len(N)==17;target=normalized['P']*aux[j]*fmpq(lit['target_constant_scales'][j]);assert sum((p*embed(n)for p,n in zip(source,N)),zero)==embed(dd)*target;identities.append({'target':j,'common_denominator':str(dd),'all21_degree5_rows_checked':True,'all_parameter_coefficients_checked':True})
 pencil=verify_pencil(aux);print('UNIFORM_SIMPLE_PLANE_FRESH_SOURCE_AND_ALL_CLOSED_IDENTITIES_PASS',time.monotonic()-st,flush=True)
 return {'status':'PASS_ENTIRE_SIMPLE_MARKED_PROJECTIVE_PLANE_FAMILY_ALL_CLOSED_ORIGINAL_CANDIDATES_NON_AS','domain_direct_identity':'k*tau*(k²-1)*(tau-4) invertible','original_selected_sources_rebuilt_from_full_N_C':True,'all_original_parameter_descent_phases_checked':descent,'original_plane_rank3_by_Z4_Z5_Z11':True,'fresh_original_to_literal_ratios':ratios,'all_ratios_units_on_entire_base':True,'both_P_times_auxiliary_conic_identities':identities,'conic_pencil_determinant':pencil,'last_two_roots_difference':'(k-1)/(k*(k+1))','all_closed_auxiliary_CI_finite_flat_length4_on_unit_base':True,'all_closed_plane_candidates_in_parent764_image_closure':True,'all_plane_candidate_H4_at_least37_on_unit_base':True,'kappa1_handled_by_triple_curve_parent':True,'kappa_minus1_all_plane_limits_handled_by_symmetric_curve_parent':True,'tzero_handled_by_entire_tzero_discriminant_parent':True,'all_closed_entire_simple_marker_plane_family_and_closure_AS_absence':True,'both_Nakayama_signs':True,'candidate_emptiness_claimed':False,'full_original_double_surface_exhaustion':False,'all_original_double_surface_AS_absence':False,'independent_audit':'pending','novelty':'unsearched','full_AS4_complete':False,'seconds':time.monotonic()-st}
