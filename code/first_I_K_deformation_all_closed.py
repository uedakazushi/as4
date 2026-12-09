"""Source-bound complete AS criterion on the two-parameter K surface.

Two exact generic filtrations, four actual parameter charts, resultants,
number-field saturation and 23 complete positive local unit certificates
cover all closed parameters off the already excluded discriminant.
"""
from pathlib import Path
import json,time,hashlib,itertools
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx,nmod_poly,fq_default_ctx,fmpz_mod_poly_ctx
from first_I_K_deformation_Z2_all_closed import build_gaussian_K_point_model
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from exact_number_field_polynomial import NumberFieldPolynomial
from finite_extension_product import FiniteExtension,Product
from finite_quadratic_residue_product import quadratic_pivot_certificate
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError

def canonical(obj):return json.loads(json.dumps(obj))
def build_surface_filtration(root):
 m=build_gaussian_K_point_model(root);F,Q,W,points,coordinate_data=[m[n]for n in ['F','Q','W','points','coordinate_data']]
 ref=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json').read_text())
 spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
 Qdata={'representatives':{deg:[{word:Q(co)for word,co in row.items()}for row in rows]for deg,rows in coordinate_data['representatives'].items()},'coordinates':{deg:[[Q(co)for co in row]for row in rows]for deg,rows in coordinate_data['coordinates'].items()}}
 p=1009;im=469;at=(2,3);eta=245;assert (im*im+1)%p==0
 def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def pol(pp):return sum(rat(c)*pow(at[0],int(ex[0]),p)*pow(at[1],int(ex[1]),p)for ex,c in pp.to_dict().items())%p
 def base(v):return(pol(v.real)+im*pol(v.imag))*pow(pol(v.den),-1,p)%p
 assert (eta*eta-base(Q.square))%p==0
 sample=lambda v:(base(v.a)+eta*base(v.b))%p
 return locals()

def source_leaves(model):
 def leaves(v):
  if isinstance(v,GaussianMultivariateFraction):yield v
  else:yield from leaves(v.a);yield from leaves(v.b)
 for v in model['W']+[v for pt in model['points']for v in pt]+[model['Q'].square]:yield from leaves(v)
 for rows in model['Qdata']['representatives'].values():
  for row in rows:
   for v in row.values():yield from leaves(v)
 for rows in model['Qdata']['coordinates'].values():
  for row in rows:
   for v in row:yield from leaves(v)

def factor_support(polys,ctx):
 facts={}
 for pp in polys:
  assert pp
  co,fs=pp.factor();back=ctx.constant(co)
  for f,e in fs:
   back*=f**e
   if f.degrees()!=(0,0):f=f/f.leading_coefficient();facts[str(f)]=f
  assert back==pp
 return facts

def filtration_localization(model,norms):
 ctx=model['F'].context;polys={}
 for v in source_leaves(model):polys[str(v.den)]=v.den
 # Each returned pivot norm is already relative to the point quadratic.
 for nn in list(norms)+[model['Q'].square]:
  assert isinstance(nn,GaussianMultivariateFraction)
  for pp in [nn.den,nn.real*nn.real+nn.imag*nn.imag]:
   assert pp;polys[str(pp)]=pp
 return factor_support(polys.values(),ctx)

def surface_allowed(ctx):
 u,k=ctx.gens();D=(k*k-2*k+2)**4*(u+1)**2-64*u*k*k*(k-1)**2*(k-2)**2
 polys=[u,k,k-1,k-2,u-1,u+1,k*k-2,D,k*k+1,k*k+4,k*k+2*k+2,k*k-2*k+2,k*k-4*k+2]
 return factor_support(polys,ctx)

def transformed_factors(facts,ctx,inv,swap):
 u,k=ctx.gens();polys=[]
 for f in facts.values():
  du,dk=map(int,f.degrees());g=ctx.constant(0)
  for (a,b),co in f.to_dict().items():g+=co*u**(du-int(a)if inv else int(a))*2**(int(b)if swap else 0)*k**(dk-int(b)if swap else int(b))
  polys.append(g)
 return factor_support(polys,ctx)

def verify_surface_generic_and_cover(model,literal):
 Q,W,sample,p,spaces,points,table,Qdata,ref=[model[n]for n in ['Q','W','sample','p','spaces','points','table','Qdata','ref']];ctx=model['F'].context
 generic=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']),coordinate_data=Qdata);n1=generic.pop('pivot_norms');assert len(n1)==189 and canonical(generic)==literal['generic_D1']
 D1=filtration_localization(model,n1);assert set(D1)==set(literal['D1_factors'])
 allowed=surface_allowed(ctx);models=[];patches=[]
 for name,inv,swap in [('id',False,False),('J',True,False),('swap',False,True),('Jswap',True,True)]:
  fs=transformed_factors(D1,ctx,inv,swap);patches.append(fs);models.append({'name':name,'bad_factors':[s for s in fs if s not in allowed]})
 common=set.intersection(*(set(m['bad_factors'])for m in models));targets=[fmpq_mpoly(s,ctx)for s in sorted(common)if fmpq_mpoly(s,ctx).degrees()[0]>0];assert len(targets)==4
 for v in source_leaves(model):assert all(divmod(v.den,f)[1]for f in targets)
 rejected=[0]
 def unit(nn):
  if any(not divmod(nn.real*nn.real+nn.imag*nn.imag,f)[1]or not divmod(nn.den,f)[1]for f in targets):rejected[0]+=1;raise NonUnitPivotError('nonunit on one of the four shared curve components')
 alternate=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']),coordinate_data=Qdata,unit_callback=unit,unit_pivot_search=True);n2=alternate.pop('pivot_norms');assert len(n2)==189 and canonical(alternate)==literal['generic_D2']
 assert canonical([[str(v.real),str(v.imag),str(v.den)]for v in n2])==literal['D2_norms']
 D2=filtration_localization(model,n2);assert set(D2)==set(literal['D2_factors']);models.append({'name':'alternate_minors','bad_factors':[s for s in D2 if s not in allowed]})
 cover=literal['factor_cover'];assert set(allowed)==set(cover['allowed_factors_with_closed_vertical_parents'])
 for m,want in zip(models,cover['models']):assert m['name']==want['name']and set(m['bad_factors'])==set(want['bad_factors'])
 assert not set.intersection(*(set(m['bad_factors'])for m in models));seen=set();pairs=0
 for c in cover['coverage']:
  f=c['f'];j=int(c['alternate_model']);assert f in models[0]['bad_factors']and f not in models[j]['bad_factors']and f not in seen;seen.add(f);assert set(c['g_factors'])==set(models[j]['bad_factors']);pairs+=len(c['g_factors'])
 assert seen==set(models[0]['bad_factors'])and pairs==48==cover['pair_count']
 # All original coordinates and the auxiliary quadratic are etale away from
 # the allowed factors, independently of any chosen generic pivot.
 inputs={str(v.den):v.den for v in source_leaves(model)};sq=Q.square;inputs[str(sq.real*sq.real+sq.imag*sq.imag)]=sq.real*sq.real+sq.imag*sq.imag
 source_factors=factor_support(inputs.values(),ctx);assert set(source_factors)<=set(allowed)
 # The same integer edge choices are used in every closed local certificate.
 weights=literal['local_units']['cases'][0]['edge_weights'];newpoints=list(points);newtable={}
 for sj,(smaller,letter,target)in table.items():
  ws=weights[str(sj)];assert len(ws)==len(spaces[sj]);pp=[sum((Q(int(ws[j]))*spaces[sj][j][c]for j in range(len(ws))),Q.zero)for c in range(4)];newtable[sj]=(smaller,len(newpoints),target);newpoints.append(pp)
 lifted=certify([Q(v)for v in W],Q,sample,p,spaces,newpoints,newtable,int(ref['full']),coordinate_data=Qdata);n3=lifted.pop('pivot_norms');assert len(n3)==189
 assert lifted['basis_trace']==generic['basis_trace']and lifted['ideal_dimensions']==generic['ideal_dimensions']
 return {'D1_factors':len(D1),'D2_factors':len(D2),'bad_factor_counts':[len(m['bad_factors'])for m in models],'pairs':pairs,'generic_rank_checks':len(generic['basis_trace']),'source_factors':sorted(source_factors),'integer_edge_generic_filtration':canonical(lifted)},generic

def surface_resultants(cover):
 ctx=fmpq_mpoly_ctx.get(('u','k'));u,k=ctx.gens();pure=[fmpq_mpoly(s,ctx)for s in cover['allowed_factors_with_closed_vertical_parents']if fmpq_mpoly(s,ctx).degrees()[0]<=0]
 def uni(pp):
  assert pp.degrees()[0]<=0
  return fmpq_poly([pp.to_dict().get((0,j),0)for j in range(max(0,int(pp.degrees()[1]))+1)])
 def mp(pp):return ctx.from_dict({(0,j):co for j,co in enumerate(pp.coeffs())if co})
 allowed=[uni(p)for p in pure];records=[];qpool={}
 for fi,c in enumerate(cover['coverage']):
  f=fmpq_mpoly(c['f'],ctx)
  for gi,gs in enumerate(c['g_factors']):
   g=fmpq_mpoly(gs,ctx);r=f.resultant(g,0);assert r;rr=uni(r);co,fs=rr.factor();back=fmpq_poly([co]);factors=[]
   for q,e in fs:
    back*=q**e
    if q.degree()<=0:continue
    q=q/q.leading_coefficient();excluded=any(not divmod(a,q)[1]for a in allowed);qm=mp(q);ff=f%qm;gg=g%qm;assert ff and gg
    while not divmod(ff,u)[1]:ff=ff//u
    while not divmod(gg,u)[1]:gg=gg//u
    no_finite_root=ff.degrees()[0]<=0 or gg.degrees()[0]<=0
    key=tuple(map(str,q.coeffs()));qid=hashlib.sha256('|'.join(key).encode()).hexdigest()[:20]
    if not excluded and not no_finite_root:qpool[qid]={'q':list(key),'degree':q.degree()}
    factors.append({'q_id':qid,'degree':q.degree(),'multiplicity':int(e),'excluded_k_parameter':excluded,'no_finite_u_root_by_degree_drop':no_finite_root,'q':list(key)if excluded or no_finite_root else None})
   assert back==rr;records.append({'f_index':fi,'g_index':gi,'alternate_model':c['alternate_model'],'resultant_degree':rr.degree(),'factors':factors})
 return {'expected_pairs':48,'completed_pairs':len(records),'records':records,'q_pool':qpool}

def surface_saturated_fibers(cover,inventory):
 rows=[];fibers={};fields={}
 for ri,rec in enumerate(inventory['records']):
  c=cover['coverage'][rec['f_index']]
  for fac in rec['factors']:
   if fac['excluded_k_parameter']or fac['no_finite_u_root_by_degree_drop']:continue
   qid=fac['q_id'];q=fmpq_poly(list(map(fmpq,inventory['q_pool'][qid]['q'])))
   if qid not in fields:fields[qid]=NumberFieldPolynomial(q)
   F=fields[qid];h=F.gcd(F.poly(c['f']),F.poly(c['g_factors'][rec['g_index']]));assert len(h)>1;h=F.radical(h);orig=len(h)-1
   for a in cover['allowed_factors_with_closed_vertical_parents']:h=F.sat(h,F.poly(a))
   aftersat=len(h)-1;dims=[]
   for model in cover['models']:
    if len(h)<=1:break
    pr=[fmpq_poly([1])]
    for a in model['bad_factors']:pr=F.mod(F.mul(pr,F.poly(a)),h)
    h=F.gcd(h,pr);dims.append(len(h)-1)
   row={'record_index':ri,'q_id':qid,'q_degree':q.degree(),'initial_u_degree':orig,'after_allowed_saturation':aftersat,'after_model_intersections':dims,'remaining_u_degree':len(h)-1,'h':F.enc(h)if len(h)>1 else None};rows.append(row)
   if len(h)>1:
    if qid in fibers:
     old=F.dec(fibers[qid]['h']);g=F.gcd(h,old);quo,rem=F.dm(old,g);assert not rem;h=F.radical(F.mul(quo,h))
    fibers[qid]={'q':list(map(str,q.coeffs())),'h':F.enc(h),'q_degree':q.degree(),'u_degree':len(h)-1}
 return rows,fibers

def verify_surface_fiber_involutions(fibers,groups):
 covered=set();z=fmpq_poly([])
 for group in groups:
  qid=group['representative'];source=fibers[qid];q=fmpq_poly(list(map(fmpq,source['q'])));F=NumberFieldPolynomial(q);h=F.dec(source['h']);assert group['covers'][0]=={'q_id':qid,'k_action':'id','u_actions':['id']}
  covered.add(qid)
  for case in group['covers'][1:]:
   tid=case['q_id'];assert case['k_action']=='2/k'and case['u_actions']==['id','1/u'];targetq=fmpq_poly([co*2**j for j,co in enumerate(q.coeffs())][::-1]);targetq/=targetq.leading_coefficient();assert list(map(str,targetq.coeffs()))==fibers[tid]['q'];T=NumberFieldPolynomial(targetq);change=(2*T.iv(fmpq_poly([0,1])))%targetq
   def coeff(c):
    a=z
    for co in reversed(c.coeffs()):a=(a*change+co)%targetq
    return a
   ht=T.gcd([coeff(c)for c in h],[]);rev=T.gcd(list(reversed(ht)),[]);gg=T.gcd(ht,rev);quo,rem=T.dm(ht,gg);assert not rem;both=T.mul(quo,rev);want=T.dec(fibers[tid]['h']);assert not T.dm(both,want)[1];covered.add(tid)
 assert covered==set(fibers)and len(groups)==23 and len(fibers)==34
 return sum(v['q_degree']*v['u_degree']for v in fibers.values())

def verify_surface_positive_locals(model,fibers,groups,literal,generic):
 Q,W,points,coord,ref=[model[n]for n in ['Q','W','points','coordinate_data','ref']];certify_local=quadratic_pivot_certificate();reports=[];allowed=surface_allowed(model['F'].context)
 assert len(literal['cases'])==len(groups)==23
 for group,loc in zip(groups,literal['cases']):
  qid=group['representative'];assert loc['q_id']==qid;fiber=fibers[qid];p,kap=int(loc['prime']),int(loc['kappa']);assert S.isprime(p)and p%4==1
  def rat(c):c=fmpq(c);return int(c.numerator)*pow(int(c.denominator),-1,p)%p
  qm=nmod_poly([rat(c)for c in fiber['q']],p);assert qm.degree()==fiber['q_degree']and not qm(kap)and qm.derivative()(kap)
  modulus=nmod_poly(list(map(int,loc['finite_extension_modulus'])),p);nativeEF=fq_default_ctx(modulus=fmpz_mod_poly_ctx(p)(list(map(int,loc['finite_extension_modulus']))),var='a');EF=FiniteExtension(nativeEF);assert modulus.degree()==loc['finite_extension_degree'];a=EF(nativeEF.gen())
  def elem(cs):
   v=EF.zero()
   for c in reversed(cs):v=v*a+int(c)
   return v
  embeddings=[(elem(e['u']),int(e['i']),elem(e['eta']))for e in loc['all_embeddings']];uniqueU={tuple(map(int,u.to_list())):u for u,im,eta in embeddings};assert len(uniqueU)==fiber['u_degree']and len(embeddings)==4*fiber['u_degree']
  hs=[int(nmod_poly([rat(c)for c in co],p)(kap))for co in fiber['h']];hm=nmod_poly(hs,p);assert hm.degree()==fiber['u_degree']and hm.gcd(hm.derivative()).degree()==0
  pcache={};lcache={}
  def pol(pp,u):
   key=(str(pp),tuple(map(int,u.to_list())))
   if key not in pcache:
    dd={}
    for (aa,b),c in pp.to_dict().items():dd[int(aa)]=(dd.get(int(aa),0)+rat(c)*pow(kap,int(b),p))%p
    v=EF.zero()
    for aa in range(max(dd.keys(),default=0),-1,-1):v=v*u+EF(dd.get(aa,0))
    pcache[key]=v
   return pcache[key]
  def leaf(v,u,im):
   key=(str(v.real),str(v.imag),str(v.den),tuple(map(int,u.to_list())),im)
   if key not in lcache:lcache[key]=(pol(v.real,u)+im*pol(v.imag,u))/pol(v.den,u)
   return lcache[key]
  for u in uniqueU.values():
   hval=EF.zero()
   for co in reversed(hs):hval=hval*u+co
   assert not hval
   assert all(pol(pp,u)for pp in allowed.values()),'LocalReductionOutsideAllowedOpenSet'
   es=[(im,eta)for uu,im,eta in embeddings if uu==u];ims={im for im,eta in es};assert ims==set(map(int,S.sqrt_mod(-1,p,all_roots=True)))
   for im in ims:
    sq=leaf(Q.square,u,im);etas=[eta for j,eta in es if j==im];assert len(etas)==2 and etas[0]and etas[0]==-etas[1]and all(e*e==sq for e in etas)
  def ev(v,e):
   if isinstance(v,GaussianMultivariateFraction):return leaf(v,e[0],e[1])
   return ev(v.a,e)+e[2]*ev(v.b,e)
  Bp=Product(EF,p,len(embeddings));image=lambda v:Bp.vec([ev(v,e)for e in embeddings]);ww=[image(Q(v))for v in W];pts=[[image(v)for v in row]for row in points];spaces={int(j):[pts[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={}
  assert loc['edge_weights']==literal['cases'][0]['edge_weights']
  for sj,(smaller,letter,target)in ((int(j),tuple(v))for j,v in ref['filtration'].items()):
   rows=spaces[sj];ws=loc['edge_weights'][str(sj)];assert len(ws)==len(rows);candidate=[sum((rows[j][c]*int(ws[j])for j in range(len(rows))),Bp.zero)for c in range(4)];table[sj]=(int(smaller),len(pts),int(target));pts.append(candidate)
  dd={'representatives':{deg:[{word:image(Q(c))for word,c in row.items()}for row in rows]for deg,rows in coord['representatives'].items()},'coordinates':{deg:[[image(Q(c))for c in row]for row in rows]for deg,rows in coord['coordinates'].items()}}
  def unit(n):
   if not n:raise NonUnitPivotError('zero complete norm on a closed surface fiber')
  out=certify_local(ww,Bp,lambda v:v.v[0],p,spaces,pts,table,int(ref['full']),coordinate_data=dd,unit_callback=unit,unit_pivot_search=True);ns=out.pop('pivot_norms');assert len(ns)==189 and all(ns)and ns==loc['all189_positive_complete_norms']
  assert out['basis_trace']==generic['basis_trace']and out['ideal_dimensions']==generic['ideal_dimensions']and canonical(out)==loc['finite_filtration']
  reports.append({'q_id':qid,'irreducible_k_degree':fiber['q_degree'],'finite_u_degree':fiber['u_degree'],'prime':p,'kappa':kap,'all_embeddings':len(embeddings),'complete_nonzero_norms':len(ns),'rank_checks':len(out['basis_trace']),'allowed_and_source_denominators_are_units':True})
  print('PASS_SURFACE_ALL_CLOSED_LOCAL',len(reports),qid,flush=True)
 return reports

def verify_all_closed_K_surface(root,literal):
 st=time.monotonic();model=build_surface_filtration(root);global_report,generic=verify_surface_generic_and_cover(model,literal);print('SURFACE_THREE_EXACT_GENERIC_FILTRATIONS_READY',time.monotonic()-st,flush=True)
 cover=literal['factor_cover'];inventory=surface_resultants(cover);assert inventory==literal['resultant_inventory'];rows,fibers=surface_saturated_fibers(cover,inventory);assert rows==literal['saturated_fibers']and fibers==literal['fiber_orbits']['fibers'];groups=literal['fiber_orbits']['groups'];count=verify_surface_fiber_involutions(fibers,groups);assert count==1066
 print('SURFACE_ALL_48_RESULTANTS_AND_FINITE_SATURATIONS_READY',time.monotonic()-st,flush=True);local_report=verify_surface_positive_locals(model,fibers,groups,literal['local_units'],generic)
 # The discriminant equation descends from u to the complete reflection
 # invariant v=u+1/u. This is the sole new excluded hypersurface.
 u,Z,v=S.symbols('u Z v');D=(Z-2)**4*(u+1)**2-64*u*(Z-3)**2;G=(Z-2)**4*(v+2)-64*(Z-3)**2;assert S.expand(D-u*G.subs(v,u+1/u))==0
 return {'status':'PASS_K_DEFORMATION_ENTIRE_TWO_PARAMETER_SURFACE_ALL_CLOSED_AS_IFF_DISCRIMINANT_NONZERO_AND_COMPLETE_CLASSES','global_cover':global_report,'exact_resultants':48,'candidate_irreducible_k_factors':len(inventory['q_pool']),'remaining_irreducible_k_fibers':len(fibers),'geometric_points_before_involution_cover':count,'positive_local_representatives':len(local_report),'local_units':local_report,'AS_iff':'(Z-2)^4*(u+1)^2-64*u*(Z-3)^2 != 0 on the allowed K-deformation domain','complete_classes':'(Z,v) with Z!=3,Z^2!=8,v!=±2,(Z-2)^4*(v+2)-64*(Z-3)^2!=0, separately for each Nakayama sign','automorphisms':'Gm','full_firstI_exhaustion':False,'full_AS4_complete':False,'seconds':time.monotonic()-st}
