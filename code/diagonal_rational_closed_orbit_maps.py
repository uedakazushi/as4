"""Exact full Klein-four orbits on the complete reduced closed candidate fibers."""
from pathlib import Path
import json,time,functools,itertools
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from diagonal_original_sources import fresh_diagonal_sources
from exact_gaussian_number_field import Z,O,ii
from exact_gaussian_closed_primitive import simplify
from diagonal_closed_candidate_algebra import original_algebra

def verify_rational_closed_diagonal_orbit_maps(root,reduced,seps,values):
 st=time.monotonic();source=fresh_diagonal_sources(root);family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());reflection=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json').read_text());records=reduced;pc=fmpq_mpoly_ctx.get(('x','y','t'));T=fmpq_poly([0,1]);reports=[]
 for value in values:
  rec=next(r for r in records if r['n']==value);n=fmpq(value);G=fmpq_poly([fmpq(c) for c in rec['squarefree_polynomial']]);W=[fmpq_poly([fmpq(c) for c in p]) for p in rec['W_coordinates']];sep=seps[value]
  @functools.cache
  def mono(ex):
   result=fmpq_poly([1])
   for j,e in enumerate(ex[1:9]):
    if e:result=(result*pow(W[j],e))%G
   return n**ex[0]*result
  V=[sum((c*mono(ex) for ex,c in p.to_dict().items()),fmpq_poly([]))%G for p in source['V']]
  TJ=[sum((fmpq_mpoly(c,pc)(n,n,0)*V[j] for j,c in enumerate(row) if c!='0'),fmpq_poly([]))%G for row in reflection['reflection_T']]
  # g sends C to diag(frame_sign) C diag(frame_sign). Extract V using a QQ left inverse
  # of the constant-row normalized original kernel, with all rows checked below.
  ggen=[1,-1,1,-1];fweights=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1];pairs=list(itertools.combinations(range(12),2));N=[[fmpq_mpoly(c,pc)(n,n,0) for c in row] for row in family['global_kernel_numerator']]
  from flint import fmpq_mat
  A=fmpq_mat(N);E,rk=A.transpose().rref();rows=[next(j for j in range(E.ncols()) if E[i,j]) for i in range(rk)];assert rk==12;B=fmpq_mat([[N[i][j] for j in range(12)] for i in rows]);BI=B.inv();CG=[fweights[i]*fweights[j]*sum((c*v for c,v in zip(row,V)),fmpq_poly([])) for row,(i,j) in zip(N,pairs)];TG=[sum((BI[k,j]*CG[i] for j,i in enumerate(rows)),fmpq_poly([]))%G for k in range(12)];assert all((sum((c*v for c,v in zip(row,TG)),fmpq_poly([]))-target)%G==fmpq_poly([]) for row,target in zip(N,CG))
  def normalize(VV):
   d=VV[11];assert d.gcd(G).degree()==0;_,inv,_=d.xgcd(G);VV=[(v*inv)%G for v in VV];return [VV[0]+2*VV[7]]+[VV[j] for j in [1,3,4,5,6,8,9]]
  WG=normalize(TG);WJ=normalize(TJ)
  def compose(poly,at):
   out=fmpq_poly([])
   for c in reversed(poly.coeffs()):out=(out*at+c)%G
   return out
  def parameter(ww):return (fmpq_poly([sep['shift_on_Punit']])+sum((c*p for c,p in zip(sep['linear_coefficients'],ww)),fmpq_poly([])))%G
  gm=parameter(WG);jm=parameter(WJ)
  for name,mapt,ww in [('g',gm,WG),('J',jm,WJ)]:
   assert not compose(G,mapt);assert all(compose(w,mapt)==target for w,target in zip(W,ww));assert compose(mapt,mapt)==T%G
  gj=compose(gm,jm);assert gj==compose(jm,gm)
  fixes={name:int(G.gcd(v-T).degree()) for name,v in [('g',gm),('J',jm),('gJ',gj)]};assert fixes==({'g':4,'J':0,'gJ':0} if value=='7' else {'g':0,'J':0,'gJ':0})
  if value=='7':
   doubled=fmpq_poly([1])
   for f in sep['factors']:
    if f['local_length']==2:doubled=doubled*fmpq_poly([fmpq(c) for c in f['coefficients']])
   assert G.gcd(gm-T)==doubled/doubled.leading_coefficient()
  # Verify both actual generator matrices on all original quartic coefficients in every field.
  tensor_checks=[]
  for fi,fac in enumerate(rec['Gaussian_factors']):
   K,ww,data=simplify(rec,fac);_,_,_,tensor=original_algebra(rec,K,ww,source,family)
   # Original T inside the simplified field is recovered from the separating linear form.
   primitive=K.eval([sep['shift_on_Punit']],O)+sum((c*w for c,w in zip(sep['linear_coefficients'],ww)),Z)
   assert K.eval(rec['squarefree_polynomial'],primitive)==Z
   for name,transformed,perm,signs in [('g',WG,list(range(4)),ggen),('J',WJ,[3,2,1,0],[1]*4)]:
    image=[K.eval(list(map(str,p.coeffs())),primitive) for p in transformed];_,_,_,target=original_algebra(rec,K,image,source,family);actual=[]
    for a,b,c,d in itertools.product(range(4),repeat=4):actual.append(signs[a]*signs[b]*signs[c]*signs[d]*tensor[64*perm[a]+16*perm[b]+4*perm[c]+perm[d]])
    k=next(j for j,c in enumerate(target) if c);Ainv=K.regular(target[k]);from flint import fmpq_mat
    rhs=fmpq_mat([[1] if j==0 else [0] for j in range(K.d)]);iv=K.poly(Ainv.solve(rhs).entries());ratio=K.mul(actual[k],iv);assert ratio;assert all(a==K.mul(ratio,b) for a,b in zip(actual,target));tensor_checks.append([fi,name,True])
  count=(G.degree()+sum(fixes.values()))//4;r={'n':value,'geometric_candidates':int(G.degree()),'fixed_points':fixes,'isomorphism_classes':int(count),'automorphism_groups':{'Gm_times_mu2_candidates':fixes['g'],'Gm_candidates':int(G.degree())-fixes['g']},'g_map':list(map(str,gm.coeffs())),'J_map':list(map(str,jm.coeffs())),'gJ_map':list(map(str,gj.coeffs())),'all_original_generator_tensor_actions_verified':tensor_checks,'seconds':time.monotonic()-st};reports.append(r);print('PASS_CLOSED_ORBIT_MAPS',value,int(count),fixes,time.monotonic()-st,flush=True)
 return reports
