"""Full original Klein-four tensor action over all conjugates of a quadratic diagonal coefficient."""
import json,time,functools,itertools
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from diagonal_original_sources import fresh_diagonal_sources
from diagonal_parameterized_candidate_field import simplify_parameterized_candidate,original_parameterized_algebra
from exact_gaussian_number_field import Z,O

def verify_quadratic_coefficient_orbit_maps(root,rec,literal):
 st=time.monotonic();source=fresh_diagonal_sources(root);family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());reflection=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json').read_text());T=fmpq_poly([0,1]);G=fmpq_poly([fmpq(c) for c in rec['squarefree_polynomial']]);n=fmpq_poly([fmpq(c) for c in rec['n_coordinate']]);W=[fmpq_poly([fmpq(c) for c in p]) for p in rec['W_coordinates']];assert rec['chart']==0;minimal=fmpq_poly([fmpq(c) for c in rec['coefficient_minimal_polynomial']]);d=int(minimal.degree());assert d==2;pc=fmpq_mpoly_ctx.get(('x','y','t'));values=[n]+W+[fmpq_poly([1])]
 def compose(p,at,mod=G):
  out=fmpq_poly([])
  for c in reversed(p.coeffs()):out=(out*at+c)%mod
  return out
 @functools.cache
 def monomial(ex):
  if not any(ex):return fmpq_poly([1])
  j=next(j for j,e in enumerate(ex) if e);pre=list(ex);pre[j]-=1;return (values[j]*monomial(tuple(pre)))%G
 V=[sum((c*monomial(ex) for ex,c in p.to_dict().items()),fmpq_poly([]))%G for p in source['V']]
 @functools.cache
 def coefficient(raw):
  result=fmpq_poly([])
  for ex,c in fmpq_mpoly(raw,pc).to_dict().items():
   if not ex[2]:result=result+c*T**(ex[0]+ex[1])
  return result%minimal
 @functools.cache
 def evaluated(raw):return compose(coefficient(raw),n)
 N=[[coefficient(c) for c in row] for row in family['global_kernel_numerator']];prime=literal['positive_minor']['prime'];at=literal['positive_minor']['n_mod']
 def sample(p):return sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,j,prime) for j,c in enumerate(p.coeffs()))%prime
 MN=nmod_mat([[sample(c) for c in row] for row in N],prime);R,rk=MN.transpose().rref();assert rk==12;rows=[next(j for j in range(R.ncols()) if R[i,j]) for i in range(rk)];A=fmpq_mat(24,24);rhs=fmpq_mat(24,12)
 for i in range(12):
  rhs[2*i,i]=1
  for j in range(12):
   for b in range(2):
    v=(N[rows[i]][j]*T**b)%minimal
    for a in range(2):A[2*i+a,2*j+b]=v[a]
 X=A.solve(rhs,algorithm='dixon');assert A*X==rhs;inverse=[[fmpq_poly([X[2*i+a,j] for a in range(2)]) for j in range(12)] for i in range(12)]
 for i in range(12):
  for j in range(12):assert sum((N[rows[i]][k]*inverse[k][j] for k in range(12)),fmpq_poly([]))%minimal==fmpq_poly([int(i==j)])
 fweights=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1];pairs=list(itertools.combinations(range(12),2));CC=[sum((evaluated(raw)*v for raw,v in zip(row,V)),fmpq_poly([]))%G for row in family['global_kernel_numerator']];CG=[fweights[i]*fweights[j]*c for (i,j),c in zip(pairs,CC)];TG=[sum((compose(inverse[k][j],n)*CG[i] for j,i in enumerate(rows)),fmpq_poly([]))%G for k in range(12)];assert all((sum((evaluated(raw)*v for raw,v in zip(row,TG)),fmpq_poly([]))-target)%G==fmpq_poly([]) for row,target in zip(family['global_kernel_numerator'],CG));TJ=[sum((evaluated(raw)*V[j] for j,raw in enumerate(row) if raw!='0'),fmpq_poly([]))%G for row in reflection['reflection_T']]
 def normalize(v):
  den=v[11];assert den.gcd(G).degree()==0;_,iv,_=den.xgcd(G);vv=[(c*iv)%G for c in v];return [vv[0]+2*vv[7]]+[vv[j] for j in [1,3,4,5,6,8,9]]
 WG,WJ=normalize(TG),normalize(TJ);weights=rec['separating_weights_n_and_W8']
 def parameter(ww):return (fmpq_poly([rec['separating_shift']])+weights[0]*n+sum((c*p for c,p in zip(weights[1:],ww)),fmpq_poly([])))%G
 gm,jm=parameter(WG),parameter(WJ)
 for m,ww in [(gm,WG),(jm,WJ)]:
  assert not compose(G,m);assert compose(n,m)==n;assert all(compose(p,m)==q for p,q in zip(W,ww));assert compose(m,m)==T%G
 gj=compose(gm,jm);assert gj==compose(jm,gm);fixed={name:int(G.gcd(m-T).degree()) for name,m in [('g',gm),('J',jm),('gJ',gj)]};assert all(v%d==0 for v in fixed.values());expected={'g':4,'J':0,'gJ':0} if rec['label']=='fzero_quadratic' else {'g':0,'J':0,'gJ':0};assert fixed==expected
 checks=[]
 for fi,fac in enumerate(rec['Gaussian_factors']):
  K,n0,w0,data=simplify_parameterized_candidate(rec,fac);model=original_parameterized_algebra(K,n0,w0,source,family);oldT=K.poly([fmpq(c) for c in data['old_T']]);tensor=model['tensor']
  for name,ww,perm,signs in [('g',WG,list(range(4)),[1,-1,1,-1]),('J',WJ,[3,2,1,0],[1]*4)]:
   image=[K.eval(list(map(str,p.coeffs())),oldT) for p in ww]+[O];target=original_parameterized_algebra(K,n0,image,source,family)['tensor'];actual=[signs[a]*signs[b]*signs[c]*signs[dd]*tensor[64*perm[a]+16*perm[b]+4*perm[c]+perm[dd]] for a,b,c,dd in itertools.product(range(4),repeat=4)];k=next(j for j,v in enumerate(target) if v);inv=K.poly(K.regular(target[k]).solve(fmpq_mat([[int(j==0)] for j in range(K.d)])).entries());ratio=K.mul(actual[k],inv);assert ratio and all(a==K.mul(ratio,b) for a,b in zip(actual,target));checks.append([fi,name,True])
 classes=(int(G.degree())+sum(fixed.values()))//(4*d);assert classes==3
 report={'label':rec['label'],'joint_geometric_candidates_over_all_coefficient_conjugates':int(G.degree()),'fixed_joint_geometric_points':fixed,'per_closed_coefficient_fixed_points':{k:v//d for k,v in fixed.items()},'per_closed_coefficient_graded_isomorphism_classes':classes,'all_original_generator_tensor_actions_verified':checks,'g_map':list(map(str,gm.coeffs())),'J_map':list(map(str,jm.coeffs())),'gJ_map':list(map(str,gj.coeffs())),'all_maps_preserve_n_and_full_original_coordinates':True,'group_laws_verified':True,'per_closed_coefficient_Aut_Gm_times_mu2_classes':1 if fixed['g'] else 0,'per_closed_coefficient_Aut_Gm_classes':2 if fixed['g'] else 3,'seconds':time.monotonic()-st};print('PASS_QUADRATIC_COEFFICIENT_COMPLETE_ORBIT_MAPS',rec['label'],classes,fixed,report['seconds'],flush=True);return report
