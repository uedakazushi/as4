from pathlib import Path
import json,re,time,itertools,sys
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();d=json.load(open('work/5825_minusone_tau2_reduced_model.json'));cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5)));W=cx.gens();z=cx.constant(0);text=Path('work/5827_minusone_tau2_reduced_QQ_GB.txt').read_text();G=[fmpq_mpoly(re.search(r'G\['+str(i)+r'\]=(.*)',text)[1],cx)for i in range(1,11)];Q=[fmpq_mpoly(p,cx)for p in d['quadrics']];Phi=[fmpq_mpoly(p,cx)for p in d['border_Phi']];P=fmpq_mpoly(d['P'],cx)
def key(ex):return(sum(ex),tuple(-v for v in ex[::-1]))
GD=[];LM=[]
for p in G:
 dd=p.to_dict();lm=max(dd,key=key);lc=dd[lm];GD.append({e:c/lc for e,c in dd.items()});LM.append(lm)
def reduce(p,gs=GD,lms=LM):
 p=dict(p);out={}
 while p:
  ex=max(p,key=key);co=p[ex];hit=next((i for i,lm in enumerate(lms)if all(a>=b for a,b in zip(ex,lm))),None)
  if hit is None:out[ex]=co;del p[ex];continue
  shift=tuple(a-b for a,b in zip(ex,lms[hit]))
  for ee,c in gs[hit].items():
   e=tuple(a+b for a,b in zip(shift,ee));v=p.get(e,fmpq(0))-co*c
   if v:p[e]=v
   elif e in p:del p[e]
 return out
for i in range(10):
 for j in range(i):
  lcm=tuple(max(a,b)for a,b in zip(LM[i],LM[j]));pp={}
  for a,sg in [(i,1),(j,-1)]:
   sh=tuple(c-b for c,b in zip(lcm,LM[a]))
   for ex,c in GD[a].items():
    e=tuple(x+y for x,y in zip(sh,ex));v=pp.get(e,fmpq(0))+sg*c
    if v:pp[e]=v
    elif e in pp:del pp[e]
  assert not reduce(pp),(i,j)
assert all(not reduce(p.to_dict())for p in Q)
def membership(sources,targets,degree):
 mons=sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),degree)});dd=[p.to_dict()for p in sources];td=[p.to_dict()for p in targets];A=fmpq_mat([[p.get(e,fmpq(0))for p in dd]for e in mons]);B=fmpq_mat([[p.get(e,fmpq(0))for p in td]for e in mons]);R,r=A.rref();rows=[next(j for j in range(len(sources))if R[i,j])for i in range(r)];RT,rt=A.transpose().rref();mr=[next(j for j in range(len(mons))if RT[i,j])for i in range(rt)];assert r==rt;AA=fmpq_mat([[A[i,j]for j in rows]for i in mr]);BB=fmpq_mat([[B[i,j]for j in range(len(targets))]for i in mr]);Y=AA.solve(BB);assert fmpq_mat([[A[i,j]for j in rows]for i in range(len(mons))])*Y==B;return {'source_columns':rows,'Y':[[str(Y[i,j])for j in range(len(targets))]for i in range(r)],'all_monomial_rows':len(mons)}
cubs=[W[0]**e[0]*W[1]**e[1]*W[2]**e[2]*W[3]**e[3]*W[4]**e[4]for e in sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),3)})];quarts=[W[0]**e[0]*W[1]**e[1]*W[2]**e[2]*W[3]**e[3]*W[4]**e[4]for e in sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),4)})];pairs=[W[i]*W[j]for i in range(5)for j in range(i,5)];quadproof=membership([q*c for q in Q for c in cubs]+[p*w for p in Phi for w in W],[P*g for g in G[:9]],5);cubicproof=membership([q*c for q in Q for c in quarts]+[p*w for p in Phi for w in pairs],[P*G[9]],6)
# The affine GB after w4=1 has basis 1,w0,w1,w2,w3,w3².
AG=[]
for p in G:
 dd={}
 for ex,c in p.to_dict().items():e=ex[:4]+(0,);dd[e]=dd.get(e,fmpq(0))+c
 lm=max(dd,key=key);lc=dd[lm];AG.append({e:c/lc for e,c in dd.items()})
ALM=[max(p,key=key)for p in AG];basis=[(0,0,0,0,0),(1,0,0,0,0),(0,1,0,0,0),(0,0,1,0,0),(0,0,0,1,0),(0,0,0,2,0)];where={e:i for i,e in enumerate(basis)};T=fmpq_mat(6,6)
for j,ex in enumerate(basis):
 e=ex[:3]+(ex[3]+1,0);rr=reduce({e:fmpq(1)},AG,ALM);assert all(a in where for a in rr)
 for a,c in rr.items():T[where[a],j]=c
poly=T.charpoly();assert poly.degree()==6 and poly.gcd(poly.derivative()).degree()==0;K=fmpq_mat(6,6);v=fmpq_mat([[1],[0],[0],[0],[0],[0]])
for j in range(6):
 for i in range(6):K[i,j]=v[i,0]
 v=T*v
assert K.det();images=[]
for i in range(1,5):
 e=fmpq_mat([[1 if j==i else 0]for j in range(6)]);c=K.solve(e);images.append(fmpq_poly([c[j,0]for j in range(6)]))
images.append(fmpq_poly([1]));zero=fmpq_poly([]);one=fmpq_poly([1])
def ev(p):
 out=zero
 for ex,c in p.to_dict().items():
  v=fmpq_poly([c])
  for a,e in zip(images,ex):
   if e:v=v*a**int(e)%poly
  out=(out+v)%poly
 return out
assert all(not ev(p)for p in Q+Phi);PE=ev(P);assert PE.gcd(poly).degree()==0;top=[ev(fmpq_mpoly(p,cx))for p in d['restricted12top']];plane=json.load(open('work/5828_minusone_canonical_plane.json'))['matrix'];plane_gcd=poly
for j in range(12):
 ann=top[j]-sum((fmpq_poly([fmpq(c)for c in vv['n']])(2)/fmpq(vv['d'][0])*top[k]for vv,k in zip(plane[j],[5,6,11])),zero);plane_gcd=plane_gcd.gcd(ann)
_,fac=poly.factor();out={'status':'PASS_TAU2_ALL_ORIGINAL_CANDIDATES_EXACTLY_SIX_REDUCED_PROJECTIVE_POINTS','quartic_identity_rounds':'5770+5773','quadric_GB_basis':list(map(str,G)),'all45_commutative_GB_critical_pairs_exact_zero':True,'P_times_all_ten_GB_forms_exact_original_Q_Phi_membership':True,'quadric_membership':quadproof,'cubic_membership':cubicproof,'w4_infinity_exclusion':'G10 givesw3³0atw4zero; G4,G7,G9 thenw2²,w1²,w0²0; allcoordinateszero=>P0','affine_dimension':6,'coordinate_primitive':'w3/w4','univariate_polynomial':list(map(str,poly.coeffs())),'coordinate_polynomials':[list(map(str,p.coeffs()))for p in images],'top12_polynomials':[list(map(str,p.coeffs()))for p in top],'originalP_polynomial':list(map(str,PE.coeffs())),'P_coprime_to_univariate':True,'all15Phi_recomputed_zero':True,'univariate_factors':[{'coefficients':list(map(str,p.coeffs())),'degree':p.degree(),'multiplicity':int(e)}for p,e in fac],'simple_plane_factor':list(map(str,plane_gcd.coeffs())),'simple_plane_degree':plane_gcd.degree(),'outside_simple_plane_degree':6-plane_gcd.degree(),'seconds':time.monotonic()-st};Path('work/5831_minusone_tau2_six_candidate_RUR.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'factors',[(p.degree(),e)for p,e in fac],'plane_degree',plane_gcd.degree(),'seconds',out['seconds'],flush=True)
