from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_x_cube_minus125_over16_classification';prior='scalar_quarter_two_point_balanced_nondeg_form_I_projective_boundary_degree2_open';ip=Path('research_inputs/'+slug+'.json');inp=json.loads(Path('research_inputs/'+prior+'.json').read_text())
for k in ['prior_open_proof','prior_open_certificate']:
 inp[k]='research/proofs/'+prior.upper()+'.tex'if k.endswith('proof')else'certificates/'+prior+'_certificate.json';inp[k+'_sha256']=hashlib.sha256(Path(inp[k]).read_bytes()).hexdigest()
inp.update(scope='Projectively extended constructed axis at q=-125/16: twelve rank6 candidates, exactly ten AS and two non-AS with A3=22; five AS graded classes, all AutGm. Classifies constructed AS subset for all q except -27/4, with the two explicit non-AS candidates removed. No ambient exhaustion.',models=['-10/17','0'],expected_AS_points=10,expected_non_AS_points=2,expected_AS_classes=5);ip.write_text(json.dumps(inp,indent=2)+'\n')
s=Path('code/verify_'+prior+'.py').read_text();s=s[:s.index('st=time.monotonic()')];s=s.replace(repr(prior),repr(slug)).replace('nmod_poly([9,0,0,36,0,0,36,0,0,8],prime).roots()','nmod_poly([1,0,0,4],prime).roots()')
# Exact field row reduction, also used independently of the finite filtration.
s+='''
import functools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
st=time.monotonic();data=json.loads((ROOT/inp['family_input']).read_text());lin={'V':inp['homogeneous_V']};pc=fmpq_mpoly_ctx.get(('x','y','t'));h=S.Symbol('hh');alpha=S.real_root(S.Rational(-1,4),3);K=S.QQ.algebraic_field(S.I,alpha);a=K.from_sympy(alpha);ii=K.from_sympy(S.I);z=a**3;xx=K.one/a-a*a
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):
  if isinstance(v,type(K.one)):return v
  try:return K.convert(v)
  except Exception:return K.from_sympy(S.sympify(v))
BA=Adapter();models=[]
def evh(q):
 n,d=S.cancel(S.sympify(q,locals={'hh':h})).as_numer_denom()
 def ev(p):return sum((K.convert(c)*a**int(m[0])for m,c in S.Poly(p,h,domain=S.QQ).terms()),K.zero)
 de=ev(d);assert de;return ev(n)/de
for value in [S.Rational(-10,17),S.Integer(0)]:
 sv=K.convert(value);rv=K.one;gamma=-((2*z*z+11*z+K.convert(9))*sv*sv+2*(z+K.convert(3))*sv+K.one)/(a*(2*z+K.one));F=NativeQuadraticFunctionField(BA,gamma);fv=F.generator
 def lift(c):return NativeQuadraticFraction(F,c,K.zero)
 from sympy.polys.rings import ring
 PR,zz=ring('zz',K);fac=(zz**2-PR(gamma)).factor_list()[1];assert len(fac)==1 and fac[0][0].degree()==2
 V=[lift(evh(row[0])*sv+evh(row[2]))+lift(evh(row[1]))*fv for row in lin['V']];C=[[F.zero]*12 for _ in range(12)]
 for row,(i,j)in zip(data['global_kernel_numerator'],itertools.combinations(range(12),2)):
  co=F.zero
  for p,v in zip(row,V):
   val=sum((K.convert(S.Rational(str(c)))*xx**int(m[0])for m,c in fmpq_mpoly(p,pc).to_dict().items()if not m[1]and not m[2]),K.zero);co+=lift(val)*v
  C[i][j]=co;C[j][i]=-co
 def rank(rows,ncols):
  M=[r[:]for r in rows];rr=0;piv=[]
  for col in range(ncols):
   choice=next((i for i in range(rr,len(M))if M[i][col].norm()),None)
   if choice is None:assert all(not M[i][col]for i in range(rr,len(M)));continue
   M[rr],M[choice]=M[choice],M[rr];iv=F.one/M[rr][col];M[rr]=[c*iv for c in M[rr]]
   for i in range(rr+1,len(M)):
    c=M[i][col]
    if c:M[i]=[u-c*v for u,v in zip(M[i],M[rr])]
   piv.append(col);rr+=1
   if rr==len(M):break
  return rr,piv
 cr,cols=rank(C,12);assert cr==6;sr,_=rank(C[:6],12)
 Z,O=F.zero,F.one;half=O/2;LL=[[Z]*12 for _ in range(16)];im=lift(ii)
 for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,lift(xx))]]):
  for row,c in terms:LL[row][col]=c
 for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=im;LL[4*j+i][col]=-im
 RR=[[sum((LL[i][j]*C[j][k]for j in range(12)),Z)for k in cols]for i in range(16)];sources=[]
 for k in range(6):
  for gen in range(4):
   row=[Z]*64;other=[Z]*64
   for ij in range(16):row[4*ij+gen]=RR[ij][k];other[16*gen+ij]=RR[ij][k]
   sources.extend([row,other])
 rank3,_=rank(sources,64);A3=64-rank3
 @functools.lru_cache(None)
 def pf(ix):
  if not ix:return O
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
 P=pf(tuple(range(6)));assert all(not pf(tuple(range(6))+(j,k))for j,k in itertools.combinations(range(6,12),2))
 rec={'s':str(value),'C_rank':cr,'symmetric_projection_rank':sr,'relation_columns':cols,'A3':A3,'degree3_relation_rank':rank3,'P_unit':bool(P.norm()),'gamma_over_h2':str(K.to_sympy(gamma/(a*a))),'field_degree':int(K.mod.degree())};models.append(rec)
 if value==0:
  assert sr==6 and A3==20 and P.norm();assert gamma==8*a*a;assert V[9].norm()and 2*V[0]/V[9]==lift(a);analyze_model('s_zero_AS',F,V,C,K)
 else:assert sr==5 and A3==22 and not P and gamma==-K.convert(4)*a*a/K.convert(17)
 print('CLOSED_MINUS125OVER16_MODEL_PASS',rec,flush=True)
assert len(proofs)==1 and proofs[0]['unit_norm_count']==197
M=fmpq_poly([-16,0,0,-13,0,0,4]);hc=fmpq_mpoly_ctx.get(('h',));source=json.loads((ROOT/inp['h_open_certificate']).read_text());units=[]
for j,v in enumerate(source['excluded_polynomials']):
 dc=fmpq_mpoly(v,hc).to_dict();n=max(m[0]for m in dc);p=fmpq_poly([dc.get((k,),0)for k in range(n+1)]);g,u,_=p.xgcd(M);assert g==fmpq_poly([1]);res=p%M;iv=u%M;assert(res*iv)%M==fmpq_poly([1]);units.append({'source_index':j,'residue':[str(c)for c in res.coeffs()],'inverse':[str(c)for c in iv.coeffs()]})
assert len(units)==57 and M.gcd(M.derivative())==fmpq_poly([1]);zz=fmpq_poly([0,1]);assert 16*(1-zz)**3+125*zz==-(4*zz+1)*(4*zz**2-13*zz-16)
assert -4*S.Rational(-125,16)-27==S.Rational(17,4)
report={'status':'PASS_CLOSED_MINUS125OVER16_EXACTLY_TEN_AS_TWO_NONAS_FIVE_CLASSES','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'models':models,'koszul_filtrations':proofs,'other_h_unit_records':units,'AS_geometric_points':10,'non_AS_geometric_points':2,'graded_AS_classes':5,'all_AS_graded_automorphism_groups':'Gm','remaining_unclassified_q':[-27,4],'complete_nonzero_AS_invariant':'(q,h/x²,[s:r]), withh=2V0/V9onthenews=0branch','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(s)
print(slug)
