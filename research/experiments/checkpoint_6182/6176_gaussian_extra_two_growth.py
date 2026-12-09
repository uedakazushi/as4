from pathlib import Path
import json,sys,itertools,time,math,functools
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from exact_number_field_polynomial import NumberFieldPolynomial
st=time.monotonic();rur=json.load(open('work/6174_gaussian_four_candidate_RUR.json'));split=json.load(open('work/6175_gaussian_plane_split.json'));family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));lit=json.load(__import__('gzip').open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz','rt'));a,b=lit['V_x_powers'],lit['V_t_powers'];mod=fmpq_poly([1,0,0,0,1]);nf=NumberFieldPolynomial(mod);z=fmpq_poly([]);one=fmpq_poly([1]);xi=fmpq_poly([0,1]);ii=xi*xi;T=(xi-xi**3)%mod;r=-ii;x=-one+2*ii;y=-one-2*ii
assert r**3%mod==ii and T*T%mod==2*one and ii*ii%mod==-one
pc=fmpq_mpoly_ctx.get(('x','y','t'));oc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'))
def gaussian(cs):return sum((fmpq(c)*ii**j for j,c in enumerate(cs)),z)%mod
def evalrur(cs,root):
 v=z
 for c in reversed(cs):v=(v*root+gaussian(c))%mod
 return v
def evpoly(p,vals):
 v=z
 for ex,c in p.to_dict().items():
  term=fmpq_poly([c])
  for vv,e in zip(vals,ex):
   if e:term=term*vv**int(e)%mod
  v=(v+term)%mod
 return v
Ns=[[fmpq_mpoly(t,pc)for t in row]for row in family['global_kernel_numerator']]
Qs=[fmpq_mpoly(t,oc)for t in qd['known_six_quadrics']+[q['quadric']for q in qd['records']]+[qd['reflected_quadric']]]
def rref(A,n):
 A=[row[:]for row in A];piv=[];rank=0
 for j in range(n):
  hit=next((i for i in range(rank,len(A))if A[i][j]),None)
  if hit is None:continue
  A[rank],A[hit]=A[hit],A[rank];iv=nf.iv(A[rank][j]);A[rank]=[c*iv%mod for c in A[rank]]
  for i in range(len(A)):
   if i!=rank and A[i][j]:
    c=A[i][j];A[i]=[(v-c*w)%mod for v,w in zip(A[i],A[rank])]
  piv.append(j);rank+=1
  if rank==len(A):break
 return A[:rank],piv
reports=[]
for factor in split['factors']:
 if factor['degree_in_parent_plane']:continue
 assert factor['degree']==1 and factor['multiplicity']==1;root=-gaussian(factor['coefficients'][0]);Z=[evalrur(cs,root)for cs in rur['original12_polynomials_Gaussian_coefficients']];V=[v*nf.iv(r**int(aa)%mod)*T**int(bb)%mod for v,aa,bb in zip(Z,a,b)]
 assert all(not evpoly(q,V+[x,y,T])for q in Qs)
 C=[[z]*12 for _ in range(12)]
 for row,(j,k)in zip(Ns,itertools.combinations(range(12),2)):
  co=sum((evpoly(p,[x,y,T])*v for p,v in zip(row,V)),z)%mod;C[j][k]=co;C[k][j]=-co
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)%mod
 P=pf(tuple(range(6)));assert P and all(not pf(ix)for ix in itertools.combinations(range(12),8));Cr,Cp=rref(C,12);assert len(Cp)==6
 for nak in [1,-1]:
  begin=time.monotonic();frame=[[z]*12 for _ in range(16)]
  entries=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,x),(2,y/2),(8,y/2),(6,T/2),(9,T/2)]]
  for j,es in enumerate(entries):
   for at,c in es:frame[at][j]=c
  for j,(aa,bb)in enumerate(itertools.combinations(range(4),2)):frame[4*aa+bb][j+6]=nak*ii;frame[4*bb+aa][j+6]=-nak*ii
  rels=[[sum((frame[w][j]*C[j][col]for j in range(12)),z)%mod for w in range(16)]for col in range(6)];rels,piv=rref(rels,16);assert len(piv)==6
  for row in rels:
   den=math.lcm(*(int(c.denominator)for p in row for c in p.coeffs()));g=math.gcd(*(abs(int(c*den))for p in row for c in p.coeffs()));scale=fmpq(den,g)
   for j in range(16):row[j]*=scale
  report={'primitive_root':list(map(str,root.coeffs())),'nakayama_sign':nak,'r':list(map(str,r.coeffs())),'x':list(map(str,x.coeffs())),'y':list(map(str,y.coeffs())),'t':list(map(str,T.coeffs())),'original12_V':[list(map(str,v.coeffs()))for v in V],'original_P':list(map(str,P.coeffs())),'all_original15Q_and495Pf_zero':True,'exact_original_C_rank':6,'relations':[[list(map(str,p.coeffs()))for p in row]for row in rels],'dimensions':{}}
  for degree in [3,4]:
   bt=time.monotonic();dim=4**degree;nr=6*(degree-1)*4**(degree-2);A=fmpq_mat(4*nr,4*dim);k=0
   for rel in rels:
    for shift in range(degree-1):
     for before in itertools.product(range(4),repeat=shift):
      for after in itertools.product(range(4),repeat=degree-2-shift):
       for ab,c in enumerate(rel):
        if not c:continue
        at=0
        for v in before+divmod(ab,4)+after:at=4*at+v
        for e in range(4):
         value=c*xi**e%mod
         for j,co in enumerate(value.coeffs()):A[4*k+e,4*at+j]=co
       k+=1
   assert k==nr;rank=A.rank();assert rank%4==0;hh=dim-rank//4;report['dimensions'][str(degree)]=hh
   print('EXACT_GAUSSIAN_EXTRA_GROWTH',list(map(str,root.coeffs())),'nak',nak,'degree',degree,'dimension',hh,'QQrank',rank,'seconds',time.monotonic()-bt,flush=True)
  report['seconds']=time.monotonic()-begin;reports.append(report)
status='PASS_BOTH_GAUSSIAN_EXTRA_POINTS_BOTH_NAKS_NON_AS_DEGREE4_OBSTRUCTION'if len(reports)==4 and all(r['dimensions'].get('4')!=35 for r in reports)else'EXACT_GAUSSIAN_GROWTH_REQUIRES_FURTHER_ANALYSIS'
out={'status':status,'coefficient_field':'QQ(xi)/(xi^4+1), i=xi²,T=xi-xi³,r=-i,k=i; allfourGaloisembeddings covert=k±sqrt2,k±i andνconjugation','field_modulus':list(map(str,mod.coeffs())),'original_C_Q_P_and_all495Pf_recomputed':True,'both_extra_points_and_both_Nakayama_signs_checked':True,'candidates':reports,'scope':'Exact fixedr=-i originalgrowth only. Toextendallr³=k roots, document diagonal generator equivariance for ζ³=1; toallk/t use allfourfieldembeddings. Candidateexhaustion6174/plane768 separatelyrequired.','seconds':time.monotonic()-st}
Path('work/6176_gaussian_extra_two_growth.json').write_text(json.dumps(out,indent=2)+'\n');print(status,'seconds',out['seconds'],flush=True)
