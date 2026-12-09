"""All closed Sunit AS candidates on the coefficient open U.

Exact source identities and local full-norm minors are separated from
finite-field pivot proposals. The full AS4 problem is not declared solved.
"""
from pathlib import Path
import json,time,itertools,functools
import sympy as sp
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_tzero_global_candidate_intersection import construct_homogeneous_candidate_model
from first_I_tzero_zone_all_closed import scaled_point_quadratic
from first_I_resonant_fzero_uniform_Koszul import null
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from apolar_finite_filtration_basis_trace import certify

def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return [encode(v.a),encode(v.b)]

def build_scaled_model(root,F,U,V,r):
 K=F;UU,VV=U,V;z=r*r
 alpha=-4*U+3*V-1;b=12*U*U-16*U*V+3*V*V+24*U-10*V-1;T=8*U*U-8*U*V+V*V+40*U-6*V+1
 assert alpha*alpha*z*z+2*b*z+T==F.zero
 cc=-(16*U*U-10*U*V+V*V+6*U-1+(8*U*U-10*U*V+3*V*V+6*U-4*V+1)*z)/(8*U*(U-1));ii=F(sp.I)
 m=construct_homogeneous_candidate_model(root);ctx,S,C,f,I,H,y,x,M,red,zero,one=[m[k]for k in ['ctx','S','C','f','I','H','y','x','M','red','zero','one']]
 ss=[[zero]*6 for _ in range(16)];kk=[[zero]*6 for _ in range(16)]
 for n,entries in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,x),(2,y/2),(8,y/2)]]):
  for at,v in entries:ss[at][n]=v
 for n,(a,b)in enumerate(itertools.combinations(range(4),2)):kk[4*a+b][n]=one;kk[4*b+a][n]=-one
 gw=[0,5,2,1];fw=[5,1,0,3,2,4]
 @functools.cache
 def mon(k,m,c,rp):return UU**k*VV**m*cc**c*r**rp
 @functools.cache
 def rational(num,den):return F(num)/den
 
 def convert(poly,shift):
  poly=poly.compose(one,C,f,I,H,y);out=F.zero
  for ex,co in poly.to_dict().items():
   assert not ex[0];he=int(ex[1]+ex[2]-ex[3]+ex[4]-2*ex[5]+shift);assert he%3==0
   out+=rational(int(co.numerator),int(co.denominator))*mon(he//3,int(ex[5]),int(ex[1]),int(ex[2]))
  return out
 R=[]
 for row in range(16):
  a,b=divmod(row,4);out=[]
  for k in range(6):
   re=red(sum((ss[row][j]*M[j][k]for j in range(6)),zero));im=red(sum((kk[row][j]*M[j+6][k]for j in range(6)),zero));shift=3-fw[k]-gw[a]-gw[b]
   out.append(convert(re,shift)+ii*convert(im,shift))
  R.append(out)
 
 W=[]
 for row,col in itertools.product(range(16),repeat=2):
  re=zero;im=zero
  for i,j in itertools.product(range(6),repeat=2):
   re+=ss[row][i]*M[i][j]*ss[col][j]-kk[row][i]*M[i+6][j+6]*kk[col][j]
   im+=ss[row][i]*M[i][j+6]*kk[col][j]+kk[row][i]*M[i+6][j]*ss[col][j]
  a,b=divmod(row,4);c,e=divmod(col,4);shift=3-gw[a]-gw[b]-gw[c]-gw[e]
  W.append(convert(red(re),shift)+ii*convert(red(im),shift))
 CSS=[[F.zero for _ in range(6)]for _ in range(6)]
 for i,j in itertools.combinations(range(6),2):
  CSS[i][j]=convert(M[i][j],3-fw[i]-fw[j]);CSS[j][i]=-CSS[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return F.one
  return sum(((-1)**(j+1)*CSS[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
 PPP=pf(tuple(range(6)));assert PPP
 CI=[[F.zero for _ in range(6)]for _ in range(6)]
 for i,j in itertools.combinations(range(6),2):
  CI[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6)if k not in[i,j]))/PPP;CI[j][i]=-CI[i][j]
 assert all(sum((CSS[i][k]*CI[k][j]for k in range(6)),F.zero)==F(int(i==j))for i,j in itertools.product(range(6),repeat=2))
 Rraw=[row[:]for row in R]
 R=[[sum((R[row][k]*CI[k][j]for k in range(6)),F.zero)for j in range(6)]for row in range(16)]
 return locals()

def construct_global_main_model(root):
 st=time.monotonic();us,ts=sp.symbols('u t');K=GaussianMultivariateFunctionField(us,ts);U,tt=K(us),K(ts);ss=(tt*tt-2*tt-1)/(tt*tt+1);kk=(1-2*tt-tt*tt)/(tt*tt+1);rr=kk/ss;V=-(ss*ss+2*(U-1)*ss+4*U+1)/(ss*ss-3)
 assert ss*ss+kk*kk==2 and rr*rr==2/(ss*ss)-1
 d=build_scaled_model(root,K,U,V,rr);F=K;W,R,CI,CSS,ii,UU=[d[k]for k in ['W','R','CI','CSS','ii','UU']]
 B2=[{1:F.one,4:F.one},{3:F.one,12:F.one},{7:UU**2,13:UU**2},{11:F.one,14:F.one},{15:F.one},{5:UU**2}]
 assert all(sum((co*R[word][j]for word,co in bb.items()),F.zero)==F(int(i==j))for i,bb in enumerate(B2)for j in range(6))
 assert all(sum((a*b*W[16*wa+wb]for wa,a in B2[i].items()for wb,b in B2[j].items()),F.zero)==CSS[i][j]for i,j in itertools.product(range(6),repeat=2))
 def combine(d,word,co):
  d[word]=d.get(word,F.zero)+co
  if not d[word]:del d[word]
 for sign in [1,-1]:
  B3=[]
  for at,k,scale in [(0,1,F.one),(2,3,UU**2),(3,3,F.one),(1,0,F.one)]:
   dd={}
   for j in range(6):
    for word,co in B2[j].items():
     combine(dd,4*word+k,scale*CI[at][j]*co);combine(dd,16*k+word,sign*ii*scale*CI[at][j]*co)
   B3.append(dd)
  good=all(sum((co*W[4*word+l]for word,co in bb.items()),F.zero)==F(int(i==l))for i,bb in enumerate(B3)for l in range(4))
  if good:break
 else:raise AssertionError('NO_TWISTED_B3_SIGN')
 B4={}
 for j in range(6):
  for wa,ca in B2[0].items():
   for wb,cb in B2[j].items():combine(B4,16*wa+wb,CI[j][0]*ca*cb)
 assert sum((co*W[word]for word,co in B4.items()),F.zero)==F.one
 coordinate_data={'representatives':{1:[{j:F.one}for j in range(4)],2:B2,3:B3,4:[B4]},'coordinates':{1:[[F(int(i==j))for j in range(4)]for i in range(4)],2:R,3:[W[4*j:4*j+4]for j in range(64)],4:[[w]for w in W]}}
 Q,psi,up,um=scaled_point_quadratic(F,R,U,0);RQ=[[Q(c)for c in row]for row in R]
 def nextpoint(v):
  M=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for i in range(4)]for k in range(6)];ker=null(M,4,Q);assert len(ker)==1;v=ker[0];j=next(j for j in [0,3,1,2]if v[j]);return[c/v[j]for c in v]
 points=[[Q(c)for c in up],[Q(c)for c in um]];first=[c/psi[0]for c in psi];vv=first
 for j in range(4):points.append(vv);vv=nextpoint(vv)
 assert vv==first and all(points[j]!=points[k]for j in range(6)for k in range(j))
 Qdata={'representatives':{deg:[{word:Q(co)for word,co in row.items()}for row in rows]for deg,rows in coordinate_data['representatives'].items()},'coordinates':{deg:[[Q(co)for co in row]for row in rows]for deg,rows in coordinate_data['coordinates'].items()}}
 return locals()

def verify_global_generic(root,model,literal,allowed_polynomial):
 st=time.monotonic();K,Q,W,points,Qdata,d=[model[k]for k in ['K','Q','W','points','Qdata','d']];p,im,at,qm=1009,469,(2,3),362
 def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def pol(pp):return sum(rat(c)*pow(at[0],int(ex[0]),p)*pow(at[1],int(ex[1]),p)for ex,c in pp.to_dict().items())%p
 def ev(v):
  if isinstance(v,GaussianMultivariateFraction):return(pol(v.real)+im*pol(v.imag))*pow(pol(v.den),-1,p)%p
  return(ev(v.a)+qm*ev(v.b))%p
 assert(im*im+1)%p==0 and(qm*qm-ev(Q.square))%p==0
 ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
 result=certify([Q(v)for v in W],Q,ev,p,spaces,points,table,int(ref['full']),coordinate_data=Qdata);norms=result.pop('pivot_norms');assert len(norms)==189 and len(result['basis_trace'])==150 and all(full_norm(v)for v in norms)
 assert json.loads(json.dumps(result))==literal['finite_filtration'] and [[encode(v)for v in row]for row in points]==literal['points']
 polys={}
 def put(pp):
  assert pp
  if pp.degrees()!=(0,0):polys[str(pp)]=pp
 def walk(v):
  if isinstance(v,GaussianMultivariateFraction):put(v.den)
  else:walk(v.a);walk(v.b)
 for v in W+[v for row in d['Rraw']for v in row]+[v for row in points for v in row]+[Q.square]:walk(v)
 for v in norms+[Q.square]:
  nn=full_norm(v);walk(nn);put(nn.real*nn.real+nn.imag*nn.imag)
 factors={}
 for pp in polys.values():
  for fac,mul in pp.factor()[1]:
   if fac.degrees()!=(0,0):fac=fac/fac.leading_coefficient();factors[str(fac)]=fac
 assert set(factors)==set(literal['D_factors'])
 # Prescribed apolar coordinates use only the already-unit CSS inverse.
 # Check every printed rational denominator against the permitted unit factors.
 def check_den(v):
  if isinstance(v,GaussianMultivariateFraction):
   den=v.den
   while(g:=den.gcd(allowed_polynomial)).degrees()!=(0,0):den=den//g
   assert den.degrees()==(0,0),('NONREGULAR_COORDINATE_DENOMINATOR',str(den))
  else:check_den(v.a);check_den(v.b)
 for rows in Qdata['coordinates'].values():
  for row in rows:
   for v in row:check_den(v)
 for rows in Qdata['representatives'].values():
  for row in rows:
   for v in row.values():check_den(v)
 return {'status':'PASS_FRESH_GLOBAL_GENERIC_189_KOSZUL_IDENTITIES_AND_UNIFORM_APOLAR_COORDINATES','finite_filtration':result,'localization_factor_count':len(factors),'all189_exact_norms_nonzero':True,'all_global_coordinate_denominators_permitted_units':True,'seconds':time.monotonic()-st}

def verify_global_Sunit_all_closed(root,literal):
 from first_I_tzero_global_Sunit_finite_cover import verify_rational_cover_geometry,construct_orbit_cover,reconstruct_closed_cases,reduce_vertical_cases
 from first_I_tzero_global_Sunit_local_units import verify_all_local_units
 st=time.monotonic();model=construct_global_main_model(root);geometry=verify_rational_cover_geometry(model);cover=construct_orbit_cover(model,literal)
 generic_literal=dict(literal['generic']);generic_literal['D_factors']=literal['D_factors'];generic=verify_global_generic(root,model,generic_literal,cover['Allowed']);closed=reconstruct_closed_cases(cover,literal);vertical=reduce_vertical_cases(cover,closed,literal);local=verify_all_local_units(root,model,cover,closed,vertical,literal,generic)
 return {'status':'PASS_GLOBAL_SUNIT_ALL_CLOSED_AS_AND_COMPLETE_ORBIT_CLASSIFICATION','rational_cover_geometry':geometry,'generic':generic,'finite_case_count':closed['case_count'],'finite_case_kinds':closed['kind_counts'],'largest_irreducible_projection_degree':closed['max_q_degree'],'vertical_reduced_quotients':len(vertical),'local':local,'all_closed_Sunit_Punit_rank6_candidates_on_U_are_Koszul_AS':True,'all_original_Punit_rank6_candidates_on_U_AS_with_parent_Szero_theorem':True,'complete_isomorphism':'same (u,v,z) or (u^-1,(1+v-u)/u,z)','complete_invariants':['u+1/u','v+(1+v-u)/u','xy','z'],'Aut_if_z_nonzero':'Gm','Aut_if_z_zero':'Gm x mu2','full_AS4_complete':False,'original_scheme_equality_claimed':False,'seconds':time.monotonic()-st}
