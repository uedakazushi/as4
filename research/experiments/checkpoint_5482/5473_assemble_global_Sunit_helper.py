from pathlib import Path
p=Path('code/first_I_tzero_zone_all_closed.py').read_text();a=p.index(' m=construct_homogeneous_candidate_model(root)');b=p.index(' return locals()',a)+len(' return locals()');body=p[a:b];body=body.replace(" print('SCALED_ORIGINAL_6_RELATIONS_READY',time.monotonic()-st,flush=True)\n",'').replace(" R=[[sum((R[row][k]*CI[k][j]for k in range(6)),F.zero)for j in range(6)]for row in range(16)]"," Rraw=[row[:]for row in R]\n R=[[sum((R[row][k]*CI[k][j]for k in range(6)),F.zero)for j in range(6)]for row in range(16)]")
head='''"""All closed Sunit AS candidates on the coefficient open U.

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
'''
main=head+body+'\n\n'
main+='''def construct_global_main_model(root):
 st=time.monotonic();us,ts=sp.symbols('u t');K=GaussianMultivariateFunctionField(us,ts);U,tt=K(us),K(ts);ss=(tt*tt-2*tt-1)/(tt*tt+1);kk=(1-2*tt-tt*tt)/(tt*tt+1);rr=kk/ss;V=-(ss*ss+2*(U-1)*ss+4*U+1)/(ss*ss-3)
 assert ss*ss+kk*kk==2 and rr*rr==2/(ss*ss)-1
 d=build_scaled_model(root,K,U,V,rr);F=K;W,R,CI,CSS,ii,UU=[d[k]for k in ['W','R','CI','CSS','ii','UU']]
'''
# Exact, source-derived global coordinates; remove exploratory sign loop.
q=Path('work/5440_uniform_apolar_coordinates_probe.py').read_text();start=q.index('B2=[');end=q.index("print('PASS_UNIFORM_FREE_APOLAR_");coord=q[start:end];coord=coord.replace(" print('GLOBAL_B3_SIGN_TEST',sign,good,time.monotonic()-st,flush=True)\n",'')
main+=''.join(' '+ln+'\n'for ln in coord.splitlines())
main+=''' Q,psi,up,um=scaled_point_quadratic(F,R,U,0);RQ=[[Q(c)for c in row]for row in R]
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
'''
Path('code/first_I_tzero_global_Sunit_all_closed.py').write_text(main)
# Dedicated arithmetic implementation; parent finite rank code stays immutable.
Path('code/finite_quadratic_residue_product.py').write_text(Path('work/5471_quadratic_residue_product.py').read_text())
print('MAIN_SOURCE_BUILDER_READY')
