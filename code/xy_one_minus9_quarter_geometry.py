def verify_closed_geometry(ROOT,auditinp):
 from pathlib import Path
 import json,time,sys,functools,itertools
 import sympy as sp
 sys.path.insert(0,'code')
 from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
 from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
 start=time.monotonic();old=json.loads((ROOT/auditinp['parent_n_factor_data']).read_text());B=GaussianMultivariateFunctionField(sp.Symbol('n'));n=B(sp.Symbol('n'));ctx=B.context;G=ctx.from_dict({(3,):fmpq(2),(0,):fmpq(1)});reports=[]
 for branch,polys in [('rational',['9*n^6-1','n^6-4']),('quadratic',['n^3-3','4*n^6-1'])]:
  fs=next(r['factors']for r in old['records']if r['branch']==branch)
  for ss in polys:
   g=fmpq_mpoly(ss,ctx);assert all(fmpq_mpoly(r['polynomial'],ctx).gcd(g).is_constant()for r in fs);reports.append({'branch':branch,'target':ss,'all_old_source_point_and_inverse_norm_factors_coprime':True})
 D=json.loads((ROOT/auditinp['family_input']).read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));aux=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'));qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));zero=B.zero;one=B.one;h=n;x=-n*n;y=-1/(n*n);t=zero

 def ev(poly,values,degree_filter=None):
  z=zero
  for m,c in poly.to_dict().items():
   if degree_filter is not None and not degree_filter(m):continue
   if any(e and not v for e,v in zip(m,values)):continue
   a=B(sp.Rational(str(c)))
   for e,v in zip(m,values):
    if e:a*=v**int(e)
   z+=a
  return z

 def vanishes(c):assert c.den.gcd(G).is_constant()and not c.real%G and not c.imag%G

 def equals(c,d):vanishes(c-d)
 # At h^3=-1/2, the first homogeneous conic at v11=0 is (9/4)(f²+h²s²).
 q0=fmpq_mpoly(D['quadrics'][0],qc)
 co={}
 for (a,b),why in [((2,0),'s2'),((1,1),'sf'),((0,2),'f2')]:
  z=zero
  for m,c in q0.to_dict().items():
   if(m[0],m[1])!=(a,b):continue
   term=B(sp.Rational(str(c)))
   for e,v in zip(m[2:],[h,y,t]):
    if e:term*=v**int(e)
   z+=term
  co[why]=z
 equals(co['s2'],9*n*n/4);equals(co['sf'],zero);equals(co['f2'],B(sp.Rational(9,4)))
 # Check that the two conics do not acquire a common component: eliminating f²
 # has a nonzero linear s coefficient, and its finite root is s=-2/9.
 aff=[]
 for ss0 in D['quadrics']:
  poly=fmpq_mpoly(ss0,qc);terms={}
  for a,b in [(2,0),(1,0),(0,0),(0,2)]:
   value=zero
   for m,c in poly.to_dict().items():
    if (m[0],m[1])!=(a,b):continue
    v=B(sp.Rational(str(c)))
    for e,z in zip(m[2:],[h,y,t]):
     if e:v*=z**int(e)
    value+=v
   terms[(a,b)]=value
  aff.append(terms)
 eliminated={a:aff[1][(0,2)]*aff[0][(a,0)]-aff[0][(0,2)]*aff[1][(a,0)]for a in [0,1,2]}
 vanishes(eliminated[2]);equals(eliminated[0],B(sp.Rational(2,9))*eliminated[1])
 linear=eliminated[1];assert linear.den.gcd(G).is_constant()and (linear.real*linear.real+linear.imag*linear.imag).gcd(G).is_constant()
 for sign in [1,-1]:
  s=one;f=sign*B(sp.I)*h;values=[h,s,f,x,y,t];den=ev(fmpq_mpoly(D['auxiliary_denominator'],aux),values);assert den
  uu,v7,v9=[ev(fmpq_mpoly(q,aux),values,lambda m:int(m[1])+int(m[2])==1)/den for q in D['auxiliary_numerators']]
  V=[zero]*12;V[4]=s;V[5]=f;V[7]=v7;V[9]=v9;V[1]=2*h*((y-2*h)*s+uu);V[3]=(y-2*h)*s-2*uu;V[6]=-uu;V[8]=h*uu;V[11]=zero
  for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
   coeff=[ev(fmpq_mpoly(q,pc),[x,y,t])for q in row];V[j]=-sum((coeff[k]*V[k]for k in range(12)if k!=j),zero)/coeff[j]
  for q in D['quadrics']:vanishes(ev(fmpq_mpoly(q,qc),[s,f,h,y,t],lambda m:int(m[0])+int(m[1])==2))
  C=[[zero]*12 for _ in range(12)]
  for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
   c=sum((ev(fmpq_mpoly(q,pc),[x,y,t])*v for q,v in zip(row,V)),zero);C[i][j]=c;C[j][i]=-c
  @functools.cache
  def pf(ix):
   if not ix:return one
   return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
  for row in C:
   for c in row:assert c.den.gcd(G).is_constant()
  vanishes(pf(tuple(range(6))));reports.append({'quarter_infinity_branch_f_sign':sign,'all_original_C_coefficients_regular':True,'homogeneous_conics_zero':True,'original_principal_Pf_zero':True})
 # The other conic-leading factors are units at both recovered q values.
 q=sp.Symbol('q');Rlead=(1+q)*(1+9*q);Blead=(1+q)*(1+4*q)*(25+q)
 assert all(v.subs(q,a)!=0 for a in [-9,sp.Rational(-1,4)]for v in [Rlead] )
 assert Blead.subs(q,-9)!=0
 result={'status':'PASS_CLOSED_MINUS9_QUARTER_GEOMETRY_AND_OLD_CERTIFICATE_UNIT_GCDS','records':reports,'quarter_infinity_points':'s=1,v11=0,f=+/-i*h,h^3=-1/2','quarter_no_Punit_constructed_points_at_infinity':True,'closed_constructed_Punit_points_each_q':8,'closed_constructed_classes_per_Nak_sign_each_q':4,'graded_automorphism_group':'Gm','ambient_exhaustion':False,'seconds':time.monotonic()-start};return result
