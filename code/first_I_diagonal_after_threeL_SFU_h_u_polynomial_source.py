"""Allclosed physical h/u parameter source from proved SFUunit coordinates.
No ycomponent splitting; h/u are independent physicalcovercoordinates.
Native100degree/40000bit/100kterms/1mproducts/120sstages/600s/2GiB.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
CERT='certificates/first_I_diagonal_after_threeL_SFU_all_closed_unit_coordinates_and_original_C_source.json.gz'
def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));raw=archive(CERT)['fresh_exact_coordinate_unit_and_source_inverse'];K=Field(*sp.symbols('h u'));h,u=map(K,K.parameters);z,o=K.zero,K.one;y=(u-1)/(u+1);r=(h-1)/(h+1)/y;s=y*y;assert(1+y)/(1-y)==u and(1+r*y)/(1-r*y)==h;assert(3+r*r*s)/(1-r*r*s)==h+1/h+1;
 assert 2*(1+s)/(1-s)==u+1/u;assert s-1==-4*u/(u+1)**2 and s+1==2*(u*u+1)/(u+1)**2;assert r*r*s-1==-4*h/(h+1)**2 and r*r*s+3==4*(h*h+h+1)/(h+1)**2;ctx=K.context;H,U=ctx.gens();pows={};poly_products=0;poly_maxdegrees=[0,0];poly_maxbits=0
 def pbound(p):
  nonlocal poly_maxbits
  dd=p.to_dict();assert len(dd)<=100000
  for j,d in enumerate(p.degrees()):poly_maxdegrees[j]=max(poly_maxdegrees[j],int(d));assert d<=100
  for c in dd.values():poly_maxbits=max(poly_maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert poly_maxbits<=40000
  return p
 def pmul(a,b):
  nonlocal poly_products
  poly_products+=1;assert poly_products<=1000000;return pbound(a*b)
 def power(base,k):
  key=(str(base),k)
  if key not in pows:pows[key]=ctx.constant(1)if k==0 else pmul(power(base,k-1),base)
  return pows[key]
 cache={}
 def pol(row):
  key=tuple((tuple(m),v)for m,v in row)
  if key in cache:return cache[key]
  if not row:return z
  aa=max(m[0]for m,v in row);bb=max(max(2*m[1]-m[0],0)for m,v in row);cc=max(max(m[0]-2*m[1],0)for m,v in row);num=ctx.constant(0)
  for(a,b),v in row:
   d=2*b-a;assert d+cc>=0 and bb-d>=0;term=ctx.constant(fmpq(v))
   for base,kk in[(H-1,a),(H+1,aa-a),(U-1,d+cc),(U+1,bb-d)]:term=pmul(term,power(base,kk))
   num=pbound(num+term)
  den=pmul(pmul(power(H+1,aa),power(U-1,cc)),power(U+1,bb));value=K(GaussianMultivariateFraction(K.native,num,K.native.polynomial_zero,den));cache[key]=value;return value
 def dec(co):
  assert not co['imag'];return pol(co['real'])/pol(co['den'])
 source=[]
 for col in raw['actual_polynomial_C_source_columns_both_y_components']:
  vals=[]
  for even,odd in col:value=dec(even)+y*dec(odd);assert not value.imag;vals.append(value)
  source.append(vals)
 units={'h','u','h - 1','h + 1','u - 1','u + 1','u^2 + 1','h^2 + h + 1'};fac=lambda p:[(str(f/f.leading_coefficient()),int(e))for f,e in p.factor()[1]];columns=[];scales=[];profiles=[];nativecoefficient_products=0
 for j,col in enumerate(source):
  signal.alarm(120);D=ctx.constant(1)
  for c in col:D*=c.den//D.gcd(c.den)
  df=fac(D);assert{f for f,e in df}<=units,('hu_extra_pole',df);DD=K(GaussianMultivariateFraction(K.native,D,K.native.polynomial_zero,K.native.polynomial_one));values=[c*DD for c in col];G=None
  for c in values:
   assert c.den==K.native.polynomial_one and not c.imag
   if c:G=c.real if G is None else G.gcd(c.real)
  assert G is not None;gf=fac(G);assert{f for f,e in gf}<=units,('hu_nonunit_content_kept',gf);GG=K(GaussianMultivariateFraction(K.native,G,K.native.polynomial_zero,K.native.polynomial_one));values=[c/GG for c in values];scale=DD/GG
  for old,new in zip(col,values):assert new/scale==old
  profiles.append([max((int(c.real.degrees()[a])for c in values if c),default=-1)for a in range(2)]);columns.append(list(map(encode,values)));scales.append({'actual_hu_column_unit':encode(scale),'denominator_factors':df,'removed_content_factors':gf})
 assert poly_products+K.multiplications<=1000000
 out={'status':'EXACT_ALL_CLOSED_PHYSICAL_H_U_SFU_POLYNOMIAL_FIVE_SOURCE','physical_parameter_map':{'r':'(h-1)*(u+1)/((h+1)*(u-1))','s':'(u-1)^2/(u+1)^2','y':'(u-1)/(u+1)','n':'h+h^-1+1','t':'u+u^-1'},'all_inverse_parameter_and_workingunit_identities_exact':True,'workingunit_order':sorted(units),'actual_polynomial_C_columns':columns,'actual_unit_column_change_from_SFU_source':scales,'actual_h_u_column_degree_profiles':profiles,'all720_original_source_inverse_coefficients_exact':True,'source_scope':'FulloriginalThreeLfive-source atALLregularh,u;n!=-1,0,3. h2+1(n1)isNOTinverted. yisactual(u-1)/(u+1);neverzeroformalcomponentswithoutproof. OriginalASconstructedplaneiff lasttwohu-sourcephaseszero,viaretainedSFUandcolumnunits. RecognitionitselfstillOPEN.','native_direct_polynomial_products':poly_products,'native_direct_polynomial_max_degrees':poly_maxdegrees,'native_direct_polynomial_max_coefficient_bits':poly_maxbits,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/after_threeL_SFU_h_u_polynomial_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALL_CLOSED_H_U_SFU_SOURCE','profiles',profiles,'products',K.multiplications,'degrees',K.max_degrees,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':run()
