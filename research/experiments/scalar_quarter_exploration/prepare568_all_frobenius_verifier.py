from pathlib import Path
src=Path('code/verify_scalar_quarter_ten_weight_generic_frobenius.py').read_text();src=src[:src.index("print('G3 BUILT'")];src=src.replace('Generic quadratic Frobenius dual from explicit finite quotient minors;Koszulity is not asserted.','All-parameter quadratic Frobenius dual via two independent minor covers;Koszulity is not asserted.')
src+='''
# Use trace coordinates on E3. They require no selected inverse minor.
records=json.loads((ROOT/'research_inputs/scalar_quarter_ten_weight_all_frobenius_minors.json').read_text());domain=s.QQ_I;D0=s.Poly(u*(1+4*u**4),u,domain=domain)
def localized_unit(expr):
 n,d=s.cancel(expr).as_numer_denom()
 for q in[n,d]:
  p=s.Poly(q,u,domain=domain)
  if p.is_zero:return False
  while p.degree()>0:
   gg=s.gcd(p,D0)
   if gg.degree()==0:return False
   p=p.exquo(gg)
 return True
m3=M3.to_list();rows=[]
for a in range(6):
 for j in range(10):
  row=[K.zero]*16
  for b,c in product(range(4),repeat=2):
   val=EE[4*b+c][j]
   if val:
    for k in range(4):row[4*k+c]+=val*m3[4*a+b][k]
  rows.append(row)
G4=DomainMatrix.from_list(rows,K);top=DomainMatrix.from_list([[K.one if a==b else K.zero]for a,b in product(range(4),repeat=2)],K);assert(G4*top).is_zero_matrix
# A global E3 basis minor,unlike the earlier artifact with an extra degree8 factor.
rs0=[22,23,4,8];minor0=K.to_sympy(M3.extract(rs0,list(range(4))).det());assert localized_unit(minor0)
proof=[]
for degree,G,rank in[(3,G3,20),(4,G4,15)]:
 rec=next(r for r in records if r['degree']==degree);polys=[];ds=[]
 for row in rec['records']:
  assert len(row['rows'])==rank and len(row['columns'])==rank
  val=G.extract(row['rows'],row['columns']).det();expr=K.to_sympy(val);assert s.cancel(expr-s.sympify(row['minor']))==0
  num,den=s.cancel(expr).as_numer_denom();assert localized_unit(den);polys.append(s.Poly(num,u,domain=domain));ds.append(str(expr));print('EXACT_MINOR_PASS',degree,len(polys),flush=True)
 assert len(polys)==2
 aa,bb,gg=s.gcdex(polys[0],polys[1]);assert aa*polys[0]+bb*polys[1]==gg and localized_unit(gg.as_expr())
 proof.append({'degree':degree,'rank':rank,'minors':rec['records'],'bezout_coefficients':[str(aa.as_expr()),str(bb.as_expr())],'unit_gcd':str(gg.as_expr())})
# In trace-dual degree3 coordinates,the four square relations already kill degree5.
G5=DomainMatrix.from_list([[EE[4*a+c][j]for c in range(4)]for a in range(4)for j in range(10)],K)
assert G5.extract([10*a+a for a in range(4)],list(range(4)))==DomainMatrix.eye(4,K).to_dense()
report={'status':'PASS','scope':'Every u!=0 with1+4u^4!=0,including the nine-weight boundary1+8u^4=0.','coefficient_field':'Q(i)(u),with all rank lower bounds proved over Q(i)[u,1/(u(1+4u^4))]','quadratic_dual_dimensions':[1,4,6,4,1,0],'relation_quotient_ranks':[20,15,4],'global_apolar3_basis_rows':rs0,'global_apolar3_unit_minor':str(minor0),'rank_certificates':proof,'method':'Two exact minors and an independently expanded polynomial Bezout identity for each of degrees3 and4;degree5 identity submatrix;full apolar quotient maps and scalar cyclic tensor.','limitations':['Finite quadratic Frobenius does not imply Koszul. AS regularity remains unproved.','The u=0 and1+4u^4=0 loci are outside this rank-six chart.']}
(ROOT/'certificates/scalar_quarter_ten_weight_all_frobenius_certificate.json').write_text(json.dumps(report,indent=2)+'\\n');print('PASS: all parameters,including the nine-weight boundary;quadratic Frobenius14641;Koszulity not asserted')
'''
Path('code/verify_scalar_quarter_ten_weight_all_frobenius.py').write_text(src)
