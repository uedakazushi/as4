exec(open('work/5095_third_S_coordinate_and_even_Y_gcd.py').read().split('gcd=None')[0])
from first_I_resonant_third_all_finite_Punit_AS import separate_graphs
cases,graphs=separate_graphs(P,E.square)
def inverse(p,g):
 gg,a,b=p.xgcd(g);assert gg.degree()==0 and gg[0];return(a/gg[0])%g
def lf(v,g):
 assert not v.imag;return(qqpoly(str(v.real))*inverse(qqpoly(str(v.den)),g))%g
def kval(v,rr,g):return(lf(v.a,g)+rr*lf(v.b,g))%g
# Audit S on all P-unit graphs: it vanishes on the critical quartic unit graph.
S_exceptions=[]
assert not s.b
for case in cases:
 g=qqpoly(case['factor']);rr=qqpoly(case['r_graph'])%g;a,b=kval(s.a.a,rr,g),kval(s.a.b,rr,g)
 val=(a*a-kval(E.square,rr,g)*b*b)%g if case['Y_graph']is None else(a+qqpoly(case['Y_graph'])*b)%g
 if val.gcd(g).degree()!=0:S_exceptions.append(case['name'])
assert S_exceptions==['quartic_critical_Yplus'];print('PASS_S_EXCEPTION_EXACTLY_QUARTIC_CRITICAL_YPLUS',flush=True)
# Raw intrinsic Y recovery: two eta-even compact coefficients suffice off two quadratics.
cofs=[];nn=[]
for i,j in [(0,2),(0,4)]:
 v=C[i][j]*F(u);assert not v.b;bb=v.a.b;a,b=complete_norm(bb);cofs.append(bb);nn.append(a)
g6=qqpoly('u^2-6*u+1');g34=qqpoly('u^2-34*u+1');expected=(g6*g34)**2;gg=nn[0].gcd(nn[1]);assert gg/gg.leading_coefficient()==expected/expected.leading_coefficient()
for formula in ['u^2-6*u+1','u^2-34*u+1']:
 g=qqpoly(formula);rr=qqpoly(graphs[formula]['critical_r_graph']);rr=-rr
 assert any(kval(v,rr,g).gcd(g).degree()==0 for v in cofs)
print('PASS_GLOBAL_RAW_Y_RECOVERY_PLUS_PUNIT_COMPLEMENT_GRAPHS',time.monotonic()-st,flush=True)
# B14 primitive chart.
g=next(qqpoly(ss)for ss in json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree40_open_literals.json.gz','rt'))['degree40_factors']if qqpoly(ss).degree()==14)
lam=W[1];assert not lam.b;sp=s/lam;nr,dr=complete_norm(sp);assert nr.gcd(g).degree()==0 and dr.gcd(g).degree()==0
v=W[3]/lam;assert not v.b;nr,dr=complete_norm(v.a.b);assert nr.gcd(g).degree()==0 and dr.gcd(g).degree()==0
print('PASS_B14_PRIMITIVE_S_AND_Y_RECOVERY',time.monotonic()-st,flush=True)
# Elliptic quotient in the exact source convention.
r=K.generator;alpha=3+2*r;delta=3-2*r;c=25-35*r/2;b=delta**3;k=2*(1+alpha);tt=r/(2*delta**2);XX=(5/c)*(u+c+b/u);ZZ=E.generator*E(tt*(1-b/u**2));assert ZZ*ZZ==E(XX**3-10*XX**2+17*XX)
u1=b/u;Y1=E.generator*E(-b/u**2);assert Y1*Y1==E(k*u1*(u1*u1+c*u1+b));assert (5/c)*(u1+c+b/u1)==XX;assert Y1*E(tt*(1-b/u1**2))==ZZ
# Eta-zero point and its translate, evaluated without an etale assumption.
def evleaf(v,at):
 def pp(p):return sum((K(int(co.numerator))/int(co.denominator)*at**int(e[0])for e,co in p.to_dict().items()),K.zero)
 return(pp(v.real)+K(S.I)*pp(v.imag))/pp(v.den)
def evK(v,at):return evleaf(v.a,at)+r*evleaf(v.b,at)
def eta(at,yy):return evK(F.square.a,at)+yy*evK(F.square.b,at)
a=10*(r-1);zero_sign=next(sign for sign in [1,-1]if not eta(K.one,sign*a));assert eta(K.one,-zero_sign*a)
Yzero=zero_sign*a;assert not eta(b,-b*Yzero);assert eta(b,b*Yzero);assert (5/c)*(1+c+b)==K(25);assert E(tt*Yzero*(1-b))==E(zero_sign*70*r)
# Images of every excluded P-zero graph in E': coordinates are rational over QQ(r).
images={}
for formula,rec in graphs.items():
 g=qqpoly(formula);rr=qqpoly(rec['critical_r_graph'])%g;dd=(3-2*rr)%g;bb=dd**3%g;cc=(25-35*rr/2)%g;X=(5*inverse(cc,g)*(qqpoly('u')+cc+bb*inverse(qqpoly('u'),g)))%g
 if rec.get('critical_r_all_Y_Pzero'):
  assert X==fmpq_poly([9]);images[formula]='(9, both signs 6r)';continue
 yy=qqpoly(rec['critical_Pzero_Y_minus'])%g;Z=(rr*inverse(2*dd**2,g)*yy*(1-bb*inverse(qqpoly('u^2'),g)))%g
 if g.degree()==2:assert X==fmpq_poly([1])and not(Z+2*rr)%g;images[formula]='(1,-2r)'
 else:
  assert X==fmpq_poly([17]);sgn=next(sign for sign in [1,-1]if not(Z-sign*34*rr)%g);images[formula]='(17,'+str(sgn)+'*34r)'
print('PASS_ELLIPTIC_QUOTIENT_REMOVED_POINTS_AND_SINGLE_ETA_ZERO_ORBIT',zero_sign,images,time.monotonic()-st,flush=True)
record={'status':'PASS_CLOSED_PARAMETER_SEPARATION_S_Y_AND_ELLIPTIC_QUOTIENT_POINT_IDENTITIES','S_exceptions':S_exceptions,'S_global_unit_claim':False,'raw_Y_coefficient_norm_gcd':'(u²-6u+1)²(u²-34u+1)²','B14_primitive_S_and_Y_units':True,'source_eta_zero_Y_at_u1_sign':zero_sign,'exceptional_Aut_orbit_point':['25',str(zero_sign)+'*70r'],'removed_elliptic_points':images,'elliptic_quotient_formula':'X=5/c*(u+c+b/u),Z=r/(2delta²)*Y*(1-b/u²)','full_closed_isomorphism_theorem_written':False,'seconds':time.monotonic()-st};Path('work/5099_third_closed_parameter_separation_and_elliptic_points.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],record['seconds'],flush=True)
