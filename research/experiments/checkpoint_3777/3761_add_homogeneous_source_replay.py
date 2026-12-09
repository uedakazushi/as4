from pathlib import Path
p=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_projective_boundary_degree2_open.py');s=p.read_text();needle='# The x image has degree nine, so each of the nine critical x has exactly one A9 root.'
code='''# Independently derive homogeneous coordinates and conics from the pinned original family.
hh,vs,vf,vr=S.symbols('hh v4 v5 rr');yy,tt=S.symbols('y t');xa=1/hh-hh*hh
sub={S.Symbol('hh'):hh,S.Symbol('v4'):vs,S.Symbol('v5'):vf,S.Symbol('x'):xa,yy:0,tt:0}
dn=S.cancel(S.sympify(data['auxiliary_denominator']).subs(sub));u,g,j=[S.cancel(S.sympify(q).subs(sub)/dn)for q in data['auxiliary_numerators']]
va=[S.Integer(0)]*12;va[4]=vs;va[5]=vf;va[7]=g;va[9]=j;va[1]=2*hh*(-2*hh*vs+u);va[3]=-2*hh*vs-2*u;va[6]=-u;va[8]=hh*u;va[11]=1
for jj,row in zip(data['linear_solved_coordinates'],data['linear_rows']):
 cs=[S.sympify(q).subs({S.Symbol('x'):xa,yy:0,tt:0})for q in row];va[jj]=S.cancel(-sum(cs[k]*va[k]for k in range(12)if k!=jj)/cs[jj])
for v,row in zip(va,inp['homogeneous_V']):
 pp=S.Poly(v,vs,vf,domain=S.QQ.frac_field(hh));assert pp.total_degree()<=1
 assert all(S.cancel(pp.coeff_monomial(m)-S.sympify(c))==0 for m,c in zip([vs,vf,1],row))
expected=[(2*hh**6+11*hh**3+9)*vs**2+2*(hh**3+3)*vs*vr+vr**2+hh*(2*hh**3+1)*vf**2,hh**2*((10*hh**3+11)*vs**2+4*(1-hh**3)*vs*vr)+(2*hh**3+1)*(4*hh**3+1)*vf**2]
for raw,ex,scale in zip(data['quadrics'],expected,[hh**2/2,hh]):
 pp=S.Poly(S.sympify(raw).subs({yy:0,tt:0}),vs,vf);hom=sum(co*vs**m[0]*vf**m[1]*vr**(2-sum(m))for m,co in pp.terms());assert S.expand(hom-scale*ex)==0
'''
assert needle in s;s=s.replace(needle,code+'\n'+needle);p.write_text(s)
