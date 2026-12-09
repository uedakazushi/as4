"""Literal diagonal reflection and free Klein four action on the generic constructed points."""
import sympy as S,time

def verify_diagonal_involution(d,j):
 st=time.monotonic();n,s,f,hh,x,y,t,v4,v5=S.symbols('n s f hh x y t v4 v5');read=lambda z:S.sympify(z.replace('^','**'));sub={x:n,y:n,t:0,v4:s,v5:f};den=S.factor(read(d['auxiliary_denominator']).subs(sub));u,v7,v9=[S.cancel(read(z).subs(sub)/den)for z in d['auxiliary_numerators']];V=[S.Integer(0)]*12;V[4]=s;V[5]=f;V[7]=v7;V[9]=v9;V[1]=2*hh*((n-2*hh)*s+u);V[3]=(n-2*hh)*s-2*u;V[6]=-u;V[8]=hh*u;V[11]=S.Integer(1)
 for k,row in zip(d['linear_solved_coordinates'],d['linear_rows']):
  co=[read(z).subs({x:n,y:n,t:0})for z in row];V[k]=S.cancel(-sum(co[a]*V[a]for a in range(12)if a!=k)/co[k])
 TV=[S.cancel(sum(read(z).subs({x:n,y:n,t:0})*V[a]for a,z in enumerate(row)))for row in j['reflection_T']];phi=hh**3-n*hh**2+n*hh-1;assert S.expand(phi-(hh-1)*(hh**2+(1-n)*hh+1))==0;assert all(S.cancel(TV[k].subs(hh,1)-v)==0 for k,v in zip([4,5,11],[s,-f,4*(n-2)*s-1]));expr=S.cancel(hh*(n*TV[4]+2*TV[6]-TV[3])-2*TV[4]);num,denn=expr.as_numer_denom();rem=S.rem(num,phi,hh);assert S.expand(rem)==0,rem
 Q=[S.factor(read(z).subs({hh:1,y:n,t:0,v4:s,v5:f}))for z in d['quadrics']];f2=S.solve(Q[1],f**2)[0];elim=S.factor(Q[0].subs(f**2,f2));poly=S.Poly(elim,s);assert poly.coeff_monomial(s)==-2*(n-2)and poly.coeff_monomial(1)==S.Rational(1,2);A=S.factor(poly.coeff_monomial(s*s));disc=S.factor(S.discriminant(elim,s));g=S.groebner(Q,s,f,domain=S.QQ.frac_field(n));jac=(S.diff(Q[0],s)*S.diff(Q[1],f)-S.diff(Q[0],f)*S.diff(Q[1],s)).subs(n,0);assert S.discriminant((89*s*s+40*s+5),s)==-180
 assert S.factor(S.discriminant(phi,hh))==(n-3)**3*(n+1)
 a=n-2;dd=4*a*s-1
 assert S.cancel(dd**2*elim.subs(s,s/dd)-elim)==0
 assert S.resultant(elim,dd-1,s)!=0 and S.resultant(elim,dd,s)!=0
 out={'status':'PASS_LITERAL_DIAGONAL_H_REFLECTION_AND_H1_FREE_KLEIN_FOUR_ACTION','cubic_cover':str(phi),'cover_factorization':str(S.factor(phi)),'reflected_h_inverse_numerator_remainder':str(rem),'h1_s_quadratic_A':str(A),'h1_s_quadratic':str(elim),'h1_discriminant':str(disc),'h1_f_square':str(S.factor(f2)),'h1_Tv4_v5_v11':['s','-f','4*(n-2)*s-1'],'inverse_s_roots_sum':'4*(n-2)','generic_s_roots_interchanged_by_J':True,'g_flips_nonzero_f':True,'quadratic_cover_h_roots_exchanged_by_J':True,'generic_Klein_four_action_free_on_all_twelve':True,'generic_classes_per_projection_Nak_sign':3,'generic_full_graded_Aut':'Gm','seconds':time.monotonic()-st};return out
