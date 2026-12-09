"""One nonzero external coefficient: universal volume reduction and a complete affine candidate atlas."""
from pathlib import Path
from itertools import combinations
import json,time
import sympy as s
from verify_cy_one_commutator_double_split_full_zero_external import x,g,ss,tt,hh,kk,Q,R
from verify_x_full22 import exact_hilbert_from_coefficients

def main():
 root=Path(__file__).resolve().parents[1];started=time.monotonic()
 eqs=sorted(set(s.expand(a.subs({ss:0,kk:hh})) for a in Q),key=str)
 print('START full one-external QQ Groebner basis',flush=True)
 GB=s.groebner(eqs,*x[:9],tt,g,hh,domain=s.QQ,order='grevlex')
 needed=[-4*g*g+4*hh+tt*tt,tt*(hh*hh*x[2]-x[8]),hh*hh*x[1]-hh*hh*x[2]-x[7]+x[8],
 (8*g-1)*(x[0]-2*x[1]+x[2]),(8*g-1)*(x[4]-2*x[7]+x[8]),
 hh*x[0]-2*hh*x[1]+hh*x[2]-tt+x[3]-2*x[5]+x[6],
 -hh*tt+hh*x[3]-2*hh*x[5]+hh*x[6]+x[4]-2*x[7]+x[8],
 8*g*g-g+2*hh*tt*(x[1]-x[2])+2*tt*(x[5]-x[6])]
 assert all(GB.reduce(s.expand(a))[1]==0 for a in needed)
 aa,bb,dd=s.symbols('aa bb dd');hv=g*g-tt*tt/4
 cv=dd+g*(1-8*g)/(2*tt)-hv*(aa-bb)
 reduced={x[0]:2*aa-bb,x[1]:aa,x[2]:bb,x[3]:2*cv-dd+tt,x[4]:hv*hv*(2*aa-bb),x[5]:cv,x[6]:dd,x[7]:hv*hv*aa,x[8]:hv*hv*bb}
 polys=sorted(set(s.cancel(a.subs(hh,hv).subs(reduced,simultaneous=True)).as_numer_denom()[0] for a in eqs),key=str)
 small=s.groebner(polys,aa,bb,dd,g,tt,domain=s.QQ,order='grevlex')
 force=[tt*tt*(4*(aa-bb)*g*tt+8*g-1),tt*(4*bb*g*g+bb*tt*tt-4*dd-2*tt)]
 assert all(small.reduce(s.expand(a))[1]==0 for a in force)
 # t!=0 forces g!=0; the entire non-eighth-volume locus lies in this irreducible family.
 delta=(1-8*g)/(4*g*tt);JJ=g*g+tt*tt/4
 normal=dict(zip(x[:9],[bb+2*delta,bb+delta,bb,(bb+2*delta)*JJ+tt/2,hv*hv*(bb+2*delta),(bb+delta)*JJ-tt/2,bb*JJ-tt/2,hv*hv*(bb+delta),hv*hv*bb]))
 assert all(s.cancel(a.subs(hh,hv).subs(normal,simultaneous=True))==0 for a in eqs)
 external={x[9]:0,x[10]:1,x[11]:1,x[12]:hv,x[13]:hv,x[14]:tt}
 rr=R.subs({**external,**normal},simultaneous=True).applyfunc(s.cancel);K=s.QQ.frac_field(g,tt,bb)
 rels=[[(i//4,i%4,K.from_sympy(rr[i,j])) for i in range(16) if rr[i,j]] for j in range(6)]
 dims,steps=exact_hilbert_from_coefficients(rels,K,3);assert dims==[1,4,10,21]
 print('NON-EIGHTH EXCLUSION PASS',flush=True)
 # The eighth-volume atlas, without any extra parameter localization.
 aa,bb,cc,vv,DD,SS,qq=s.symbols('aa bb cc vv DD SS qq');he=s.Rational(1,64)-tt*tt/4
 linear={x[0]:aa,x[1]:bb,x[2]:cc,x[3]:vv+tt-he*(aa-cc),x[4]:he*he*aa,x[5]:vv-he*(bb-cc),x[6]:vv,x[7]:he*he*bb,x[8]:he*he*cc}
 diff={aa:cc+2*DD+SS,bb:cc+DD};q=vv+he*cc-2*he/tt
 T1=SS*q-DD/(16*tt);T2=cc-1/tt-16*(tt*DD+2)*q
 originals=[s.expand(a.subs({g:s.Rational(1,8),hh:he}).subs(linear,simultaneous=True).subs(diff)) for a in eqs]
 rows=[]
 for f in originals:
  alpha=f.coeff(SS).coeff(vv);beta=-f.coeff(DD).coeff(vv)/(16*tt)
  assert s.cancel(f-alpha*T1-beta*T2)==0;rows.append([alpha,beta])
 # One coefficient minor is a nonzero constant times a power of t; hence the two displayed equations are necessary as well as sufficient at every t!=0.
 chosen=None;matrix=s.Matrix(rows)
 for inds in combinations(range(len(rows)),2):
  det=s.factor(matrix[list(inds),:].det())
  if not det:continue
  num,den=s.cancel(det).as_numer_denom();factors=s.factor_list(num)[1]+s.factor_list(den)[1]
  if all(s.expand(f-tt)==0 or s.expand(f+tt)==0 for f,power in factors):chosen={'rows':inds,'determinant':str(det)};break
 assert chosen is not None
 cv=1/tt+32*qq+256*tt*tt*SS*qq*qq;dv=16*tt*SS*qq;vvalue=qq-he*cv+2*he/tt
 coordinates={aa:cv+2*dv+SS,bb:cv+dv,cc:cv,vv:vvalue}
 atlas={a:s.cancel(b.subs(coordinates,simultaneous=True)) for a,b in linear.items()}
 assert all(s.cancel(a.subs({g:s.Rational(1,8),hh:he}).subs(atlas,simultaneous=True))==0 for a in eqs)
 assert s.cancel((atlas[x[0]]-2*atlas[x[1]]+atlas[x[2]])-SS)==0
 assert s.cancel((atlas[x[6]]+he*atlas[x[2]]-2*he/tt)-qq)==0
 # S=0 is the already excluded family at g=1/8, with b=C.
 excluded={a:s.cancel(b.subs(g,s.Rational(1,8)).subs(s.Symbol('bb'),cv.subs(SS,0))) for a,b in normal.items()}
 assert all(s.cancel(atlas[a].subs(SS,0)-excluded[a])==0 for a in x[:9])
 report={'status':'PASS','scope':'Four-cross S4_22 with exactly one nonzero external coefficient, normalized to s=0,t!=0.',
 'full_QQ_basis':{'variables':list(map(str,[*x[:9],tt,g,hh])),'order':'grevlex','basis':list(map(str,GB)),'verified_consequences':list(map(str,needed))},
 'non_eighth_volume':{'reduced_basis':list(map(str,small)),'forcing_equations':list(map(str,force)),
 'complete_containing_family':{str(a):str(b) for a,b in normal.items()},'parameter_domain':'g*t*(4*g^2-t^2)!=0, b arbitrary; the argument only needs its g!=1/8 open subset.',
 'generic_Hilbert_dimensions':dims,'quotient_steps':steps,'uniform_exclusion':'The original polynomial degree3 relation matrix has generic rank43. Its specializations have dim A3>=21.'},
 'eighth_volume_atlas':{'h':'1/64-t^2/4','domain':'t*(4*t-1)*(4*t+1)!=0, S and q arbitrary.',
 'normal_form':{str(a):str(b) for a,b in atlas.items()},'two_equations':[str(T1),str(T2)],'original_equation_coefficients':[[str(c) for c in row] for row in rows],
 'unit_coefficient_minor':chosen,'inverse':['S=x0-2*x1+x2','q=x6+h*x2-2*h/t'],'excluded_divisor':'S=0 is contained in the above excluded family.'},
 'elapsed_seconds':time.monotonic()-started,
 'limitations':['Regularity for S!=0 and the full residual orbits of the eighth-volume atlas remain.','Four-cross strata with both external coefficients nonzero, independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_one_external_reduction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: one-external volume=1/8 for all regular members; complete affine two-parameter mixed atlas; S=0 excluded',flush=True)
if __name__=='__main__':main()
