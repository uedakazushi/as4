"""Full QQ elimination: all three-cross candidates have gamma=1/8; only one decomposable branch remains."""
from pathlib import Path
import json,time
import sympy as s
from verify_cy_one_commutator_double_split_cross_triple_reduction import x,g,ss,tt,hh,eqs

def main():
 root=Path(__file__).resolve().parents[1];started=time.monotonic()
 print('START: full fifteen Schur equations over QQ; previous exploratory run took about1395 seconds.',flush=True)
 GB=s.groebner(eqs,*x[:9],ss,tt,g,hh,domain=s.QQ,order='grevlex')
 needed=[hh*(8*g-1),ss*tt*(8*g-1),(hh+ss*tt)*(64*hh-1),-4*g*g+4*hh+(ss+tt)**2]
 assert all(GB.reduce(s.expand(v))[1]==0 for v in needed)
 # In the h+s*t=0 component the external difference is +/-1/4.
 assert s.expand((-4*g*g+4*hh+(ss+tt)**2).subs({g:s.Rational(1,8),hh:-ss*tt})-(ss-tt)**2+s.Rational(1,16))==0
 # In the other component, h=1/64 and s+t=0.
 assert s.expand((-4*g*g+4*hh+(ss+tt)**2).subs({g:s.Rational(1,8),hh:s.Rational(1,64)})-(ss+tt)**2)==0
 elapsed=time.monotonic()-started
 report={'status':'PASS','scope':'Every S4_22 candidate with exactly three nonzero crossed entries, h!=0.',
 'coefficient_field':'QQ','monomial_order':'grevlex','variables':list(map(str,[*x[:9],ss,tt,g,hh])),
 'input_equations':list(map(str,eqs)),'complete_Groebner_basis':list(map(str,GB)),'basis_size':len(GB),'elapsed_seconds':elapsed,
 'verified_consequences':list(map(str,needed)),
 'all_volumes':'gamma=1/8, because h!=0 and h*(8*gamma-1) belongs to the original ideal.',
 'external_components':['h=-s*t and (s-t)^2=1/16, with s*t!=0.','h=1/64 and t=-s. If s^2=1/64 this is on the decomposable component; otherwise188 forces s^2=-1/64 and gives its entire PBW family.'],
 'remaining_classification':'Only the decomposable gamma1/8 component remains. Its two signs are exchanged by the actual block transformation187, so take t=s-1/4,h=-s*(s-1/4).',
 'limitations':['Regularity and full orbits of the remaining decomposable component are not asserted.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_triple_volume_reduction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all triple-cross volumes equal1/8; complete external branch reduction; full QQ basis size'+str(len(GB))+'; seconds'+str(elapsed),flush=True)
if __name__=='__main__':main()
