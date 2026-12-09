"""Exact reduction of all nonzero-volume diagonal crossed support to two volume values."""
from pathlib import Path
import json
import sympy as s
from verify_cy_one_commutator_double_split_diagonal_nonisotropic import x,g,ss,tt,kk,Q,eqs

def main():
 root=Path(__file__).resolve().parents[1]
 GB=s.groebner(eqs,*x[:9],ss,tt,g,kk,domain=s.QQ,order='grevlex')
 params=[v for v in GB if not (v.free_symbols & set(x))]
 canonical={s.Poly(v,ss,tt,g,kk).monic().as_expr() for v in params}
 wanted=[g*kk*(8*g-1)*(12*g-1),g*kk*(8*g-1)*(108*kk-1)]
 assert all(s.Poly(v,ss,tt,g,kk).monic().as_expr() in canonical for v in wanted)
 assert s.expand(tt**2*Q[0,0]+ss**2*Q[5,5]-2*ss*tt*Q[0,5]+2*g*ss*tt-4*kk*(ss+tt)**2)==0
 assert Q[0,0].subs(ss,0)==4*kk and Q[5,5].subs(tt,0)==4*kk
 G8=s.groebner([v.subs(g,s.Rational(1,8)) for v in params],ss,tt,kk,domain=s.QQ,order='grevlex')
 c8=[4*kk+(ss-tt)**2-s.Rational(1,16),ss*tt-16*kk*(ss+tt)**2,
 (1-64*kk)*((ss+tt)**2-s.Rational(1,16))]
 assert all(G8.reduce(v)[1]==0 for v in c8)
 G12=s.groebner([v.subs({g:s.Rational(1,12),kk:s.Rational(1,108)}) for v in params],ss,tt,domain=s.QQ,order='grevlex')
 c12=[ss**2+tt**2+s.Rational(5,108),ss*tt+s.Rational(1,54),(tt-2*ss)*(ss-2*tt)]
 assert all(G12.reduce(v)[1]==0 for v in c12)
 # Coordinate consequences simplify the exceptional volume, before any regularity claim.
 coord=[g*(g-s.Rational(1,8))*x[j] for j in [2,4,6,7]]+[g*(kk*x[1]-x[6]),g*(kk*x[3]-x[7])]
 canonical_full={s.Poly(v,*x[:9],ss,tt,g,kk).monic().as_expr() for v in GB}
 assert all(s.Poly(v,*x[:9],ss,tt,g,kk).monic().as_expr() in canonical_full for v in coord)
 report={'status':'PASS','scope':'Necessary complete finite base-parameter reduction for S4_22 diagonal support with k*gamma!=0; no regularity sufficiency asserted.',
 'full_groebner_basis':list(map(str,GB)),'parameter_only_basis_elements':list(map(str,params)),
 'volume_constraints':list(map(str,wanted)),'nonzero_external_coordinates':'s*t!=0, since Q00 at s=0 and Q55 at t=0 equal4k.',
 'gamma_one_eighth_groebner':list(map(str,G8)),'gamma_one_eighth_consequences':list(map(str,c8)),
 'gamma_one_eighth_cases':['k=s*t, s+t=+/-1/4; all s*t!=0.','k=1/64, s=t!=0; overlap with preceding case exactly s=t=+/-1/8.'],
 'gamma_one_twelfth_groebner':list(map(str,G12)),'gamma_one_twelfth_consequences':list(map(str,c12)),
 'gamma_one_twelfth_cases':'k=1/108; (s,t)=(a,2a) or (2a,a), a^2=-1/108; four points.',
 'exceptional_volume_coordinate_consequences':list(map(str,coord)),
 'limitations':['Remaining mixed coefficients, existence, regularity and all isomorphisms in these nonzero-volume charts still require classification.','Crossed supports of size three/four, independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_diagonal_volume_reduction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all nonzero diagonal volumes reduce to gamma1/8 (three curves) or gamma1/12,k1/108 (four points); exact full Schur elimination',flush=True)
if __name__=='__main__':main()
