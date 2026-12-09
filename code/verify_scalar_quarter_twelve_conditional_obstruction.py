"""Verify the polynomial identities in a conditional ten-equation obstruction.
This does not prove these ten equations necessary for the original rank locus.
"""
import json,sympy as s
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
A,C,D,E,F,G,H,r,ss,t,u,v=s.symbols('A C D E F G H r s t u v')
fs=[F*G+E*H+r,v*F-2*u*H,ss*F-u*F/2+r*H/4-ss*H/2-u*H/2,r*F+u*F-r*H/2+ss*H+u*H,t*E,C*D-D*H+E*H+G*H+r/2-ss+t-v/2+u,A*C-2*C*G+D*H-2*G*H-2*t+v,v*A+v*D-v*G+C+H,r*A+u*E+u*G+C+F,r*v]
data=json.loads((ROOT/'research_inputs/scalar_quarter_twelve_conditional_obstruction.json').read_text())
rename={'z0':A,'z2':C,'z9':D,'z12':E,'z13':F,'z15':G,'z16':H,'z4':r,'z5':ss,'z10':t,'z14':u,'z11':v}
assert len(data['constraints'])==10
assert all(s.expand(s.sympify(q.replace('^','**'),locals=rename)-f)==0 for q,f in zip(data['constraints'],fs))
zero=lambda e: s.expand(e)==0
z={t:0,u:0,v:0};f3,f4=fs[2].subs(z),fs[3].subs(z)
assert zero(4*(F-H/2)*f4-4*H*f3-4*r*F*(F-H))
assert zero(fs[8].subs({**z,F:H,C:-H})-r*A)
z.update({r:0,ss:0,H:-C,F:-C})
assert zero(fs[0].subs(z)+C*(E+G))
assert zero(fs[5].subs(z)-2*C*D+C*(E+G))
z={r:0,ss:0,t:0,H:-F,v:-2*u,G:E}
assert all(zero(fs[j].subs(z))for j in[0,1,2,3,4,9])
assert zero((fs[2]+fs[3]/2).subs(r,0)-ss*F)
z.update({F:-u*(A+D),H:u*(A+D),C:u*(A+D-2*E)})
assert zero(fs[7].subs(z,simultaneous=True))and zero(fs[8].subs(z,simultaneous=True))
assert zero(fs[5].subs(z,simultaneous=True)-2*u*(A*E+1))
assert zero(fs[6].subs(z,simultaneous=True)-u*((A+D-2*E)**2-2*(A*E+1)))
report={'status':'PASS','scope':'Explicit algebraic identities supporting the complete written case proof for ten displayed equations.','nonzero_hypotheses':['A','C','D','E','F','H'],'conclusion':'The ten equations have no simultaneous solution under these hypotheses.','limitations':['Necessity of these equations for the original twelve-support rank-six locus is unproved.','This certificate does not assert characteristic-zero exclusion of twelve supports.']}
(ROOT/'certificates/scalar_quarter_twelve_conditional_obstruction_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: conditional ten-equation obstruction identities;original-ideal necessity remains unproved')
