"""Positive elimination for the two actual mixed functional charts.

Scalar polynomial identities only;1600degree/250000bits/100000terms,
integer-clearing24000degree,120s stages/600s/2GiB. No AS adoption.
"""
import json,signal,time,resource
import sympy as sp
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);h,u,v=sp.symbols('h u v');polys=[];metadata=[]
    for chart in[1,3]:
        report=json.loads((ROOT/f'work/first_I_diagonal_remaining_rational_nil_mixed_pair_chart{chart}_norm_probe.json').read_text());record=next(a for a in report['factorizations']if a['name']=='norm_QQ_primitive_numerator');assert len(record['factors'])==1;factor=record['factors'][0];p=sp.Poly(sp.sympify(factor['polynomial'].replace('^','**')),h,u);assert all(m[1]%2==0 for m,c in p.terms());q=sp.Poly.from_dict({(m[0],m[1]//2):c for m,c in p.terms()},(h,v)).as_expr();polys.append(q);metadata.append({'chart':chart,'factor':factor})
    A,B=polys;D=sp.QQ.frac_field(h);a,b=sp.Poly(A,v,domain=D),sp.Poly(B,v,domain=D);quot,rem=sp.div(b,a);print('EXACT_PAIRING_SECOND_FACTOR_REDUCED',a.degree(),b.degree(),rem.degree(),'seconds',time.monotonic()-start,flush=True);s,t,g=sp.gcdex(a,rem);assert g.as_expr()==1;s=s-t*quot;assert s*a+t*b==g;print('EXACT_PAIRING_FUNCTION_FIELD_BEZOUT','seconds',time.monotonic()-start,flush=True);signal.alarm(120);K=ScalarField(h,u);co=[]
    for q in[s,t]:co.append(K(sp.cancel(q.as_expr().subs(v,u*u))))
    aa,bb=[K(q.subs(v,u*u))for q in[A,B]];assert co[0]*aa+co[1]*bb==K.one;den=co[0].den;den=den*(co[1].den//den.gcd(co[1].den));p=K(GaussianMultivariateFraction(K.native,den,K.native.polynomial_zero,K.native.polynomial_one));x,y=[c*p for c in co];assert x*aa+y*bb==p and x.den.is_one()and y.den.is_one();fac=den.factor();print('EXACT_PAIRING_COVER_BASE_DENOMINATOR',[(str(f),int(e))for f,e in fac[1]],'seconds',time.monotonic()-start,flush=True);report={'status':'POSITIVE_TWO_PAIRING_CHART_BEZOUT_EXCEPT_EXPLICIT_BASE_DENOMINATOR_ONLY_NO_AS_CLAIM','factors':metadata,'positive_Bezout':[encode(x),encode(y)],'denominator':str(den),'denominator_factors':[[str(f),int(e)]for f,e in fac[1]],'scalar_degrees':K.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_rational_nil_pairing_cover_probe.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);return report


if __name__=='__main__':run()
