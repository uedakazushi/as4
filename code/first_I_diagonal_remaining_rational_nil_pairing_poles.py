"""Actual mixed-table and pairing poles; bookkeeping q is never inverted.

This returns scalar support certificates, no new algebra coordinates.
100degree source coordinates,1600degree scalar identities,120s/600s/2GiB.
"""
import json,signal,time,resource
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_tensor import construct
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);B,E,h,u,n,t,C,R,W,up,um,ep,em,a,ann,source=construct();polynomials={}
    def scalar(c):
        polynomials[str(c.den)]=c.den
    def walk(c):
        if hasattr(c,'raw'):scalar(c)
        elif hasattr(c,'values'):
            for d in c.values:walk(d)
        else:
            for d in c:walk(d)
    walk([E.table,C,R,W,up,um,ep,em,a,ann])
    def encoded(c):
        p=lambda data:B.context.from_dict({tuple(m):fmpq(v)for m,v in data});z=B(GaussianMultivariateFraction(B.native,p(c['real']),p(c['imag']),p(c['den'])));scalar(z)
    for chart in[1,3]:
        d=json.loads((ROOT/f'work/first_I_diagonal_remaining_rational_nil_mixed_chart{chart}_witnesses.json').read_text())
        for key in['functional','L','pairing']:
            def scan(x):
                if isinstance(x,dict)and'real'in x:encoded(x)
                else:
                    for y in x:scan(y)
            scan(d[key])
    factors={}
    for p in polynomials.values():
        unit,fac=p.factor();q=B.native.polynomial_one*unit
        for f,e in fac:q*=f**int(e);factors[str(f)]=f
        assert q==p
    # Directly confirm the two nil/parent planes complement each other.
    from first_I_diagonal_L_zero_remaining_cubic_tensor import det
    mat=list(map(list,zip(up,ep,um,em)));dd=det(mat,E);expected=E(-(u-1/u)**2/h);assert dd==expected
    # Coefficient Gaussian conjugation fixes the actual algebra, and turns
    # a right nil multiplication minor into a left one.
    conj=lambda z:GaussianMultivariateFraction(B.native,z.real,-z.imag,z.den)
    assert all(not x.imag for row in E.table for col in row for x in col)
    assert all(B(conj(R[j][4*b+c].values[k]))==R[j][4*c+b].values[k]for j in range(6)for b in range(4)for c in range(4)for k in range(4))
    report={'status':'EXACT_ALL_ACTUAL_RATIONAL_NIL_MIXED_AND_TWO_PAIRING_POLES','actual_denominator_polynomials':sorted(polynomials),'irreducible_actual_pole_support':sorted(factors),'excluded_bookkeeping':'The stored monogenic q and old basis determinant are not used in mixed multiplication, original conics, point map, or pairing norm and impose no additional open condition.','point_map':'F=1; S=basis3,U=basis1,U2=basis2. The original conics vanish. The free4 algebra and finiteflat4 projective intersection have equal ranks; generated affine coordinate algebra gives a closed immersion, finite/proper gives global closed immersion, hence an isomorphism.','nil_parent_complement_determinant':'-(u-u^-1)^2/h','Gaussian_conjugation_transposes_all6_actual_relations':True,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_rational_nil_pairing_poles.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print('EXACT_RATIONAL_NIL_ACTUAL_POLES',sorted(factors),'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
