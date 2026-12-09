"""Specialization of the eight-cycle flag to (kappa+1)a^2=1."""
from sympy import Poly, QQ, cancel, factor_list, resultant, symbols
from sympy.polys.agca.extensions import MonogenicFiniteExtension
from verify_semisimple_direct345_secant_one import Specialization, relations, root_fields
from verify_semisimple_direct345_secant_one_collision import check_flag


def verify():
    t,z = symbols("t z")
    a = (t*t-2*t-1)/(t*t+1)
    c = (1-2*t-t*t)/(t*t+1)
    k = 1/a**2-1
    assert cancel(a*a+c*c-2)==0
    square = -2*t*(t+1)/(t*t+1)
    v = -a*(3*t*t+2*t+1)/(2*t*(t+1))
    base = QQ.frac_field(t)
    checks = Specialization(base)
    modulus = Poly(z*z-square,z,domain=base)
    assert modulus.is_irreducible
    checks.unit(square)
    field = MonogenicFiniteExtension(modulus)
    r = relations(k,a,c)
    def check_at(field,cv,root,checker):
        rel = [[cv(r[i,j]) for j in range(6)] for i in range(16)]
        seed = (field.one,cv(-a),root,root*cv(v))
        check_flag(field,rel,checker,seed)
    def generic_convert(x):
        checks.defined(x)
        return field.convert(x)
    check_at(field,generic_convert,field.generator,checks)
    A = symbols("A")
    support = {A-1}
    for f in checks.factors:
        other = cancel(f.subs(t,(1-t)/(1+t))).as_numer_denom()[0]
        if any(Poly(other,t).rem(Poly(g,t)).is_zero for g in checks.factors):
            support.update(g for g,_ in factor_list(resultant(f,(t*t+1)*A-(t*t-2*t-1),t))[1])
    assert support=={A,A-1,A+1,A*A+1,A*A-2,A*A+2,A**4-A*A-1}
    # One point above each irreducible A-factor covers all its conjugates.
    # The two c-values for a given A are isomorphic by (RP1).
    for residual in (A*A+2,A**4-A*A-1):
        lift = cancel(residual.subs(A,a)).as_numer_denom()[0]
        f = min((p for p,_ in factor_list(lift)[1]),key=lambda p: Poly(p,t).degree())
        special = Specialization(base,f)
        for fiber,cv,root in root_fields(modulus,special):
            check_at(fiber,cv,root,Specialization(QQ))
        print("PASS specialized flag",residual,flush=True)
    print("PASS eight-cycle on (kappa+1)a^2=1")


if __name__=="__main__":
    verify()
