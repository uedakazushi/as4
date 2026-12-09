"""Independent whole-polynomial B-clears for actual original Pf values."""
from first_I_degree4_rank_syzygies import MONS


def evaluator(F,data):
    coefficient_cache={}
    def coefficient(ts,D):
        key=ts,D
        if key not in coefficient_cache:
            coefficient_cache[key]=sum((c*F.parameter(a,b,D)for a,b,c in ts),F.zero)%F.G
        return coefficient_cache[key]
    def values(point):
        powers=[[F.power(c,j)for j in range(5)]for c in point];monomials={}
        for j,q in enumerate(data[675:708],675):
            D=max((b for ts in q.values()for a,b,c in ts),default=0);value=F.zero
            for at,ts in q.items():
                if at not in monomials:
                    m=F.one
                    for i,a in enumerate(MONS[4][at]):
                        if a:m=F.mul(m,powers[i][a])
                    monomials[at]=m
                value=(value+F.mul(coefficient(ts,D),monomials[at]))%F.G
            value=F.mul(value,F.inv(F.power(F.B,D)))
            if value:return {'nonzero_index':j,'value':value}
        return {'nonzero_index':None,'value':F.zero}
    return values
