"""Exact linear front covering every candidate avoiding the two-generator square quotient."""
import sympy as s

def square_growth_front(D):
    assert all(sum(mon)==4 for pp in D['generators']for mon,co in pp.terms())
    assert all(sum(mon)==3 for mon,co in D['pfaffian'].terms())
    symbols=D['symbols'];C=D['matrix'];Z=D['frame'];n=len(symbols)
    assert all(Z[row,j]==0 for row in(0,1,4)for j in range(12)if j!=6)
    assert Z[0,6]==0
    F=s.Matrix([[s.expand(C[6,col]).coeff(var)for var in symbols]for col in range(12)])
    assert F*s.Matrix(symbols)==C[6,:].T
    reduced,pivots=F.rref();r=len(pivots);B=reduced[:r,:];assert B[:,list(pivots)]==s.eye(r)
    assert F==F[:,list(pivots)]*B
    forms=B*s.Matrix(symbols);free=[j for j in range(n)if j not in pivots];cases=[]
    for j in range(r):
        su={pivots[i]:s.expand((1 if i==j else 0)-sum(B[i,k]*symbols[k]for k in free))for i in range(j+1)}
        assert all(s.expand(forms[i].subs({symbols[k]:co for k,co in su.items()},simultaneous=True)-(1 if i==j else 0))==0 for i in range(j+1))
        cases.append({'name':'front'+str(j),'substitutions':su,'form':forms[j]})
    zero_subs={pivots[i]:s.expand(-sum(B[i,k]*symbols[k]for k in free))for i in range(r)}
    zero=C.subs({symbols[k]:co for k,co in zero_subs.items()},simultaneous=True)
    assert all(s.expand(co)==0 for co in zero[6,:])
    image=Z*zero;assert all(s.expand(image[row,col])==0 for row in(0,1,4)for col in range(12))
    return {'rank':r,'pivots':pivots,'basis':B,'forms':forms,'cases':cases,'zero_substitutions':zero_subs}
