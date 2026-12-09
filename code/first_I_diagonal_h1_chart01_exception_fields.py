"""Exact finite fields of the two auxiliary chart-divisor intersections.

120s/2GiB;degree1000 resultant,250000bit scalars,100000terms.
Every field gcd carries a positive polynomial Bezout identity.
"""
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx


def compute(norm0,norm1):
    B=fmpq_mpoly_ctx.get(('n','T'));n,T=B.gens()
    def get(report,degree):
        for row in report['records']:
            for f in row['QQ_norm_numerator_factors']:
                if f['bidegree']!=degree:continue
                assert all(m[1]%2==0 for m,c in f['polynomial']);p=B.from_dict({(m[0],m[1]//2):fmpq(c)for m,c in f['polynomial']});return p/p.leading_coefficient()
        raise AssertionError(('missing auxiliary factor',degree))
    E0,E1=get(norm0,[4,16]),get(norm1,[4,6]);assert E0.gcd(E1)==1;res=E0.resultant(E1,1);assert res;fac=res.factor();prod=B.constant(fac[0])
    for p,e in fac[1]:prod*=p**int(e)
    assert prod==res;fields=[];zero=fmpq_poly([]);one=fmpq_poly([1]);enc=lambda p:list(map(str,p.coeffs()))
    def encm(p):return[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())]
    for factor,exponent in fac[1]:
        assert all(m[1]==0 for m,c in factor.to_dict().items());degree=int(factor.degrees()[0]);g=fmpq_poly([factor.to_dict().get((i,0),0)for i in range(degree+1)]);g/=g.leading_coefficient()
        if g==fmpq_poly([-3,1]):continue
        assert len(g.factor()[1])==1
        def inv(a):
            d,v,w=a.xgcd(g);assert d.degree()==0 and d[0];return(v/d[0])%g
        def trim(a):
            a=list(a)
            while a and not a[-1]:a.pop()
            return a
        def add(a,b,sign=1):return trim([((a[i]if i<len(a)else zero)+sign*(b[i]if i<len(b)else zero))%g for i in range(max(len(a),len(b)))])
        def mul(a,b):
            if not a or not b:return[]
            out=[zero]*(len(a)+len(b)-1)
            for i,x in enumerate(a):
                for j,y in enumerate(b):out[i+j]=(out[i+j]+x*y)%g
            return trim(out)
        def divrem(a,b):
            assert b;a=trim(a);q=[zero]*max(0,len(a)-len(b)+1);iv=inv(b[-1])
            while len(a)>=len(b):
                j=len(a)-len(b);c=a[-1]*iv%g;q[j]=c
                for k,v in enumerate(b):a[j+k]=(a[j+k]-c*v)%g
                a=trim(a)
            return trim(q),a
        def coeffs(p):
            dd=p.to_dict();out=[]
            for j in range(int(p.degrees()[1])+1):out.append(fmpq_poly([dd.get((i,j),0)for i in range(int(p.degrees()[0])+1)])%g)
            return trim(out)
        a,b=coeffs(E0),coeffs(E1);r0,r1=a,b;s0,s1=[one],[];t0,t1=[],[one]
        while r1:q,r2=divrem(r0,r1);r0,r1=r1,r2;s0,s1=s1,add(s0,mul(q,s1),-1);t0,t1=t1,add(t0,mul(q,t1),-1)
        iv=inv(r0[-1]);r0=[x*iv%g for x in r0];s0=[x*iv%g for x in s0];t0=[x*iv%g for x in t0];assert add(mul(s0,a),mul(t0,b))==r0 and len(r0)==2;image=-r0[0]%g
        def ev(p):
            out=zero
            for (i,j),c in p.to_dict().items():out=(out+c*(fmpq_poly([0,1])**int(i)%g)*(image**int(j)%g))%g
            return out
        assert not ev(E0)and not ev(E1);Q=(n-3)**2+T*(T-4);R=get(norm0,[2,8]);base=(n+1)*(n-3)*T*(T-4)*(n+T-7)*(n+1-T)*(-T*T+(2*n*n-6*n+8)*T-9*n*n+30*n-25);values={'Q':ev(Q),'R':ev(R),'base':ev(base)}
        fields.append({'degree':degree,'n_minpoly':enc(g),'T_image':enc(image),'positive_Bezout':{'u':[enc(x)for x in s0],'v':[enc(x)for x in t0],'gcd_linear':[enc(x)for x in r0]},'actual_E0_E1_substitutions_zero':True,'Q_R_base_values':{k:enc(v)for k,v in values.items()},'on_common_Q_or_R':not values['Q']or not values['R'],'outside_base_domain':not values['base']})
    return{'E0':encm(E0),'E1':encm(E1),'resultant_in_n':encm(res),'resultant_full_factors':[[encm(p),int(e)]for p,e in fac[1]],'fields':fields}
