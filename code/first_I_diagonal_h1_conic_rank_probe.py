"""Exact two-parameter h1 conic multiplication minors on x=y=n.

600s/2GiB,parameterdegree100,100000terms,40000bit coefficients.
Discovery only until all closed rank/support consequences are proved.
"""
import itertools,json,resource,signal,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');C=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));G=fmpq_mpoly_ctx.get(('n','t'));n,t=G.gens();one=G.constant(1);zero=G.constant(0);conics=[]
    def bound(p):
        d=p.to_dict();assert len(d)<=100000 and all(max(m)<=100 for m in d)
        assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in d.values());return p
    for label,text in enumerate(D['quadrics']):
        q={}
        for (s,f,h,y,tt),c in fmpq_mpoly(text,C).to_dict().items():
            m=(int(s),int(f),2-int(s)-int(f));assert min(m)>=0;co=G.from_dict({(int(y),int(tt)):c});q[m]=q.get(m,zero)+co
        q={m:bound(c)for m,c in q.items()if c}
        if label==1:
            for m,c in q.items():
                value=c//(n-3);assert value*(n-3)==c;q[m]=value
        conics.append(q)
    mons=[tuple(w.count(j)for j in range(3))for w in itertools.combinations_with_replacement(range(3),3)];rows=[]
    for q in conics:
        for k in range(3):
            row={tuple(v+int(j==k)for j,v in enumerate(m)):c for m,c in q.items()};rows.append([row.get(m,zero)for m in mons])
    def det(a):
        a=[row[:]for row in a];last=one;sign=1
        for k in range(len(a)-1):
            hit=next((i for i in range(k,len(a))if a[i][k]),None)
            if hit is None:return zero
            if hit!=k:a[hit],a[k]=a[k],a[hit];sign=-sign
            p=a[k][k]
            for i in range(k+1,len(a)):
                for j in range(k+1,len(a)):
                    numerator=bound(p*a[i][j]-a[i][k]*a[k][j]);value=numerator//last;assert value*last==numerator;a[i][j]=bound(value)
            last=p
        return sign*a[-1][-1]
    enc=lambda p:[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())];out=[];g=zero
    for cols in itertools.combinations(range(10),6):
        d=det([[row[j]for j in cols]for row in rows]);out.append({'columns':list(cols),'determinant':enc(d)});g=g.gcd(d)if g else d
        if len(out)%30==0:print('EXACT_DIAGONAL_H1_CONIC_MINOR',len(out),'gcd',str(g),'seconds',time.monotonic()-start,flush=True)
    print('ALL210_MINOR_GCD',str(g),flush=True);report={'status':'EXACT_CONIC210_MINORS_NO_CLOSED_RANK_CLAIM_YET','source_conics':[ [[list(m),enc(c)]for m,c in q.items()]for q in conics],'minor_gcd':enc(g),'minors':out};print('DONE',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    r=compute();path=ROOT/'work/first_I_diagonal_h1_conic_minors.json';path.write_text(json.dumps(r,indent=2)+'\n')
