"""Fresh210 minors on the other diagonal branch after removing both old poles."""
import itertools,json,resource,signal,time
from flint import fmpq_mpoly_ctx,fmpq,fmpq_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_quadratic_branch_plane_probe import compute as plane


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=plane();signal.alarm(max(1,int(600-(time.monotonic()-start))));G=fmpq_mpoly_ctx.get(('h','t','S','F','U'));h,t,S,F,U=G.gens();C=fmpq_mpoly_ctx.get(('h','t'));hh,tt=C.gens();zero=C.constant(0);one=C.constant(1);H=2*h*h+h+1;divisors=[h**11*H**2,h**13*H*(h-1)];conics=[]
    enc=lambda p:[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())]
    def bound(p):
        data=p.to_dict();assert len(data)<=100000 and all(max(m)<=100 for m in data)
        assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in data.values());return p
    for literal,d in zip(r['transformed_original_conics_with_contents'],divisors):
        raw=G.from_dict({tuple(m):fmpq(c)for m,c in literal});q=raw//d;assert q*d==raw;co={}
        for m,c in q.to_dict().items():
            mon=tuple(map(int,m[2:]));assert sum(mon)==2;co[mon]=co.get(mon,zero)+C.from_dict({tuple(map(int,m[:2])):c})
        conics.append({m:bound(c)for m,c in co.items()})
    mons=[tuple(w.count(j)for j in range(3))for w in itertools.combinations_with_replacement(range(3),3)];rows=[]
    for q in conics:
        for k in range(3):
            rr={tuple(v+int(j==k)for j,v in enumerate(m)):c for m,c in q.items()};rows.append([rr.get(m,zero)for m in mons])
    def det(a):
        a=[row[:]for row in a];last=one;sign=1
        for k in range(5):
            hit=next((i for i in range(k,6)if a[i][k]),None)
            if hit is None:return zero
            if hit!=k:a[k],a[hit]=a[hit],a[k];sign=-sign
            pivot=a[k][k]
            for i in range(k+1,6):
                for j in range(k+1,6):
                    numerator=bound(pivot*a[i][j]-a[i][k]*a[k][j]);value=numerator//last;assert value*last==numerator;a[i][j]=bound(value)
            last=pivot
        return sign*a[-1][-1]
    records=[];g=zero
    for cols in itertools.combinations(range(10),6):
        value=det([[row[j]for j in cols]for row in rows]);records.append({'columns':list(cols),'determinant':enc(value)});g=g.gcd(value)if g else value
        if len(records)%30==0:print('EXACT_QUADRATIC_MARKER_CONIC_MINORS',len(records),'gcd',str(g),'seconds',time.monotonic()-start,flush=True)
    out={'status':'EXACT_QUADRATIC_BRANCH_CONIC210_MINORS_NOT_YET_CLOSED_RANK_PROOF','marker_plane':r,'source_conics':[[[list(m),enc(c)]for m,c in q.items()]for q in conics],'minor_gcd':enc(g),'minors':records};print('ALL210_QUADRATIC_MINOR_GCD',str(g),time.monotonic()-start,flush=True);return out


if __name__=='__main__':
    r=compute();(ROOT/'work/first_I_diagonal_quadratic_conic_minors.json').write_text(json.dumps(r,indent=2)+'\n')
