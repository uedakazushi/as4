"""Ten cubic coefficient rows: original P versus all20 nil3 minors.

Discovery only. Seeks P in their positive cubic span modulo the two
original conics. No allclosed nil-rank claim. Scalar1600/250000bits,
integer clearing24000degree,120s/600s/2GiB.
"""
import itertools,functools,json,signal,time,resource
from flint import nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_tensor import construct
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT,archive


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,E,h,u,n,t,C,R,W,up,um,ep,em,a,ann,source=construct();signal.alarm(120);K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));zero=K.zero;one=K.one;v=[lift(z.values[0])for z in up];mons=[m for m in itertools.product(range(4),repeat=3)if sum(m)==3]
    def add(a,b,scalar=one):
        out=dict(a)
        for m,c in b.items():out[m]=out.get(m,zero)+scalar*c
        return{m:c for m,c in out.items()if c}
    def mul(a,b):
        out={}
        for m,c in a.items():
            for n,d in b.items():mm=tuple(x+y for x,y in zip(m,n));out[mm]=out.get(mm,zero)+c*d
        return{m:c for m,c in out.items()if c}
    def lin(z):
        assert not z.values[2];return{m:lift(c)for m,c in zip([(0,1,0),(0,0,1),(1,0,0)],[z.values[0],z.values[1],z.values[3]])if c}
    cc=[[lin(C[i][j])for j in range(6)]for i in range(6)];rr=[[lin(z)for z in row]for row in R];mat=[]
    for k in range(6):
        row=[]
        for b in[0,2,3]:
            x={}
            for c in range(4):x=add(x,rr[k][4*b+c],v[c])
            row.append(x)
        mat.append(row)
    @functools.cache
    def pf(ix):
        if not ix:return{(0,0,0):one}
        out={}
        for j in range(1,len(ix)):out=add(out,mul(cc[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),K((-1)**(j+1)))
        return out
    P=pf(tuple(range(6)));columns=[];labels=[]
    for rows in itertools.combinations(range(6),3):
        out={}
        for perm in itertools.permutations(range(3)):
            x={(0,0,0):one}
            for i,j in enumerate(perm):x=mul(x,mat[rows[i]][j])
            out=add(out,x,K((-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3))))
        columns.append(out);labels.append({'nil_rows':list(rows),'nil_columns':[0,2,3]})
    native=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');hh,uu=lift(h),lift(u);tt=uu+1/uu
    for j,q in enumerate(native['source_conics_after_exact_content_divisions']):
        qq={tuple(m):sum((K(str(c))*hh**a*tt**b for(a,b),c in terms),zero)for m,terms in q}
        for k in range(3):columns.append(mul(qq,{tuple(int(i==k)for i in range(3)):one}));labels.append({'original_conic':j,'linear_factor':k})
    primitive_columns=[];scales=[]
    for col in columns:
        if col:
            pp,ss=primitive({i:col.get(m,zero)for i,m in enumerate(mons)},K);primitive_columns.append([pp[i]for i in range(10)]);scales.append(ss)
        else:primitive_columns.append([zero]*10);scales.append(zero)
    target,ps=primitive({i:P.get(m,zero)for i,m in enumerate(mons)},K);p=1009
    def sample(c):
        ev=lambda q:sum(int(a.numerator)%p*pow(int(a.denominator)%p,-1,p)*pow(2,int(m[0]),p)*pow(628,int(m[1]),p)for m,a in q.to_dict().items())%p
        d=ev(c.den);assert d;return(ev(c.real)+469*ev(c.imag))*pow(d,-1,p)%p
    values=[[sample(c)for c in col]for col in primitive_columns];matrix=nmod_mat(list(map(list,zip(*values))),p);rank_nil=nmod_mat(list(map(list,zip(*values[:20]))),p).rank();reduced,rank=matrix.rref();pivots=[next(j for j in range(26)if reduced[i,j])for i in range(rank)];print('ORIGINAL_TEN_CUBIC_ROWS_GENERIC_NIL_AND_WITH_CONICS_RANKS',rank_nil,rank,'pivots',pivots,'seconds',time.monotonic()-start,flush=True)
    report={'status':'EXACT_ORIGINAL_TEN_CUBIC_COEFFICIENT_SYSTEM_ONLY_NO_GLOBAL_MEMBERSHIP_OR_AS_CLAIM','cubic_monomials':[list(m)for m in mons],'column_labels':labels,'primitive_columns':[[encode(c)for c in col]for col in primitive_columns],'column_scalars':[encode(s)for s in scales],'primitive_main_P':[encode(target[i])for i in range(10)],'main_P_scalar':encode(ps),'proper_finite_guide':{'p':p,'h':2,'u':628,'physical_t':3,'i':469,'rank_of20_nil_minors':int(rank_nil),'rank_with6_conic_multiples':int(rank),'selected_columns':pivots},'primitive_coefficient_max_degrees':[max((int(q.degrees()[j])for col in primitive_columns for c in col for q in[c.real,c.imag,c.den]),default=0)for j in range(2)],'scalar_degrees':K.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_nil_cubic_positive_module_probe.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
