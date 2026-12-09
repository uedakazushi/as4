from pathlib import Path
import sys,json,time,gzip,hashlib
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();ks,qs=S.symbols('k q');F=GaussianMultivariateFunctionField(ks,qs);fc=F.context;zero,one=F.zero,F.one;inp=json.load(open('work/5707_weighted_simple_relations.json'))
def dec(v):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],fc),fmpq_mpoly(v['imag'],fc),fmpq_mpoly(v['den'],fc),True)
def enc(v):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
rels=[[dec(v)for v in row]for row in inp['relations']];prime=1009;at=[8,3];iroot=540
def sample(v):
    rat=lambda c:int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
    def ev(p):return sum(rat(c)*pow(at[0],int(ex[0]),prime)*pow(at[1],int(ex[1]),prime)for ex,c in p.to_dict().items())%prime
    return (ev(v.real)+iroot*ev(v.imag))*pow(ev(v.den),-1,prime)%prime
def complexity(v):return len(v.real)+len(v.imag)+len(v.den)
def save(stage,rows,piv,extra=None):
    data={'stage':stage,'pivot_columns':piv,'rows':[{str(k):enc(v)for k,v in row.items()}for row in rows],'seconds':time.monotonic()-st,'extra':extra};path=Path('work/5708_'+stage+'_state.json.gz');tmp=path.with_suffix('.tmp')
    with gzip.GzipFile(str(tmp),'wb',mtime=0)as out:out.write(json.dumps(data,separators=(',',':')).encode())
    tmp.replace(path)
def echelon(rows,n,pivots,stage,allrows=False):
    rows=[{i:v for i,v in enumerate(row)if v}for row in rows];rank=0;piv=[]
    for col in pivots:
        hits=[i for i in range(rank,len(rows))if rows[i].get(col)and sample(rows[i][col])]
        assert hits,('NO_GOOD_PIVOT',stage,col,rank);hit=min(hits,key=lambda i:complexity(rows[i][col]));rows[rank],rows[hit]=rows[hit],rows[rank];u=rows[rank][col];rows[rank]={k:v/u for k,v in rows[rank].items()}
        indices=range(len(rows))if allrows else range(rank+1,len(rows))
        for i in indices:
            if i==rank or not rows[i].get(col):continue
            c=rows[i][col]
            for k,v in rows[rank].items():
                new=rows[i].get(k,zero)-c*v
                if new:rows[i][k]=new
                elif k in rows[i]:del rows[i][k]
        piv.append(col);rank+=1
        if rank%5==0 or rank==len(pivots):
            terms=sum(complexity(v)for row in rows for v in row.values());print('EXACT_FUNCTION_FIELD_PIVOT',stage,rank,'terms',terms,'seconds',time.monotonic()-st,flush=True);save(stage,rows,piv);assert terms<500000,('COEFFICIENT_GROWTH_LIMIT',stage,rank,terms)
    assert all(not row for row in rows[rank:]),('ADDITIONAL_GENERIC_RELATIONS',stage,rank)
    return rows[:rank],piv
AM=nmod_mat([[sample(v)for v in row]for row in rels],prime);RR,r2=AM.rref();assert r2==6;piv2=[next(j for j in range(16)if RR[i,j])for i in range(6)];R2,piv2=echelon(rels,16,piv2,'quadratic',True);rels=[[row.get(j,zero)for j in range(16)]for row in R2];print('SIX_QUADRATIC_RELATIONS_RREF_COMPLETE',time.monotonic()-st,flush=True)
src3=[]
for rel in rels:
    for shift in range(2):
        for letter in range(4):
            v=[zero]*64
            for ab,c in enumerate(rel):
                a,b=divmod(ab,4);ix=16*a+4*b+letter if shift==0 else 16*letter+4*a+b;v[ix]=c
            src3.append(v)
AM=nmod_mat([[sample(v)for v in row]for row in src3],prime);RR,r3=AM.rref();assert r3==44;piv3=[next(j for j in range(64)if RR[i,j])for i in range(44)];R3,piv3=echelon(src3,64,piv3,'cubic');free3=[j for j in range(64)if j not in piv3];nf=[{}for _ in range(64)]
for j,k in enumerate(free3):nf[k]={j:one}
for word,row in reversed(list(zip(piv3,R3))):
    out={}
    for k,c in row.items():
        if k==word:continue
        assert k>word
        for j,d in nf[k].items():
            v=out.get(j,zero)-c*d
            if v:out[j]=v
            elif j in out:del out[j]
    nf[word]=out
for row in src3:
    for j in range(20):assert not sum((c*nf[k].get(j,zero)for k,c in enumerate(row)if c),zero)
save('normal_forms_degree3',[{i:row.get(i,zero)for i in row}for row in nf],piv3,{'free_words':free3,'quadratic_pivots':piv2,'quadratic_relations':[[enc(v)for v in row]for row in rels]});print('EXACT_GENERIC_A3_DIMENSION20_ALL48SOURCES_VERIFIED',time.monotonic()-st,flush=True)
Path('work/5708_generic_A3_report.json').write_text(json.dumps({'status':'PASS_EXACT_GENERIC_RATIONAL_SIMPLE_DOUBLE_A3_20_QUARTIC_PENDING','pivots':piv3,'free_words':free3,'seconds':time.monotonic()-st},indent=2)+'\n')
