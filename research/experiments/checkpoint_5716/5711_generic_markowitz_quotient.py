from pathlib import Path
import sys,json,time,gzip,hashlib
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq_mpoly,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();ks,qs=S.symbols('k q');F=GaussianMultivariateFunctionField(ks,qs);fc=F.context;zero,one=F.zero,F.one;inp=json.load(open('work/5707_weighted_simple_relations.json'));prime=1009;at=[8,3];iroot=540
def dec(v):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],fc),fmpq_mpoly(v['imag'],fc),fmpq_mpoly(v['den'],fc),True)
def enc(v):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
def sample(v):
    rat=lambda c:int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
    def ev(p):return sum(rat(c)*pow(at[0],int(ex[0]),prime)*pow(at[1],int(ex[1]),prime)for ex,c in p.to_dict().items())%prime
    return (ev(v.real)+iroot*ev(v.imag))*pow(ev(v.den),-1,prime)%prime
def size(v):return len(v.real)+len(v.imag)+len(v.den)
def rowsize(row):return sum(size(v)for v in row.values())
def save(stage,rows,gr,piv,extra=None):
    data={'stage':stage,'pivots':piv,'rows':[{str(j):enc(v)for j,v in row.items()}for row in rows],'modular_rows':[{str(j):int(v)for j,v in row.items()}for row in gr],'seconds':time.monotonic()-st,'extra':extra};p=Path('work/5711_'+stage+'_state.json.gz');tmp=p.with_suffix('.tmp')
    with gzip.GzipFile(str(tmp),'wb',mtime=0)as out:out.write(json.dumps(data,separators=(',',':')).encode())
    tmp.replace(p)
def echelon(source,target_rank,stage):
    rows=[{j:v for j,v in enumerate(row)if v}for row in source];gr=[{j:sample(v)for j,v in row.items()if sample(v)}for row in rows];piv=[];rank=0
    while rank<target_rank:
        counts={}
        for row in rows[rank:]:
            for j in row:
                if j not in piv:counts[j]=counts.get(j,0)+1
        choices=[(size(rows[i][j]),(len(rows[i])-1)*(counts[j]-1),rowsize(rows[i]),i,j)for i in range(rank,len(rows))for j in gr[i]if j not in piv];assert choices,('NO_POSITIVE_PIVOT',stage,rank);_,_,_,hit,col=min(choices);rows[rank],rows[hit]=rows[hit],rows[rank];gr[rank],gr[hit]=gr[hit],gr[rank];u=rows[rank][col];gu=gr[rank][col];rows[rank]={j:v/u for j,v in rows[rank].items()};gi=pow(gu,-1,prime);gr[rank]={j:v*gi%prime for j,v in gr[rank].items()}
        for i in range(rank+1,len(rows)):
            if not rows[i].get(col):continue
            c=rows[i][col];cg=gr[i].get(col,0)
            for j,v in rows[rank].items():
                new=rows[i].get(j,zero)-c*v;gv=(gr[i].get(j,0)-cg*gr[rank].get(j,0))%prime
                if new:rows[i][j]=new
                elif j in rows[i]:del rows[i][j]
                if gv:gr[i][j]=gv
                elif j in gr[i]:del gr[i][j]
                assert new or gv==0
            oldsize=rowsize(rows[i]);hits=[j for j in gr[i]if rows[i].get(j)]
            if oldsize>2000 and hits:
                j=min(hits,key=lambda k:size(rows[i][k]));c=rows[i][j];candidate={k:v/c for k,v in rows[i].items()}
                if rowsize(candidate)<oldsize*0.9:
                    rows[i]=candidate;gi=pow(gr[i][j],-1,prime);gr[i]={k:v*gi%prime for k,v in gr[i].items()}
        piv.append(col);rank+=1
        if rank%5==0 or rank==target_rank:
            terms=sum(rowsize(row)for row in rows);print('MARKOWITZ_EXACT_PIVOT',stage,rank,'column',col,'terms',terms,'seconds',time.monotonic()-st,flush=True);save(stage,rows,gr,piv);assert terms<600000,('COEFFICIENT_GROWTH_LIMIT',stage,rank,terms)
    assert all(not row for row in rows[rank:]),('ADDITIONAL_GENERIC_RELATIONS',stage,rank)
    return rows[:rank],piv
def normal_forms(rows,piv,n):
    free=[j for j in range(n)if j not in piv];nf=[{}for _ in range(n)]
    for j,k in enumerate(free):nf[k]={j:one}
    done=set(free)
    for col,row in reversed(list(zip(piv,rows))):
        out={}
        for k,c in row.items():
            if k==col:continue
            assert k in done
            for j,d in nf[k].items():
                v=out.get(j,zero)-c*d
                if v:out[j]=v
                elif j in out:del out[j]
        nf[col]=out;done.add(col)
    return nf,free
def verify_projection(source,nf,dim):
    for row in source:
        for j in range(dim):assert not sum((c*nf[k].get(j,zero)for k,c in enumerate(row)if c),zero)
rels=[[dec(v)for v in row]for row in inp['relations']];AM=nmod_mat([[sample(v)for v in row]for row in rels],prime);RR,r2=AM.rref();assert r2==6;piv2=[next(j for j in range(16)if RR[i,j])for i in range(6)];free2=[j for j in range(16)if j not in piv2];src3=[]
for rel in rels:
    for shift in range(2):
        for letter in range(4):
            v=[zero]*64
            for ab,c in enumerate(rel):
                a,b=divmod(ab,4);ix=16*a+4*b+letter if shift==0 else 16*letter+4*a+b;v[ix]=c
            src3.append(v)
assert nmod_mat([[sample(v)for v in row]for row in src3],prime).rank()==44;R3,piv3=echelon(src3,44,'cubic');nf3,free3=normal_forms(R3,piv3,64);verify_projection(src3,nf3,20);print('GENERIC_A3_NORMAL_FORMS_ALL48_SOURCE_IDENTITIES',time.monotonic()-st,flush=True);save('normal_forms3',nf3,[{}for _ in nf3],piv3,{'free_words':free3,'quadratic_free_words':free2})
src4=[]
for rel in rels:
    for suffix in free2:
        x,y=divmod(suffix,4);row=[zero]*80
        for ab,c in enumerate(rel):
            if not c:continue
            a,b=divmod(ab,4);word=16*b+4*x+y
            for j,d in nf3[word].items():row[20*a+j]+=c*d
        src4.append(row)
assert nmod_mat([[sample(v)for v in row]for row in src4],prime).rank()==43;R4,piv4=echelon(src4,43,'quartic');nf4,free4=normal_forms(R4,piv4,80);verify_projection(src4,nf4,37);save('normal_forms4',nf4,[{}for _ in nf4],piv4,{'free_columns':free4});print('GENERIC_A4_NORMAL_FORMS_ALL60_SOURCE_IDENTITIES',time.monotonic()-st,flush=True)
Path('work/5711_generic_small_hilbert_report.json').write_text(json.dumps({'status':'PASS_EXACT_GENERIC_SIMPLE_MARKED_DOUBLE_H3_20_H4_37','coefficient_field':'QQ(i)(k,q), k=h³ after exact Laurent generator change','A3_dimension':20,'A4_dimension':37,'all48_degree3_sources_verified':True,'all60_degree4_quotient_sources_verified':True,'positive_GF_rank_lower_bounds':[6,44,43],'seconds':time.monotonic()-st},indent=2)+'\n')
