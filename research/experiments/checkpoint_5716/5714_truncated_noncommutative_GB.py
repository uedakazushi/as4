from pathlib import Path
import json,sys,time,itertools,heapq,gzip
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();ks,qs=S.symbols('k q');F=GaussianMultivariateFunctionField(ks,qs);fc=F.context;prime=1009;iroot=540;at=[8,3];inp=json.load(open('work/5707_weighted_simple_relations.json'))
def dec(v):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],fc),fmpq_mpoly(v['imag'],fc),fmpq_mpoly(v['den'],fc),True)
def enc(v):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
def sample(v):
    rat=lambda c:int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
    def ev(p):return sum(rat(c)*pow(at[0],int(ex[0]),prime)*pow(at[1],int(ex[1]),prime)for ex,c in p.to_dict().items())%prime
    return (ev(v.real)+iroot*ev(v.imag))*pow(ev(v.den),-1,prime)%prime
original=[[dec(v)for v in row]for row in inp['relations']];sourceorder=sorted(range(6),key=lambda i:sum(len(v.real)+len(v.imag)for v in original[i]))
def run(perm,generic):
    inv={v:i for i,v in enumerate(perm)};zero=F.zero if generic else 0;one=F.one if generic else 1;G=[];deriv=[];queue=[];seen=set();processed=[];reductions=0
    add=lambda a,b:a+b if generic else(a+b)%prime;mul=lambda a,b:a*b if generic else a*b%prime;neg=lambda a:-a if generic else-a%prime;iv=lambda a:one/a if generic else pow(a,-1,prime)
    def shifted(out,g,pre,suf,scale):
        for word,c in g.items():
            w=pre+word+suf;v=add(out.get(w,zero),mul(scale,c))
            if v:out[w]=v
            elif w in out:del out[w]
    def reduce(poly,record=False):
        nonlocal reductions
        p=dict(poly);out={};trace=[]
        while p:
            w=min(p);c=p[w];hit=None
            for j,g in enumerate(G):
                lm=min(g);ll=len(lm)
                for pos in range(len(w)-ll+1):
                    if w[pos:pos+ll]==lm:hit=(j,pos,lm);break
                if hit:break
            if hit is None:out[w]=c;del p[w];continue
            j,pos,lm=hit;pre=w[:pos];suf=w[pos+len(lm):];shifted(p,G[j],pre,suf,neg(c));reductions+=1
            if record:trace.append({'rule':j,'prefix':pre,'suffix':suf,'coefficient':enc(c)})
        return out,trace
    def ambiguities(i,j):
        a,b=min(G[i]),min(G[j])
        for overlap in range(1,min(len(a),len(b))):
            if a[-overlap:]==b[:overlap]:
                word=a+b[overlap:]
                if len(word)<=4:
                    key=('overlap',i,j,overlap)
                    if key not in seen:seen.add(key);heapq.heappush(queue,(len(word),word,key))
        if len(a)>=len(b):
            for pos in range(len(a)-len(b)+1):
                if a[pos:pos+len(b)]==b and (i!=j or pos!=0):
                    key=('inclusion',i,j,pos)
                    if key not in seen:seen.add(key);heapq.heappush(queue,(len(a),a,key))
    def insert(poly,origin,trace):
        lm=min(poly);scale=iv(poly[lm]);g={w:mul(c,scale)for w,c in poly.items()};idx=len(G);G.append(g);deriv.append({'origin':origin,'reduction':trace,'leading_scale':enc(scale)if generic else int(scale)})
        for j in range(len(G)):ambiguities(idx,j);ambiguities(j,idx)
        if generic:
            terms=sum(len(v.real)+len(v.imag)+len(v.den)for v in g.values());print('EXACT_NC_GB_GENERATOR',idx,'degree',len(lm),'lead',lm,'word_terms',len(g),'coefficient_terms',terms,'seconds',time.monotonic()-st,flush=True);assert terms<500000,('COEFFICIENT_GROWTH_LIMIT',idx,terms);save()
    def save():
        obj={'permutation':perm,'source_order':sourceorder,'generators':[{''.join(map(str,w)):enc(v)for w,v in g.items()}for g in G],'derivations':deriv,'queue':queue,'processed':processed,'seconds':time.monotonic()-st};p=Path('work/5714_generic_GB_state.json.gz');tmp=p.with_suffix('.tmp')
        with gzip.GzipFile(str(tmp),'wb',mtime=0)as out:out.write(json.dumps(obj,separators=(',',':')).encode())
        tmp.replace(p)
    for j in sourceorder:
        p={tuple(inv[a]for a in divmod(ab,4)):(v if generic else sample(v))for ab,v in enumerate(original[j])if v if generic or sample(v)};p,trace=reduce(p,generic);assert p;insert(p,{'original_relation':j},trace)
    while queue:
        _,word,key=heapq.heappop(queue);kind,i,j,n=key;a,b=min(G[i]),min(G[j]);poly={}
        if kind=='overlap':shifted(poly,G[i],(),b[n:],one);shifted(poly,G[j],a[:-n],(),neg(one))
        else:shifted(poly,G[i],(),(),one);shifted(poly,G[j],a[:n],a[n+len(b):],neg(one))
        rem,trace=reduce(poly,generic);processed.append(key)
        if rem:insert(rem,{'ambiguity':key},trace)
        elif generic and len(processed)%5==0:print('EXACT_NC_AMBIGUITIES_VERIFIED',len(processed),'of',len(processed)+len(queue),'seconds',time.monotonic()-st,flush=True);save()
    leads=[min(g)for g in G]
    def normal(w):return all(not any(w[i:i+len(l)]==l for i in range(len(w)-len(l)+1))for l in leads)
    hh=[sum(normal(w)for w in itertools.product(range(4),repeat=d))for d in range(5)];result={'mode':'QQi(k,q)'if generic else'GF_DISCOVERY','permutation':perm,'source_order':sourceorder,'generator_degrees':[len(w)for w in leads],'leading_words':leads,'normal_word_counts_through4':hh,'ambiguities_checked':len(processed),'reduction_steps':reductions,'coefficient_word_terms':sum(len(g)for g in G),'seconds':time.monotonic()-st}
    if generic:save()
    return result
profiles=[run(p,False)for p in [(1,2,0,3),(1,2,3,0),(2,1,0,3),(2,1,3,0)]];Path('work/5714_modular_GB_profiles.json').write_text(json.dumps(profiles,indent=2)+'\n');best=min(profiles,key=lambda r:(r['coefficient_word_terms'],r['reduction_steps']));print('BEST_MODULAR_TRUNCATED_GB',best,flush=True);report=run(tuple(best['permutation']),True);report['status']='PASS_EXACT_TRUNCATED_NONCOMMUTATIVE_GB_H3_20_H4_37'if report['normal_word_counts_through4']==[1,4,10,20,37]else'EXACT_TRUNCATED_GB_DIFFERENT_HILBERT_PROFILE';Path('work/5714_generic_GB_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report,flush=True)
