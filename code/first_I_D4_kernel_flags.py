#!/usr/bin/env python3
"""Exact polynomial kernel flags at the three D4 ratio roots."""
import itertools,json,math,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point

Z=fmpq_poly([]);O=fmpq_poly([1]);X=fmpq_poly([0,1])
def at(p,pt):
    c=p(pt.k);assert int(c.denominator)%pt.p;return int(c.numerator)%pt.p*pow(int(c.denominator),-1,pt.p)%pt.p
def encode(p):return list(map(str,p.coeffs()))
def det2(a,b,c,d):return a*d-b*c
def normalize(q):
    g=Z
    for p in q.values():g=g.gcd(p)
    return({m:p/g for m,p in q.items()if p}if g else{}),g
def quadric_compose(Q,F):
    n=len(F[0]);out={};cache={}
    for m,c in Q.items():
        ij=[i for i,e in enumerate(m)for h in range(e)];assert len(ij)==2;i,j=ij
        if(i,j)not in cache:
            d={}
            for a in range(n):
                for b in range(n):e=tuple(int(h==a)+int(h==b)for h in range(n));d[e]=d.get(e,Z)+F[i][a]*F[j][b]
            cache[i,j]=d
        for e,p in cache[i,j].items():out[e]=out.get(e,Z)+c*p
    return{m:p for m,p in out.items()if p}
def small_kernel(E,n,points):
    normalized=[]
    for row in E:
        g=Z
        for p in row:g=g.gcd(p)
        normalized.append([p/g for p in row]if g else[Z]*8)
    for K in range(36):
        unknowns=[(j,a)for j in range(8)for a in range(K+1)];assert len(unknowns)<=288;cols=[];rs=set()
        for j,a in unknowns:dd={(i,b+a):c for i,row in enumerate(normalized)for b,c in enumerate(row[j].coeffs())if c};cols.append(dd);rs.update(dd)
        rows=sorted(rs);A=fmpq_mat([[dd.get(r,0)for dd in cols]for r in rows]);R,rank=A.rref();piv=[next(j for j in range(len(cols))if R[i,j])for i in range(rank)];free=[j for j in range(len(cols))if j not in piv];vectors=[];finite=[[]for pt in points]
        for j in free:
            co={j:fmpq(1)}
            for i,h in enumerate(piv):
                if R[i,j]:co[h]=-R[i,j]
            den=math.lcm(*(int(c.denominator)for c in co.values()));v=[Z]*8
            for h,c in co.items():i,a=unknowns[h];v[i]+=int(c*den)*X**a
            g=Z
            for p in v:g=g.gcd(p)
            v=[p/g for p in v];vals=[[at(p,pt)for p in v]for pt in points]
            if all(nmod_mat(finite[i]+[a],pt.p).rank()==len(vectors)+1 for i,(pt,a)in enumerate(zip(points,vals))):
                vectors.append(v)
                for i,a in enumerate(vals):finite[i].append(a)
            if len(vectors)==n:break
        if len(vectors)==n:
            F=[[vectors[h][i]for h in range(n)]for i in range(8)]
            for row in E:
                for h in range(n):assert not sum((p*F[i][h]for i,p in enumerate(row)),Z)
            return F,K
    raise RuntimeError('bounded288-variable D4 kernel search exhausted')
def marker_relations(Q,n,wanted,points):
    rr=[];contents=[];lcm=O
    for q in Q:
        r,g=normalize({m:p for m,p in q.items()if not m[0]});g=g or O;rr.append(r);contents.append(g);lcm=lcm*g/lcm.gcd(g)
    for K in range(19):
        unknowns=[(j,a)for j in range(len(Q))for a in range(K+1)];assert len(unknowns)<=288;cols=[];rs=set()
        for j,a in unknowns:dd={(m,b+a):c for m,p in rr[j].items()for b,c in enumerate(p.coeffs())if c};cols.append(dd);rs.update(dd)
        rows=sorted(rs);A=fmpq_mat([[dd.get(r,0)for dd in cols]for r in rows]);R,rank=A.rref();piv=[next(j for j in range(len(cols))if R[i,j])for i in range(rank)];free=[j for j in range(len(cols))if j not in piv];equations=[];proofs=[];finite=[[]for p in points]
        for j in free:
            co={j:fmpq(1)}
            for i,h in enumerate(piv):
                if R[i,j]:co[h]=-R[i,j]
            den=math.lcm(*(int(c.denominator)for c in co.values()));weights=[Z]*len(Q)
            for h,c in co.items():i,a=unknowns[h];weights[i]+=int(c*den)*X**a
            weights=[p*(lcm/g)for p,g in zip(weights,contents)];g=Z
            for p in weights:g=g.gcd(p)
            if not g:continue
            weights=[p/g for p in weights];full={}
            for w,q in zip(weights,Q):
                for m,p in q.items():full[m]=full.get(m,Z)+w*p
            assert all(not p for m,p in full.items()if not m[0]);line={tuple(a-int(i==0)for i,a in enumerate(m)):p for m,p in full.items()if p};line,g=normalize(line)
            if not g or not all(at(g,pt)for pt in points):continue
            row=[line.get(tuple(int(i==j)for i in range(n)),Z)for j in range(n)];vals=[[at(p,pt)for p in row]for pt in points]
            if all(nmod_mat(finite[i]+[a],pt.p).rank()==len(equations)+1 for i,(pt,a)in enumerate(zip(points,vals))):
                equations.append(row);proofs.append({'weights':[encode(p)for p in weights],'linear_content':encode(g)})
                for i,a in enumerate(vals):finite[i].append(a)
            if len(equations)==wanted:return equations,proofs,K
    raise RuntimeError('bounded288-variable marker-relation search exhausted')
def cramer2(L,n,points):
    chosen=None
    for a,b in itertools.combinations(range(1,n),2):
        D=det2(L[0][a],L[0][b],L[1][a],L[1][b])
        if all(at(D,p)for p in points):chosen=a,b,D;break
    assert chosen;a,b,D=chosen;free=[j for j in range(n)if j not in[a,b]];F=[[Z]*len(free)for j in range(n)]
    for h,j in enumerate(free):F[j][h]=D;F[a][h]=-det2(L[0][j],L[0][b],L[1][j],L[1][b]);F[b][h]=-det2(L[0][a],L[0][j],L[1][a],L[1][j])
    for row in L:
        for h in range(len(free)):assert not sum((p*F[i][h]for i,p in enumerate(row)),Z)
    contents=[]
    for h in range(len(free)):
        g=Z
        for row in F:g=g.gcd(row[h])
        assert all(at(g,p)for p in points);contents.append(encode(g))
        for row in F:row[h]/=g
    return F,{'pivot_columns':[a,b],'minor':encode(D),'column_contents':contents}
def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_D4_kernel_flags';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'discovery.json').exists(),'do not repeat completed D4 kernel flags'
    def expired(a,b):raise TimeoutError('600-second exact D4 kernel-flag stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);data=archive('research_inputs/first_I_D4_quadric_pencil_discovery.json.gz');minor=json.loads((ROOT/'work/first_I_D4_pencil_minors/discovery.json').read_text());ctx=fmpq_mpoly_ctx.get(('k','u'));E=[[fmpq_mpoly(s,ctx)for s in row]for row in data['new_matrix_E6x8']];cases=archive('research_inputs/first_I_D4_intersections.json')['records'];points=[Point(*r['witness']['reflected_point'],r['witness']['prime'])for r in cases];base=[{tuple(m):fmpq_poly(list(map(fmpq,cs)))for m,cs in q}for q in data['primitive_full_quadrics']];records=[]
    for ri,n,wanted in[(0,3,2),(1,3,3),(2,4,2)]:
        factor=fmpq_mpoly(minor['known_primitive_ratio_factors'][ri],ctx);D=fmpq_poly([0]);N=fmpq_poly([0])
        for(a,b),c in factor.to_dict().items():
            if b:D+=c*X**int(a)
            else:N-=c*X**int(a)
        Er=[]
        for row in E:
            rr=[]
            for f in row:p=sum((c*X**int(a)*(N if b else D)for(a,b),c in f.to_dict().items()),Z);rr.append(p)
            Er.append(rr)
        frame,K=small_kernel(Er,n,points);pivot=next(j for j in range(n)if all(at(frame[1][j],pt)for pt in points));order=[pivot]+[j for j in range(n)if j!=pivot];frame=[[row[j]for j in order]for row in frame];marker=frame[1][:];aligned=[[row[0]]+[marker[0]*row[j]-marker[j]*row[0]for j in range(1,n)]for row in frame];colcontents=[]
        for h in range(n):
            g=Z
            for row in aligned:g=g.gcd(row[h])
            assert all(at(g,pt)for pt in points);colcontents.append(encode(g))
            for row in aligned:row[h]/=g
        assert all(not p for p in aligned[1][1:])and all(at(aligned[1][0],pt)for pt in points);Q=[];qrecords=[]
        for j,q in enumerate(base):
            qq,g=normalize(quadric_compose(q,aligned))
            if not g:continue
            assert all(at(g,pt)for pt in points),('new quadric normalization not unit',ri,j);Q.append(qq);qrecords.append({'source_Q':j,'content':encode(g),'primitive_coefficients':[[list(m),encode(p)]for m,p in sorted(qq.items())]})
        L,proofs,LK=marker_relations(Q,n,wanted,points);rec={'root_index':ri,'u_numerator':encode(N),'u_denominator':encode(D),'kernel_dimension':n,'kernel_search_k_degree':K,'original_kernel_coefficients':[[encode(p)for p in row]for row in frame],'marker_aligned_kernel':[[encode(p)for p in row]for row in aligned],'aligned_column_contents':colcontents,'restricted_quadrics':qrecords,'new_linear_rows':[[encode(p)for p in row]for row in L],'positive_marker_relations':proofs,'marker_relation_search_k_degree':LK}
        if ri in[0,2]:
            F,info=cramer2(L,n,points);rec['second_kernel']=[[encode(p)for p in row]for row in F];rec['second_kernel_recipe']=info
            if ri==2:
                final=[quadric_compose(q,F)for q in Q];assert all(all(not p for m,p in q.items()if not m[0])for q in final);quot=[[q.get(tuple(int(i==0)+int(i==j)for i in range(2)),Z)for j in range(2)]for q in final];rec['final_marker_linear_quotients']=[[encode(p)for p in row]for row in quot]
                for pt in points:assert nmod_mat([[at(p,pt)for p in row]for row in quot],pt.p).rank()==2
            else:rec['remaining_original_eight_point']=[encode(sum((aligned[i][j]*F[j][0]for j in range(3)),Z))for i in range(8)]
        else:
            for pt in points:assert nmod_mat([[at(p,pt)for p in row]for row in L],pt.p).rank()==3
        records.append(rec);print('EXACT_D4_ROOT_KERNEL_FLAG',ri,'kernel_K',K,'linear_K',LK,'seconds',time.monotonic()-start,flush=True)
    assert time.monotonic()-start<600;signal.alarm(0);report={'status':'EXACT_D4_THREE_ROOT_KERNEL_FLAGS_FIRST_ROOT_REQUIRES_ORIGINAL_PF','records':records};(scratch/'discovery.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
