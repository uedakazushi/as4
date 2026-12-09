"""Exact finite PBW basis search for the two isolated T2 infinity algebras.

At most4 explicit generator changes*24 orders per algebra,120s/2GiB,
fielddegree100/40000bits/1m products;all4 diamond overlaps checked if found.
"""
import functools,itertools,json,resource,signal,time
from first_I_diagonal_h1_Aline_zero_T2_tensor import construct
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(Wvalue):
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,K,s,im,R,W,P=construct(Wvalue);one,zero=K.one,K.zero;up=[zero,one,(-s+im*s)/2,zero];um=[zero,one,(-s-im*s)/2,zero];e=[[K(int(i==j))for j in range(4)]for i in range(4)];plus=[a+b for a,b in zip(e[0],e[3])];minus=[a-b for a,b in zip(e[0],e[3])];bases=[('original',e),('nil_endpoints',[up,e[0],e[3],um]),('J_eigenvectors',[plus,[a+b for a,b in zip(e[1],e[2])],minus,[a-b for a,b in zip(e[1],e[2])]]),('nil_and_J_ad',[up,plus,minus,um])];trials=0
    for name,G in bases:
        RR=[[sum((G[a][c]*G[b][d]*row[4*c+d]for c in range(4)for d in range(4)),zero)for a in range(4)for b in range(4)]for row in R]
        for order in itertools.permutations(range(4)):
            trials+=1;rankof={a:j for j,a in enumerate(order)};words=sorted(itertools.product(range(4),repeat=2),key=lambda w:tuple(rankof[a]for a in w),reverse=True);A=[[row[4*a+b]for a,b in words]for row in RR];T=[[K(int(i==j))for j in range(6)]for i in range(6)];piv=[];r=0
            for col in range(16):
                hit=next((i for i in range(r,6)if A[i][col]),None)
                if hit is None:continue
                A[r],A[hit]=A[hit],A[r];T[r],T[hit]=T[hit],T[r];iv=one/A[r][col];A[r]=[c*iv for c in A[r]];T[r]=[c*iv for c in T[r]]
                for i in range(6):
                    if i!=r and A[i][col]:a=A[i][col];A[i]=[x-a*y for x,y in zip(A[i],A[r])];T[i]=[x-a*y for x,y in zip(T[i],T[r])]
                piv.append(col);r+=1
                if r==6:break
            assert r==6
            wanted={(a,b)for a in range(4)for b in range(4)if rankof[a]>rankof[b]}
            if{words[c]for c in piv}!=wanted:continue
            rules={words[c]:{words[j]:-a for j,a in enumerate(A[i])if a and j!=c}for i,c in enumerate(piv)};updates=0
            def add(x,y):
                nonlocal updates
                out=dict(x)
                for m,c in y.items():
                    updates+=1;assert updates<=100000;v=out.get(m,zero)+c
                    if v:out[m]=v
                    else:out.pop(m,None)
                return out
            @functools.cache
            def nf(word):
                pos=next((j for j in range(len(word)-1)if word[j:j+2]in rules),None)
                if pos is None:return{word:one}
                out={}
                for replacement,c in rules[word[pos:pos+2]].items():out=add(out,{m:c*v for m,v in nf(word[:pos]+replacement+word[pos+2:]).items()})
                return out
            overlaps=[]
            for word in itertools.product(range(4),repeat=3):
                if word[:2]not in rules or word[1:]not in rules:continue
                left={};right={}
                for rep,c in rules[word[:2]].items():left=add(left,{m:c*v for m,v in nf(rep+word[2:]).items()})
                for rep,c in rules[word[1:]].items():right=add(right,{m:c*v for m,v in nf(word[:1]+rep).items()})
                assert left==right,'actual PBW critical overlap';overlaps.append(list(word))
            assert len(overlaps)==4
            for i in range(6):
                assert all(A[i][j]==sum((T[i][k]*RR[k][4*words[j][0]+words[j][1]]for k in range(6)),zero)for j in range(16))
            report={'status':'EXACT_T2_INFINITY_PBW_BASIS_FOUND','W':Wvalue,'generator_basis':name,'G':[[encode(c)for c in row]for row in G],'order':list(order),'rules':[[list(w),[[list(m),encode(c)]for m,c in rule.items()]]for w,rule in rules.items()],'all_four_overlaps':overlaps,'all_relation_row_reconstructions_exact':True,'trials':trials,'base_products':B.multiplications};(ROOT/f'work/first_I_diagonal_h1_Aline_zero_T2_W{Wvalue}_PBW_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],Wvalue,name,order,'trials',trials,'seconds',time.monotonic()-start,flush=True);return report
    report={'status':'BOUNDED_EXACT_PBW_SEARCH_NO_POSITIVE_CERTIFICATE','W':Wvalue,'trials':trials,'no_NONAS_conclusion':True};(ROOT/f'work/first_I_diagonal_h1_Aline_zero_T2_W{Wvalue}_PBW_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],Wvalue,'trials',trials,'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))
