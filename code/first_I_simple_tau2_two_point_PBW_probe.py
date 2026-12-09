#!/usr/bin/env python3
"""Finite exact PBW search in bases adapted to the two symmetric base points.

24 orders per field,120s/field,2GiB;failed searches are not NON-AS claims.
"""
import itertools,json,resource,signal,time
from functools import lru_cache
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT


def test(R,g,h,order):
    Z=fmpq_poly([]);O=fmpq_poly([1]);mod=lambda q:q%g
    # Old (A,B,C,D)=(a,e+f,(-1+i)e+(-1-i)f,d).
    M=[[O,Z,Z,Z],[Z,Z,O,O],[Z,Z,-O+h,-O-h],[Z,O,Z,Z]]
    T=[]
    for row in R:
        out=[Z]*16
        for k,c in enumerate(row):
            if c:
                a,b=divmod(k,4)
                for i,j in itertools.product(range(4),repeat=2):
                    if M[a][i]and M[b][j]:out[4*i+j]=mod(out[4*i+j]+c*M[a][i]*M[b][j])
        T.append(out)
    weights={a:i for i,a in enumerate(order)};words=sorted(itertools.product(range(4),repeat=2),key=lambda w:tuple(weights[a]for a in w),reverse=True)
    A=[[row[4*a+b]for a,b in words]for row in T];rank=0;piv=[]
    for j in range(16):
        at=next((i for i in range(rank,6)if A[i][j]),None)
        if at is None:continue
        A[rank],A[at]=A[at],A[rank];gg,inverse,_=A[rank][j].xgcd(g);assert gg.degree()==0;scale=inverse/gg[0]
        A[rank]=[mod(q*scale)for q in A[rank]]
        for i in range(6):
            if i!=rank and A[i][j]:c=A[i][j];A[i]=[mod(a-c*b)for a,b in zip(A[i],A[rank])]
        piv.append(j);rank+=1
        if rank==6:break
    assert rank==6
    heads=[words[j]for j in piv]
    wanted={(a,b)for a,b in itertools.product(range(4),repeat=2)if weights[a]>weights[b]}
    if set(heads)!=wanted:return {'status':'NO_POLYNOMIAL_PBW_LEADING_PATTERN','heads':[list(w)for w in heads]}
    rules={words[j]:{words[k]:-A[i][k]for k in range(16)if k!=j and A[i][k]}for i,j in enumerate(piv)}
    def add(out,word,c):
        v=mod(out.get(word,Z)+c)
        if v:out[word]=v
        else:out.pop(word,None)
    @lru_cache(None)
    def normal(w):
        at=next((i for i in range(len(w)-1)if w[i:i+2]in rules),None)
        if at is None:return {w:O}
        out={}
        for tail,c in rules[w[at:at+2]].items():
            for word,b in normal(w[:at]+tail+w[at+2:]).items():add(out,word,c*b)
        return out
    def branch(word,at):
        out={}
        for tail,c in rules[word[at:at+2]].items():
            for w,b in normal(word[:at]+tail+word[at+2:]).items():add(out,w,c*b)
        return out
    overlaps=[]
    for word in itertools.product(range(4),repeat=3):
        if word[:2]in rules and word[1:]in rules:
            left,right=branch(word,0),branch(word,1)
            if left!=right:return {'status':'NONZERO_PBW_OVERLAP','word':list(word)}
            overlaps.append(list(word))
    assert len(overlaps)==4
    return {'status':'EXACT_FOUR_OVERLAP_POLYNOMIAL_PBW_DISCOVERY','order_small_to_large':list(order),'basis_names':['a','d','e','f'],'rules':[{ 'head':list(head),'tail':[[list(w),str(c)]for w,c in sorted(row.items())]}for head,row in sorted(rules.items())],'all_four_overlaps':overlaps}


def run():
    begin=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_two_point_PBW';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    parent=json.loads((ROOT/'work/first_I_simple_tau2_actual_cubic/report.json').read_text());records=[]
    pc=__import__('flint').fmpq_mpoly_ctx.get(('x',))
    def poly(text,d):
        p=__import__('flint').fmpq_mpoly(text,pc).to_dict();return fmpq_poly([p.get((k,),0)for k in range(d)])
    for field in parent['records']:
        signal.alarm(120);g=fmpq_poly([fmpq(c)for c in field['field_polynomial']]);d=g.degree();h=poly(field['i_polynomial'],d);R=[[poly(c,d)for c in row]for row in field['relations']];failures=[];success=None
        for order in itertools.permutations(range(4)):
            report=test(R,g,h,order)
            if report['status']=='EXACT_FOUR_OVERLAP_POLYNOMIAL_PBW_DISCOVERY':success=report;break
            failures.append({'order':list(order),**report})
        record={'field_degree':d,'i_polynomial':field['i_polynomial'],'result':success,'failed_orders':failures};records.append(record);print('TWO_POINT_PBW',d,field['i_polynomial'],'success',success is not None,'failedorders',len(failures),'seconds',time.monotonic()-begin,flush=True)
    report={'status':'FINITE_TWO_POINT_PBW_SEARCH_DISCOVERY','records':records,'seconds':time.monotonic()-begin,'limits':['Failure in these24 fixed orders is not non-Koszul or NON-AS.','Positive PBW still requires actual tensor dual-Frobenius verification and fresh source replay.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
