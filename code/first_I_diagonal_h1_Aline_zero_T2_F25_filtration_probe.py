"""Bounded finite-positive Koszul filtration search at the proper F25 place.

At most20000 projective lines,30000 plane edges,500000 hyperplane
edges;whole600s/2GiB,120s per layer.No inference from a negative search.
"""
import itertools,json,resource,signal,time
from first_I_diagonal_h1_Aline_zero_T2_tensor import construct
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from finite_small_polynomial_field import PolynomialField
from first_I_reflected_regular_points import ROOT


class F25(PolynomialField):
    def __init__(self):
        super().__init__(5,[3,0,1]);aa=[[super(F25,self).add(a,b)for b in range(25)]for a in range(25)];mm=[[super(F25,self).mul(a,b)for b in range(25)]for a in range(25)];nn=[super(F25,self).neg(a)for a in range(25)];ii=[0]+[super(F25,self).inv(a)for a in range(1,25)];self.aa,self.mm,self.nn,self.ii=aa,mm,nn,ii
    def add(self,a,b):return self.aa[a][b]if hasattr(self,'aa')else super().add(a,b)
    def mul(self,a,b):return self.mm[a][b]if hasattr(self,'mm')else super().mul(a,b)
    def neg(self,a):return self.nn[a]if hasattr(self,'nn')else super().neg(a)
    def inv(self,a):assert a;return self.ii[a]if hasattr(self,'ii')else super().inv(a)
    def sub(self,a,b):return self.aa[a][self.nn[b]]if hasattr(self,'aa')else super().sub(a,b)


def run(value):
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);B,K,s,im,R,W,P=construct(value);F=F25()
    def leaf(c):
        assert all(int(d)<=0 for q in[c.raw.real,c.raw.imag,c.raw.den]for d in q.degrees());a=c.raw.real.to_dict().get((0,),0);b=c.raw.imag.to_dict().get((0,),0);d=c.raw.den.to_dict().get((0,),0);return F.mul(F.add(F.scalar(a),F.mul(2,F.scalar(b))),F.inv(F.scalar(d)))
    def ev(c):return F.add(leaf(c.a),F.mul(5,leaf(c.b)))
    WW=[[ev(c)for c in row]for row in W];assert ev(P);basis,NF,mu,checks=apolar(F,WW);print('T2_F25_APOLAR',value,checks,'seconds',time.monotonic()-start,flush=True);dims=[1,4,6,4,1];ideals={};edges={};zero=();counts={};stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))))
    def canonical(rows):
        if not rows:return()
        A,rank,_=F.rref([list(row)for row in rows]);return tuple(tuple(row)for row in A[:rank])
    def vecmul(degree,index,x):
        out=[0]*dims[degree+1]
        for a,c in enumerate(x):
            if c:
                for j,v in enumerate(mu[degree][index][a]):out[j]=F.add(out[j],F.mul(c,v))
        return out
    def ideal(U):
        if U not in ideals:
            ans=[()for d in range(5)];ans[1]=U
            for d in[2,3,4]:ans[d]=canonical([vecmul(d-1,i,x)for x in U for i in range(dims[d-1])])
            ideals[U]=ans
        return ideals[U]
    def reduce(v,S):
        v=list(v)
        for row in S:
            p=next(j for j,c in enumerate(row)if c);c=v[p]
            if c:v=[F.sub(a,F.mul(c,b))for a,b in zip(v,row)]
        return v
    def nullspace(rows,n):
        if not rows:return canonical([[int(i==j)for j in range(n)]for i in range(n)])
        A,rank,piv=F.rref(rows);out=[]
        for j in range(n):
            if j in piv:continue
            v=[0]*n;v[j]=1
            for i,p in enumerate(piv):v[p]=F.neg(A[i][j])
            out.append(v)
        return canonical(out)
    def colon(J,x):
        I=ideal(J);images=[reduce(vecmul(1,i,x),I[2])for i in range(4)];U=nullspace(list(map(list,zip(*images))),4)
        if not U:return None
        K=ideal(U);dd=[len(U)]
        for d in[2,3]:
            rows=[reduce(vecmul(d,i,x),I[d+1])for i in range(dims[d])];dd.append(dims[d]-F.rref(rows)[1])
        dd.append(1)
        return U if dd==[len(K[d])for d in range(1,5)]else None
    def projective(n):
        for first in range(n):
            for rest in itertools.product(range(25),repeat=n-first-1):yield(0,)*first+(1,)+rest
    def extensions(J):
        piv=[next(j for j,c in enumerate(row)if c)for row in J];free=[j for j in range(4)if j not in piv]
        for line in projective(len(free)):
            x=[0]*4
            for j,c in zip(free,line):x[j]=c
            yield canonical(list(J)+[x]),tuple(x)
    stage();linecount=0
    for v in projective(4):
        linecount+=1;assert linecount<=20000
        # Only degree-one nonzero annihilators can enter a linear filtration.
        images=[vecmul(1,i,v)for i in range(4)]
        if F.rref(images)[1]==4:continue
        U=(v,);Z=colon(zero,v)
        if Z is not None:edges[U]=[(zero,v,Z)]
    counts['projective_lines']=linecount;counts['valid_line_nodes']=len(edges);print('T2_F25_LINES',value,counts,'seconds',time.monotonic()-start,flush=True)
    for dimension,budget in[(2,30000),(3,500000)]:
        stage();parents=[U for U in edges if len(U)==dimension-1];tested=0;new={}
        for J in parents:
            for U,x in extensions(J):
                tested+=1;assert tested<=budget,('declared finite edge budget',dimension,tested)
                Z=colon(J,x)
                if Z is not None:new.setdefault(U,[]).append((J,x,Z))
        edges.update(new);counts['dimension'+str(dimension)]={'tested_edges':tested,'valid_nodes':len(new)};print('T2_F25_LAYER',value,dimension,counts['dimension'+str(dimension)],'seconds',time.monotonic()-start,flush=True)
    full=canonical([[int(i==j)for j in range(4)]for i in range(4)]);edges[full]=[]
    for J in list(edges):
        if len(J)!=3:continue
        U,x=next(extensions(J));assert U==full;Z=colon(J,x)
        if Z is not None:edges[full].append((J,x,Z))
    live=set(edges)|{zero}
    while True:
        bad={U for U in live if U and not any(J in live and Z in live for J,x,Z in edges[U])}
        if not bad:break
        live-=bad
    counts['closed_nodes']=len(live)-1
    report={'status':'FINITE_T2_F25_SEARCH_NO_POSITIVE_CERTIFICATE','W':value,'proper_place':{'p':5,'i':2,'sqrt2':5,'irreducible_modulus':[3,0,1]},'apolar_checks':checks,'counts':counts,'seconds':time.monotonic()-start,'no_NONAS_inference':True}
    if full in live:
        choices={U:next(edge for edge in edges[U]if edge[0]in live and edge[2]in live)for U in live if U};pending=[full];selected={}
        while pending:
            U=pending.pop()
            if not U or U in selected:continue
            J,x,Z=choices[U];assert colon(J,x)==Z;selected[U]=(J,x,Z);pending.extend([J,Z])
        ordered=[zero]+sorted(selected,key=lambda U:(len(U),U));index={U:i for i,U in enumerate(ordered)};report.update({'status':'POSITIVE_T2_F25_ALL_DEGREE_KOSZUL_FILTRATION','radical':index[full],'ideals':[{'ideal':index[U],'basis':[list(v)for v in U],'graded_dimensions':[len(ideal(U)[d])for d in range(5)],'parent':index[selected[U][0]],'new_generator':list(selected[U][1]),'colon':index[selected[U][2]]}for U in ordered if U]})
    signal.alarm(0);report['seconds']=time.monotonic()-start;(ROOT/f'work/first_I_diagonal_h1_Aline_zero_T2_W{value}_F25_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],value,counts,'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))
