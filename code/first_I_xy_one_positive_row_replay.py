"""Exact integer replay of saved positive source rows,without new RREF.

Whole callers retain600s/2GiB;UFcomplexity16384 and cleared polynomial
degree24000/coefficient40000bit gates are retained.The original source,
each division trace,and each positive change of rows are checked exactly.
"""
import itertools,json,math,time
from flint import fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_univariate_fraction import UF,UZERO,UONE


class Replay:
    def __init__(self,Q,Pf,spec):
        self.Q,self.Pf,self.spec=Q,Pf,spec;self.start=time.monotonic();self.counts={'integer_row_identities':0,'integer_trace_identities':0,'max_trace_clearing_degree':0};self.D=fmpz_poly([1]);self.seen=set();self.cleared={};p=[1,4,6,5,3,0,2,7,8];self.key=lambda m:(sum(m),tuple(-m[j]for j in reversed(p)));self.mons={d:sorted([tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),d)],key=self.key,reverse=True)for d in[2,3,4]}
    @staticmethod
    def primitive(p):
        c=math.gcd(*(abs(int(a))for a in p.coeffs()));out=p//fmpz_poly([c]);return -out if out.leading_coefficient()<0 else out
    @staticmethod
    def bound(p):
        assert p.degree()<=24000 and all(abs(int(c)).bit_length()<=40000 for c in p.coeffs());return p
    def support(self,p):
        assert p
        if p.degree()<=0:return
        key=tuple(map(int,p.coeffs()))
        if key in self.seen:return
        self.seen.add(key);p=self.primitive(p//p.gcd(p.derivative()));self.D=self.primitive(self.D//self.D.gcd(p)*p)
    def scalar(self,c):
        x=UF(fmpz_poly(c[0]),fmpz_poly(c[1]));assert x.complexity()<=16384;self.support(x.den);return x
    def polynomial(self,records):return {tuple(m):self.scalar(c)for m,c in records}
    def basis_clear(self,q):
        token=id(q)
        if token not in self.cleared:
            D=fmpz_poly([1])
            for c in q.values():D=self.bound(D//D.gcd(c.den)*c.den)
            self.cleared[token]=(D,{m:self.bound(c.num*(D//c.den))for m,c in q.items()})
        return self.cleared[token]
    def trace(self,raw,rem,terms,label):
        # raw-rem=sum(c*monomial*basisrow).Clear once per complete row.
        weights=[];D=fmpz_poly([1])
        for q,shift,c in terms:
            den,integer=self.basis_clear(q);w=UF(c.num,c.den*den);weights.append((integer,shift,w));D=self.bound(D//D.gcd(w.den)*w.den)
        for q in[raw,rem]:
            for c in q.values():D=self.bound(D//D.gcd(c.den)*c.den)
        acc={}
        for q,sign in[(raw,1),(rem,-1)]:
            for m,c in q.items():acc[m]=acc.get(m,fmpz_poly([]))+sign*c.num*(D//c.den)
        for integer,shift,w in weights:
            multiplier=w.num*(D//w.den)
            for m,c in integer.items():
                at=tuple(a+b for a,b in zip(m,shift));acc[at]=acc.get(at,fmpz_poly([]))-multiplier*c
        assert all(not c for c in acc.values()),('false positive source trace',label);self.counts['integer_trace_identities']+=1;self.counts['max_trace_clearing_degree']=max(self.counts['max_trace_clearing_degree'],D.degree());print('EXACT_INTEGER_SOURCE_TRACE',label,'Ddegree',D.degree(),'seconds',time.monotonic()-self.start,flush=True)
    def rref(self,inputs,columns,record):
        assert len(inputs)==record['source_count']<=40 and len(columns)==record['monomial_count']and len(columns)+len(inputs)<=300;A=[]
        for q,c in zip(inputs,record['row_clears']):
            D,G=fmpz_poly(c['denominator']),fmpz_poly(c['content']);self.support(D);self.support(G);row=[]
            for m in columns:
                a=q.get(m,UZERO);assert not D%a.den;n=a.num*(D//a.den);v=n//G;assert v*G==n;row.append(v)
            A.append(row)
        basis=[]
        for item,encoded in zip(record['all_integer_positive_rows'],record['basis']):
            D=fmpz_poly(item['row_denominator']);self.support(D);rr=list(map(fmpz_poly,item['integer_row']));w=list(map(fmpz_poly,item['integer_change']));assert len(rr)==len(columns)and len(w)==len(inputs);assert all(rr[j]==sum((c*A[k][j]for k,c in enumerate(w)),fmpz_poly([]))for j in range(len(columns)));row=self.polynomial(encoded);assert all(row.get(m,UZERO)==UF(a,D)for m,a in zip(columns,rr));assert all(m in columns for m in row);basis.append(row);self.counts['integer_row_identities']+=1
            for a in rr+w+[D]:self.bound(a)
        assert len(basis)==len(inputs);piv=record['pivot_columns'];assert len(piv)==len(basis)and all(row.get(columns[piv[j]],UZERO)==int(i==j)for i,row in enumerate(basis)for j in range(len(basis)));return basis
    def spair(self,basis,i,j):
        a,b=max(basis[i],key=self.key),max(basis[j],key=self.key);lc=tuple(max(x,y)for x,y in zip(a,b));u,v=tuple(x-y for x,y in zip(lc,a)),tuple(x-y for x,y in zip(lc,b));out={tuple(x+y for x,y in zip(m,u)):c for m,c in basis[i].items()}
        for m,c in basis[j].items():
            at=tuple(x+y for x,y in zip(m,v));z=out.get(at,UZERO)-c
            if z:out[at]=z
            else:out.pop(at,None)
        return out
    def normal(self,basis,degree):
        heads=[max(q,key=self.key)for q in basis];return [m for m in self.mons[degree]if not any(all(a<=b for a,b in zip(h,m))for h in heads)]
    def prefix(self,proposal,fixed):
        cache={r['label']:r for r in fixed['records']};basis=self.rref(self.Q,self.mons[2],cache['Q2'])
        for stage in proposal['positive_S_traces']:
            positive=[];degree=stage['degree']
            for item in stage['selected_pairs']:
                i,j=item['pair'];raw=self.spair(basis,i,j);rem=self.polynomial(item['positive_residual']);terms=[(basis[k],tuple(shift),self.scalar(c))for k,shift,c in item['exact_reduction_trace']];self.trace(raw,rem,terms,'S'+str(degree)+'_'+str(i)+'_'+str(j));positive.append(rem)
            basis+=self.rref(positive,self.normal(basis,degree),cache['S'+str(degree)])
        return basis
    def original(self,label):
        if label[0]=='Pf':return self.Pf[label[1]]
        assert label[0]=='Q';shift=tuple(label[2]);return {tuple(a+b for a,b in zip(m,shift)):c for m,c in self.Q[label[1]].items()}
    def run(self,proposal):
        fixed=archive('research_inputs/first_I_xy_one_threeL_positive_prefix_and_bulk_selection_WIP.json.gz');assert self.spec['fresh_source_sha256']==fixed['source_sha256']==proposal['fresh_source']['fresh_source_sha256'];basis=self.prefix(proposal,fixed)
        if proposal['status']=='POSITIVE_CACHED_BLOCK_THREE_L_NINE_RANK471_ATLAS':
            items=proposal['selected_original_Pf_traces'];at=0
            for rec in proposal['records']:
                if rec['label']in['Q2','S3','S4']:continue
                inputs=[]
                for item in items[at:at+rec['source_count']]:
                    rem=self.polynomial(item['positive_residual']);terms=[(basis[k],tuple(shift),self.scalar(c))for k,shift,c in item['exact_reduction_trace']];self.trace(self.Pf[item['original_Pf_index']],rem,terms,'Pf'+str(item['original_Pf_index']));inputs.append(rem)
                at+=rec['source_count'];basis+=self.rref(inputs,self.normal(basis,4),rec)
            assert at==35 and all(q[max(q,key=self.key)]==UONE for q in basis);std=self.normal(basis,4);assert len(std)==24 and all(m[8]for m in std);conclusion={'source_rank_lower':471,'boundary_rank_lower':330,'normal4':std}
        else:
            assert proposal['status']=='FRACTIONFREE_GUIDED_NINE_RANK471_AND_BOUNDARY330_ATLAS';guided=proposal['guided_selection'];firstcols=list(map(tuple,guided['first_block_column_order']));secondcols=list(map(tuple,guided['second_block_column_order']));blocks=[]
            for block,cols in[(0,firstcols),(1,secondcols)]:
                inputs=[]
                for item in proposal['selected_original_source_traces']:
                    if item['block']!=block:continue
                    rem=self.polynomial(item['positive_residual']);terms=[(basis[k],tuple(shift),self.scalar(c))for k,shift,c in item['prefix_exact_reduction_trace']]
                    if block:terms +=[(blocks[0][k],(0,)*9,self.scalar(c))for k,c in item['first_block_linear_reduction']]
                    self.trace(self.original(item['original_source_label']),rem,terms,'guided'+str(block)+'_'+str(item['original_source_label']));inputs.append(rem)
                rec=next(r for r in proposal['records']if r['label']=='guided4block'+str(block));blocks.append(self.rref(inputs,cols,rec))
            assert all(q[max(q,key=self.key)]==UONE for q in basis);assert len(self.normal(basis,4))==65 and sum(not m[8]for m in self.normal(basis,4))==18
            for block,cols in[(0,firstcols),(1,secondcols)]:
                n=len(blocks[block]);assert n==[18,23][block];assert all(row.get(m,UZERO)==int(i==j)for i,row in enumerate(blocks[block])for j,m in enumerate(cols[:n]))
            assert all(m[8]for q in blocks[1]for m in q if m not in firstcols[:18]);conclusion={'source_rank_lower':471,'boundary_rank_lower':330,'guided_point':guided['proper_guided_point']}
        assert self.counts['integer_trace_identities']>0;return {'status':'EXACT_ORIGINAL_POSITIVE_INTEGER_RANK_AND_BOUNDARY_REPLAY','counts':self.counts,'squarefree_source_localization_polynomial':list(map(int,self.D.coeffs())),'source_localization_degree':self.D.degree(),'conclusion':conclusion}
