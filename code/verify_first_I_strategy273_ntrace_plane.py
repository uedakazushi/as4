#!/usr/bin/env python3
"""Three necessary Macaulay determinants over (tau,v), certified at scalar grid points."""
import ctypes
from collections import defaultdict
from pathlib import Path
import resource,signal,subprocess,tempfile,time
from math import comb,prod,factorial
from flint import fmpz_poly
from verify_first_I_strategy273_ntrace_source import trace_rows,distinct,ROOT

SELECTIONS=[
    (3,4,[0,1,2,3,6,7,8,9,10,11,12,13,14,15,16,17,19,22,23,24]),
    (4,4,[1,2,6,7,8,9,10,13,15,16,17,21,24,31,34,35,36,38,39,43,44,49,51,53,55]),
    (5,3,[0,1,2,3,6,8,9,10,12,13,14,15,17,19,22,24,25,26,28,30,31,32,33,34])]
POWERS=[(34,21,34,36,4,24,1,1),(52,24,38,43,5,29,2,1),(40,25,43,43,6,30,1,1)]
DEGREES=[(16,34),(23,47),(18,37)]


def templates(rows,index):
    a,z,selected=SELECTIONS[index]
    allrows=[]
    for g in rows:
        dg=g.degrees()
        for i in range(a-int(dg[0])+1):
            for j in range(z-int(dg[2])+1):
                row=[[] for _ in range((a+1)*(z+1))]
                for (aa,t,zz,v,k,_),c in g.to_dict().items():
                    assert c.q==1
                    col=(int(aa)+i)*(z+1)+int(zz)+j
                    row[col].append((int(t),int(v),int(k),int(c.p)))
                allrows.append(row)
    assert len(selected)==(a+1)*(z+1) and selected==sorted(set(selected))
    entries=[]
    ids={}
    mat=[]
    for i in selected:
        rr=[]
        for q in allrows[i]:
            key=tuple(sorted(q))
            if key not in ids:ids[key]=len(entries);entries.append(key)
            rr.append(ids[key])
        mat.append(rr)
    return mat,entries


def assignment(M):
    # Minimum-weight perfect matching. Explicit integral dual and matching certify the answer.
    n=len(M)
    a=[0]*(n+1);b=a.copy();p=a.copy();parent=a.copy()
    for i in range(1,n+1):
        p[0]=i
        j0=0
        minimum=[10**8]*(n+1);used=[False]*(n+1)
        while True:
            used[j0]=True
            h=p[j0]
            diff=10**8;j1=0
            for j in range(1,n+1):
                if used[j]:continue
                d=M[h-1][j-1]-a[h]-b[j]
                if d<minimum[j]:minimum[j]=d;parent[j]=j0
                if minimum[j]<diff:diff=minimum[j];j1=j
            for j in range(n+1):
                if used[j]:a[p[j]]+=diff;b[j]-=diff
                else:minimum[j]-=diff
            j0=j1
            if not p[j0]:break
        while j0:
            j1=parent[j0]
            p[j0]=p[j1];j0=j1
    assert sorted(p[1:])==list(range(1,n+1))
    assert all(a[i+1]+b[j+1]<=M[i][j] for i in range(n) for j in range(n))
    assert sum(M[p[j]-1][j-1] for j in range(1,n+1))==sum(a[1:])+sum(b[1:])==-b[0]
    return -b[0]


def order(entry,axis,at):
    if not entry:return 10000
    d=max(m[axis] for m in entry)
    for i in range(d+1):
        buf=defaultdict(int)
        for a,b,k,c in entry:
            e,o=(a,b) if axis==0 else (b,a)
            if e>=i:
                buf[o,k]+=c*comb(e,i)*at**(e-i)
        if any(buf.values()):return i
    raise AssertionError('nonzero polynomial has finite order')


def bounds(M,entries,index):
    exps=POWERS[index];out=[]
    for ax in (0,1):
        legs=[]
        for root in (0,1):
            ws=[order(e,ax,root) for e in entries]
            legs.append(assignment([[ws[i] for i in row] for row in M]))
        assert all(left<=right for left,right in zip(legs,exps[3*ax:3*ax+2]))
        ws=[-max((m[ax] for m in e),default=-10000) for e in entries]
        raw=-assignment([[ws[i] for i in row] for row in M])
        gate=sum(exps[:3]) if ax==0 else sum(exps[3:])
        out.append(max(raw,gate+DEGREES[index][ax])-sum(legs)+1)
    assert tuple(out)==[(72,81),(86,101),(87,91)][index]
    return out


def multiply(a,b):
    u,v=a;x,y=b
    return u*x+v*y,u*y+v*x-2*v*y


def quotient(a,b):
    x,y=multiply(a,(b[0]-2*b[1],-b[1]))
    norm=b[0]*(b[0]-2*b[1])-b[1]*b[1]
    u,rr=divmod(x,norm);v,ss=divmod(y,norm)
    assert not rr and not ss
    return u,v


def differences(line,d):
    for _ in range(d+1):
        line=[(a-c,b-e) for (c,e),(a,b) in zip(line,line[1:])]
    assert not any(a or b for a,b in line)


class QuadraticDeterminant:
    def __init__(self,folder):
        path=Path(folder)/'ntrace_determinant.so'
        source=ROOT/'code'/'first_I_strategy273_quadratic_determinant.cpp'
        subprocess.run(['g++','-std=c++17','-O3','-shared','-fPIC',str(source),'-lgmp','-o',str(path)],check=True)
        self.lib=ctypes.CDLL(str(path))
        self.lib.det2.argtypes=[ctypes.c_int,ctypes.POINTER(ctypes.c_char_p),ctypes.c_char_p,
                                ctypes.c_char_p,ctypes.c_int]
        self.lib.det2.restype=ctypes.c_int
        self.out0=ctypes.create_string_buffer(12050)
        self.out1=ctypes.create_string_buffer(12050)

    def __call__(self,template,entries):
        ix=[i for row in template for i in row]
        data=[s for i in ix for s in entries[i]]
        arr=(ctypes.c_char_p*len(data))(*data)
        assert not self.lib.det2(len(template),arr,self.out0,self.out1,12050)
        return int(self.out0.value),int(self.out1.value)


def grid(rows,index,det):
    M,entries=templates(rows,index)
    nt,nv=bounds(M,entries,index)
    a,b=DEGREES[index]
    ex=POWERS[index]
    assert nv*nt<10000
    # Both real embeddings of k have absolute value <3. A determinant expansion
    # bounds every minor by n! times the largest embedded entry to the nth power.
    # Bareiss uses products of at most three such minors before exact division.
    size=len(M)
    max_entry=max(sum(abs(c)*(nt+2)**i*(nv+2)**j for i,j,k,c in poly) for poly in entries)
    minor_bound=factorial(size).bit_length()+size*((4*max_entry).bit_length()+1)+3
    assert 4*minor_bound+10<=40000
    values=[]
    started=time.monotonic()
    for tau in range(3,nt+3):
        parts=[]
        for entry in entries:
            size=max((j for i,j,k,c in entry),default=0)+1
            p=[[0]*size for h in range(2)]
            for i,j,k,c in entry:p[k][j]+=c*tau**i
            parts.append([fmpz_poly(q) for q in p])
        row=[]
        for v in range(3,nv+3):
            q=[(str(lo(v)).encode(),str(hi(v)).encode()) for lo,hi in parts]
            pair=det(M,q)
            assert max(a.bit_length() for a in pair)<40000
            s=prod(x**j for x,j in zip((tau,tau-1,tau+1,v,v-1,v+1),ex[:6]))
            h=(s,0)
            for _ in range(ex[6]):h=multiply(h,(v,1))
            for _ in range(ex[7]):h=multiply(h,(v+1,-2))
            row.append(quotient(pair,h))
        differences(row,b)
        values.append(row)
    for line in zip(*values):differences(line,a)
    print('Exact scalar grid',index,nt,nv,'seconds',round(time.monotonic()-started,2),flush=True)
    return [row[:b+1] for row in values[:a+1]]


def grids():
    rows=distinct(trace_rows())
    with tempfile.TemporaryDirectory() as tmp:
        det=QuadraticDeterminant(tmp)
        tables=[]
        for index in range(3):
            signal.alarm(120)
            tables.append(grid(rows,index,det))
    return tables


if __name__=='__main__':
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    grids()
    print('PASS n=1+s/r+r/s three plane determinants, early factors, and all integer divisions.')
