"""Bounded exact polynomial coefficient matrices and positive normal forms."""
import math,struct
from flint import fmpz,fmpz_poly,fmpq_mat
Z=lambda:fmpz_poly([])
ONE=lambda:fmpz_poly([1])


def encoded(m):return sum(e<<(4*i)for i,e in enumerate(m))


def clear_columns(columns):
    out=[];scales=[]
    for q in columns:
        den=math.lcm(*(int(c.denominator)for p in q.values()for c in p.coeffs()));content=0
        for p in q.values():
            for c in p.coeffs():content=math.gcd(content,int(c*den))
        assert den and content
        out.append({encoded(m):fmpz_poly([fmpz(int(c*den)//content)for c in p.coeffs()])for m,p in q.items()if p});scales.append([str(den),str(content)])
    return out,scales


def point_trace(columns,value=5,prime=1009):
    C=[{r:int(p(value))%prime for r,p in col.items()if p(value)%prime}for col in columns];active=[True]*len(C);rows={}
    for j,col in enumerate(C):
        for r in col:rows.setdefault(r,set()).add(j)
    trace=[]
    while True:
        candidates=[((len(col)-1)*(len(rows[r])-1),len(col),j,r)for j,col in enumerate(C)if active[j]for r in col]
        if not candidates:break
        _,_,pc,pr=min(candidates);pivot=C[pc];inv=pow(pivot[pr],-1,prime)
        for j in list(rows[pr]):
            if j==pc:continue
            col=C[j];a=col[pr]*inv%prime
            for r,c in pivot.items():
                v=(col.get(r,0)-a*c)%prime
                if v:col[r]=v;rows.setdefault(r,set()).add(j)
                else:col.pop(r,None);rows[r].discard(j)
        for r in pivot:rows[r].discard(pc)
        C[pc]={};active[pc]=False;trace.append([pc,pr])
    return trace


def write_input(path,columns):
    with path.open('wb')as out:
        out.write(struct.pack('<IIII',0x4153344B,0,len(columns),0))
        for key,col in enumerate(columns):
            out.write(struct.pack('<II',key,len(col)))
            for row,p in sorted(col.items()):
                terms=[(e,str(c).encode())for e,c in enumerate(p.coeffs())if c];out.write(struct.pack('<QI',row,len(terms)))
                for e,c in terms:out.write(struct.pack('<II',e,len(c)));out.write(c)


def read_history(path,trace,ns):
    data=path.read_bytes();pos=0
    def u32():
        nonlocal pos
        v=struct.unpack_from('<I',data,pos)[0];pos+=4;return v
    def u64():
        nonlocal pos
        v=struct.unpack_from('<Q',data,pos)[0];pos+=8;return v
    assert u32()==0x4153464E and u32()==ns and u32()==len(trace);out=[]
    for pc,pr in trace:
        assert u32()==pc and u64()==pr;n=u32();col={}
        for j in range(n):
            row,size=u64(),u32();tokens=data[pos:pos+size].split();pos+=size;length=int(tokens[0]);assert length==len(tokens)-1;col[row]=fmpz_poly([fmpz(c.decode())for c in tokens[1:]])
        assert pr in col and col[pr];out.append([pc,pr,col])
    assert pos==len(data);return out


def normal_form(rows,history):
    pivotrows={pr for pc,pr,col in history};free=[r for r in rows if r not in pivotrows];k=len(free);images={r:([fmpz_poly([int(i==j)])for i in range(k)],ONE())for j,r in enumerate(free)}
    for pc,pr,col in reversed(history):
        refs=[r for r in col if r!=pr];assert all(r in images for r in refs);D=ONE()
        for r in refs:den=images[r][1];D=D*(den//D.gcd(den))
        nums=[Z()for j in range(k)]
        for r in refs:
            N,den=images[r];scale=-col[r]*(D//den)
            for j,n in enumerate(N):
                if n:nums[j]=nums[j]+scale*n
        den=D*col[pr];g=den
        for p in nums:
            g=g.gcd(p)
            if g==1:break
        assert g;nums=[p//g for p in nums];den=den//g
        if den.leading_coefficient()<0:den=-den;nums=[-p for p in nums]
        assert den and den.degree()<=100 and all(p.degree()<=100 for p in nums),'NF parameterdegree100 cap';assert all(abs(int(c)).bit_length()<=40000 for p in nums+[den]for c in p.coeffs()),'NF coefficient40000bit cap';images[pr]=nums,den
    assert set(images)==set(rows);D=ONE()
    for r in rows:den=images[r][1];D=D*(den//D.gcd(den));assert D.degree()<=100,'global normal-form denominator100 cap'
    N=[[images[r][0][j]*(D//images[r][1])for r in rows]for j in range(k)];assert sum(len(p.coeffs())for row in N for p in row)<=2000000
    return free,D,N


def check(columns,rows,free,D,N,trace,value=5):
    where={r:j for j,r in enumerate(rows)};assert D and len(N)==len(free)and all(len(row)==len(rows)for row in N)
    for i,row in enumerate(N):
        assert all(row[where[r]]==D*int(i==j)for j,r in enumerate(free))
        for col in columns:assert not sum((row[where[r]]*p for r,p in col.items()),Z()),'full polynomial source identity'
    A=fmpq_mat([[columns[pc].get(pr,Z())(value)for pc,r in trace]for c,pr in trace]);assert A.rank()==len(trace),'actual original selected minor at rational point'
    bad=[row[:]for row in N];j=next(r for r in columns[0]);bad[0][where[j]]=bad[0][where[j]]+1;assert sum((bad[0][where[r]]*p for r,p in columns[0].items()),Z()),'actual changed NF coefficient accepted'


def minor_polynomial(path):
    exponents={}
    for line in path.read_text().splitlines():
        tokens=line.split();power=int(tokens[0]);length=int(tokens[1]);assert len(tokens)==length+2;p=fmpz_poly([fmpz(s)for s in tokens[2:]])
        for q,m in p.factor()[1]:key=tuple(map(str,q.coeffs()));exponents[key]=exponents.get(key,0)+power*int(m)
    assert all(e>=0 for e in exponents.values()),'original source minor cannot have a nonconstant denominator';F=ONE()
    for key,e in sorted(exponents.items()):
        if e:F*=fmpz_poly([fmpz(c)for c in key])**e
    return F,[{'factor':list(key),'multiplicity':e}for key,e in sorted(exponents.items())if e]
