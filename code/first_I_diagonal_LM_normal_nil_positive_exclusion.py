"""Positive small scalar certificates for the conditional L/M nil branch.

The original three L rows are explicit hypotheses. Source coordinate
construction remains bounded separately. Scalar division and identities
use1600degree/250000bits/100000terms/1000000products,120s/600s/2GiB.
"""
import functools,itertools,json,math,resource,signal,sys,time,os,subprocess
from pathlib import Path
from flint import fmpq,fmpq_poly,fmpz_poly,nmod_mat
from first_I_univariate_fraction import UF
from first_I_reflected_regular_points import ROOT


class Scalar:
    products=0;maxdegree=0;maxbits=0;poles=set()
    def __init__(self,x=0):
        self.x=x if isinstance(x,UF)else UF(x)
        for q in[self.x.num,self.x.den]:
            Scalar.maxdegree=max(Scalar.maxdegree,q.degree());assert q.degree()<=1600
            assert len(q)<=100000
            for a in q.coeffs():Scalar.maxbits=max(Scalar.maxbits,abs(int(a)).bit_length());assert abs(int(a)).bit_length()<=250000
        if self.x.den.degree()>0:Scalar.poles.add(tuple(map(int,self.x.den.coeffs())))
    def __bool__(self):return bool(self.x)
    def __neg__(self):return Scalar(-self.x)
    def __add__(self,y):return Scalar(self.x+(y.x if isinstance(y,Scalar)else y))
    __radd__=__add__
    def __sub__(self,y):return self+-S(y)
    def __rsub__(self,y):return S(y)+-self
    def __mul__(self,y):
        Scalar.products+=1;assert Scalar.products<=1000000
        return Scalar(self.x*(y.x if isinstance(y,Scalar)else y))
    __rmul__=__mul__
    def __truediv__(self,y):return Scalar(self.x/S(y).x)
    def __rtruediv__(self,y):return S(y)/self
    def __eq__(self,y):return self.x==S(y).x


def S(x=0):return x if isinstance(x,Scalar)else Scalar(x)


def decode(c):
    assert not c['imag'];a={m[0]:fmpq(v)for m,v in c['real']};b={m[0]:fmpq(v)for m,v in c['den']};l=math.lcm(*(int(x.denominator)for x in list(a.values())+list(b.values())))
    def poly(dd):return fmpz_poly([int(dd.get(j,fmpq(0))*l)for j in range(max(dd,default=-1)+1)])
    return S(UF(poly(a),poly(b)))


def encode(c):return{'num':list(map(str,c.x.num.coeffs())),'den':list(map(str,c.x.den.coeffs()))}


def run(component='L'):
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);Scalar.products=0;Scalar.maxdegree=0;Scalar.maxbits=0;Scalar.poles=set();r=json.load(open(ROOT/f'work/first_I_diagonal_{component}_normal_nil_exact_system.json'));Q=[{tuple(m):decode(c)for m,c in q}for q in r['Q']];Pf=[{tuple(m):decode(c)for m,c in q}for q in r['SchurPf8']];P={tuple(m):decode(c)for m,c in r['main_P']};zero=S();one=S(1);zmons=[tuple(int(i==j)for i in range(6))for j in range(6)];mons2=[tuple(w.count(j)for j in range(6))for w in itertools.combinations_with_replacement(range(6),2)];A=[[q.get(m,zero)for m in mons2]for q in Q];T=[[S(int(i==j))for j in range(15)]for i in range(15)]
    for j in range(15):
        k=next(i for i in range(j,15)if A[i][j]);A[j],A[k]=A[k],A[j];T[j],T[k]=T[k],T[j];a=A[j][j];A[j]=[b/a for b in A[j]];T[j]=[b/a for b in T[j]]
        for i in range(15):
            if i!=j and A[i][j]:
                a=A[i][j];A[i]=[b-a*c for b,c in zip(A[i],A[j])];T[i]=[b-a*c for b,c in zip(T[i],T[j])]
    assert all(sum((T[i][j]*Q[j].get(m,zero)for j in range(15)),zero)==A[i][k]for i in range(15)for k,m in enumerate(mons2));G=[{m:c for m,c in zip(mons2,row)if c}for row in A];heads=mons2[:15]
    print('EXACT_Q2_POSITIVE_RREF',component,'seconds',time.monotonic()-start,'degree',Scalar.maxdegree,flush=True)
    def add(a,b,s=one):
        o=dict(a)
        for m,c in b.items():o[m]=o.get(m,zero)+s*c
        return{m:c for m,c in o.items()if c}
    def shift(q,nn):return{tuple(a+b for a,b in zip(m,nn)):c for m,c in q.items()}
    def normal(q):
        q=dict(q);o={}
        while q:
            m=max(q);a=q[m];j=next((j for j,h in enumerate(heads)if all(x<=y for x,y in zip(h,m))),None)
            if j is None:o[m]=a;del q[m]
            else:q=add(q,shift(G[j],tuple(b-a for a,b in zip(heads[j],m))),-a)
        return o
    p=1009;uv=628
    def sample(c):
        a=int(c.x.num(uv))%p;b=int(c.x.den(uv))%p;assert b;return a*pow(b,-1,p)%p
    def fadd(a,b,s=1):
        o=dict(a)
        for m,c in b.items():o[m]=(o.get(m,0)+s*c)%p
        return{m:c for m,c in o.items()if c}
    GF=[{m:sample(c)for m,c in g.items()}for g in G]
    def fnormal(q):
        q=dict(q);o={}
        while q:
            m=max(q);a=q[m];j=next((j for j,h in enumerate(heads)if all(x<=y for x,y in zip(h,m))),None)
            if j is None:o[m]=a;del q[m]
            else:q=fadd(q,shift(GF[j],tuple(b-a for a,b in zip(heads[j],m))),-a)
        return o
    mons3=[(0,0,0)+tuple(w.count(j)for j in range(3))for w in itertools.combinations_with_replacement(range(3),3)];pairs=list(itertools.product(range(15),range(6)));gg=[fnormal(shift(GF[a],zmons[b]))for a,b in pairs];N=nmod_mat([[g.get(m,0)for g in gg]for m in mons3],p);R,rank=N.rref();cols=[next(j for j in range(90)if R[i,j])for i in range(rank)];assert rank==4;C3=[normal(shift(G[a],zmons[b]))for a,b in[pairs[j]for j in cols]];assert all(all(not any(m[:3])for m in g)for g in C3)
    raw_sources=[shift(g,zmons[j])for g in C3 for j in[3,4,5]]+[normal(q)for q in Pf];raw_targets=[normal(shift(P,zmons[j]))for j in range(6)]
    def primitive(q):
        if not q:return{},one
        d=fmpz_poly([1])
        for c in q.values():
            d=d*(c.x.den//d.gcd(c.x.den));assert d.degree()<=24000 and all(abs(int(a)).bit_length()<=40000 for a in d.coeffs())
        cleared={m:c.x.num*(d//c.x.den)for m,c in q.items()};g=fmpz_poly([])
        for a in cleared.values():g=g.gcd(a);assert a.degree()<=24000 and all(abs(int(x)).bit_length()<=40000 for x in a.coeffs())
        scale=S(UF(g,d));out={m:S(UF(a//g))for m,a in cleared.items()};assert all(c*scale==q[m]for m,c in out.items());return out,scale
    ps=[primitive(q)for q in raw_sources];pt=[primitive(q)for q in raw_targets];sources=[q for q,s in ps];targets=[q for q,s in pt];mons4=[(0,0,0)+tuple(w.count(j)for j in range(3))for w in itertools.combinations_with_replacement(range(3),4)];V=nmod_mat([[sample(g.get(m,zero))for g in sources]for m in mons4],p);RR,rank=V.rref();sc=[next(j for j in range(len(sources))if RR[i,j])for i in range(rank)];U=nmod_mat([[V[i,j]for i in range(15)]for j in sc],p);UR,rank2=U.rref();sr=[next(j for j in range(15)if UR[i,j])for i in range(rank2)];assert rank==rank2 and rank in[13,14];AA=[[sources[j].get(mons4[i],zero)for j in sc]+[q.get(mons4[i],zero)for q in targets]for i in sr]
    print('EXACT_SMALL_POSITIVE_SYSTEM',component,rank,'seconds',time.monotonic()-start,'degree',Scalar.maxdegree,flush=True)
    # Fractionfree integer polynomial linear algebra: the archived rational
    # Gauss attempt reached scalar1600degree. This uses the existing driver
    # unchanged (40rows/300cols/1024input/24000integerclearing/40000bits).
    integer_rows=[]
    for row in AA:
        d=fmpz_poly([1])
        for c in row:d=d*(c.x.den//d.gcd(c.x.den));assert d.degree()<=24000
        rr=[c.x.num*(d//c.x.den)for c in row];g=fmpz_poly([])
        for a in rr:g=g.gcd(a)
        rr=[a//g for a in rr];assert all(a.degree()<=1024 and all(abs(int(v)).bit_length()<=40000 for v in a.coeffs())for a in rr);integer_rows.append(rr)
    scratch=ROOT/f'work/first_I_diagonal_{component}_normal_nil_fractionfree';scratch.mkdir(exist_ok=True);env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'rref';subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_bounded_univariate_rref.cpp'),lib,'-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    def line(a):return str(len(a.coeffs()))+' '+' '.join(map(str,a.coeffs()))+'\n'
    inp=scratch/'input.txt';dest=scratch/'output.txt';inp.write_text(f'{rank} {rank+6}\n'+''.join(line(c)for row in integer_rows for c in row));print('FRACTIONFREE_INPUT_MAXDEGREE',max(c.degree()for row in integer_rows for c in row),'seconds',time.monotonic()-start,flush=True);process=subprocess.run([str(binary),str(inp),str(dest)],env=env,capture_output=True,text=True,timeout=min(120,max(1,120-(time.monotonic()-start))));(scratch/'native.out').write_text(process.stdout+process.stderr);assert process.returncode==0,process.returncode
    def read(s):a=list(map(int,s.split()));assert a[0]==len(a)-1;return fmpz_poly(a[1:])
    lines=dest.read_text().splitlines();assert lines[0]==f'{rank} {rank+6} {rank}';den=read(lines[1]);flat=list(map(read,lines[2:]));assert len(flat)==rank*(rank+6);BB=[flat[i*(rank+6):(i+1)*(rank+6)]for i in range(rank)];assert all(BB[i][j]==(den if i==j else fmpz_poly([]))for i in range(rank)for j in range(rank));weights=[[S(UF(BB[i][rank+j],den))for i in range(rank)]for j in range(6)]
    for target,ww in zip(targets,weights):
        for m in mons4:assert sum((w*sources[i].get(m,zero)for i,w in zip(sc,ww)),zero)==target.get(m,zero)
    raw_weights=[[w*pt[j][1]/ps[i][1]for i,w in zip(sc,ww)]for j,ww in enumerate(weights)]
    for target,ww in zip(raw_targets,raw_weights):
        for m in mons4:assert sum((w*raw_sources[i].get(m,zero)for i,w in zip(sc,ww)),zero)==target.get(m,zero)
    # Every scalar in the actual positive derivation must be defined on the
    # declared open; record its full reduced denominator support.
    D=fmpz_poly([1]);
    for pp in sorted(Scalar.poles):
        q=fmpz_poly(list(pp));q=q//q.gcd(q.derivative());D=D*(q//D.gcd(q));assert D.degree()<=24000
    assert time.monotonic()-start<120;signal.alarm(0);out={'status':'EXACT_CONDITIONAL_NORMAL_NIL_PUNIT_EXCLUSION_ON_DECLARED_DENOMINATOR_OPEN','component':component,'conditional_threeL_required':True,'Q2_rref_positive_transform':[[encode(c)for c in row]for row in T],'positive_cubic_indices':[list(pairs[j])for j in cols],'small_positive_source_columns':sc,'small_source_rank':int(rank),'small_selected_rows':sr,'all6_positive_target_weights_for_unscaled_sources':[[encode(c)for c in row]for row in raw_weights],'primitive_source_scales':[encode(s)for q,s in ps],'primitive_target_scales':[encode(s)for q,s in pt],'all90_final_coefficient_checks_zero':True,'scalar_denominator_support':list(map(str,D.coeffs())),'scalar_denominator_degree':D.degree(),'scalar_products':Scalar.products,'scalar_max_degree':Scalar.maxdegree,'scalar_max_bits':Scalar.maxbits,'seconds':time.monotonic()-start};(ROOT/f'work/first_I_diagonal_{component}_normal_nil_positive_exclusion.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],component,'seconds',time.monotonic()-start,'degree',Scalar.maxdegree,'polesdegree',D.degree(),flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'L')
