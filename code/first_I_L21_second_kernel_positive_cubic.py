#!/usr/bin/env python3
"""Replace the identically zero old Q10 normalization on the L21 graph.

Primitive polynomial kernel columns,actual15 Q restrictions,and the raw
P restriction give a9x9 integer-polynomial Cramer solve. Every10 cubic
rows are multiplied back. Native120seconds/2GiB;whole600seconds.
"""
import hashlib,itertools,json,math,os,resource,signal,subprocess,time
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_cyclotomic_closed_point_lift import pivots
from first_I_tau24_A0_probe import ep,Z,ONE
from exact_parameter_fraction import RF,PC,ZERO

A=fmpz_poly([-1,6,-1]);B=fmpz_poly([0,1]);X=B


def build():
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');literal=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')['records'][1]
    vc=fmpq_mpoly_ctx.get(('v0','v1','v2','k','tau'));linear=[]
    for text in literal['kernel_images']:
        q=fmpq_mpoly(text,vc);assert all(sum(e[:3])==1 for e in q.to_dict());linear.append(q)
    frame=[[Z]*3 for i in range(8)];column_scales=[]
    for j in range(3):
        terms=[(i,e,c)for i,q in enumerate(linear)for e,c in q.to_dict().items()if e[j]];D=max((int(e[4])for i,e,c in terms),default=0);C=math.lcm(*(int(c.denominator)for i,e,c in terms))
        column=[Z]*8
        for i,e,c in terms:column[i]+=int(c*C)*X**int(e[3])*A**int(e[4])*B**(D-int(e[4]))
        g=Z
        for p in column:g=g.gcd(p)
        assert g
        for i,p in enumerate(column):frame[i][j]=p//g
        column_scales.append({'B_power':D,'integer_clear':C,'removed_content':list(map(int,g.coeffs()))})
    def add(a,b):
        out=dict(a)
        for m,c in b.items():
            v=out.get(m,Z)+c
            if v:out[m]=v
            else:out.pop(m,None)
        return out
    def mul(a,b):
        out={}
        for m,c in a.items():
            for n,d in b.items():
                e=tuple(x+y for x,y in zip(m,n));out[e]=out.get(e,Z)+c*d
        return {m:c for m,c in out.items()if c}
    images=[{tuple(int(a==j)for a in range(3)):frame[i][j]for j in range(3)if frame[i][j]}for i in range(8)];names=('m0','m1')+tuple('s'+str(i)for i in range(6));wc=fmpq_mpoly_ctx.get(names+('k','tau'));powercache={}
    def restrict(text):
        q=fmpq_mpoly(text,wc);D=max((int(e[-1])for e in q.to_dict()),default=0);C=math.lcm(*(int(c.denominator)for c in q.coeffs()))if q else 1;out={}
        for e,c in q.to_dict().items():
            co=int(c*C)*X**int(e[-2])*A**int(e[-1])*B**(D-int(e[-1]));term={(0,0,0):co}
            for i,a in enumerate(e[:8]):
                if a:
                    key=i,int(a)
                    if key not in powercache:
                        pp={(0,0,0):ONE}
                        for j in range(int(a)):pp=mul(pp,images[i])
                        powercache[key]=pp
                    term=mul(term,powercache[key])
            out=add(out,term)
        return out,{'B_power':D,'integer_clear':C}
    Q=[];Qscales=[]
    for text in geom['adapted_quadrics']:
        q,scale=restrict(text);g=Z
        for c in q.values():g=g.gcd(c)
        Q.append({m:c//g for m,c in q.items()}if g else{});Qscales.append(dict(scale,content=list(map(int,g.coeffs()))))
    P,Pscale=restrict(geom['adapted_P']);assert P
    # Exact necessity of the displayed primitive frame for the second root.
    qc=fmpq_mpoly_ctx.get(('k','tau'));ec=fmpq_mpoly_ctx.get(('k','tau','u'))
    def rf(text):
        q=fmpq_mpoly(text,qc);D=max((int(b)for a,b in q.to_dict()),default=0);C=math.lcm(*(int(c.denominator)for c in q.coeffs()))if q else 1
        n=sum((int(c*C)*X**int(a)*A**int(b)*B**(D-int(b))for(a,b),c in q.to_dict().items()),Z);return RF(ep(n),ep(C*B**D))
    root=fmpq_mpoly('(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1',ec)
    f=[rf(str(qc.from_dict({e[:2]:c for e,c in root.to_dict().items()if e[2]==i})))for i in[0,1]]
    for row in geom['matrix_E6x8']:
        er=[]
        for text in row:
            p=fmpq_mpoly(text,ec);co=[rf(str(qc.from_dict({e[:2]:c for e,c in p.to_dict().items()if e[2]==i})))for i in[0,1]];er.append(f[1]*co[0]-f[0]*co[1])
        for j in range(3):assert not sum((c*RF(ep(frame[i][j]))for i,c in enumerate(er)),ZERO),'actual second-root polynomial kernel'
    return geom,frame,column_scales,Q,Qscales,P,Pscale


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_L21_second_kernel_positive_cubic';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat stopped/completed L21 positive solve'
    def expired(a,b):raise TimeoutError('600-second L21 positive-cubic stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    geom,frame,colscales,Q,qscales,P,pscale=build();mons=[tuple(ix.count(j)for j in range(3))for ix in itertools.combinations_with_replacement(range(3),3)];columns=[];labels=[]
    for i,q in enumerate(Q):
        if not q:continue
        for j in range(3):columns.append({tuple(a+int(h==j)for h,a in enumerate(m)):c for m,c in q.items()});labels.append([i,j])
    found=None
    for prime in[1009,1013,1019]:
        for k in range(4,36):
            if not int(B(k))%prime:continue
            if any(r['content']and not int(fmpz_poly(r['content'])(k))%prime for r in qscales):continue
            NF=nmod_mat([[int(c(k))%prime for c in row]for row in frame],prime)
            if NF.rank()!=3:continue
            M=nmod_mat([[int(q.get(m,Z)(k))%prime for q in columns]for m in mons],prime);selected=pivots(M)
            if len(selected)!=9:continue
            rows=pivots(nmod_mat([[M[i,j]for i in range(10)]for j in selected],prime));assert len(rows)==9
            found={'prime':prime,'k':k,'tau':int(A(k))*pow(int(B(k)),-1,prime)%prime,'rows':rows,'columns':selected,'kernel_minor_rows':pivots(NF.transpose())};break
        if found:break
    assert found,'bounded9-minor selection failed'
    matrix=[[columns[j].get(mons[i],Z)for j in found['columns']]for i in found['rows']];rhs=[P.get(mons[i],Z)for i in found['rows']]
    assert max((f.degree()for row in matrix for f in row),default=0)<=1024 and max((abs(int(c)).bit_length()for row in matrix for f in row for c in f.coeffs()),default=0)<=40000
    env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');exe=scratch/'solve'
    subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/univariate_polynomial_solve.cpp'),lib,'-lgmp','-o',str(exe)],env=env,check=True,timeout=30)
    def line(f):return str(len(f.coeffs()))+' '+' '.join(map(str,f.coeffs()))+'\n'
    path=scratch/'input.txt';dest=scratch/'output.txt';path.write_text('9\n'+''.join(line(f)for row in matrix for f in row)+''.join(map(line,rhs)))
    print('L21_SECOND_CUBIC_NATIVE_BEGIN','source_quadrics',sum(bool(q)for q in Q),'input_maxdegree',max(f.degree()for row in matrix for f in row),'seconds',time.monotonic()-start,flush=True)
    def memory():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    try:p=subprocess.run([str(exe),str(path),str(dest)],env=env,capture_output=True,text=True,timeout=min(120,600-(time.monotonic()-start)),preexec_fn=memory)
    except subprocess.TimeoutExpired:
        (scratch/'report.json').write_text(json.dumps({'status':'BOUNDED_L21_SECOND_CUBIC_120_SECOND_STOP','point':found,'seconds':time.monotonic()-start},indent=2)+'\n');raise
    assert p.returncode==0,p.stderr;lines=dest.read_text().splitlines();assert lines[0]=='1'and len(lines)==11
    def read(s):a=list(map(int,s.split()));assert a[0]==len(a)-1;return fmpz_poly(a[1:])
    D=read(lines[1]);Y=list(map(read,lines[2:]));assert D
    g=D
    for q in Y:g=g.gcd(q)
    D//=g;Y=[q//g for q in Y]
    for m in mons:assert D*P.get(m,Z)==sum((y*columns[j].get(m,Z)for y,j in zip(Y,found['columns'])),Z),'all10 original cubic integer coefficient identities'
    def encode(q):return [[list(m),list(map(int,c.coeffs()))]for m,c in sorted(q.items())]
    pins=['code/first_I_L21_second_kernel_positive_cubic.py','code/univariate_polynomial_solve.cpp','research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz','research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz']
    report={'status':'EXACT_L21_SECOND_KERNEL_P_POSITIVE_CUBIC_ALL10_INTEGER_ROWS','kernel_columns':[[list(map(int,c.coeffs()))for c in row]for row in frame],'kernel_column_scalings':colscales,
        'quadric_scalings':qscales,'primitive_quadrics':[encode(q)for q in Q],'raw_target_P':encode(P),'target_scaling':pscale,
        'point_minor_selection':found,'selected_positive_source_labels':[labels[j]for j in found['columns']],
        'identity_denominator':list(map(int,D.coeffs())),'positive_integer_weights':[list(map(int,y.coeffs()))for y in Y],
        'all10_cubic_integer_rows_exact':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'seconds':time.monotonic()-start,
        'limits':['Generic positive membership in the actual second-root kernel;its finite denominator/frame/content poles still need closed proof.','No old Q10 normalization is inverted;zero restricted sources are explicitly retained as zero.']}
    signal.alarm(0);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'Ddegree',D.degree(),'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
