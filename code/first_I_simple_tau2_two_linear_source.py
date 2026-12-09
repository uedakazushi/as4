#!/usr/bin/env python3
"""Use the PROVED two linears before constructing a smaller degree4 space.

Ten homogeneous coordinates;825 original Q multiples and495 original Pf,
715 original monomial rows. No L1 or projective-coordinate nonzero assumed.
"""
import hashlib,itertools,json,math,os,resource,signal,struct,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_simple_xy_one_source import source_data


def generate(work):
    sources,targets,spec=source_data(work)
    oldmons=[tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)]
    old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)));small=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(10)))
    U=small.gens();zero=small.constant(0);images=[zero]*12;free=[0,1,2,3,4,5,6,8,9,11]
    for k,u in zip(free,U):images[k]=u
    images[7]=-images[1]+images[11]+images[3]/2+3*images[4]/2+images[5]-images[6]-2*images[8]+images[9]
    images[10]=-images[3]+images[4]-2*images[5]+6*images[6]+4*images[8]-2*images[9]
    def polynomial(col,remove=False):
        terms={}
        for j,p in col.items():
            c=int(p(2))
            if not c:continue
            m=list(oldmons[j])
            if remove:m[0]-=2;assert min(m)>=0
            terms[tuple(m)]=c
        return old.from_dict(terms).compose(*images)
    Q=[polynomial(sources[78*j],True)for j in range(15)]
    S=[q*U[i]*U[j]for q in Q for i in range(10)for j in range(i,10)]+[polynomial(q)for q in sources[1170:]]
    T=polynomial(targets[1]);assert T and not polynomial(targets[0])and not polynomial(targets[2]);assert len(S)==1320
    mons=[tuple(w.count(i)for i in range(10))for w in itertools.combinations_with_replacement(range(10),4)];where={m:j for j,m in enumerate(mons)};assert len(mons)==715
    cols=[];scales=[]
    for q in S+[T]:
        if not q:cols.append({});scales.append([1,1]);continue
        den=math.lcm(*(int(c.denominator)for c in q.coeffs()));content=math.gcd(*(int(c*den)for c in q.coeffs()));assert content
        cols.append({where[m]:int(c*den)//content for m,c in q.to_dict().items()});scales.append([den,content])
    data=work/'original.bin'
    with data.open('wb')as fp:
        fp.write(struct.pack('<IIII',0x4153344B,0,1320,1))
        for key,col in enumerate(cols):
            fp.write(struct.pack('<II',key,len(col)))
            for j,c in sorted(col.items()):
                word=sum(e<<(4*i)for i,e in enumerate(mons[j]));v=str(c).encode();fp.write(struct.pack('<QIII',word,1,0,len(v)));fp.write(v)
    description={'status':'EXACT_ORIGINAL_DEGREE4_SOURCE_AFTER_TWO_PROVED_LINEARS','source_count':1320,'monomial_rows':715,
        'original_basis_free_coordinates':free,'original_images':[str(q)for q in images],
        'only_original_L0_L2_imposed':True,'original_L1_not_imposed':True,'all_column_nonzero_rational_scales':scales,
        'input_sha256':hashlib.sha256(data.read_bytes()).hexdigest(),'parent_fresh_source_sha256':spec['fresh_source_sha256']}
    (work/'two_linear_input.json').write_text(json.dumps(description,indent=2)+'\n')
    return cols,description


def run():
    begin=time.monotonic();work=ROOT/'work/first_I_simple_tau2_two_linear';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    cols,spec=generate(work);env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';env['LD_LIBRARY_PATH']=str(__import__('pathlib').Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','')
    binary=work/'native';subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/native_univariate_QQ_sparse.cpp'),lib,'-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(130)
    try:
        with(work/'native.out').open('w')as out:r=subprocess.run([str(binary),str(work/'original.bin'),str(work/'exact'),'120','--discover'],env=env,stdout=out,stderr=subprocess.STDOUT,preexec_fn=limits,timeout=130)
        assert r.returncode==0;report=json.loads((work/'exact_report.json').read_text())
    except BaseException as error:report={'status':'BOUNDED_TWO_LINEAR_SOURCE_STOP_NO_L1_PROOF','error':repr(error)}
    report.update(seconds_total=time.monotonic()-begin,limits=['Native discovery only until original positive weights and independent715-row replay.','No closed candidate count or AS sufficiency inferred.']);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',report['seconds_total'],flush=True)
    return report


if __name__=='__main__':run()
