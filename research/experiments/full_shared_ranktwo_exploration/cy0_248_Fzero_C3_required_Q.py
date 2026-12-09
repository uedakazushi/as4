import sys,pickle,sympy as s
sys.path.insert(0,'code');from cy_four_simple_rank_two_exact import FractionField,multiply,transpose,strip_known_units
from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,theta,aa,w,NT,LT,es0,units0=pickle.load(open('work/cy0_248_Fzero_invertible_identity.pkl','rb'));lam,x,g,*_=D;values,units,esold=pickle.load(open('work/cy0_248_Fzero_C3_finish.pkl','rb'));K=FractionField([lam,g]);ld={'lam':lam,'g':g};vm={lam:K.from_sympy(lam),g:K.from_sympy(g),**{k:K.from_sympy(v) for k,v in values.items()}}
from functools import lru_cache
@lru_cache(None)
def ev(ex):
 if ex in vm:return vm[ex]
 if ex.is_Rational:return K(int(ex.p))/K(int(ex.q))
 if ex.is_Add:return sum((ev(e) for e in ex.args),K.zero)
 if ex.is_Mul:
  out=K.one
  for e in ex.args:out=out*ev(e)
  return out
 if ex.is_Pow and ex.exp.is_Integer:
  n=int(ex.exp);a=ev(ex.base);out=K.one
  for _ in range(abs(n)):out=out*a
  return out if n>=0 else K.one/out
 raise ValueError(ex)
la=vm[lam];gg=vm[g];av=vm[aa];tv=vm[theta];pp=tv*(2*la+1-tv)/(la*la+tv);qq=la*((la+2)*tv-la)/(tv*(la*la+tv));dd=pp*qq-1;kk=[1-qq,1-pp,dd];mm=[[pp,K.one,K.one],[K.one,qq,K.one],[K.one,K.one,(pp+qq-2)/dd]];nn=[[ev(NT[i,j]) for j in range(3)] for i in range(3)];ll=[[ev(LT[i,j]) for j in range(3)] for i in range(3)];hi=[[K.zero,K.zero,K(-2)/(la+1)],[K.zero,K(2)/la,K.zero],[K(2),K.zero,K.zero]];tar=[[K.zero,K.zero,gg],[K.zero,(la+1)/8-gg,K.zero],[gg-la/8,K.zero,K.zero]];ti=[[K.zero,K.zero,K.one/(gg-la/8)],[K.zero,K.one/((la+1)/8-gg),K.zero],[K.one/gg,K.zero,K.zero]];prod=multiply(multiply(transpose(nn),hi,K),ll,K);bb=[[tar[i][j]-prod[i][j]/av for j in range(3)] for i in range(3)];rr=multiply(bb,ti,K);trr=sum((rr[i][i] for i in range(3)),K.zero)/2;vv=[[rr[i][j]-(trr if i==j else K.zero) for j in range(3)] for i in range(3)];assert all(vv[i][j]*kk[2]==vv[i][2]*kk[j] for i in range(3) for j in range(2));vec=multiply(ti,[[vv[i][2]/dd] for i in range(3)],K);b=[vec[i][0] for i in range(3)];sk=[[K.zero,-b[2],b[1]],[b[2],K.zero,-b[0]],[-b[1],b[0],K.zero]];ht=-(4*av+1)*(la*la+tv)/(8*(la+1)*(la-tv));detT=gg*(8*gg-la)*(8*gg-la-1)/64;qreq=multiply(multiply(nn,transpose(ti),K),sk,K);qreq=[[a*detT/ht for a in row] for row in qreq]
cr=multiply(multiply(mm,transpose(hi),K),qreq,K);assert all(cr[i][j]+prod[i][j]/av==tar[i][j] for i in range(3) for j in range(3));lo=multiply(multiply(transpose(ll),transpose(hi),K),qreq,K);assert all(not(lo[i][j]+lo[j][i]) for i in range(3) for j in range(3));print('REQUIRED_Q_FULL_D_PASS',flush=True)
es=[]
for e in [qreq[0][1]-qreq[1][0],qreq[0][2]+qreq[2][0],qreq[1][2]-qreq[2][1]]:
 f=core(s.sympify(str(e.n),locals=ld),units);es.append(f);print('CY_SHAPE',s.factor(f),flush=True)
pickle.dump((units,es,[[str(v) for v in row] for row in qreq]),open('work/cy0_248_Fzero_C3_required_Q.pkl','wb'));GG=s.groebner(es,g,lam,order='grevlex');print('CY_RAW_GB',list(GG),flush=True);pickle.dump(list(GG),open('work/cy0_248_Fzero_C3_required_Q_gb.pkl','wb'))
