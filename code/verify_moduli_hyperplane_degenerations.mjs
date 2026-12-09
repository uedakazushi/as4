// Run: node code/verify_moduli_hyperplane_degenerations.mjs
// All-coefficient identities in Gaussian-integer Laurent rings.
// Additional PH/QH identities use r^4=-1 and 2*L^2=-(r+r^3).
// No sampling, external packages, or floating-point coefficients.
function verify(){
const vars=["u","r","a","m","d","l","h","L"],N=vars.length,key=e=>e.join(",");
const P=(v=0)=>new Map(v?[[key(Array(N).fill(0)),[BigInt(v),0n]]]:[]);
const I=new Map([[key(Array(N).fill(0)),[0n,1n]]]);
const mono=(o={},a=1n,b=0n)=>new Map([[key(vars.map(v=>o[v]||0)),[a,b]]]);
const add=(...ps)=>{const r=new Map();for(const p of ps)for(const[k,[a,b]]of p){const c=r.get(k)||[0n,0n],v=[c[0]+a,c[1]+b];if(v[0]||v[1])r.set(k,v);else r.delete(k);}return r;};
const neg=p=>new Map([...p].map(([k,[a,b]])=>[k,[-a,-b]])),sub=(a,b)=>add(a,neg(b));
const mul=(...ps)=>ps.reduce((a,b)=>{const r=new Map();for(const[ka,[ar,ai]]of a)for(const[kb,[br,bi]]of b){const ea=ka.split(",").map(Number),eb=kb.split(",").map(Number),k=key(ea.map((v,j)=>v+eb[j])),v=[ar*br-ai*bi,ar*bi+ai*br],old=r.get(k)||[0n,0n],n=[old[0]+v[0],old[1]+v[1]];if(n[0]||n[1])r.set(k,n);else r.delete(k);}return r;},P(1));
// L^2=-u^(rule[0]) r^(rule[1]).
const norm=(p,rule)=>{let ans=P();for(const[k,c]of p){const e=k.split(",").map(Number),n=Math.floor(e[7]/2);e[7]-=2*n;e[0]+=rule[0]*n;e[1]+=rule[1]*n;const s=n%2?-1n:1n;ans=add(ans,new Map([[key(e),[s*c[0],s*c[1]]]]));}return ans;};
const word=w=>new Map([[w,P(1)]]);
const vsum=(...ps)=>{const r=new Map();for(const p of ps)for(const[k,v]of p){const n=add(r.get(k)||P(),v);if(n.size)r.set(k,n);else r.delete(k);}return r;};
const vscale=(c,v)=>new Map([...v].map(([k,p])=>[k,mul(c,p)])),vneg=v=>vscale(P(-1),v);
const vmul=(a,b)=>{let r=new Map();for(const[wa,ca]of a)for(const[wb,cb]of b)r=vsum(r,new Map([[wa+wb,mul(ca,cb)]]));return r;};
const anti=(a,b)=>vsum(vmul(a,b),vmul(b,a)),comm=(a,b)=>vsum(vmul(a,b),vneg(vmul(b,a))),square=x=>vmul(x,x);
const X=word("x"),Y=word("y"),Z=word("z"),T=word("t"),e=square(X),f=square(Y),S=anti(X,Y),J=comm(X,Y),Q=vsum(e,f);
const u=mono({u:1}),ui=mono({u:-1}),ui2=mono({u:-2}),ui3=mono({u:-3}),r=mono({r:1}),ri=mono({r:-1}),ri2=mono({r:-2});
const a=mono({a:1}),m=mono({m:1}),d=mono({d:1}),l=mono({l:1}),h=mono({h:1}),Li=mono({L:-1}),L2=mono({L:2});
const checks=[];
function check(label,left,right,rule){for(const[w,p]of vsum(left,vneg(right)))if(norm(p,rule).size)throw Error(label+": "+w);checks.push(label);}
function qmove(kind){
const x=X,y=vscale(neg(ui),vsum(X,vscale(I,Y))),z=Z,t=vscale(Li,T),A=add(a,mul(P(2),m,ui2)),M=mul(I,m,ui2),h0=neg(mul(I,h));
const q0=vsum(anti(x,y),vscale(u,square(y))),ox=vsum(vmul(t,x),vscale(h,vmul(vsum(x,vscale(u,y)),t))),oy=vsum(vmul(t,y),vscale(neg(h),vmul(y,t)));
const tx=vsum(vmul(T,X),vscale(h0,vmul(Y,T))),ty=vsum(vmul(T,Y),vscale(neg(h0),vmul(X,T))),rule=[-1,0],pre="qmove "+kind+" ";
check(pre+"q",q0,vscale(neg(ui),Q),rule);check(pre+"tx",ox,vscale(Li,tx),rule);check(pre+"ty",oy,vscale(neg(mul(ui,Li)),vsum(tx,vscale(I,ty))),rule);
if(kind==="QH3"){
const r4=vsum(square(z),square(x)),r5=vsum(anti(x,z),vscale(a,square(x)),vscale(m,square(y))),r6=vsum(square(t),vscale(d,square(x)),vscale(l,square(y)),vscale(m,anti(y,z)));
const t4=vsum(square(Z),e),t5=vsum(anti(X,Z),vscale(A,e),vscale(M,S)),D=neg(mul(ui,add(d,mul(P(2),l,ui2),mul(m,ui,A)))),F=neg(mul(ui,add(mul(I,l,ui2),mul(m,ui,M)))),t6=vsum(square(T),vscale(D,e),vscale(F,S),vscale(M,anti(Y,Z)));
check(pre+"r4",r4,t4,rule);check(pre+"r5",r5,vsum(t5,vscale(neg(mul(m,ui2)),Q)),rule);check(pre+"r6",vscale(L2,r6),vsum(t6,vscale(mul(l,ui3),Q),vscale(mul(m,ui2),t5)),rule);
}else{
const plus=kind==="CH+sym",r4=plus?comm(x,z):anti(x,z),t4=plus?comm(X,Z):anti(X,Z),r5=vsum(square(z),vscale(a,square(x)),vscale(m,square(y)));
const r6=vsum(square(t),plus?vscale(d,comm(x,y)):vsum(vscale(d,square(x)),vscale(l,square(y))),vscale(m,plus?comm(y,z):anti(y,z)));
const t5=vsum(square(Z),vscale(A,e),vscale(M,S)),D=plus?mul(I,d,ui2):neg(add(mul(d,ui),mul(P(2),l,ui3))),F=neg(mul(I,l,ui3));
const t6=vsum(square(T),plus?vscale(D,J):vsum(vscale(D,e),vscale(F,S)),vscale(M,plus?comm(Y,Z):anti(Y,Z)));
check(pre+"r4",r4,t4,rule);check(pre+"r5",r5,vsum(t5,vscale(neg(mul(m,ui2)),Q)),rule);check(pre+"r6",vscale(L2,r6),vsum(t6,vscale(mul(m,ui2),t4),...(plus?[]:[vscale(mul(l,ui3),Q)])),rule);
}}
for(const k of ["QH3","CH+sym","CH-sym"])qmove(k);
function cubicmove(kind){
const x=X,y=Y,z=vsum(vscale(r,Z),vscale(neg(ui),X)),t=vscale(Li,T),asym=kind==="CH-alt",cn=kind==="CN-",q=cn?Q:asym?J:S,B=cn?S:f,av=add(mul(r,r),ui2),A=neg(mul(P(2),ui,ri)),M=neg(mul(m,u,ri)),rule=[1,-2];
const r4=vsum(square(z),vscale(av,e),vscale(m,B)),r5=vsum(anti(x,z),vscale(neg(mul(m,u)),B)),D=cn?vsum(vscale(d,e),vscale(l,S)):asym?new Map():vsum(vscale(d,e),vscale(l,f)),r6=vsum(square(t),D,vscale(m,asym?comm(y,z):anti(y,z)));
const t4=vsum(square(Z),e),t5=vsum(anti(X,Z),vscale(A,e),vscale(M,B)),Td=cn?vsum(vscale(d,e),vscale(sub(l,mul(m,ui)),S)):D,t6=vsum(square(T),vscale(neg(mul(u,ri2)),Td),vscale(M,asym?comm(Y,Z):anti(Y,Z))),pre="cubicmove "+kind+" ";
check(pre+"r4+r5/u",vsum(r4,vscale(ui,r5)),vscale(mul(r,r),t4),rule);check(pre+"r5",r5,vscale(r,t5),rule);check(pre+"r6",vscale(L2,r6),cn?t6:vsum(t6,vscale(mul(P(asym?-1:1),m,ri2),q)),rule);
const oddH=cn?[vscale(neg(h),Y),vscale(h,X)]:asym?[vscale(h,X),vscale(h,Y)]:[vscale(neg(h),X),vscale(h,Y)];
for(let j=0;j<2;j++){const w=j?Y:X,rx=vsum(vmul(t,w),vneg(vmul(oddH[j],t))),rt=vsum(vmul(T,w),vneg(vmul(oddH[j],T)));check(pre+"odd"+j,rx,vscale(Li,rt),rule);}check(pre+"q",q,q,rule);
}
for(const k of ["CN-","CH-sym","CH-alt"])cubicmove(k);

const old_count=checks.length;if(old_count!==36)throw Error("old boundary identities");
function normR(p){
 let ans=P();for(const[k,v]of p){const e=k.split(",").map(Number),n=Math.floor(e[1]/4);e[1]-=4*n;const s=n%2?-1n:1n;ans=add(ans,new Map([[key(e),[s*v[0],s*v[1]]]]));}return ans;
}
function normQ(p){
 let ans=P();for(const[k,v]of p){
  const e=k.split(",").map(Number);
  if(e[7]===2){if(v[0]%2n||v[1]%2n)throw Error("clear square-root denominator");e[7]=0;const term=new Map([[key(e),[v[0]/2n,v[1]/2n]]]);ans=add(ans,mul(term,neg(add(r,mono({r:3})))));}
  else if(e[7]<2)ans=add(ans,new Map([[key(e),v]]));else throw Error("unexpected square-root power");
 }return normR(ans);
}
function exact(label,left,right,reducer=p=>p){for(const[w,p]of vsum(left,vneg(right)))if(reducer(p).size)throw Error(label+": "+w);checks.push(label);}
const c=u,ci=ui,c2=mono({u:2}),c3=mono({u:3}),b=r,bi=mono({r:-1}),b2=mono({r:2});
{
 const aa=vscale(I,T),bb=X,cc=vscale(mul(I,c),Z),dd=Y;
 const R1=vsum(square(T),anti(X,Y)),R2=vsum(square(Y),anti(X,Z),vscale(c,anti(T,Z))),R3=vsum(square(X),square(Z));
 exact("PH Klein symmetric 0",vsum(vneg(square(aa)),anti(bb,dd)),R1);
 exact("PH Klein symmetric 1",vsum(vneg(anti(aa,cc)),vscale(neg(mul(I,ci)),anti(bb,cc)),square(dd)),R2);
 exact("PH Klein symmetric 2",vsum(square(bb),vscale(neg(mul(ci,ci)),square(cc))),R3);
 exact("PH Klein alternating 0",comm(aa,bb),vscale(I,comm(T,X)));
 exact("PH Klein alternating 1",comm(cc,dd),vscale(mul(I,c),comm(Z,Y)));
 exact("PH Klein alternating 2",vsum(comm(aa,dd),vneg(comm(bb,cc))),vscale(I,vsum(comm(T,Y),vscale(neg(c),comm(X,Z)))));
}
for(const sign of[1,-1]){
 const omega=mul(P(sign),I),sx=T,sy=X,sz=Y,st=Z;
 const pt=[vsum(square(T),comm(X,Y)),vsum(vmul(T,X),vscale(neg(omega),vmul(X,T))),vsum(vmul(T,Y),vscale(omega,vmul(Y,T))),vsum(anti(Z,X),square(Y)),comm(Z,Y),vsum(square(Z),vneg(square(X)))];
 const src=[vsum(square(st),vneg(square(sy))),vsum(anti(st,sy),square(sz)),vsum(comm(sy,sz),square(sx)),comm(sz,st),vsum(vscale(omega,anti(sx,sz)),vneg(comm(sz,sx))),vsum(vscale(omega,anti(sx,sy)),vneg(comm(sx,sy)))];
 const tar=[pt[5],pt[3],pt[0],vneg(pt[4]),vscale(add(omega,P(1)),pt[2]),vscale(sub(omega,P(1)),pt[1])];
 src.forEach((r,j)=>exact("PH nil flag "+sign+" relation "+j,r,tar[j]));
}
{
 const S1=vsum(square(T),anti(X,Y),vscale(neg(mul(I,c)),anti(T,Y)),vscale(neg(c2),square(Y)));
 const S2=vsum(anti(X,Z),vneg(square(Y)),vscale(neg(mul(P(2),I,c)),anti(T,Z)),vscale(neg(mul(P(2),c2)),anti(Y,Z)));
 const S3=vsum(anti(Y,Z),vscale(mul(P(4),c2),square(Z))),S4=vsum(square(Z),vneg(square(X)));
 const K1=vsum(comm(T,X),vscale(mul(I,c),comm(X,Y)),vscale(neg(c2),comm(T,Z)),vscale(neg(mul(I,c3)),comm(Y,Z)));
 const K2=vsum(comm(T,Y),vscale(neg(mul(P(2),I,c)),comm(X,Z)));
 const Ab=vsum(T,vscale(neg(mul(I,c)),Y),vscale(neg(mul(P(2),I,b,c)),Z)),Bb=vsum(X,vscale(neg(b),Y),vscale(neg(b2),Z));
 const Qb=vsum(square(Ab),vscale(neg(bi),square(Bb)));
 exact("PH secant quartic-root expansion",Qb,vsum(S1,vscale(b,S2),vscale(neg(b2),S3),vscale(bi,S4)),normR);
 const N1=vsum(vscale(mul(P(2),c),X),vscale(mul(I,b),T),vscale(neg(mul(b,c)),Y));
 exact("PH secant common frame",vscale(mul(P(2),c),Bb),vsum(N1,vscale(neg(mul(I,b)),Ab)));
 exact("PH secant binary matrix",vscale(mul(P(4),c2),Qb),vsum(vscale(neg(bi),square(N1)),vscale(I,anti(N1,Ab)),vscale(add(mul(P(4),c2),b),square(Ab))));
 const Ac=vsum(T,vscale(neg(mul(I,c)),Y),vscale(neg(mul(P(2),I,c2)),Z)),Am=vsum(T,vscale(neg(mul(I,c)),Y),vscale(mul(P(2),I,c2),Z));
 const Bc=vsum(X,vscale(neg(c),Y),vscale(neg(c2),Z)),Bm=vsum(X,vscale(c,Y),vscale(neg(c2),Z));
 const wc=comm(Ac,Bc),wm=comm(Am,Bm);
 exact("PH secant two-plane sum",vscale(P(2),K1),vsum(wc,wm));
 exact("PH secant two-plane difference",vscale(mul(P(2),c),K2),vsum(wm,vneg(wc)));
}
{
 const eta=r,ei=mono({r:-1}),s=b2,be=mono({L:1}),lambda=d;
 const rr=[vsum(vmul(X,Y),vscale(neg(s),vmul(Y,X))),vsum(vmul(T,X),vscale(neg(ei),vmul(X,T))),vsum(vmul(T,Y),vscale(neg(eta),vmul(Y,T))),vsum(square(Z),vneg(square(X))),vsum(comm(X,Z),vscale(neg(s),square(Y))),vsum(square(T),vscale(eta,vmul(Y,Z)),vscale(ei,vmul(Z,Y)),vscale(lambda,vmul(Y,X)))];
 const xx=Y,yy=vscale(be,T),pp=vscale(s,Z),qq=X,p0=mul(s,eta,lambda);
 const ss=[vsum(vmul(qq,xx),vscale(neg(s),vmul(xx,qq))),vsum(vmul(qq,yy),vscale(neg(eta),vmul(yy,qq))),vsum(vmul(yy,xx),vscale(neg(eta),vmul(xx,yy))),vsum(comm(pp,qq),vneg(square(xx))),vsum(square(pp),square(qq)),vsum(vmul(pp,xx),vscale(s,vmul(xx,pp)),vscale(neg(add(P(1),s)),square(yy)),vscale(p0,vmul(xx,qq)))];
 const tt=[rr[0],vscale(neg(mul(be,eta)),rr[1]),vscale(be,rr[2]),vscale(neg(s),rr[4]),vneg(rr[3]),vscale(mul(s,eta),rr[5])];
 ss.forEach((x,j)=>exact("QH3 nil three relation "+j,vscale(P(2),x),vscale(P(2),tt[j]),normQ));
}

{
 function determinant(A){if(A.length===1)return A[0][0];return add(...A[0].map((x,j)=>mul(P(j%2?-1:1),x,determinant(A.slice(1).map(row=>row.filter((_,k)=>k!==j))))));}
 const U0=vsum(vscale(P(2),X),vscale(I,T),vscale(neg(c),Y)),V0=vsum(vscale(P(2),X),vscale(neg(I),T),vscale(c,Y));
 const U1=vsum(T,vscale(neg(mul(I,c)),Y),vscale(neg(mul(P(2),I,c2)),Z)),V1=vsum(T,vscale(neg(mul(I,c)),Y),vscale(mul(P(2),I,c2),Z));
 const N1=vsum(vscale(mul(P(2),c),X),vscale(mul(I,b),T),vscale(neg(mul(b,c)),Y)),Ab=vsum(T,vscale(neg(mul(I,c)),Y),vscale(neg(mul(P(2),I,b,c)),Z));
 exact("PH secant graph first",vscale(P(2),N1),vsum(vscale(add(c,b),U0),vscale(sub(c,b),V0)));
 exact("PH secant graph second",vscale(mul(P(2),c),Ab),vsum(vscale(add(c,b),U1),vscale(sub(c,b),V1)));
 const frame=["x","y","z","t"].map(w=>[U0,U1,V0,V1].map(v=>v.get(w)||P()));
 exact("PH secant frame determinant",vscale(determinant(frame),word("q")),vscale(mul(P(32),I,c3),word("q")));
 const G=[[neg(mul(P(4),c2,bi)),mul(P(2),I,c)],[mul(P(2),I,c),add(mul(P(4),c2),b)]];
 exact("PH secant binary determinant",vscale(determinant(G),word("q")),vscale(neg(mul(P(16),mono({u:4}),bi)),word("q")));
 const bs=[r,a,m],is=[mono({r:-1}),mono({a:-1}),mono({m:-1})],GG=bs.map((z,j)=>[neg(mul(P(4),c2,is[j])),mul(P(2),I,c),add(mul(P(4),c2),z)]);
 const vd=mul(sub(bs[1],bs[0]),sub(bs[2],bs[0]),sub(bs[2],bs[1]));
 exact("PH secant binary Vandermonde",vscale(determinant(GG),word("q")),vscale(neg(mul(P(8),I,c3,vd,...is)),word("q")));
}

if(checks.length!==70)throw Error("new identity count");

return {status:"PASS",identities:checks.length,labels:checks};
}
console.log(JSON.stringify(verify(),null,2));
