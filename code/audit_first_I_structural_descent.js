"use strict";
// Independent integer polynomial checks; no repository mathematics helper is imported.
function verifyPfaffianResolution() {
  const n=10, pairs=[], idx=new Map();
  for(let i=0;i<5;i++) for(let j=i+1;j<5;j++){idx.set(i+","+j,pairs.length);pairs.push([i,j]);}
  const zero=()=>new Map(), one=()=>new Map([[Array(n).fill(0).join(","),1n]]);
  const add=(a,b,sign=1n)=>{const c=new Map(a);for(const [k,v]of b){const w=(c.get(k)||0n)+sign*v;if(w)c.set(k,w);else c.delete(k);}return c;};
  const neg=a=>new Map([...a].map(([k,v])=>[k,-v]));
  const mul=(a,b)=>{let c=zero();for(const [ka,va]of a)for(const[kb,vb]of b){const ea=ka.split(",").map(Number),eb=kb.split(",").map(Number),k=ea.map((v,i)=>v+eb[i]).join(",");const w=(c.get(k)||0n)+va*vb;if(w)c.set(k,w);else c.delete(k);}return c;};
  const eq=(a,b)=>add(a,b,-1n).size===0;
  const variable=i=>{const e=Array(n).fill(0);e[i]=1;return new Map([[e.join(","),1n]]);};
  const T=Array.from({length:5},()=>Array.from({length:5},zero));
  pairs.forEach(([i,j],k)=>{T[i][j]=variable(k);T[j][i]=neg(T[i][j]);});
  const pf=Array.from({length:5},(_,i)=>{const [a,b,c,d]=[0,1,2,3,4].filter(j=>j!==i);let v=add(add(mul(T[a][b],T[c][d]),mul(T[a][c],T[b][d]),-1n),mul(T[a][d],T[b][c]));return i%2?neg(v):v;});
  let chainEntries=0;
  for(let i=0;i<5;i++){let l=zero(),r=zero();for(let j=0;j<5;j++){l=add(l,mul(T[i][j],pf[j]));r=add(r,mul(pf[j],T[j][i]));}if(l.size||r.size)throw Error("Pfaffian complex does not square to zero");chainEntries+=2;}
  const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p])):[[]];
  const det=A=>{let out=zero();for(const p of perms([0,1,2,3])){let v=one(),invs=0;for(let i=0;i<4;i++){v=mul(v,A[i][p[i]]);for(let j=i+1;j<4;j++)if(p[i]>p[j])invs++;}out=add(out,v,invs%2?-1n:1n);}return out;};
  for(let i=0;i<5;i++){const ids=[0,1,2,3,4].filter(j=>j!==i);if(!eq(det(ids.map(a=>ids.map(b=>T[a][b]))),mul(pf[i],pf[i])))throw Error("principal determinant");}
  let betti=new Map([["0,0",1]]);
  for(let k=0;k<3;k++){const next=new Map();for(const[key,value]of betti){const[i,j]=key.split(",").map(Number);for(const[a,b,c]of[[0,0,1],[1,2,5],[2,3,5],[3,5,1]]){const t=(i+a)+","+(j+b);next.set(t,(next.get(t)||0)+value*c);}}betti=next;}
  const rows=Array.from({length:10},(_,i)=>({homological_degree:i,shifts:[...betti].filter(([k])=>+k.split(",")[0]===i).map(([k,b])=>({shift:+k.split(",")[1],multiplicity:b})).sort((a,b)=>a.shift-b.shift)}));
  for(const[k,b]of betti){const[i,j]=k.split(",").map(Number);if(betti.get((9-i)+","+(15-j))!==b)throw Error("duality");}
  const conv=(a,b)=>{const c=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c;};
  const h=conv(conv([1,3,1],[1,3,1]),[1,3,1]);
  let denom=[1];for(let k=0;k<9;k++)denom=conv(denom,[1,-1]);
  const numerator=conv(h,denom),alternating=Array(16).fill(0);
  for(const[k,b]of betti){const[i,j]=k.split(",").map(Number);alternating[j]+=(i%2?-1:1)*b;}
  if(JSON.stringify(numerator)!==JSON.stringify(alternating))throw Error("Hilbert numerator");
  const degree=h.reduce((a,b)=>a+b,0),first=h.reduce((a,b,i)=>a+i*b,0),second=h.reduce((a,b,i)=>a+i*i*b,0);
  const twiceHP=[second-3*first+2*degree,3*degree-2*first,degree];
  if(JSON.stringify(twiceHP)!=="[400,-375,125]")throw Error("Hilbert polynomial");
  const h3=h.slice(0,4).reduce((a,b,j)=>a+b*(5-j)*(4-j)/2,0);
  if(h3!==199)throw Error("degree three");
  return {status:"PASS_INDEPENDENT_GENERIC_PFAFFIAN_COMPLEX_AND_TENSOR_BETTI",
    arithmetic:"exact sparse integer polynomials for complex identities and 4x4 determinants; integer combinatorics for Betti/Hilbert checks",
    chain_entries:chainEntries,principal_determinants:5,betti:rows,h_vector:h,degree,canonical_shift:Math.max(...rows[9].shifts.map(v=>v.shift))-12,twice_Hilbert_polynomial_ascending:twiceHP,degree_three_dimension:h3,
    limitations:["Exactness uses the written height-three and depth proof; d squared zero alone is insufficient.","Application to original Q15 depends on the generic three-Pfaffian-block theorem.","No assertion on discriminant-zero or other exceptional closed fibers, original full Pfaffian necessity, or AS4 classification."]};
}

"use strict";
function cubicCoefficientChecks() {
  function ring(names) {
    const n=names.length, z=()=>new Map(), key=e=>e.join(","), e0=Array(n).fill(0);
    function constant(c){return c?new Map([[key(e0),BigInt(c)]]):z();}
    function add(a,b,s=1n){const c=new Map(a);for(const[k,v]of b){const w=(c.get(k)||0n)+s*v;if(w)c.set(k,w);else c.delete(k);}return c;}
    function mul(a,b){const c=z();for(const[ka,va]of a)for(const[kb,vb]of b){const ea=ka.split(",").map(Number),eb=kb.split(",").map(Number),k=key(ea.map((v,i)=>v+eb[i]));const w=(c.get(k)||0n)+va*vb;if(w)c.set(k,w);else c.delete(k);}return c;}
    function pow(a,k){if(k<0)throw Error("Use Laurent monomial for negative powers");let b=constant(1);while(k){if(k%2)b=mul(b,a);a=mul(a,a);k=Math.floor(k/2);}return b;}
    const scale=(a,k)=>mul(a,constant(k)), eq=(a,b)=>add(a,b,-1n).size===0;
    const mono=(i,k=1)=>{const e=[...e0];e[i]=k;return new Map([[key(e),1n]]);};
    const gens=names.map((_,i)=>mono(i));
    return {z,constant,add,mul,pow,scale,eq,mono,gens};
  }
  function algebra(R,x,y) {
    const {z,constant:c,add,mul,pow,scale}=R;
    const basis=[[c(1),z(),z()],[z(),c(1),z()],[z(),z(),c(1)]];
    const powers=[...basis,[c(1),scale(x,-1),y],[y,add(c(1),mul(x,y),-1n),add(pow(y,2),x,-1n)]];
    function emul(a,b){const v=[z(),z(),z()];for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)v[k]=add(v[k],mul(mul(a[i],b[j]),powers[i+j][k]));return v;}
    const trace=a=>add(add(scale(a[0],3),mul(y,a[1])),mul(add(pow(y,2),scale(x,-2)),a[2]));
    return {basis,emul,trace,lambda:a=>a[2]};
  }
  function determinant3(R,A) {
    const {add,mul}=R;
    return add(add(mul(A[0][0],add(mul(A[1][1],A[2][2]),mul(A[1][2],A[2][1]),-1n)),mul(A[0][1],add(mul(A[1][0],A[2][2]),mul(A[1][2],A[2][0]),-1n)),-1n),mul(A[0][2],add(mul(A[1][0],A[2][1]),mul(A[1][1],A[2][0]),-1n)));
  }
  const R=ring(["x","y","a","b","c"]), {constant:c,add,mul,pow,scale,eq,gens:[x,y,a,b,v]}=R;
  const E=algebra(R,x,y), G=E.basis.map(u=>E.basis.map(w=>E.trace(E.emul(u,w)))), H=E.basis.map(u=>E.basis.map(w=>E.lambda(E.emul(u,w))));
  const delta=add(add(add(add(mul(pow(x,2),pow(y,2)),scale(pow(x,3),-4)),scale(pow(y,3),-4)),scale(mul(x,y),18)),c(-27));
  if(!eq(determinant3(R,H),c(-1)))throw Error("coefficient pairing determinant");
  if(!eq(determinant3(R,G),delta))throw Error("trace discriminant");
  const prime=[x,scale(y,-2),c(3)], p=[a,b,v], hp=E.emul(E.basis[1],p), h2p=E.emul(E.basis[2],p);
  const commonFactorTwice=[c(3),scale(x,-2),y], hfprime=E.emul(E.basis[1],prime); if(commonFactorTwice.some((v,i)=>!eq(v,hfprime[i])))throw Error("congruence factor hfprime");
  for(const w of E.basis)if(!eq(E.trace(w),E.lambda(E.emul(prime,w))))throw Error("trace=fprime lambda");
  if(!eq(E.lambda(p),v)||!eq(add(E.lambda(hp),mul(y,E.lambda(p)),-1n),b)||!eq(add(add(E.lambda(h2p),mul(y,E.lambda(hp)),-1n),mul(x,E.lambda(p))),a))throw Error("coefficient reconstruction");
  const dual=[[x,scale(y,-1),c(1)],[scale(y,-1),c(1),R.z()],[c(1),R.z(),R.z()]];
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(!eq(E.lambda(E.emul(E.basis[i],dual[j])),c(i===j?1:0)))throw Error("dual basis");
  const L=ring(["r"]), {constant:lc,add:la,mul:lm,pow:lp,scale:ls,eq:le,mono}=L, r=mono(0), s=mono(0,-2), xd=la(lp(r,2),ls(mono(0,-1),2)), yd=la(ls(r,2),s);
  const D=algebra(L,xd,yd), nil=[lm(r,s),ls(la(r,s),-1),lc(1)];
  if(D.emul(nil,nil).some(v=>v.size))throw Error("double nilpotent");
  for(const w of D.basis)if(D.trace(D.emul(w,nil)).size)throw Error("nilpotent trace radical");
  const GD=D.basis.map(u=>D.basis.map(w=>D.trace(D.emul(u,w))));
  const minor=la(lm(GD[0][0],GD[1][1]),lm(GD[0][1],GD[1][0]),-1n);
  if(!le(minor,ls(lp(la(r,s,-1n),2),2)))throw Error("double rank-two minor");
  if(!le(D.lambda(nil),lc(1)))throw Error("coefficient functional detects nilpotent");
  return {status:"PASS_UNIVERSAL_CUBIC_FROBENIUS_AND_DOUBLE_ROOT_TRACE_OBSTRUCTION",
    arithmetic:"exact sparse integer polynomial and Laurent polynomial identities",
    cubic:"h^3-y*h^2+x*h-1",lambda_Gram_determinant:-1,
    trace_Gram_determinant:"x^2*y^2-4*x^3-4*y^3+18*x*y-27",
    dual_basis:["h^2-y*h+x","h-y","1"],
    identity:"Tr(p)=lambda(f'(h)*p)",congruence_factor:"2*(h^3-y*h^2/2+1/2)=h*fprime(h) modulo f",
    double_root:{x:"r^2+2/r",y:"2*r+r^-2",nilpotent:"(h-r)*(h-r^-2)",nilpotent_square_zero:true,all_three_trace_tests_zero:true,lambda_nilpotent:1,trace_rank_two_minor:"2*(r-r^-2)^2"},
    limitations:["This proves a structural algebra lemma, not a new all-parameter AS necessity.","Applying coefficient extraction to original Pfaffians requires a verified integral membership identity and every denominator to be a declared unit."]};
}

"use strict";
function auditOriginalPfaffianMembership(lit, original, withDescent=false) {
  const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){const t=a%b;a=b;b=t;}return a;};
  const z=()=>({m:new Map(),d:1n}), key=e=>e.join(",");
  function tidy(m,d){if(!m.size)return z();let g=d;for(const v of m.values()){g=gcd(g,v);if(g===1n)break;}if(g!==1n){d/=g;m=new Map([...m].map(([k,v])=>[k,v/g]));}return {m,d};}
  function term(e,a=1n,d=1n){return a?tidy(new Map([[key(e),a]]),d):z();}
  function add(a,b,sign=1n){const common=a.d/gcd(a.d,b.d)*b.d,aa=common/a.d,bb=common/b.d*sign,m=new Map([...a.m].map(([k,v])=>[k,v*aa]));for(const[k,v]of b.m){const w=(m.get(k)||0n)+v*bb;if(w)m.set(k,w);else m.delete(k);}return tidy(m,common);}
  function mul(a,b){const m=new Map();for(const[ka,va]of a.m)for(const[kb,vb]of b.m){const ea=ka.split(",").map(Number),eb=kb.split(",").map(Number),k=key(ea.map((v,i)=>v+eb[i])),w=(m.get(k)||0n)+va*vb;if(w)m.set(k,w);else m.delete(k);}return tidy(m,a.d*b.d);}
  function pow(a,k){let v=term([0,0,0]);while(k){if(k%2)v=mul(v,a);a=mul(a,a);k=Math.floor(k/2);}return v;}
  function records(expr,names,allowV=false) {
    const compact=expr.replace(/\s/g,"");if(compact==="0")return [];
    if(!/^[A-Za-z0-9_+\-*/^]+$/.test(compact))throw Error("Unsupported expanded polynomial syntax");
    const chunks=compact.match(/[+-]?[^+-]+/g);if(!chunks||chunks.join("")!==compact)throw Error("Term parse");
    return chunks.map(s=>{let a=1n,d=1n;if(s[0]==="-"){a=-1n;s=s.slice(1);}else if(s[0]==="+")s=s.slice(1);const e=Array(names.length).fill(0),vs=[];
      for(const f of s.split("*")){if(/^\d+(\/\d+)?$/.test(f)){const [u,v]=f.split("/");a*=BigInt(u);d*=BigInt(v||1);}else{const m=/^([A-Za-z_]\w*)(?:\^(\d+))?$/.exec(f);if(!m)throw Error("Factor parse "+f);const exponent=Number(m[2]||1),i=names.indexOf(m[1]);if(i>=0)e[i]+=exponent;else if(allowV&&/^v([0-9]|1[01])$/.test(m[1]))for(let k=0;k<exponent;k++)vs.push(Number(m[1].slice(1)));else throw Error("Unknown variable "+m[1]);}}
      if(!d)throw Error("zero denominator");return {a,d,e,vs};
    });
  }
  function parse(s){let v=z();for(const r of records(s,["h","y","t"]))v=add(v,term(r.e,r.a,r.d));return v;}
  const pairs=[], pairIndex=new Map();for(let i=0;i<12;i++)for(let j=i;j<12;j++){pairIndex.set(i+","+j,pairs.length);pairs.push([i,j]);}
  const qs=original.known_six_quadrics.concat(original.records.map(x=>x.quadric),[original.reflected_quadric]);
  if(qs.length!==15||lit.Q_clear_h_power!==2)throw Error("parent dimensions");
  const X=add(add(term([2,1,0]),term([3,0,0]),-1n),term([0,0,0])), xp=[term([0,0,0]),X,pow(X,2)];
  const Q=qs.map(s=>{const out=Array.from({length:78},z);for(const r of records(s,["x","y","t"],true)){if(r.vs.length!==2||r.e[0]>2)throw Error("quadric degrees");r.vs.sort((a,b)=>a-b);const i=pairIndex.get(r.vs.join(","));out[i]=add(out[i],mul(xp[r.e[0]],term([2-r.e[0],r.e[1],r.e[2]],r.a,r.d)));}return out;});
  const P=lit.Pfaffian_quadric_coefficients.map(col=>col.map(parse)), N=lit.membership_numerators.map(row=>row.map(parse)), den=parse(lit.membership_denominator);
  if(P.length!==5||N.length!==15||N.some(row=>row.length!==5)||P.some(col=>col.length!==78))throw Error("literal dimensions");
  const expectedDen=term([30,0,3],-16n,75n);
  if(add(den,expectedDen,-1n).m.size)throw Error("unexpected denominator");
  let checked=0,maxTerms=0;
  for(let j=0;j<5;j++)for(let i=0;i<78;i++){let a=z();for(let k=0;k<15;k++)if(Q[k][i].m.size&&N[k][j].m.size)a=add(a,mul(Q[k][i],N[k][j]));const b=mul(den,P[j][i]);maxTerms=Math.max(maxTerms,a.m.size,b.m.size);if(add(a,b,-1n).m.size)throw Error("original membership failed "+j+","+i);checked++;}

  function coefficientDescent() {
    let maxH=0;for(const col of P)for(const a of col)for(const key of a.m.keys())maxH=Math.max(maxH,Number(key.split(",")[0]));
    const one=term([0,0,0]), rx=term([1,0,0]), ry=term([0,1,0]), hp=[[one,z(),z()],[z(),one,z()],[z(),z(),one]];
    while(hp.length<=maxH+2){const a=hp[hp.length-1];hp.push([a[2],add(a[0],mul(rx,a[2]),-1n),add(a[1],mul(ry,a[2]))]);}
    const G=[];
    for(let j=0;j<5;j++)for(let r=0;r<3;r++){const out=[];for(const a of P[j]){let v=z();for(const[k,c]of a.m){const e=k.split(",").map(Number);v=add(v,mul(hp[e[0]+r][2],term([0,e[1],e[2]],c,a.d)));}out.push(v);}G.push(out);}
    const prime=1000000007n, mod=a=>(a%prime+prime)%prime;
    function mpow(a,k){a=mod(a);let b=1n;while(k){if(k%2n)b=mod(b*a);a=mod(a*a);k/=2n;}return b;}
    function evalAt(a,pt){if(!mod(a.d))throw Error("noninvertible finite-field denominator");let s=0n;for(const[k,c]of a.m){const e=k.split(",").map(BigInt);let v=mod(c);e.forEach((e,i)=>v=mod(v*mpow(pt[i],e)));s=mod(s+v);}return mod(s*mpow(a.d,prime-2n));}
    function witness(pt){const A=Array.from({length:78},(_,i)=>G.map(col=>evalAt(col[i],pt))), ids=Array.from({length:78},(_,i)=>i), rows=[];let det=1n;
      for(let j=0;j<15;j++){let pivot=j;while(pivot<78&&!A[pivot][j])pivot++;if(pivot===78)return {rank:j};
        if(pivot!==j){[A[j],A[pivot]]=[A[pivot],A[j]];[ids[j],ids[pivot]]=[ids[pivot],ids[j]];det=mod(-det);}
        rows.push(ids[j]);const p=A[j][j];det=mod(det*p);const inv=mpow(p,prime-2n);
        for(let k=j+1;k<78;k++){const c=mod(A[k][j]*inv);if(c)for(let l=j;l<15;l++)A[k][l]=mod(A[k][l]-c*A[j][l]);}}
      // determinant above includes pivot swaps in a rectangular matrix; recompute on the selected square matrix in its recorded row order.
      const B=rows.map(i=>G.map(col=>evalAt(col[i],pt)));det=1n;
      for(let j=0;j<15;j++){let p=j;while(p<15&&!B[p][j])p++;if(p===15)throw Error("minor inconsistency");if(p!==j){[B[j],B[p]]=[B[p],B[j]];det=mod(-det);}const t=B[j][j],inv=mpow(t,prime-2n);det=mod(det*t);for(let k=j+1;k<15;k++){const c=mod(B[k][j]*inv);for(let l=j;l<15;l++)B[k][l]=mod(B[k][l]-c*B[j][l]);}}
      return {rank:15,prime:Number(prime),point_mod_p:pt.map(Number),coefficient_rows:rows,minor_determinant:Number(det)};
    }
    function format(a){if(!a.m.size)return "0";return [...a.m].sort(([a],[b])=>a.localeCompare(b)).map(([k,c])=>{const e=k.split(",").map(Number), factors=[];let v=c;if(v<0n)v=-v;factors.push(a.d===1n?String(v):v+"/"+a.d);e.forEach((d,i)=>{if(d)factors.push(["x","y","t"][i]+(d===1?"":"^"+d));});return (c<0n?"-":"+")+factors.join("*");}).join("").replace(/^\+/,"");}
    const double=[5n,mod(17n*mpow(4n,prime-2n)),7n], generic=[2n,3n,7n], dw=witness(double),gw=witness(generic);
    if(dw.rank!==15||gw.rank!==15)throw Error("expected descent full rank");
    return {definition:"G_(j,r)=lambda(h^r*P_j), j=0..4,r=0..2; lambda is the h^2 coefficient modulo h^3-y*h^2+x*h-1",quadric_monomial_pairs:pairs,coefficient_polynomials:G.map(col=>col.map(format)),generic_rank_witness:gw,double_root_rank_witness:{...dw,rational_point:["5","17/4","7"],r:"2",f:"(h-2)^2*(h-1/4)"},max_h_power_in_input:maxH,total_output_terms:G.flat().reduce((s,a)=>s+a.m.size,0)};
  }

  return {coefficient_descent:withDescent?coefficientDescent():undefined,status:"PASS_INDEPENDENT_ALL_QQ_ORIGINAL_PFAFFIAN_MEMBERSHIP",identities:checked,coefficient_ring:"QQ[h,y,t]",Q_clearing_power:2,denominator:"-16/75*h^30*t^3",max_polynomial_terms:maxTerms,
    consequence:"In B=QQ[x,y,t,t^-1][h]/(h^3-y*h^2+x*h-1), every P_j belongs to the extension of the original Q15 ideal. h is a unit with h^-1=h^2-y*h+x. Applying coefficient lambda produces necessary quadrics at every closed coefficient point with t nonzero, including Delta=0.",
    limitations:["This independently verifies the 390 membership identities only, not the parent's full original cyclic/Pfaffian certificate.","Equality of the coefficient-quadrics ideal and Q15 on every closed fiber is not established.","Neither candidate exhaustion nor full L/B necessity nor AS sufficiency follows."]};
}


function structuralReport(lit,original) {
 const membership=auditOriginalPfaffianMembership(lit,original,true),descent=membership.coefficient_descent;
 delete membership.coefficient_descent;
 return {certificate:{status:"PASS_FIRST_I_STRUCTURAL_DESCENT_INDEPENDENT_FINITE_SCOPE",
  resolution:verifyPfaffianResolution(),cubic:cubicCoefficientChecks(),membership},descent};
}
if(typeof module!=="undefined"){
 module.exports={verifyPfaffianResolution,cubicCoefficientChecks,auditOriginalPfaffianMembership,structuralReport};
 if(require.main===module){
  const fs=require("node:fs");
  const read=p=>JSON.parse(fs.readFileSync(p,"utf8"));
  const prefix="research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_";
  const {certificate,descent}=structuralReport(read(prefix+"three_Pfaffian_blocks_literal.json"),read(prefix+"fifteen_necessary_quadrics.json"));
  const saved=read("research_inputs/first_I_coefficient_descent_literal.json");
  if(JSON.stringify(saved)!==JSON.stringify(descent))throw Error("saved coefficient descent differs");
  const expected=read("certificates/first_I_structural_descent_certificate.json");
  if(JSON.stringify(expected)!==JSON.stringify(certificate))throw Error("saved finite certificate differs");
  const bad=read(prefix+"three_Pfaffian_blocks_literal.json");bad.Pfaffian_quadric_coefficients[0][0]+=" + 1";
  let rejected=false;try{auditOriginalPfaffianMembership(bad,read(prefix+"fifteen_necessary_quadrics.json"));}catch(e){rejected=String(e).includes("original membership failed");}
  if(!rejected)throw Error("corrupted Pfaffian literal accepted");
  console.log(certificate.status+"; original memberships390; coefficient terms5191; negative control rejected");
 }
}
