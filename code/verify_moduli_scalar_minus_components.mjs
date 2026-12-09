// Degree-three component certificates for scalar Nakayama families, including CY comparison.
// Fixed-minor data and all-parameter regularity inputs are explained in papers/as4-moduli.tex.
// Run: node code/verify_moduli_scalar_minus_components.mjs
// Exact modular arithmetic; no floating-point approximation or external packages.
// Word indices: quadratic 4*i+j, cubic 16*i+4*j+k.
// The characteristic-zero implication requires the all-parameter AS theorem
// and the fixed-minor lifting lemma in papers/as4-moduli.tex.
function certificate(prime=65537,kind="one-even") {
  for (let d=2; d*d<=prime; ++d) if (prime%d===0) throw Error("prime required");
  if (prime>65537) throw Error("Number arithmetic bound");
  const mod=x=>((x%prime)+prime)%prime, add=(a,b)=>mod(a+b), mul=(a,b)=>mod(a*b);
  function power(a,n){let z=1;for(;n;n=Math.floor(n/2),a=mul(a,a))if(n%2)z=mul(z,a);return z;}
  const inv=a=>{if(!a)throw Error("zero denominator");return power(a,prime-2);};
  const zeros=(m,n)=>Array.from({length:m},()=>Array(n).fill(0));
  const range=n=>Array.from({length:n},(_,i)=>i);
  const complement=(n,a)=>range(n).filter(x=>!a.includes(x));
  const sub=(A,I,J)=>I.map(i=>J.map(j=>A[i][j]));
  function product(A,B){const C=zeros(A.length,B[0].length);for(let i=0;i<A.length;++i)for(let k=0;k<B.length;++k)if(A[i][k])for(let j=0;j<B[0].length;++j)if(B[k][j])C[i][j]=add(C[i][j],mul(A[i][k],B[k][j]));return C;}
  function inverse(A){const n=A.length,M=A.map((r,i)=>r.concat(range(n).map(j=>Number(i===j))));for(let j=0;j<n;++j){let k=j;while(k<n&&!M[k][j])++k;if(k===n)throw Error("singular fixed minor");[M[j],M[k]]=[M[k],M[j]];const z=inv(M[j][j]);M[j]=M[j].map(x=>mul(x,z));for(let i=0;i<n;++i)if(i!==j&&M[i][j]){const f=M[i][j];for(let l=0;l<2*n;++l)M[i][l]=mod(M[i][l]-mul(f,M[j][l]));}}return M.map(r=>r.slice(n));}
  function determinant(A){const n=A.length,M=A.map(r=>r.slice());let d=1;for(let j=0;j<n;++j){let k=j;while(k<n&&!M[k][j])++k;if(k===n)return 0;if(k!==j){[M[j],M[k]]=[M[k],M[j]];d=mod(-d);}const v=M[j][j];d=mul(d,v);const z=inv(v);for(let i=j+1;i<n;++i)if(M[i][j]){const f=mul(M[i][j],z);for(let l=j;l<n;++l)M[i][l]=mod(M[i][l]-mul(f,M[j][l]));}}return d;}
  function rank(A){const M=A.map(r=>r.slice());let h=0;for(let j=0;j<M[0].length&&h<M.length;++j){let k=h;while(k<M.length&&!M[k][j])++k;if(k===M.length)continue;[M[h],M[k]]=[M[k],M[h]];const z=inv(M[h][j]);for(let i=h+1;i<M.length;++i)if(M[i][j]){const f=mul(M[i][j],z);for(let l=j;l<M[0].length;++l)M[i][l]=mod(M[i][l]-mul(f,M[h][l]));}++h;}return h;}
  function assertZero(A,name){if(A.some(r=>r.some(Boolean)))throw Error(name+" is nonzero");}
  function quotient(A,I,J){const F=complement(A.length,I),B=product(sub(A,F,J),inverse(sub(A,I,J))),L=zeros(F.length,A.length);for(let f=0;f<F.length;++f){L[f][F[f]]=1;for(let i=0;i<I.length;++i)L[f][I[i]]=mod(-B[f][i]);}return {projection:L,free:F};}
  let R,derivatives,I2,source;
  const J2=range(6);
  const additional=additionalFamily(kind,prime,{mod,add,mul,inv,zeros,range});
  if(additional){({R,derivatives,I2,source}=additional);}
  else if(kind==="one-even"){
    const A=[0,0,0,0,2],B=[3,0,0,0,0];R=zeros(16,6);derivatives=range(10).map(()=>zeros(16,6));
    function term(j,x,y,c=1){R[4*x+y][j]=add(R[4*x+y][j],c);}
    function sym(j,x,y){term(j,x,y);term(j,y,x);}
    sym(0,0,1);term(1,1,1);sym(1,0,2);sym(2,1,2);sym(2,0,3);
    term(3,2,2);sym(3,1,3);sym(4,2,3);term(5,0,3);term(5,3,0,-1);
    for(let j=0;j<5;++j){term(j,0,0,A[j]);term(j,3,3,B[j]);derivatives[2*j][0][j]=1;derivatives[2*j+1][15][j]=1;}
    I2=[0,1,2,3,6,7];source={A,B,smooth_dimension:10,regularity:"F=2Y^5-X^5, G=3X^5-Y^5; 3F+G=5Y^5, F+2G=5X^5"};
  }else if(kind==="three-even"){
    const point=[1,0,0,0,1,0,-1,1,1,0,0,1,-1,0,0].map(mod);
    function relation(c,commutators=true){
      const p=c.slice(0,3),q=c.slice(3,6),u=c.slice(6,9),v=c.slice(9,12),w=c.slice(12,15),z=[0,0,0],neg=a=>a.map(x=>mod(-x));
      const eta=[[neg(p),z,neg(q),z],[z,u,v,p],[neg(q),v,w,z],[z,p,z,q]],M=zeros(16,6);
      for(let i=0;i<4;++i)for(let j=0;j<4;++j)for(let a=0;a<3;++a)M[4*i+j][a]=eta[i][j][a];
      if(commutators){M[1][3]=1;M[4][3]=mod(-1);M[11][4]=1;M[14][4]=mod(-1);M[3][5]=1;M[12][5]=mod(-1);M[6][5]=mod(-1);M[9][5]=1;}return M;
    }
    const jac=zeros(5,15),p=point.slice(0,3),q=point.slice(3,6),u=point.slice(6,9),v=point.slice(9,12),w=point.slice(12,15);
    for(let j=0;j<3;++j){
      jac[0][j]=v[j];jac[0][9+j]=p[j];
      jac[1][3+j]=v[j];jac[1][9+j]=q[j];
      jac[2][j]=mod(-2*p[j]);jac[2][3+j]=u[j];jac[2][6+j]=q[j];
      jac[3][j]=w[j];jac[3][3+j]=mod(2*q[j]);jac[3][12+j]=p[j];
      jac[4][j]=q[j];jac[4][3+j]=p[j];jac[4][6+j]=w[j];jac[4][9+j]=mod(-2*v[j]);jac[4][12+j]=u[j];
    }
    const dot=(a,b)=>a.reduce((s,x,j)=>add(s,mul(x,b[j])),0);
    const equations=[dot(p,v),dot(q,v),mod(dot(q,u)-dot(p,p)),add(dot(p,w),dot(q,q)),mod(dot(p,q)+dot(u,w)-dot(v,v))];
    if(equations.some(Boolean))throw Error("source equations");
    const piv=[0,1,2,3,5],free=complement(15,piv),D=product(inverse(sub(jac,range(5),piv)),sub(jac,range(5),free)),TK=zeros(15,10);
    for(let c=0;c<10;++c){TK[free[c]][c]=1;for(let j=0;j<5;++j)TK[piv[j]][c]=mod(-D[j][c]);}
    assertZero(product(jac,TK),"source Jacobian kernel");
    derivatives=range(10).map(c=>relation(TK.map(r=>r[c]),false));R=relation(point);I2=[0,1,2,3,5,11];
    source={point:[1,0,0,0,1,0,-1,1,1,0,0,1,-1,0,0],variable_order:"p0,p1,p2,q0,q1,q2,u0,u1,u2,v0,v1,v2,w0,w1,w2",smooth_dimension:10,jacobian_rank:rank(jac),jacobian_minor:{rows:range(5),columns:piv,determinant_mod_prime:determinant(sub(jac,range(5),piv))},tangent_free_coordinates:free,regularity:"p,q independent; span(p,q,u,v,w)=k^3; det(F)=-1; v=e3 nonzero"};
  }else if(kind.startsWith("ph:")){
    const [_,p0,z0,t0]=kind.split(":"),P=Number(p0),Z=Number(z0),root=Number(t0);
    if(prime!==65537)throw Error("PH cyclotomic embedding is fixed at 65537");
    const K=P===1?-root:root*256,H=P===1?-root:-root*256;R=zeros(16,6);
    const put=(j,x,y,c=1)=>R[4*x+y][j]=add(R[4*x+y][j],c);
    put(0,3,3);put(0,0,1);put(0,1,0,P);
    put(1,3,0);put(1,0,3,-K);put(2,3,1);put(2,1,3,-H);
    put(3,2,0);put(3,0,2);put(3,1,1,Z);
    put(4,2,1);put(4,1,2,-Z);put(5,2,2);put(5,0,0,P*Z);
    I2=[0,1,2,3,6,7];source={P,Z,epsilon_or_sign_of_i:root};
  }else throw Error("unknown family");
  const Q2=quotient(R,I2,J2);
  if(kind.startsWith("ph:")){
    const orbit=zeros(60,16);
    for(let a=0;a<4;++a)for(let b=0;b<4;++b)for(let j=0;j<6;++j){
      const D=zeros(16,1);
      for(let x=0;x<4;++x)for(let y=0;y<4;++y){const c=R[4*x+y][j];if(x===b)D[4*a+y][0]=add(D[4*a+y][0],c);if(y===b)D[4*x+a][0]=add(D[4*x+a][0],c);}
      const v=product(Q2.projection,D);for(let d=0;d<10;++d)orbit[6*d+j][4*a+b]=v[d][0];
    }
    const table={
      "ph:1:1:1":[[4,6,7,8,9,10,11,21,23,25,29,33,34,35,54],64769],
      "ph:1:1:-1":[[1,2,4,6,7,9,10,11,21,23,29,33,34,35,54],64769],
      "ph:1:-1:1":[[6,7,8,9,10,11,24,25,27,28,29,33,34,35,54],2048],
      "ph:1:-1:-1":[[1,2,6,7,9,10,11,24,27,28,29,33,34,35,54],2048],
      "ph:-1:1:1":[[1,2,3,5,6,7,9,10,11,27,29,33,34,35,54],1],
      "ph:-1:1:-1":[[1,2,3,5,6,7,9,10,11,27,29,33,34,35,54],65536],
      "ph:-1:-1:1":[[1,2,3,4,5,6,7,9,10,11,29,33,34,35,54],32770],
      "ph:-1:-1:-1":[[1,2,3,4,5,6,7,9,10,11,29,33,34,35,54],32767]
    },[rows,expected]=table[kind],columns=range(15),det=determinant(sub(orbit,rows,columns)),rankO=rank(orbit);
    if(det!==expected||rankO!==15||rank(R)!==6)throw Error("PH orbit certificate");
    const symmetric=R.map((r,index)=>r.map((x,j)=>add(x,R[4*(index%4)+Math.floor(index/4)][j])));
    const alternating=R.map((r,index)=>r.map((x,j)=>mod(x-R[4*(index%4)+Math.floor(index/4)][j])));
    return {family:kind,prime,cyclotomic_embedding:"i -> 256",source,orbit_rank:rankO,relation_minor:{rows:I2,columns:J2,determinant_mod_prime:determinant(sub(R,I2,J2))},orbit_minor:{rows,columns,determinant_mod_prime:det},intersection_dimensions_mod_prime:{symmetric:6-rank(alternating),alternating:6-rank(symmetric)},interpretation:"Orbit minor lifts to Q(i); this certifies orbit dimension 15, not an ambient component."};
  }
  const mu=zeros(64,48);
  for(let a=0;a<4;++a)for(let j=0;j<6;++j)for(let w=0;w<16;++w){mu[16*a+w][6*a+j]=R[w][j];mu[4*w+a][24+4*j+a]=R[w][j];}
  const I3=additional?additional.specs.mu.rows:kind==='three-even'?[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,26,27,30,32,33,34,35,37,43,44,45,46,47,48,49,50,51,53,59]:[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,22,23,24,25,26,27,28,29,30,31,32,33,34,35,38,39,43,47,48,49,50,51,54,55]; 
  const J3=additional?additional.specs.mu.columns:kind==='three-even'?range(44):[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,37,38,39,41,42,43,45,46];
  const Q3=quotient(mu,I3,J3),F3=complement(48,J3),K=zeros(48,4);
  const KB=product(inverse(sub(mu,I3,J3)),sub(mu,I3,F3));
  for(let f=0;f<4;++f){K[F3[f]][f]=1;for(let j=0;j<44;++j)K[J3[j]][f]=mod(-KB[j][f]);}
  const theta=zeros(80,60),orbit=zeros(60,16),parameters=zeros(60,derivatives.length);
  for(let d=0;d<10;++d)for(let j=0;j<6;++j)for(let k=0;k<4;++k)for(let l=0;l<20;++l)for(let a=0;a<4;++a){
    const w=Q2.free[d],v=add(mul(K[6*a+j][k],Q3.projection[l][16*a+w]),mul(K[24+4*j+a][k],Q3.projection[l][4*w+a]));
    theta[20*k+l][6*d+j]=add(theta[20*k+l][6*d+j],v);
  }
  for(let a=0;a<4;++a)for(let b=0;b<4;++b)for(let j=0;j<6;++j){
    const D=zeros(16,1);
    for(let x=0;x<4;++x)for(let y=0;y<4;++y){const c=R[4*x+y][j];if(x===b)D[4*a+y][0]=add(D[4*a+y][0],c);if(y===b)D[4*x+a][0]=add(D[4*x+a][0],c);}
    const v=product(Q2.projection,D);for(let d=0;d<10;++d)orbit[6*d+j][4*a+b]=v[d][0];
  }
  for(let c=0;c<derivatives.length;++c){const v=product(Q2.projection,derivatives[c]);for(let d=0;d<10;++d)for(let j=0;j<6;++j)parameters[6*d+j][c]=v[d][j];}
  const saturated=orbit.map((r,i)=>r.concat(parameters[i]));
  assertZero(product(Q2.projection,R),"N R");assertZero(product(Q3.projection,mu),"L mu");assertZero(product(mu,K),"mu K");assertZero(product(theta,saturated),"theta (O|P)");
  const specs={
    relation:{rows:I2,columns:J2},
    mu:{rows:I3,columns:J3},
    theta:{rows:[0,1,3,4,5,6,7,8,9,10,11,12,14,15,16,17,18,19,20,21,23,24,25,26,28,29,30,31,40,41,47,51,55,56,59,64],columns:[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,18,19,20,21,22,23,29,30,31,32,33,34,35,41,42,43,44,45,46]},
    orbit:{rows:[5,6,7,8,9,10,11,24,25,26,27,28,29,32,34],columns:range(15)},
    saturated:{rows:[5,6,7,8,9,10,11,24,25,26,27,28,29,30,31,32,33,34,35,54,55,56,57,58],columns:[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,16,17,18,19,20,21,22,23,25]}
  };
  if(kind==="three-even"){
    specs.theta={rows:[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,23,24,25,26,27,28,29,33,43,45,49,51,55,58,59,63,65,66],columns:[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,27,29,33,34,35,36,37,38,39,40,41,44,45,51,52,53]};
    specs.orbit={rows:[0,1,2,6,7,8,9,10,11,12,13,14,15,16,21],columns:range(15)};
    specs.saturated={rows:[0,1,2,6,7,8,9,10,11,12,13,14,15,16,21,22,23,30,31,32],columns:[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,16,17,18,19,20]};
  }
  if(additional) Object.assign(specs,additional.specs);
  const matrices={relation:R,mu,theta,orbit,saturated},ranks={},minors={};
  for(const name of Object.keys(matrices)){ranks[name]=rank(matrices[name]);minors[name]={...specs[name],determinant_mod_prime:determinant(sub(matrices[name],specs[name].rows,specs[name].columns))};if(!minors[name].determinant_mod_prime)throw Error(name+" certificate vanished");}
  const expected=additional?{relation:6,mu:44,theta:additional.specs.theta.rows.length,orbit:15,saturated:additional.specs.saturated.rows.length}:kind==='three-even'?{relation:6,mu:44,theta:40,orbit:15,saturated:20}:{relation:6,mu:44,theta:36,orbit:15,saturated:24};for(const k of Object.keys(expected))if(ranks[k]!==expected[k])throw Error(k+" rank");
  if(additional) for(const name of Object.keys(minors)) if(minors[name].determinant_mod_prime!==additional.specs[name].determinant_mod_prime) throw Error(name+" fixed determinant mismatch");
  return {prime,family:kind,source,ranks,tangent_dimension:60-ranks.theta,free_quadratic_words:Q2.free,free_cubic_words:Q3.free,free_kernel_columns:F3,minors,zero_identities_checked:["N R","L mu","mu K","theta (O|P)"],interpretation:kind==="nil-zero-obstruction"?"Image dimension 20 and ambient tangent upper bound 21; no ambient component dimension certified.":"Nonzero fixed minors lift to characteristic zero under the all-parameter AS input; this is not a finite-field AS-regularity test."};
}
const ADDITIONAL_FIXED={
  "two-even-secant":{"relation":{"rows":[0,1,2,3,4,11],"columns":[0,1,2,3,4,5],"determinant_mod_prime":65501},"mu":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,32,33,34,35,36,43,44,45,46,47,48,49,50,51,52,59],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,42,43,44,45],"determinant_mod_prime":23934},"theta":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,42,43,44,45,49,50,51,55,58],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,34,35,36,37,38,39,40,41],"determinant_mod_prime":41743},"orbit":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14],"determinant_mod_prime":15500},"saturated":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,22,30,31,32,33],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,16,17,18,20,21,22,24,25],"determinant_mod_prime":61660}},
  "cy-fourpoint":{"relation":{"rows":[0,1,2,3,4,11],"columns":[0,1,2,3,4,5],"determinant_mod_prime":17354},"mu":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,27,30,31,32,33,34,35,36,43,44,45,46,47,48,49,50,51,52,59],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43],"determinant_mod_prime":54750},"theta":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,35,36,37],"columns":[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,33,34,35,39,40,41,51,52,53],"determinant_mod_prime":4365},"orbit":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14],"determinant_mod_prime":3757},"saturated":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,31,49,54,55,56],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,16,17,18,19,20,21,22,23],"determinant_mod_prime":27463}},
  "nil-flag":{"relation":{"rows":[0,1,2,5,7,11],"columns":[0,1,2,3,4,5],"determinant_mod_prime":65535},"mu":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,13,14,15,16,17,18,20,21,22,23,26,27,28,29,30,31,32,33,34,37,39,43,44,45,46,47,48,49,50,53,55,59],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,39,41,42,43,45,47],"determinant_mod_prime":16448},"theta":{"rows":[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,20,21,22,24,25,26,27,28,29,32,33,35,36,38,40,41,42,43,44,45,47,56,61],"columns":[0,1,2,3,4,5,6,7,8,9,11,12,13,14,15,16,17,18,19,20,21,22,24,25,28,29,32,33,35,38,40,42,43,46,47,50,51,53,56,57,58],"determinant_mod_prime":64509},"orbit":{"rows":[0,1,2,3,4,5,8,10,12,13,14,15,17,31,54],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14],"determinant_mod_prime":49089},"saturated":{"rows":[0,1,2,3,4,5,8,10,12,13,14,15,17,23,30,31,33,54,55],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,17,19,21,22],"determinant_mod_prime":16384}},
  "qh3-exceptional:1":{"relation":{"rows":[0,1,2,3,6,7],"columns":[0,1,2,3,4,5],"determinant_mod_prime":65521},"mu":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,22,23,24,25,26,27,28,29,30,31,32,33,34,35,38,39,43,47,48,49,50,51,54,55],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,33,34,35,36,37,38,39,41,42,43,46,47],"determinant_mod_prime":61441},"theta":{"rows":[0,1,2,3,4,5,6,7,8,11,12,13,14,15,16,17,18,20,21,22,23,24,25,26,27,28,29,30,31,32,34,36,37,38,40,41,44,46,47,50,51,54,56,77],"columns":[0,1,2,3,4,6,7,8,9,11,12,13,14,16,17,18,19,20,21,22,23,24,25,26,28,29,30,31,32,33,34,35,36,37,39,40,42,43,44,45,46,48,49,52],"determinant_mod_prime":21229},"orbit":{"rows":[1,2,3,4,5,6,7,9,10,11,27,33,34,35,59],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14],"determinant_mod_prime":49663},"saturated":{"rows":[1,2,3,4,5,6,7,9,10,11,18,27,33,34,35,59],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,16],"determinant_mod_prime":7200}},
  "qh3-exceptional:-1":{"relation":{"rows":[0,1,2,3,6,7],"columns":[0,1,2,3,4,5],"determinant_mod_prime":16},"mu":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,22,23,24,25,26,27,28,29,30,31,32,33,34,35,38,39,43,47,48,49,50,51,54,55],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,33,34,35,36,37,38,39,41,42,43,46,47],"determinant_mod_prime":4096},"theta":{"rows":[0,1,2,3,4,5,6,7,8,11,12,13,14,15,16,17,18,20,21,22,23,24,25,26,27,28,29,30,31,32,34,36,37,38,40,41,44,46,47,50,51,54,56,77],"columns":[0,1,2,3,4,6,7,8,9,11,12,13,14,16,17,18,19,20,21,22,23,24,25,26,28,29,30,31,32,33,34,35,36,37,39,40,42,43,44,45,46,48,49,52],"determinant_mod_prime":45838},"orbit":{"rows":[1,2,3,4,5,6,7,9,10,11,27,33,34,35,59],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14],"determinant_mod_prime":48643},"saturated":{"rows":[1,2,3,4,5,6,7,9,10,11,18,27,33,34,35,59],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,16],"determinant_mod_prime":9248}},
  "qh3-exceptional:3":{"relation":{"rows":[0,1,2,3,6,7],"columns":[0,1,2,3,4,5],"determinant_mod_prime":61441},"mu":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,22,23,24,25,26,27,28,29,30,31,32,33,34,35,38,39,43,47,48,49,50,51,54,55],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,33,34,35,36,37,38,39,41,42,43,46,47],"determinant_mod_prime":65521},"theta":{"rows":[0,1,2,3,4,5,6,7,8,11,12,13,14,15,16,17,18,20,21,22,23,24,25,26,27,28,29,30,31,32,34,36,37,38,40,41,44,46,47,50,51,54,56,77],"columns":[0,1,2,3,4,6,7,8,9,11,12,13,14,16,17,18,19,20,21,22,23,24,25,26,28,29,30,31,32,33,34,35,36,37,39,40,42,43,44,45,46,48,49,52],"determinant_mod_prime":60750},"orbit":{"rows":[1,2,3,4,5,6,7,9,10,11,27,33,34,35,59],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14],"determinant_mod_prime":16894},"saturated":{"rows":[1,2,3,4,5,6,7,9,10,11,18,27,33,34,35,59],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,16],"determinant_mod_prime":57381}},
  "qh3-exceptional:-3":{"relation":{"rows":[0,1,2,3,6,7],"columns":[0,1,2,3,4,5],"determinant_mod_prime":4096},"mu":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,22,23,24,25,26,27,28,29,30,31,32,33,34,35,38,39,43,47,48,49,50,51,54,55],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,33,34,35,36,37,38,39,41,42,43,46,47],"determinant_mod_prime":16},"theta":{"rows":[0,1,2,3,4,5,6,7,8,11,12,13,14,15,16,17,18,20,21,22,23,24,25,26,27,28,29,30,31,32,34,36,37,38,40,41,44,46,47,50,51,54,56,77],"columns":[0,1,2,3,4,6,7,8,9,11,12,13,14,16,17,18,19,20,21,22,23,24,25,26,28,29,30,31,32,33,34,35,36,37,39,40,42,43,44,45,46,48,49,52],"determinant_mod_prime":3245},"orbit":{"rows":[1,2,3,4,5,6,7,9,10,11,27,33,34,35,59],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14],"determinant_mod_prime":15874},"saturated":{"rows":[1,2,3,4,5,6,7,9,10,11,18,27,33,34,35,59],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,16],"determinant_mod_prime":57373}},
  "nil-zero-obstruction":{"relation":{"rows":[0,1,2,3,6,7],"columns":[0,1,2,3,4,5],"determinant_mod_prime":65536},"mu":{"rows":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,38,39,43,48,49,50,51,54,55],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,34,35,36,37,38,39,40,41,42,44,46],"determinant_mod_prime":65025},"theta":{"rows":[0,1,2,3,4,6,7,8,9,10,11,12,13,14,16,17,20,24,26,27,29,30,31,33,34,35,36,37,38,39,40,41,42,44,47,49,53,57,59],"columns":[0,1,2,3,4,5,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,27,28,29,30,31,32,33,34,35,36,37,38,39,41,42,44,45,46],"determinant_mod_prime":65505},"orbit":{"rows":[0,1,2,4,5,6,7,8,9,11,25,30,31,32,57],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14],"determinant_mod_prime":65153},"saturated":{"rows":[0,1,2,4,5,6,7,8,9,11,21,24,25,26,30,31,32,40,47,57],"columns":[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,17,18,20,24,25],"determinant_mod_prime":62465}}
};

function additionalFamily(kind, prime, {mod,add,mul,inv,zeros,range}) {
  const specs=ADDITIONAL_FIXED[kind]; if(!specs) return null;
  if(prime!==65537) throw Error("additional certificates use the fixed prime 65537");
  let R=zeros(16,6),derivatives,source;
  const put=(M,j,x,y,c=1)=>M[4*x+y][j]=add(M[4*x+y][j],c);
  const sym=(M,j,x,y,c=1)=>{put(M,j,x,y,c);put(M,j,y,x,c);};
  if(kind==="two-even-secant"){
    const t=[1,2,3,4],g=[[1,0,1],[1,1,2],[2,1,1],[1,3,10]];derivatives=[];
    for(let a=0;a<4;++a){
      const G=[[g[a][0],g[a][1]],[g[a][1],g[a][2]]],it=inv(t[a]),Dt=zeros(16,6);
      for(let u=0;u<2;++u)for(let v=0;v<2;++v){
        R[4*u+v][a]=mul(t[a],G[u][v]);R[4*u+2+v][a]=R[4*(2+u)+v][a]=G[u][v];
        R[4*(2+u)+2+v][a]=mul(it,G[u][v]);Dt[4*u+v][a]=G[u][v];
        Dt[4*(2+u)+2+v][a]=mod(-mul(mul(it,it),G[u][v]));
      }derivatives.push(Dt);
      for(const K of [[[1,0],[0,0]],[[0,1],[1,0]],[[0,0],[0,1]]]){
        const D=zeros(16,6);
        for(let u=0;u<2;++u)for(let v=0;v<2;++v){
          D[4*u+v][a]=mul(t[a],K[u][v]);D[4*u+2+v][a]=D[4*(2+u)+v][a]=K[u][v];
          D[4*(2+u)+2+v][a]=mul(it,K[u][v]);
        }derivatives.push(D);
      }
    }
    put(R,4,0,1);put(R,4,1,0,-1);put(R,5,2,3);put(R,5,3,2,-1);
    const det3=A=>A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);
    const triples=[[0,1,2],[0,1,3],[0,2,3],[1,2,3]].map(I=>det3(I.map(i=>g[i])));
    const determinants=g.map(([a,b,c])=>a*c-b*b);
    if(triples.some(x=>!x)||determinants.some(x=>!x)||new Set(t).size!==4)throw Error("secant regularity");
    source={t,g,binary_determinants:determinants,triple_determinants:triples,smooth_dimension:16,parameter_order:"t1,g100,g101,g111,...,t4,g400,g401,g411",regularity:"distinct nonzero eigenvalues; four nondegenerate binary forms in projective general position"};
  }else if(kind==="cy-fourpoint"){
    const c=x=>[mod(x),...Array(8).fill(0)],v=(x,j)=>{const a=c(x);a[j+1]=1;return a;};
    const da=(a,b)=>a.map((x,j)=>add(x,b[j])),dn=a=>a.map(x=>mod(-x)),ds=(a,b)=>da(a,dn(b));
    const dm=(a,b)=>a.map((x,j)=>j?add(mul(a[0],b[j]),mul(x,b[0])):mul(x,b[0]));
    const di=a=>{const z=inv(a[0]);return a.map((x,j)=>j?mod(-mul(mul(z,z),x)):z);},dd=(a,b)=>dm(a,di(b));
    const lambda=v(2,0),mu=v(3,1),f=[c(1)],h=Array(5),g=range(5).map(j=>v(j+3,j+3));
    h[4]=v(2,2);const dl=ds(mu,lambda),lm=ds(lambda,c(1)),mm=ds(mu,c(1));
    for(let j=3;j>=0;--j){h[j]=dd(ds(dm(mm,h[j+1]),dm(lm,g[j])),dl);f[j+1]=dd(ds(dm(dm(lambda,mm),h[j]),dm(dl,h[j+1])),dm(mu,lm));}
    const M=range(5).map(j=>[[f[j],h[j]],[h[j],g[j]]]),T=Array.from({length:16},()=>Array.from({length:6},()=>c(0)));
    for(const[j,s]of[[0,0],[1,2],[2,1]])for(let a=0;a<2;++a)for(let b=0;b<2;++b){
      T[4*a+b][j]=M[s][a][b];T[4*a+b+2][j]=T[4*(a+2)+b][j]=M[s+1][a][b];
      T[4*(a+2)+b+2][j]=M[s+2][a][b];
    }
    for(const[row,col,x]of[[1,3,1],[4,3,-1],[11,4,1],[14,4,-1],[3,5,1],[12,5,-1],[6,5,-1],[9,5,1]])T[row][col]=c(x);
    R=T.map(r=>r.map(x=>x[0]));derivatives=range(8).map(j=>T.map(r=>r.map(x=>x[j+1])));
    // The following determinant is calculated over Z after multiplying its first row by 3.
    const ff=[3,-166,-79,-34],hh=[-22,-9,-2,2],gg=[3,4,5,6],gs=[4,5,6,7];
    function detInt(A){if(A.length===1)return A[0][0];return A[0].reduce((s,x,j)=>s+(j%2?-1:1)*x*detInt(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0);}
    const delta=detInt([ff,hh,gg,gs])/3;if(delta!==340)throw Error("CY regularity determinant");
    source={lambda:2,mu:3,p:[1,2,3,4,5,6,7],Delta:delta,smooth_dimension:8,parameter_order:"lambda,mu,h4,g0,g1,g2,g3,g4",regularity:"lambda*mu*(lambda-1)*(mu-1)*(lambda-mu)*Delta is nonzero; chart f0=1"};
  }else if(kind==="nil-flag"){
    const ii=256,half=inv(2);derivatives=range(7).map(()=>zeros(16,6));
    put(R,0,3,3);put(R,0,1,1,-1);sym(R,1,3,1);put(R,1,2,2);
    put(R,2,1,2);put(R,2,2,1,-1);put(R,2,0,0);put(R,3,2,3);put(R,3,3,2,-1);
    sym(R,4,0,2,ii);put(R,4,2,0,-1);put(R,4,0,2);
    sym(R,5,0,1,ii);put(R,5,0,1,-1);put(R,5,1,0);
    put(derivatives[0],0,1,1);put(derivatives[0],2,0,0);
    put(derivatives[1],0,2,2);put(derivatives[1],3,0,0);
    put(derivatives[2],1,2,2);put(derivatives[2],2,0,0,-1);
    put(derivatives[3],3,0,0,half);put(derivatives[4],2,0,0,half);
    sym(derivatives[5],4,0,1);sym(derivatives[6],5,0,2);
    if(mod(ii*ii)!==prime-1)throw Error("i embedding");
    source={point:{A:-1,C:0,Z:1,m:0,n:-2,f:0,g:"i",j:0},Delta:4,detJ:-4,C2minusAZ2:1,smooth_dimension:7,parameter_order:"A,C,Z,m,n,f,j",tangent_rule:"dg=0 from fj-g^2=1; d(lambda)=-dA+dZ-dn/2; d(mu)=-dC-dm/2",cyclotomic_embedding:"i -> 256",regularity:"detJ*(C^2-A*Z^2) != 0 and f*j-g^2=1"};
  }else if(kind==="nil-zero-obstruction"){
    // Tangent chart of det(B)=a^2 at B00=B11=0, B01=-i, a=1.
    // Coordinates are the ten symmetric cubic coefficients, a, B00, B11.
    const ii=256,npar=13,dc=x=>[mod(x),...Array(npar).fill(0)];
    const dv=(x,j)=>{const z=dc(x);z[j+1]=1;return z;};
    const da=(a,b)=>a.map((x,j)=>add(x,b[j])),dn=a=>a.map(x=>mod(-x));
    const ds=(a,b)=>da(a,dn(b));
    const dm=(a,b)=>a.map((x,j)=>j?add(mul(a[0],b[j]),mul(x,b[0])):mul(x,b[0]));
    const di=a=>{const z=inv(a[0]);return a.map((x,j)=>j?mod(-mul(mul(z,z),x)):z);};
    const dd=(a,b)=>dm(a,di(b));
    const sum=xs=>xs.reduce(da,dc(0));
    const triples=[];for(let a=0;a<3;++a)for(let b=a;b<3;++b)for(let c=b;c<3;++c)triples.push([a,b,c]);
    const cubic=triples.map((t,j)=>dv(t.join("")==="000"||t.join("")==="022"?1:t.join("")==="112"?-1:0,j));
    const F=(i,j,k)=>cubic[triples.findIndex(t=>t.join("")===[i,j,k].sort((a,b)=>a-b).join(""))];
    const a=dv(1,10),B00=dv(0,11),B11=dv(0,12),B01=dm(dc(-ii),a),B=[[B00,B01],[B01,B11]];
    const order=[2,0,1],C=order.map(i=>order.map(j=>F(2,i,j)));
    const minor=(M,i,j)=>M.filter((_,r)=>r!==i).map(r=>r.filter((_,s)=>s!==j));
    const det2=M=>ds(dm(M[0][0],M[1][1]),dm(M[0][1],M[1][0]));
    const detC=sum(C[0].map((x,j)=>dm(x,j%2?dn(det2(minor(C,0,j))):det2(minor(C,0,j)))));
    const CI=order.map((_,i)=>order.map((_,j)=>dd((i+j)%2?dn(det2(minor(C,j,i))):det2(minor(C,j,i)),detC)));
    const b=(i,j)=>order.map(r=>F(r,i,j));
    const pair=(v,w)=>sum(v.flatMap((x,i)=>w.map((y,j)=>dm(dm(x,CI[i][j]),y))));
    const delta=ds(pair(b(0,0),b(1,1)),pair(b(0,1),b(0,1)));
    const h=dn(dd(dm(a,a),delta)),A=[[dc(0),a],[dn(a),dc(0)]];
    function phi(word){
      const nz=word.filter(x=>x===2).length,nu=word.filter(x=>x===3).length;
      if(nz&&nu)return dc(0);
      if(nz){const w=word.slice();w.splice(w.indexOf(2),1);return F(...w);}
      if(nu===4)return h;
      if(nu===1||nu===3)return dc(0);
      if(nu===2){
        for(let j=0;j<4;++j){const w=word.slice(j).concat(word.slice(0,j));if(w[0]===3&&w[1]===3)return A[w[2]][w[3]];}
        for(let j=0;j<4;++j){const w=word.slice(j).concat(word.slice(0,j));if(w[0]===3)return B[w[1]][w[3]];}
      }
      const [i,j,k,l]=word;return da(pair(b(i,j),b(k,l)),dd(dm(A[i][j],A[k][l]),h));
    }
    for(let i=0;i<4;++i)for(let j=0;j<4;++j)for(let k=0;k<4;++k)for(let l=0;l<4;++l){
      const p=phi([i,j,k,l]),q=phi([l,i,j,k]);
      if(p.some((x,h)=>x!==q[h]))throw Error("nil-zero cyclic identity and tangent");
    }
    const inputs=[[2,2],[2,0],[2,1],[3,3],[3,0],[3,1]];
    const T=range(16).map(w=>inputs.map(([k,l])=>phi([Math.floor(w/4),w%4,k,l])));
    R=T.map(row=>row.map(x=>x[0]));derivatives=range(npar).map(j=>T.map(row=>row.map(x=>x[j+1])));
    if(detC[0]!==1||delta[0]!==prime-1||h[0]!==1)throw Error("nil-zero source point");
    source={cubic_nonzero:{XXX:1,XZZ:1,YYZ:-1},cubic_order:"X,Y,Z",gram_order:"Z,X,Y",a:1,B:[[0,"-i"],["-i",0]],h:1,delta:-1,smooth_dimension:13,parameter_order:"F000,F001,F002,F011,F012,F022,F111,F112,F122,F222,a,B00,B11",tangent_rule:"dB01=-i*da from det(B)=a^2",cyclotomic_embedding:"i -> 256",regularity:"apolar quadrics XY, X^2-Z^2, XZ+Y^2 have no projective base point; exact zero-divisor pair Z,U gives Koszulity",interpretation:"20-dimensional irreducible image; ambient dimension 20 or 21, not a component certificate"};
  }else if(kind.startsWith("qh3-exceptional:")){
    const exponent=Number(kind.split(":")[1]),base=16,eta=exponent===1?base:exponent===-1?mod(-base):exponent===3?mul(mul(base,base),base):mod(-mul(mul(base,base),base));
    const s=mul(eta,eta),ie=inv(eta);if(mul(s,s)!==prime-1)throw Error("primitive eighth root");
    put(R,0,0,1);put(R,0,1,0,-s);put(R,1,3,0);put(R,1,0,3,-ie);put(R,2,3,1);put(R,2,1,3,-eta);
    put(R,3,2,2);put(R,3,0,0,-1);put(R,4,0,2);put(R,4,2,0,-1);put(R,4,1,1,-s);
    put(R,5,3,3);put(R,5,1,2,eta);put(R,5,2,1,ie);
    derivatives=[zeros(16,6)];derivatives[0][4][5]=1;
    source={eta_label:exponent,eta_mod_prime:eta,h:1,lambda:0,smooth_dimension:1,parameter_order:"lambda",cyclotomic_embedding:"zeta8 -> 16; labels ±1,±3 mean ±zeta8,±zeta8^3",regularity:"all lambda; identified with SCALAR_MINUS_ZERO_RANK_FIVE_NIL_THREE"};
  }else throw Error("additional family mismatch");
  return {R,derivatives,I2:specs.relation.rows,source,specs};
}

function verifyCyclicKernelDimensions(){
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){let t=a%b;a=b;b=t;}return a;};
 function primitive(row){let g=0n;for(const a of row)g=gcd(g,a);return g>1n?row.map(x=>x/g):row;}
 function rank(A){let M=A.map(r=>r.map(BigInt)),h=0;for(let j=0;j<30&&h<M.length;j++){let k=h;while(k<M.length&&M[k][j]===0n)k++;if(k===M.length)continue;[M[h],M[k]]=[M[k],M[h]];M[h]=primitive(M[h]);let a=M[h][j];for(let i=h+1;i<M.length;i++)if(M[i][j]){const b=M[i][j];M[i]=primitive(M[i].map((x,l)=>a*x-b*M[h][l]));}h++;}return h;}
 const qs=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++){let q=Array(16).fill(0);q[4*i+j]=1;q[4*j+i]=1;qs.push(q);}
 const e=(i,j,c=1)=>{let v=Array(16).fill(0);v[4*i+j]=c;v[4*j+i]=-c;return v;},sum=(a,b)=>a.map((x,i)=>x+b[i]);
 const reps=[
 [e(0,1),e(0,2),sum(e(0,3),e(1,2))],
 [e(0,1),sum(e(0,2),e(1,3)),sum(e(0,3),e(1,2))],
 [sum(e(0,1),e(2,3)),sum(e(0,2),e(1,3,-1)),sum(e(0,3),e(1,2))]
 ];
 return reps.map((W,index)=>{const A=Array.from({length:256},()=>Array(30).fill(0));W.forEach((w,j)=>qs.forEach((q,h)=>{
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++)A[64*a+16*b+4*c+d][10*j+h]=q[4*a+b]*w[4*c+d]+w[4*a+b]*q[4*c+d]+q[4*d+a]*w[4*b+c]+w[4*d+a]*q[4*b+c];
 }));const r=rank(A);if(r!==15)throw Error("cyclic kernel");return {wedge_rank:index+1,integer_matrix:[256,30],exact_rank:r,kernel_dimension:30-r};});
}

/** Exact characteristic-zero tangent rank at PH(-1,-1,i), using Q(i). */
function exactNilZeroTheta() {
  const abs = a => a < 0n ? -a : a;
  function gcd(a, b) {
    a = abs(a); b = abs(b);
    while (b) { const c = a % b; a = b; b = c; }
    return a;
  }
  function Q(a = 0n, b = 0n, d = 1n) {
    a = BigInt(a); b = BigInt(b); d = BigInt(d);
    if (!d) throw Error("zero denominator");
    if (!a && !b) return [0n, 0n, 1n];
    if (d < 0n) { a = -a; b = -b; d = -d; }
    const g = gcd(gcd(a, b), d);
    return [a / g, b / g, d / g];
  }
  const z = Q(), one = Q(1), minusOne = Q(-1), minusI = Q(0, -1);
  const nz = a => a[0] !== 0n || a[1] !== 0n;
  const add = (a, b) =>
    Q(a[0] * b[2] + b[0] * a[2],
      a[1] * b[2] + b[1] * a[2], a[2] * b[2]);
  const neg = a => [-a[0], -a[1], a[2]];
  const subQ = (a, b) => add(a, neg(b));
  const mul = (a, b) =>
    Q(a[0] * b[0] - a[1] * b[1],
      a[0] * b[1] + a[1] * b[0], a[2] * b[2]);
  const inv = a => {
    if (!nz(a)) throw Error("zero inverse");
    return Q(a[0] * a[2], -a[1] * a[2],
             a[0] * a[0] + a[1] * a[1]);
  };
  const range = n => Array.from({ length: n }, (_, i) => i);
  const zeros = (m, n) => Array.from({ length: m }, () => Array(n).fill(z));
  const complement = (n, a) => range(n).filter(i => !a.includes(i));
  const select = (M, I, J) => I.map(i => J.map(j => M[i][j]));
  function product(A, B) {
    const C = zeros(A.length, B[0].length);
    for (let i = 0; i < A.length; i++)
      for (let k = 0; k < B.length; k++) if (nz(A[i][k]))
        for (let j = 0; j < B[0].length; j++) if (nz(B[k][j]))
          C[i][j] = add(C[i][j], mul(A[i][k], B[k][j]));
    return C;
  }
  function inverse(A) {
    const n = A.length;
    const M = A.map((r, i) =>
      r.concat(range(n).map(j => i === j ? one : z)));
    for (let j = 0; j < n; j++) {
      let k = j;
      while (k < n && !nz(M[k][j])) k++;
      if (k === n) throw Error("singular");
      [M[j], M[k]] = [M[k], M[j]];
      const v = inv(M[j][j]);
      M[j] = M[j].map(x => mul(x, v));
      for (let i = 0; i < n; i++) if (i !== j && nz(M[i][j])) {
        const f = M[i][j];
        for (let l = 0; l < 2 * n; l++)
          M[i][l] = subQ(M[i][l], mul(f, M[j][l]));
      }
    }
    return M.map(r => r.slice(n));
  }
  function quotient(A, I, J) {
    const F = complement(A.length, I);
    const B = product(select(A, F, J), inverse(select(A, I, J)));
    const L = zeros(F.length, A.length);
    for (let f = 0; f < F.length; f++) {
      L[f][F[f]] = one;
      for (let j = 0; j < I.length; j++) L[f][I[j]] = neg(B[f][j]);
    }
    return { projection: L, free: F };
  }
  function rref(A) {
    const M = A.map(r => r.slice()), pivots = [];
    let h = 0;
    for (let j = 0; j < M[0].length && h < M.length; j++) {
      let k = h;
      while (k < M.length && !nz(M[k][j])) k++;
      if (k === M.length) continue;
      [M[h], M[k]] = [M[k], M[h]];
      const v = inv(M[h][j]);
      for (let l = j; l < M[0].length; l++) M[h][l] = mul(M[h][l], v);
      for (let i = 0; i < M.length; i++) if (i !== h && nz(M[i][j])) {
        const f = M[i][j];
        for (let l = j; l < M[0].length; l++)
          M[i][l] = subQ(M[i][l], mul(f, M[h][l]));
      }
      pivots.push(j); h++;
    }
    return { M, pivots };
  }
  function assertZero(A, name) {
    if (A.some(r => r.some(nz))) throw Error(name);
  }
  // PH(-1,-1,i), columns (r4,r6,-r5,r1,-i*r3,-i*r2).
  // Quadratic word index: 4*x+y; generators (x,y,z,t).
  const R = zeros(16, 6);
  const put = (j, x, y, v = one) =>
    R[4 * x + y][j] = add(R[4 * x + y][j], v);
  put(0, 0, 2); put(0, 2, 0); put(0, 1, 1, minusOne);
  put(1, 0, 0); put(1, 2, 2);
  put(2, 1, 2, minusOne); put(2, 2, 1, minusOne);
  put(3, 3, 3); put(3, 0, 1); put(3, 1, 0, minusOne);
  put(4, 3, 1, minusI); put(4, 1, 3);
  put(5, 3, 0, minusI); put(5, 0, 3, minusOne);
  const I2 = [0,1,2,3,6,7], J2 = range(6);
  const Q2 = quotient(R, I2, J2);
  const mu = zeros(64, 48);
  for (let a = 0; a < 4; a++)
    for (let j = 0; j < 6; j++)
      for (let w = 0; w < 16; w++) {
        mu[16 * a + w][6 * a + j] = R[w][j];
        mu[4 * w + a][24 + 4 * j + a] = R[w][j];
      }
  const I3 = [
    0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,
    21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,38,39,43,
    48,49,50,51,54,55
  ];
  const J3 = [
    0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,
    20,21,22,23,24,25,26,27,28,29,30,31,32,34,35,36,37,38,
    39,40,41,42,44,46
  ];
  const Q3 = quotient(mu, I3, J3);
  const F3 = complement(48, J3), K = zeros(48, 4);
  const KB = product(inverse(select(mu, I3, J3)), select(mu, I3, F3));
  for (let f = 0; f < 4; f++) {
    K[F3[f]][f] = one;
    for (let j = 0; j < 44; j++) K[J3[j]][f] = neg(KB[j][f]);
  }
  assertZero(product(Q2.projection, R), "N R");
  assertZero(product(Q3.projection, mu), "L mu");
  assertZero(product(mu, K), "mu K");
  const theta = zeros(80, 60);
  for (let d = 0; d < 10; d++)
    for (let j = 0; j < 6; j++)
      for (let k = 0; k < 4; k++)
        for (let l = 0; l < 20; l++)
          for (let a = 0; a < 4; a++) {
            const w = Q2.free[d];
            const v = add(
              mul(K[6 * a + j][k], Q3.projection[l][16 * a + w]),
              mul(K[24 + 4 * j + a][k], Q3.projection[l][4 * w + a])
            );
            theta[20 * k + l][6 * d + j] =
              add(theta[20 * k + l][6 * d + j], v);
          }
  const rr = rref(theta), free = complement(60, rr.pivots);
  const kernel = zeros(60, free.length);
  free.forEach((f, k) => {
    kernel[f][k] = one;
    rr.pivots.forEach((j, i) => kernel[j][k] = neg(rr.M[i][f]));
  });
  assertZero(product(theta, kernel), "theta kernel");
  if (rr.pivots.length !== 39 || free.length !== 21)
    throw Error("unexpected exact rank");
  return {
    field: "Q(i), i^2=-1",
    rank_theta: rr.pivots.length,
    tangent_dimension: free.length,
    pivot_columns: rr.pivots,
    kernel_free_coordinates: free,
    zero_identities: ["N R", "L mu", "mu K", "theta kernel"],
    relation_order: "r4,r6,-r5,r1,-i*r3,-i*r2",
    interpretation:
      "Exact Gaussian rational arithmetic; 21 independent kernel columns have identity free block."
  };
}

const families=["one-even","three-even",...Object.keys(ADDITIONAL_FIXED),...Array.from([1,-1],p=>Array.from([1,-1],z=>Array.from([1,-1],t=>"ph:"+p+":"+z+":"+t))).flat(2)];
console.log(JSON.stringify({component_and_orbit_certificates:families.map(kind=>certificate(65537,kind)),cyclic_kernel_dimensions:verifyCyclicKernelDimensions(),nil_zero_exact_characteristic_zero:exactNilZeroTheta()},null,2));
