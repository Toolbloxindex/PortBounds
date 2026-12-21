/* Independent browser replay for the fixed 10 dB examples. BigInt only.
   Matrix entries are pairs of signed integers with shared denominators.
   Nothing is sent outside the page. */
"use strict";

const PortProof = (() => {
  const ZERO = [0n,0n];
  const ONE = [1n,0n];
  const U = 100000000000000n;
  const need = (v,m="Evidence did not verify") => { if (!v) throw new Error(m); };
  const gcd = (x,y) => {
    x=x<0n?-x:x; y=y<0n?-y:y;
    while(y!==0n) [x,y]=[y,x%y];
    return x;
  };
  const lcm = (x,y) => x*y/gcd(x,y);
  function rational(value) {
    if(typeof value==="number") need(Number.isSafeInteger(value),"Unsafe numerical coefficient");
    else need(typeof value==="string" && value.length>0 && value.length<=256,"Invalid number");
    const s=String(value);
    if(/^[+-]?\d+\/\d+$/.test(s)){
      const [a,b]=s.split("/").map(BigInt);
      need(b>0n);
      const h=gcd(a,b);return [a/h,b/h];
    }
    const p=/^([+-]?)(\d*)(?:\.(\d*))?(?:[eE]([+-]?\d{1,3}))?$/.exec(s);
    need(p && (p[2]||p[3]),"Use a decimal or a fraction");
    const f=p[3]||"", exp=Number(p[4]||0)-f.length;
    need(Math.abs(exp)<=512);
    const y=BigInt((p[2]||"0")+f)*(p[1]==="-"?-1n:1n);
    const a=exp<0?y:y*10n**BigInt(exp), b=exp<0?10n**BigInt(-exp):1n;
    const h=gcd(a,b);return [a/h,b/h];
  }
  function common(xs) {
    const v=xs.map(rational);
    const d=v.reduce((l,t)=>lcm(l,t[1]),1n);
    return [v.map(([a,b])=>a*(d/b)),d];
  }
  function compare(a,b) {
    const [x,y]=rational(a),[v,w]=rational(b);
    const diff=x*w-y*v;
    return diff<0n?-1:diff>0n?1:0;
  }
  function num(a) {const [x,y]=rational(a);return Number(x)/Number(y);}
  function signed(v,n) {
    need(Array.isArray(v)&&v.length===n&&v.every(Number.isSafeInteger),"Bad witness vector");
    return v.map(t=>BigInt(t));
  }
  function add(a,b){return [a[0]+b[0],a[1]+b[1]];}
  function sub(a,b){return [a[0]-b[0],a[1]-b[1]];}
  function mul(a,b){return [a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];}
  function conj(a){return [a[0],-a[1]];}
  function scale(s,a){return [s*a[0],s*a[1]];}
  function sq(a){return a[0]*a[0]+a[1]*a[1];}
  const matrix = v => [[v[0],v[1]],[v[2],v[3]],[v[4],v[5]],[v[6],v[7]]];
  function read(record) {
    need(Array.isArray(record.S)&&record.S.length===4&&record.S.every(c=>Array.isArray(c)&&c.length===2));
    need(Array.isArray(record.g)&&record.g.length===2);
    need(compare(record.tau2,"1/10")===0,"Only the 10 dB power mask is supported here");
    const [v,z]=common(record.S.flat().concat(record.delta));
    const [g,m]=common(record.g);
    const n=2n*z,d=2n*v[8],s=matrix(v.map(a=>2n*a));
    need(d>=0n&&sq(g)<m*m,"Invalid budget or load");
    return {s,n,d,g,m};
  }
  function strict([a,b,c,d],radius) {
    const x=radius*radius-sq(a)-sq(c);
    const y=radius*radius-sq(b)-sq(d);
    const z=add(mul(conj(a),b),mul(conj(c),d));
    return x>0n&&y>0n&&x*y>sq(z);
  }
  function point(data,value) {
    const {s,n,d,g,m}=data;
    const q=signed(value,6);
    const X=matrix(q.slice(0,4).concat(q.slice(2)));
    need(strict(X,U),"The proposed model fails strict passivity");
    need(strict(X.map((v,j)=>sub(scale(n,v),scale(U,s[j]))),d*U),"The model misses the error budget");
    const [a,b,c,f]=X;
    const D=sub([m*U,0n],mul(g,f));
    const N=add(mul(a,D),mul(g,mul(b,c)));
    const e=10n*sq(N)-U*U*sq(D);
    need(e!==0n&&sq(D)>0n,"Equality is unresolved");
    return e<0n?"clear":"short";
  }
  function ceilSqrt(x){
    need(x>=0n);
    if(x<=1n) return x;
    let s=1n<<BigInt(Math.ceil(x.toString(2).length/2));
    while(true){
      const t=(s+x/s)/2n;
      if(t>=s) return s*s===x?s:s+1n;
      s=t;
    }
  }
  const PREC=10n**36n;
  function nuclear(m) {
    const [a,b,c,d]=m;
    const tr=m.reduce((s,z)=>s+sq(z),0n);
    const det=sub(mul(a,d),mul(b,c));
    const p=PREC*PREC;
    return ceilSqrt(tr*p+2n*ceilSqrt(sq(det)*p*p));
  }
  function separates(context,lo,normal) {
    if(compare(lo,"0")===0){need(normal.length===0);return;}
    const {s,n,d}=read({...context,delta:lo});
    const v=signed(normal,8);
    const Y=matrix(v.map(t=>2n*t));
    const b=[v[2]+v[4],v[3]+v[5]];
    const P=[Y[0],b,b,Y[3]];
    let h=0n;
    for(let i=0;i<4;i++) h+=mul(conj(Y[i]),s[i])[0];
    need(h*PREC>n*nuclear(P)+d*nuclear(Y),"The exclusion below the first model is unsupported");
  }
  function inner(x,y){
    return add(mul(conj(x[0]),y[0]),mul(conj(x[1]),y[1]));
  }
  function disk(data,cut){
    let {s,n,d,g,m}=data;
    need(sq(sub([m*n,0n],mul(g,s[3])))>=d*d*sq(g),"Not in the supported convex regime");
    let r=d*d;
    let w;
    if(cut==="reciprocal"){
      const z=add(s[1],s[2]).map(t=>t/2n);
      r-=sq(sub(s[1],z));
      need(r>=0n);
      s=[s[0],z,z,s[3]];
      w=[0n,0n,0n,0n,1n,0n,0n,0n];
    } else {
      w=signed(cut,8);
    }
    need(w.some(x=>x!==0n),"Zero disk weights");
    const basis=[
      [[ONE,ZERO],[ZERO,ZERO]],[[ZERO,ONE],[ONE,ZERO]],
      [[ZERO,ZERO],[ZERO,ONE]],[[ZERO,ZERO],[ZERO,ZERO]]
    ];
    // Each coefficient represents two columns of the three wave maps.
    const C=basis.map((Y,k)=>Y.map(([a,b],col)=>{
      const x=k===3&&col===0?[m,0n]:ZERO;
      const t=add(k===3&&col===1?[m,0n]:ZERO,mul(g,b));
      const out=[scale(n*m,a),scale(n*m,b)];
      const residual=out.map((z,j)=>sub(z,add(mul(s[2*j],x),mul(s[2*j+1],t))));
      return [out,[x,t],residual];
    }));
    let H=Array.from({length:4},()=>Array.from({length:4},()=>ZERO));
    for(let q=0;q<2;q++){
      const [a,b,c,d2]=w.slice(4*q,4*q+4);
      need(a>=0n&&d2>=0n&&a*d2>=b*b+c*c,"Indefinite disk weight");
      const W=[[[a,0n],[b,c]],[[b,-c],[d2,0n]]];
      for(let j=0;j<4;j++)for(let k=0;k<4;k++){
        let v=ZERO;
        for(let i=0;i<2;i++)for(let l=0;l<2;l++){
          const x=C[j][i],y=C[k][l];
          const z=sub(inner(x[2*q],y[2*q]),scale(q===0?n*n:r,inner(x[1],y[1])));
          v=add(v,mul(z,W[l][i]));
        }
        H[j][k]=add(H[j][k],v);
      }
    }
    for(const j of [2,1]){
      const [a,b]=H[j][j];
      need(a>=0n&&b===0n);
      if(a===0n){ need(H[j].every(v=>sq(v)===0n));continue; }
      H=H.map((row,k)=>row.map((v,l)=>sub(scale(a,v),mul(H[k][j],H[j][l]))));
    }
    need(H[0][0][0]>=0n && H[3][3][1]===0n);
    const [x,y]=H[0][3];
    return [20n*x,20n*y,-H[0][0][0]-10n*H[3][3][0]];
  }
  function outside(planes) {
    // At |w|²=1/10 only a planar half-plane intersection remains.
    const P=[];
    for(const [a,b,c] of planes){
      if(a===0n&&b===0n){if(c<0n)return true;continue;}
      P.push([a,b,c]);
    }
    if(!P.length) return false;
    let near=false,far=false;
    const test=(x,y,n)=>{
      if(n===0n)return;
      if(n<0n){x=-x;y=-y;n=-n;}
      if(P.every(([a,b,c])=>a*x+b*y<=c*n)){
        const sign=10n*(x*x+y*y)-n*n;
        if(sign<=0n) near=true;
        if(sign>=0n) far=true;
      }
    };
    test(0n,0n,1n);
    for(let i=0;i<P.length;i++){
      const [a,b,c]=P[i];
      if(P.every(([d,e])=>d*b-e*a<=0n)||P.every(([d,e])=>d*b-e*a>=0n))far=true;
      test(a*c,b*c,a*a+b*b);
      for(let j=0;j<i;j++){
        const [u,v,w]=P[j];
        test(c*v-b*w,a*w-c*u,a*v-b*u);
      }
    }
    return !(near&&far);
  }
  function fixed(context,delta,proof) {
    need(proof.v==="portbounds.disk.v1");
    const data=read({...context,delta});
    const pts=proof.points.map(z=>point(data,z));
    if(proof.label==="both"){
      need(pts.join(",")==="clear,short"&&proof.cuts.length===0,"Opposite evidence did not verify");
    } else if(proof.label==="clear"||proof.label==="short"){
      need(pts.length===1&&pts[0]===proof.label);
      need(proof.cuts.length>=1&&proof.cuts.length<=64);
      need(outside(proof.cuts.map(z=>disk(data,z))),"The threshold remains possible");
    } else {
      throw new Error("Unproven decision");
    }
    return proof.label;
  }
  function verify(entry) {
    need(entry.v==="portbounds.margin.v1");
    const {context:c,first:f,change:t}=entry;
    need(compare(f.lo,"0")>=0&&compare(f.lo,f.hi)<0);
    need(compare(f.hi,t.lo)<=0&&compare(t.lo,t.hi)<0);
    separates(c,f.lo,f.normal);
    need(point(read({...c,delta:f.hi}),f.point)===f.side);
    need(fixed(c,t.lo,t.stable)===f.side);
    need(fixed(c,t.hi,t.pair)==="both");
    return true;
  }
  function at(entry,delta){
    const {first:f,change:t}=entry;
    need(compare(delta,"0")>=0,"Negative radius");
    if(compare(f.lo,"0")>0&&compare(delta,f.lo)<=0)return "empty";
    if(compare(delta,t.hi)>=0)return "both";
    if(compare(delta,f.hi)>=0&&compare(delta,t.lo)<=0)return f.side;
    return "open";
  }
  function projection(u) {
    need(Number.isInteger(u)&&u>=0&&u<=1000);
    // Rational half-angle t=u/1000. The squared reflection numerator is
    // 125 + 44 cos(2 theta), and the denominator is 1600.
    const n=BigInt(u)**2n,m=1000000n;
    const b=(m+n)**2n;
    const a=m*m-6n*m*n+n*n;
    const side=44n*a<=35n*b?"clear":"short";
    const re=Number(a)/Number(b);
    const im=-4*(u/1000)*(1-(u/1000)**2)/(1+(u/1000)**2)**2;
    return {side,re,im,angle:360*Math.atan(u/1000)/Math.PI,
      w:[.275+.05*re,.05*im],power:(125+44*re)/1600};
  }
  return Object.freeze({at,compare,num,verify,fixed,read,point,outside,projection});
})();
if(typeof module!=="undefined"&&module.exports) module.exports=PortProof;
