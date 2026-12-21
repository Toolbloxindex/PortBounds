/* Circuit view and plotting helpers. Only formatted readouts use binary floating point. */
"use strict";
const PortUI=(()=>{
 const P=typeof PortProof!=="undefined"?PortProof:require("./proof.js");
 const maximum="0.5";
 const U=100000000000000;
 const plus=([a,b],[c,d])=>[a+c,b+d],times=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
 const quotient=([a,b],[c,d])=>[(a*c+b*d)/(c*c+d*d),(b*c-a*d)/(c*c+d*d)];
 const power=a=>a[0]*a[0]+a[1]*a[1];
 function reflection(m,g){
   return plus(m[0],quotient(times(g,times(m[1],m[2])),plus([1,0],times([-1,0],times(g,m[3])))));
 }
 const compact=(a,k=3)=>(Math.abs(a)<.5*10**(-k)?0:a).toFixed(k).replace("-","−");
 const logPower=p=>p===0?"∞":compact(-10*Math.log10(p),3);
 const signed=(x,k=4)=>compact(x[0],k)+(x[1]<0&&Math.abs(x[1])>=.5*10**(-k)?" − ":" + ")+compact(Math.abs(x[1]),k)+"i";
 function vec(z){
   const q=z.map(x=>x/U);
   return [[q[0],q[1]],[q[2],q[3]],[q[2],q[3]],[q[4],q[5]]];
 }
 const real=p=>p.map(x=>x.map(P.num));
 function matrixText(m){return "["+signed(m[0],7)+"    "+signed(m[1],7)+"]\n["+signed(m[2],7)+"    "+signed(m[3],7)+"]";}
 const decimal=x=>{
   const y=P.num(x).toFixed(12);
   if(P.compare(y,x)!==0) throw new RangeError("The exact decimal endpoint was lost");
   return y;
 };
 function checked(dataset){
   if(dataset.cases.length!==2)throw new Error("Missing observation");
   let checks=0,examples=0;
   for(const c of dataset.cases) {
     if(!["215.75","186.75"].includes(c.ghz)||!Object.hasOwn(c.targets,c.defaultLoad))throw new Error("Example labels do not match");
     if(P.compare(c.repeat,c.repeatLo)<0||P.compare(c.repeat,maximum)>0)throw new Error("Invalid repeat scale");
     for(const z of [25,50,100]){
       const {entry,examples:more}=c.targets[z];
       if(!P.verify(entry))throw new Error("Unverified bracket");
       const g=entry.context.g;
       if(P.compare(g[0],({25:"-1/3",50:"0",100:"1/3"})[z])!==0||P.compare(g[1],"0")!==0)throw new Error("Incorrect load");
       for(const t of [entry.change,entry.first])for(const x of [t.lo,t.hi])decimal(x);
       if(P.compare(entry.change.hi,maximum)>=0)throw new Error("Missing display range");
       for(const e of more){
         if(P.compare(e.radius,entry.change.hi)<0||P.fixed(entry.context,e.radius,e.proof)!=="both")throw new Error("Invalid expanded witness pair");
         examples++;
       }
       checks++;
     }
   }
   return {checks,examples};
 }
 function valid(text){
   if(typeof text!=="string"||text.length>24||!/^(?:\d+(?:\.\d*)?|\.\d+)$/.test(text))return false;
   return P.compare(text,"0")>=0&&P.compare(text,maximum)<=0;
 }
 function choose(rec,load,delta){
   if(!valid(delta)||![25,50,100].includes(load))throw new RangeError("Choose a load and a budget between 0 and 0.5");
   const {entry:e,examples}=rec.targets[String(load)];
   const state=P.at(e,delta),first=e.first,change=e.change;
   const source=real(e.context.S),g=e.context.g.map(P.num);
   const measured=reflection(source,g);
   const evidence=[];
   const add=z=>{
     const side=P.point(P.read({...e.context,delta}),z);
     const mat=vec(z),w=reflection(mat,g);
     evidence.push({side,mat,w,power:power(w)});
   };
   if(state==="both"){
     // Prefer the most widely separated certified pair at or below this budget.
     let best=-1,pair;
     for(const candidate of [change.pair,...examples.filter(s=>P.compare(s.radius,delta)<=0).map(e=>e.proof)]){
       const w=candidate.points.map(z=>reflection(vec(z),g));
       const d=Math.hypot(w[0][0]-w[1][0],w[0][1]-w[1][1]);
       if(d>best){best=d;pair=candidate.points;}
     }
     pair.forEach(add);
   } else if(state==="clear"||state==="short")add(first.point);
   else if(state==="open"&&P.compare(delta,first.hi)>=0)add(first.point);
   return {record:rec,load,delta,state,e,source,measured,evidence};
 }

 const addText=(x,y,label,size=13,color="#c1d9d8",anchor="middle",extra="")=>'<text x="'+x+'" y="'+y+'" font-size="'+size+'" fill="'+color+'" text-anchor="'+anchor+'" '+extra+'>'+label+'</text>';
 function line(x1,y1,x2,y2,stroke,w=1,dash=""){
   return '<path d="M'+x1+' '+y1+'L'+x2+' '+y2+'" stroke="'+stroke+'" stroke-width="'+w+'" fill="none"'+(dash?' stroke-dasharray="'+dash+'"':'')+'/>';
 }
 function dot(x,y,kind,size=5){
   const outline=' stroke="#103039" stroke-width="1.6"';
   if(kind==="clear")return '<circle cx="'+x+'" cy="'+y+'" r="'+size+'" fill="#86f0cd"'+outline+'/>';
   if(kind==="short")return '<rect x="'+(x-size)+'" y="'+(y-size)+'" width="'+(2*size)+'" height="'+(2*size)+'" rx="1" fill="#ffb380"'+outline+'/>';
   return '<path d="M'+x+' '+(y-size-2)+'l'+(size+2)+' '+(size+2)+' '+(-size-2)+' '+(size+2)+' '+(-size-2)+' '+(-size-2)+'Z" fill="#103039" stroke="#fff" stroke-width="1.7"/>';
 }
 function coordinateTransform(x,y,scale,focus=[0,0]){
   return w=>[x+scale*(w[0]-focus[0]),y-scale*(w[1]-focus[1])];
 }
 function boundary(map,scale,id){
   const [x,y]=map([0,0]),r=scale/Math.sqrt(10);
   return '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="url(#'+id+')" stroke="#e0f6f0" stroke-width="1.45"/>';
 }
 function shades(id){
   return '<linearGradient id="'+id+'" x1="0" x2="0" y1="0" y2="1"><stop offset="0%" stop-color="#57d2be" stop-opacity=".18"/><stop offset="100%" stop-color="#43ceb4" stop-opacity=".08"/></linearGradient>';
 }
 function plane(model,compact=false){
   const width=compact?340:570,height=compact?590:337;
   const cx=compact?170:160, cy=161, scale=352;
   const origin=coordinateTransform(cx,cy,scale);
   const marks=[...model.evidence.map(q=>({v:q.w,kind:q.side})),{v:model.measured,kind:"measured"}];
   const points=marks.map(z=>z.v);
   const center=[0,1].map(d=>{
     const x=points.map(v=>v[d]);return (Math.max(...x)+Math.min(...x))/2;
   });
   const extent=Math.max(...points.flatMap(p=>p.map((x,j)=>Math.abs(x-center[j]))));
   const span=Math.max(.001,2.7*extent);
   const size=compact?208:202,zx=compact?170:453,zy=compact?442:155;
   const scale2=size/span,loc=coordinateTransform(zx,zy,scale2,center);
   const [a,b]=origin(center);
   const clip='<clipPath id="localBox"><rect x="'+(zx-size/2)+'" y="'+(zy-size/2)+'" width="'+size+'" height="'+size+'" rx="10"/></clipPath>';
   let s='<defs>'+shades("water")+clip+'</defs>';
   s+=boundary(origin,scale,"water");
   for(const k of [-.3,-.2,-.1,0,.1,.2,.3]){
     const [x,y]=origin([k,k]),stroke=k===0?"#709398":"#355960";
     s+=line(x,cy-129,x,cy+129,stroke,1);
     s+=line(cx-138,y,cx+138,y,stroke,1);
     if(k===-.3||k===0||k===.3)s+=addText(x,cy+147,k<0?"−0.3":k===0?"0":"0.3",13);
   }
   s+=addText(cx,19,"Imaginary",13)+addText(cx,cy+166,"Real",13);
   s+=addText(cx-116,cy-101,"+0.3",12,"#c1d9d8","end")+addText(cx-116,cy+110,"−0.3",12,"#c1d9d8","end");
   const side=Math.max(22,span*scale);
   s+='<rect x="'+(a-side/2)+'" y="'+(b-side/2)+'" width="'+side+'" height="'+side+'" fill="none" stroke="#b3d4d7" stroke-width="1.1" stroke-dasharray="3 4" rx="3"/>';
   for(const map of [origin,loc]){
     if(map===loc){
       s+=addText(zx,zy-size/2-19,"Local detail",15,"#f0fcf8","middle",'font-weight="600"');
       s+='<g clip-path="url(#localBox)"><rect x="'+(zx-size/2)+'" y="'+(zy-size/2)+'" width="'+size+'" height="'+size+'" fill="#092832"/>'+boundary(map,scale2,"water");
       for(const off of [-1,0,1]){
          s+=line(zx+off*size/4,zy-size/2,zx+off*size/4,zy+size/2,"#30515b",.7);
          s+=line(zx-size/2,zy+off*size/4,zx+size/2,zy+off*size/4,"#30515b",.7);
       }
     }
     if(model.evidence.length===2)s+=line(...map(points[0]),...map(points[1]),"#f2eee3",1.3,"3 3");
     // Raw measurement is a reference. Draw it first so it never hides the fitted models.
     s+=dot(...map(model.measured),"measured",map===loc?7:5);
     for(const m of model.evidence)s+=dot(...map(m.w),m.side,map===loc?6.6:4.7);
     if(map===loc){
       s+='</g><rect x="'+(zx-size/2)+'" y="'+(zy-size/2)+'" width="'+size+'" height="'+size+'" rx="10" stroke="#72959b" fill="none"/>';
       s+=addText(zx,zy+size/2+21,"Width "+compactNumber(span)+" Γ units",13);
       s+=addText(zx,zy+size/2+40,"Center "+signed(center,4),12);
     }
   }
   return {viewBox:"0 0 "+width+" "+height,content:s};
 }
 function compactNumber(x){return x.toPrecision(3);}
 function strip(m,compact=false){
   const w=compact?380:1000,edge=18,span=w-2*edge,h=compact?112:87;
   const fx=v=>edge+span*P.num(v)/P.num(maximum);
   const f=m.e.first,t=m.e.change;
   const one=fx(f.hi),two=fx(t.hi),v=fx(m.delta);
   const y=25;
   let ink='<defs><clipPath id="axis"><rect x="'+edge+'" y="'+y+'" width="'+span+'" height="15" rx="5"/></clipPath></defs>';
   ink+='<g clip-path="url(#axis)">';
   function band(lo,hi,color){if(hi>lo)ink+='<rect x="'+lo+'" y="'+y+'" width="'+(hi-lo)+'" height="15" fill="'+color+'"/>';}
   band(edge,one,"#9caaaa"); band(one,two,f.side==="clear"?"#07866f":"#b45b2a");band(two,w-edge,"#7164aa");ink+='</g>';
   for(let i=0;i<6;i++)ink+=addText(edge+i*span/5,y+35,(i/10).toFixed(1),compact?13:12,"#526b6e");
   for(const p of [one,two])ink+=line(p,19,p,45,"#253d40",1.1);
   const xpos=Math.min(w-50,Math.max(50,v));
   ink+=line(v,y-5,v,y+19,"#142c32",2);
   ink+=addText(xpos,14,"δ "+P.num(m.delta).toFixed(5),13,"#12353c","middle",'font-weight="650"')+'<circle cx="'+v+'" cy="'+(y+7.5)+'" r="5.4" fill="white" stroke="#0f3036" stroke-width="2.4"/>';
   for(const [x,color,label] of [[edge,"#9caaaa","No model"],[compact?132:166,f.side==="clear"?"#07866f":"#b45b2a",f.side==="clear"?"All clear":"All short"],[compact?242:322,"#7164aa","Both possible"]]){
     ink+='<circle cx="'+(x+4)+'" cy="79" r="4.3" fill="'+color+'"/>'+addText(x+15,83,label,13,"#456168","start");
   }
   if(compact)ink+=addText(18,106,"The two boundaries may coincide at this scale.",12,"#5a7476","start");
   return {viewBox:"0 0 "+w+" "+h,content:ink};
 }

 function jump(t,compact=false){
    const w=compact?380:570,h=compact?267:310,cx=w/2,cy=h*.40;
    const scale=(w-77)/.135;
    const map=coordinateTransform(cx,cy,scale,[.275,-.011]);
    const [xa,y]=map([.225,0]),xb=map([.325,0])[0];
    const state=P.projection(t);
    const [x0,y0]=map([0,0]);
    let s='<defs>'+shades("passshade")+'<clipPath id="arcRect"><rect x="14" y="12" width="'+(w-28)+'" height="'+(h-34)+'" rx="8"/></clipPath></defs>';
    s+='<g clip-path="url(#arcRect)">'+boundary(map,scale,"passshade")+'</g>';
    for(const re of [.225,.25,.275,.30,.325]){
      const x=map([re,0])[0];
      s+=line(x,47,x,h-38,"#41636c",.8);
      s+=addText(x,h-12,re.toFixed(3),compact?13:14);
    }
    s+=line(24,y,w-24,y,"#93b7b7");
    s+='<path d="M'+xa+' '+y+'A'+(.05*scale)+' '+(.05*scale)+' 0 0 0 '+xb+' '+y+'" fill="none" stroke="#90cdc0" stroke-width="2.8" stroke-dasharray="4 3"/>';
    const [ux,uy]=map(state.w);
    s+=dot(xa,y,"clear",5.5)+dot(xb,y,"short",5.5);
    s+=addText(xb,y-17,"Real",14,"#ffd0ab")+addText(xa,y-17,"−i",14,"#acf7d8");
    s+=addText(28,30,"Clears 10 dB",14,"#b8e4d6","start");
    s+=addText(w-23,30,"Short",14,"#ffcfad","end");
    s+=line(cx,y,ux,uy,"#edfcf7",1.3);
    s+='<circle cx="'+cx+'" cy="'+y+'" r="3" fill="#e1faee"/><circle cx="'+ux+'" cy="'+uy+'" r="10.5" stroke="#fff" stroke-width="1.8" fill="#102f39"/>'+dot(ux,uy,state.side,6.4);
    s+=addText(cx,y-14,"Re Γ",13);
    return {viewBox:"0 0 "+w+" "+h,content:s};
 }
 function percent(p){
   if(p===.1)return "10%";
   for(let k=3;k<=12;k++){
     const x=compact(100*p,k);
     if(Number(x)!==10)return x+"%";
   }
   return "≈10%";
 }
 function reading(label,value,sub,cls=""){
   return '<div class="'+cls+'"><small>'+label+'</small><b>'+value+'</b><small>'+sub+'</small></div>';
 }
 function witnessCards(m){
   if(!m.evidence.length)return reading("Measured matrix",percent(power(m.measured)),"Reference only. This matrix need not meet the constraints.");
   return m.evidence.map(q=>{
     const tag=q.side==="clear"?"Clears":"Falls short";
     const label=logPower(q.power)==="10.000"?"≈10 dB":logPower(q.power)+" dB";
     return reading(tag+" · "+label,percent(q.power),"Γ = "+signed(q.w,5),q.side==="clear"?"ok":"no");
   }).join("");
 }
 function matrices(m){
   const recs=[["Measured S",m.source],...m.evidence.map((v,i)=>["Model "+(i+1)+(v.side==="clear"?" · clears":" · falls short"),v.mat])];
   return recs.map(([tag,x])=>'<div class="matrixSheet"><h3>'+tag+'</h3><pre class="matrixText">'+matrixText(x)+'</pre></div>').join("");
 }
 function decision(m){
   return ({
    empty:["No feasible fit","The budget is too small","No reciprocal passive matrix fits the measurement within this error budget. Increase δ to the first supported value."],
    clear:["Stable decision","Every model clears 10 dB","All admissible models reflect at most 10% of incident power. One verified example is shown."],
    short:["Stable decision","Every model falls short","All admissible models reflect more than 10% of incident power. One verified example is shown."],
    both:["Decision changes","Both answers are possible","Two matrices fit this same measurement within δ. One clears the 10 dB threshold and the other falls short."],
    open:["Precision limit","Not resolved here","This value falls inside a narrow certified bracket. Inspect the endpoints below. The rounded plot cannot decide the result."]
   })[m.state];
 }
 function describe(m){
   const f=m.e.first,t=m.e.change;
   const lower=P.compare(m.delta,f.hi)>=0;
   let explanation="The diamond marks the original measurement. ";
   if(m.evidence.length>0){
     const close=m.evidence.length===2&&Math.hypot(m.evidence[0].w[0]-m.evidence[1].w[0],m.evidence[0].w[1]-m.evidence[1].w[1])<.003;
     explanation+=close?"These two examples nearly coincide at full scale. The verdict uses exact arithmetic.":"The points are verified examples. More extreme values may exist. The pale disk clears 10 dB.";
   }else explanation+="The shaded disk clears 10 dB. No admissible witness is shown for this budget.";
   const counts=t.stable.cuts.length;
   const reason=lower?"A model fits at the first upper endpoint. The lower crossing certificate uses "+counts+" weighted "+(counts===1?"disk":"disks")+".":"The separation proof rules out every candidate up to the lower endpoint of the first bracket.";
   return {explanation,note:"Matrices above are rounded to seven places. "+reason+" The labels and exact input numbers travel with the saved brackets."};
 }
 const fields=["source","family","group","load_ohm","budget_hundredths","files","incompatible","early_clear","early_short","early_pairs","hard","both","clear","short","new_stable","extension","local_pairs","conic_matched"];
 const FMT=n=>n.toLocaleString("en-US");
 const groups=["avx0","avx1","avx3","avx4","clay","reference","device1","device2"];
 function census(records,group="all",load=0,d=0){
    const labels=new Set(),a=Array(13).fill(0);
    if(!Array.isArray(records)||records.length!==48)throw Error("Study matrix incomplete");
    const keys=new Set();
    const lines=[fields.join(",")];
    for(const row of records){
       if(!Array.isArray(row)||row.length!==fields.length||!row.slice(3).every(n=>Number.isSafeInteger(n)&&n>=0&&n<=250000))throw Error("Study count invalid");
       const [src,fam,id,z,r,n,bad,low,high,pair,hard,both,clear,short,additional,extended,local,conic]=row;
       const team=id.startsWith("avx")?"avx":id==="clay"?"clay":"lab";
       if(!groups.includes(id)||src!==team||fam!==(team==="lab"?"switch":id)||![25,50,100].includes(z)||![1,5].includes(r)||!n)throw Error("Study index invalid");
       const key=[id,z,r].join("-");
       if(keys.has(key)||hard!==both+clear+short||additional>clear+short||extended>additional||conic!==hard||local>both)throw Error("Contradictory study cells");
       keys.add(key);
       if((group!=="all"&&id!==group&&src!==group)||(load&&load!==z)||(d&&d!==r))continue;
       lines.push(row.join(","));
       for(let i=0;i<a.length;i++) if(i||!labels.has(id))a[i]+=row[i+5];
       labels.add(id);
    }
    const [files,bad,low,high,pair,hard,both,clear,short,additional,extended,local,conic]=a;
    const total=bad+low+high+pair+hard;
    if(!total || (group==="all"&&!load&&!d&&[files,total,hard,both,clear,short,additional,extended].join()!=[121,246816,723,308,389,26,200,51].join()))throw Error("Study totals differ");
    return {files,bad,low,high,pair,hard,both,clear,short,additional,extended,local,conic,total,csv:lines.join("\r\n")+"\r\n"};
 }
 function comparisons(c){
   const series=(title,rows,n,tail)=>{
     const width=x=>n?(100*x/n).toFixed(6):"0";
     return '<section><h2>'+title+'</h2><div class="segment" aria-hidden="true">'+rows.map(([x,_,color])=>'<i style="width:'+width(x)+'%;background:'+color+'"></i>').join("")+'</div>'+rows.map(([x,label,color])=>'<div class="studyline"><i style="background:'+color+'"></i><span>'+label+'</span><b>'+FMT(x)+'</b></div>').join("")+'<p>'+tail+'</p></section>';
   };
   const news=c.hard?FMT(c.additional)+" stable decisions go beyond the stronger scalar bounds. Of those, "+FMT(c.extended)+" extend a sampled run with the same verdict.":"No decisions needed the full solver.";
   return '<div class="studyBlock">'+series("All sampled decisions",[[c.low+c.high,"Already stable","#1e6764"],[c.pair,"Two models already found","#779cba"],[c.bad,"No fit in the numerical screen","#d6ae6e"],[c.hard,"Unresolved after first pass","#b04924"]],c.total,"The first pass settles "+(100*(1-c.hard/c.total)).toFixed(2)+"% of this selection. A numerical incompatibility flags the budget for review.")+series("Cases left open",[[c.clear,"Every model clears 10 dB","#137861"],[c.short,"Every model falls short","#bc512b"],[c.both,"Two models disagree","#44769d"]],c.hard,news)+'</div>';
 }
 return Object.freeze({census,comparisons,checked,choose,valid,decimal,plane,strip,jump,matrices,witnessCards,describe,decision,reflection,power,signed,reading,percent,logPower,maximum});
})();
if(typeof module!=="undefined"&&module.exports)module.exports=PortUI;

if(typeof document!=="undefined"){
 const A=PortUI;
 const $=id=>document.getElementById(id);
 const write=(id,value)=>{$(id).textContent=value;};
 const fail=e=>{
   $("error").hidden=false;
   write("error","Verification stopped. Please open a fresh, complete copy. "+String(e.message).slice(0,140));
   write("verification","Check failed");
   $("app").hidden=true;
 };
 try{
   const source=JSON.parse($("data").textContent);
   const audit=A.checked(source);
   const labels=new Set(source.cases.map(c=>c.ghz));if(labels.size!==2)throw new Error("Repeated example");
   const fit=window.matchMedia("(max-width:530px)");
   const buttons=(id,fn)=>$(id).querySelectorAll("button").forEach(fn);
   const press=(button,test)=>button.setAttribute("aria-pressed",test?"true":"false");
   const svg=(id,part)=>{$(id).setAttribute("viewBox",part.viewBox);$(id).innerHTML=part.content;};
   const range=v=>A.decimal(v.lo)+" – "+A.decimal(v.hi);
   let item=source.cases[0],load=item.defaultLoad,delta=item.repeat,view;
   function fire(fn){return (...args)=>{try{return fn(...args);}catch(e){fail(e);}};}
   function update(d){
     const key=String(d).trim();
     if(!A.valid(key)){
       $("numberError").hidden=false;
       write("numberError","Enter a decimal from 0 to 0.5. The chart keeps the previous valid value.");
       $("delta").setAttribute("aria-invalid","true");
       $("export").disabled=true;
       return;
     }
     $("delta").removeAttribute("aria-invalid");$("numberError").hidden=true;$("export").disabled=false;
     delta=key;
     const m=A.choose(item,load,key);view=m;
     const [a,b,c]=A.decision(m);
     $("result").dataset.state=m.state;
     write("resultTag",a);write("verdict",b);write("explain",c);
     $("budget").value=key;
     if($("delta").value!==key)$("delta").value=key;
     $("budget").setAttribute("aria-valuetext",key+" spectral norm");
     write("loadLabel",item.ghz+" GHz  ·  "+load+" Ω");
     buttons("frequencies",b=>press(b,b.dataset.ghz===item.ghz));
     buttons("loads",b=>press(b,Number(b.dataset.load)===load));
     buttons("presets",b=>press(b,PortProof.compare(key,b.dataset.amount==="repeat"?item.repeat:b.dataset.amount)===0));
     const compact=fit.matches;
     svg("plane",A.plane(m,compact));svg("strip",A.strip(m,compact));
     write("maxLabel",A.maximum);
     write("repeatText","Repeat scale "+item.repeat+" from another specimen. This example carries no coverage probability.");
     $("witnessCards").innerHTML=A.witnessCards(m);
     const desc=A.describe(m);
     write("plotNote",desc.explanation);
     write("floorRange",range(m.e.first));write("switchRange",range(m.e.change));
     write("equation","Γ = X₁₁ + g X₁₂X₂₁ / (1 − g X₂₂)   ·   g = "+m.e.context.g[0]+"   ·   δ = "+key);
     $("matrixCards").innerHTML=A.matrices(m);
     write("certNote",desc.note+" Frequency "+item.ghz+" GHz. Positive-frequency index "+item.positiveIndex+". File "+item.name+". Source file SHA-256 "+item.sha+".");
   }
   function pick(index){
     item=source.cases[index];load=item.defaultLoad;
     update(item.repeat);
   }
   for(const [index,c] of source.cases.entries()){
     const b=document.createElement("button");
     b.dataset.ghz=c.ghz;b.textContent=c.ghz+" GHz";
     b.onclick=fire(()=>pick(index));
     $("frequencies").append(b);
   }
   buttons("loads",b=>b.onclick=fire(()=>{load=Number(b.dataset.load);update(delta);}));
   buttons("presets",b=>b.onclick=fire(()=>update(b.dataset.amount==="repeat"?item.repeat:b.dataset.amount)));
   $("delta").oninput=fire(()=>update($("delta").value));
   $("delta").onkeydown=fire(ev=>{if(ev.key==="Escape")update(delta);});
   $("budget").oninput=fire(()=>update(Number($("budget").value).toFixed(6)));
   $("reset").onclick=fire(()=>pick(0));
   function endpoint(which){
     update(A.decimal(view.e[which].hi));
     $("verdict").scrollIntoView({block:"nearest"});
   }
   $("toFirst").onclick=fire(()=>endpoint("first"));
   $("toSwitch").onclick=fire(()=>endpoint("change"));
   $("export").onclick=fire(()=>{
     const blob=new Blob([JSON.stringify(view.e,null,2)+"\n"],{type:"application/json"});
     const target=URL.createObjectURL(blob);
     const link=document.createElement("a");link.href=target;
     link.download="PortBounds-"+item.ghz.replace(".","_")+"GHz-"+load+"ohm.json";
     document.body.append(link);link.click();link.remove();
     setTimeout(()=>URL.revokeObjectURL(target),1200);
   });
   const credit=$("credit");
   const src=source.source;
   if(src.source!=="https://doi.org/10.5281/zenodo.22658069"||src.license!=="https://creativecommons.org/licenses/by/4.0/")throw new Error("Source record differs");
   function ref(name,url){
     const a=document.createElement("a");a.textContent=name;a.href=url;
     a.target="_blank";a.rel="noopener noreferrer";return a;
   }
   credit.append("Measurements by "+src.authors+". ",ref("Source archive",src.source)," · ",ref("CC BY 4.0",src.license),". "+src.changes);
   function jump(){
     const p=Number($("power").value),i=Number($("angle").value);
     const z=PortProof.projection(i);
     const epsilon=10**(-p);
     write("epsText","10"+String(-p).split("").map(k=>k==="-"?"⁻":"⁰¹²³⁴⁵⁶⁷⁸⁹"[+k]).join(""));
     write("angleText",(i?"−":"")+z.angle.toFixed(2)+"°");
     $("power").setAttribute("aria-valuetext","10 to the power minus "+p);
     $("angle").setAttribute("aria-valuetext",(-z.angle).toFixed(2)+" degrees");
     press($("pathA"),i===0);press($("pathB"),i===1000);
     $("jumpResult").dataset.state=z.side;
     write("jumpVerdict",z.side==="clear"?"Clears 10 dB":"Falls short of 10 dB");
     write("jumpText","The fitted model reflects "+A.percent(z.power)+" of incident power. Return loss is "+A.logPower(z.power)+" dB at Γ = "+A.signed(z.w,5)+".");
     svg("jumpPlane",A.jump(i,fit.matches));
     $("separations").innerHTML=A.reading("Input distance",(Math.SQRT2*epsilon).toExponential(3),"Between the two extreme paths")+A.reading("Fit distance","0.200","For every positive ε","ok");
   }
   $("power").oninput=$("angle").oninput=fire(jump);
   $("pathA").onclick=fire(()=>{$("angle").value=0;jump();});
   $("pathB").onclick=fire(()=>{$("angle").value=1000;jump();});
   function tab(name){
     for(const id of ["real","jump","field"]){
       $(id).hidden=id!==name;
       press($(id+"Tab"),id===name);
     }
   }
   for(const id of ["real","jump","field"])$(id+"Tab").onclick=()=>tab(id);
   let stats;
   function field(){
     stats=A.census(source.field,$("portSource").value||"all",Number($("portLoad").value),Number($("portBudget").value));
     const f=x=>x.toLocaleString("en-US");
     $("caseReadout").innerHTML="<b>"+f(stats.additional)+"</b> extra stable decisions across "+f(stats.total)+" tests in "+f(stats.files)+(stats.files===1?" file":" files")+" ("+(100*stats.additional/stats.total).toFixed(3)+"% of all selected tests).";
     $("portNumbers").innerHTML=A.comparisons(stats);
   }
   for(const id of ["portSource","portLoad","portBudget"])$(id).onchange=fire(field);
   $("allCases").onclick=fire(()=>{
      $("portSource").value="all";$("portLoad").value="0";$("portBudget").value="0";field();
   });
   $("fieldExport").onclick=fire(()=>{
      const a=document.createElement("a");
      const url=URL.createObjectURL(new Blob([stats.csv],{type:"text/csv;charset=utf-8"}));
      a.href=url;a.download="PortBounds-counts.csv";
      document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1200);
   });
   field();
   fit.addEventListener("change",fire(()=>{svg("plane",A.plane(view,fit.matches));svg("strip",A.strip(view,fit.matches));jump();}));
   pick(0);jump();
   write("verification",audit.checks+" cases verified");
   $("app").hidden=false;
 }catch(e){fail(e);}
}
