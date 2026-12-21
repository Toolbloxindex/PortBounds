/* Run the exact proof checker, both modes, changes of load and the offline controls. */
"use strict";
const fs=require("node:fs"),path=require("node:path"),assert=require("node:assert/strict"),vm=require("node:vm");
const P=require("./proof.js"),UI=require("./app.js");
const page=fs.readFileSync(path.resolve(__dirname,"..","PortBounds.html"),"utf8");
const doc=page.slice(0,page.indexOf("<script"));
const data=JSON.parse(page.match(/<script id="data" type="application\/json">([\s\S]+?)<\/script>/)[1]);
assert(!page.match(/<(script|iframe|link|img)\b[^>]*\b(src|href)\s*=/i));
assert(page.includes("connect-src 'none'"));
const fixed=JSON.parse(fs.readFileSync(path.resolve(__dirname,"..","disks","receipts","margins.json"),"utf8"));
const samples=JSON.parse(fs.readFileSync(path.resolve(__dirname,"..","Reciprocal","certificates.json"),"utf8"));
assert.deepEqual(UI.checked(data),{checks:6,examples:6});
let total=0,masks=0,precision=0,mutated=0;
function fails(fn){assert.throws(fn);mutated++;}
function close(x,y,tol=2e-14){assert(Math.abs(x-y)<=tol,x+" differs from "+y);}
function verifySVG(chart){
 assert(/^0 0 [0-9]+ [0-9]+$/.test(chart.viewBox));
 assert(!/NaN|Infinity|undefined|<script|onload|onerror/.test(chart.content));
}
for(const [i,c] of data.cases.entries()){
 const raw=samples.cases[i].rows.at(-1);
 assert.equal(raw.member,c.name);
 assert.equal(raw.sha256,c.sha);
 assert.equal(Number(raw.row[0])/1e9,Number(c.ghz));
 assert.equal(samples.cases[i].repeat_upper,c.repeat);
 for(const load of [25,50,100]){
   const entry=c.targets[load].entry;
   assert.deepEqual(entry,fixed["through-"+(i+1)+"-"+load]);
   const f=entry.first,t=entry.change;
   for(const [delta,label] of [[f.lo,"empty"],[f.hi,f.side],[t.lo,f.side],[t.hi,"both"]]){
     assert.equal(P.at(entry,delta),label);
     assert.equal(UI.choose(c,load,UI.decimal(delta)).state,label);
     precision++;
   }
   for(const v of [f,t]){
     const mid=((P.num(v.lo)+P.num(v.hi))/2).toFixed(14);
     assert.equal(P.at(entry,mid),"open");
     assert.equal(UI.choose(c,load,mid).state,"open");precision++;
   }
   for(const delta of [...Array.from({length:501},(_,n)=>(n/1000).toFixed(3)),c.repeat,c.repeatLo,UI.decimal(t.hi),UI.decimal(f.hi)]){
     const x=Number(delta);
     const expected=x<=P.num(f.lo)?"empty":x<P.num(f.hi)?"open":x<=P.num(t.lo)?f.side:x<P.num(t.hi)?"open":"both";
     const m=UI.choose(c,load,delta);
     assert.equal(m.state,expected);
     assert.equal(m.evidence.length,m.state==="both"?2:m.state==="empty"?0:1);
     for(const z of m.evidence){
       assert.equal(z.side,z.power<=.1?"clear":"short");
       const [a,b,,d]=z.mat;
       const g=(load-50)/(load+50);
       // Solve the complex load circuit by eliminating the reflected second wave.
       const u=(1-g*d[0])**2+(g*d[1])**2;
       const v=(b[0]*(1-g*d[0])-b[1]*g*d[1])/u,w=(b[1]*(1-g*d[0])+b[0]*g*d[1])/u;
       close(a[0]+g*(b[0]*v-b[1]*w),z.w[0]);
       close(a[1]+g*(b[0]*w+b[1]*v),z.w[1]);
       masks++;
     }
     if(total%7===0||x===Number(c.repeat)||delta.length>8){
      for(const small of [true,false]){
       verifySVG(UI.plane(m,small));verifySVG(UI.strip(m,small));
      }
      assert(!/NaN|undefined/.test(UI.witnessCards(m)+UI.matrices(m)));
      assert.equal(UI.decision(m).length,3);
     }
     total++;
   }
   for(const mutate of [
    e=>e.context.tau2="1/2",
    e=>e.context.g=["3/1",0],
    e=>e.first.point[0]=1e17,
    e=>e.change.stable.cuts=[],
    e=>e.first.normal=Array(8).fill(0),
    e=>e.change.pair.points.reverse(),
    e=>e.change.lo=e.change.hi,
    e=>e.first.side="unknown",
    e=>e.context.S[2]=[4,3],
   ]){
     const changed=structuredClone(entry);mutate(changed);fails(()=>P.verify(changed));
   }
 }
}
for(const bad of ["","-2","0.500000000000001","1e-2","NaN","0,04","1 / 5",true,".","0x9","0\n"]){
 assert(!UI.valid(bad));fails(()=>UI.choose(data.cases[0],25,bad));
}
let passing=0;
for(let i=0;i<=1000;i++){
 const a=P.projection(i),theta=2*Math.atan(i/1000);
 close(a.w[0],.275+.05*Math.cos(2*theta));close(a.w[1],-.05*Math.sin(2*theta));
 close(a.power,a.w[0]**2+a.w[1]**2);
 assert.equal(a.side,a.power<=.1?"clear":"short");
 if(a.side==="clear")passing++;
 verifySVG(UI.jump(i,!!(i%2)));
}
close(P.projection(0).power,169/1600);close(P.projection(1000).power,81/1600);
assert(passing>0&&passing<1001);
assert.deepEqual(UI.choose(data.cases[0],25,data.cases[0].repeat).evidence.map(v=>v.power.toFixed(5)),["0.07997","0.12244"]);
assert.deepEqual(UI.choose(data.cases[1],100,data.cases[1].repeat).evidence.map(v=>v.power.toFixed(5)),["0.08212","0.11944"]);
console.log({total,masks,precision,mutated,angles:1001,passing});

// Exercise the actual embedded controllers against an intentionally small local DOM stub.
const ids=[...doc.matchAll(/\bid="([^"]+)"/g)].map(m=>m[1]);assert.equal(ids.length,new Set(ids).size);
const click=el=>{assert.equal(typeof el.onclick,"function");el.onclick();};
function mount(obj){
  const events={},generated=[];
  function make(tag){
    return {tag,attributes:{},hidden:false,value:"",disabled:false,children:[],dataset:{},textContent:"",
      append(...xs){this.children.push(...xs);},
      querySelectorAll(selector){assert.equal(selector,"button");return this.children;},
      setAttribute(k,v){this.attributes[k]=v;},removeAttribute(k){delete this.attributes[k];},
      addEventListener(k,v){this[k]=v;},
      click(){if(this.tag==="a")events.last=this.download;},remove(){},scrollIntoView(){}
    };
  }
  const dict=Object.fromEntries(ids.map(id=>[id,make(id)]));
  dict.data={textContent:JSON.stringify(obj)};
  dict.power.value="8";dict.angle.value="0";
  dict.error.hidden=true;dict.app.hidden=true;
  const buttons=(id,field,vals)=>dict[id].append(...vals.map(v=>{const b=make("button");b.dataset[field]=String(v);return b;}));
  buttons("presets","amount",["0.01","0.05","repeat"]);buttons("loads","load",[25,50,100]);
  const dom={getElementById(id){assert(Object.hasOwn(dict,id),id);return dict[id];},createElement:make,body:make("body")};
  const media={matches:false,addEventListener(_,f){events.resize=f;}};
  const ctx=vm.createContext({document:dom,window:{matchMedia:()=>media},console,
    Blob:class MakeBlob{constructor(parts){generated.push(parts.join(""));}},
    URL:{createObjectURL:()=>"blob:offline",revokeObjectURL(){}},setTimeout:f=>f()});
  const programs=[...page.matchAll(/<script>([\s\S]+?)<\/script>/g)];
  assert.equal(programs.length,2);
  for(const [,js] of programs)new vm.Script(js).runInContext(ctx,{timeout:3000});
  return {d:dict,events,generated,media};
}
const {d,events,generated,media}=mount(data);
assert(!d.app.hidden&&d.error.hidden,d.error.textContent);
assert.equal(d.result.dataset.state,"both");assert.equal(d.verification.textContent,"6 cases verified");
click(d.jumpTab);assert(d.real.hidden&&!d.jump.hidden);click(d.pathB);
assert.equal(d.jumpResult.dataset.state,"clear");click(d.pathA);assert.equal(d.jumpResult.dataset.state,"short");
d.power.value="14";d.power.oninput();assert(d.separations.innerHTML.includes("e-14"));
click(d.realTab);assert(!d.real.hidden&&d.jump.hidden);
for(const [i,frequency] of d.frequencies.children.entries()){
  click(frequency);
  for(const [j,load] of d.loads.children.entries()){
   click(load);
   click(d.toFirst);assert(["short","clear"].includes(d.result.dataset.state));
   click(d.toSwitch);assert.equal(d.result.dataset.state,"both");
   d.delta.value="foo";d.delta.oninput();assert(d.export.disabled&&!d.numberError.hidden);
   d.delta.onkeydown({key:"Escape"});assert(!d.export.disabled&&d.numberError.hidden);
   d.budget.value="0";d.budget.oninput();assert.equal(d.result.dataset.state,"empty");
   click(d.presets.children[2]);assert.equal(d.delta.value,data.cases[i].repeat);
   click(d.export);
   assert.deepEqual(JSON.parse(generated.at(-1)),data.cases[i].targets[[25,50,100][j]].entry);
   media.matches=!media.matches;events.resize();
   assert(!d.error.textContent,d.error.textContent);
   assert(events.last.endsWith(".json"));
  }
}
assert.equal(generated.length,6);click(d.reset);
assert.equal(d.delta.value,data.cases[0].repeat);
const broken=structuredClone(data);
broken.cases[1].targets["100"].entry.first.side="unknown";
const blocked=mount(broken).d;
assert(blocked.app.hidden&&!blocked.error.hidden);
console.log("PASS six JSON exports, round-trip controls, interrupted verification and narrow layouts");
{
 const roots=["all","avx","avx0","avx1","avx3","avx4","clay","lab","reference","device1","device2"];
 let tried=0;
 click(d.fieldTab);
 assert(d.jump.hidden&&d.real.hidden&&!d.field.hidden);
 const datafile=JSON.parse(fs.readFileSync(path.resolve(__dirname,"..","disks","transfer","results.json"),"utf8"));
 for(const tag of roots)for(const z of [0,25,50,100])for(const n of [0,1,5]){
   const rows=UI.census(data.field,tag,z,n);
   const pick=u=>(tag==="all"||u.group===tag||u.subgroup===tag);
   const hard=datafile.hard.filter(r=>pick(r)&&(!z||r.load===z)&&(!n||r.radius===n));
   const files=datafile.design.files.filter(r=>r.status==="used"&&pick(r));
   assert.equal(hard.length,rows.hard);
   assert.equal(files.length,rows.files);
   assert.equal(files.reduce((a,b)=>a+b.sampled,0)*(z?1:3)*(n?1:2),rows.total);
   assert.equal(hard.filter(r=>r.new_stable).length,rows.additional);
   assert.equal(hard.filter(r=>r.local).length,rows.local);
   for(const side of ["clear","short","both"])assert.equal(hard.filter(r=>r.label===side).length,rows[side]);
   d.portSource.value=tag;d.portLoad.value=String(z);d.portBudget.value=String(n);
   d.portLoad.onchange();
   assert(!d.error.textContent);
   assert(!/NaN|Infinity|undefined/.test(d.portNumbers.innerHTML));
   click(d.fieldExport);
   assert.equal(generated.at(-1),rows.csv);assert.equal(events.last,"PortBounds-counts.csv");
   tried++;
 }
 click(d.allCases);
 assert(d.caseReadout.innerHTML.includes("246,816"));
 click(d.realTab);assert(d.field.hidden);
 const wrong=structuredClone(data);wrong.field[0][12]++;
 assert(mount(wrong).d.app.hidden);
 console.log("PASS",tried,"study filters, totals, CSV exports and tampered aggregates");
}
