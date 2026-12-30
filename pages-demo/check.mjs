import assert from "node:assert/strict";import fs from "node:fs";import crypto from "node:crypto";import {chromium} from "playwright";const d=JSON.parse(fs.readFileSync(process.argv[2],"utf8")),url=process.argv[3],browser=await chromium.launch({headless:true});
try{for(const viewport of [{width:1280,height:800},{width:375,height:812}]){const p=await browser.newPage({viewport});let errors=[];p.on("pageerror",e=>errors.push(String(e)));await p.goto(url);await p.locator("#left option").first().waitFor({state:"attached"});
 for(const side of ["left","right"]){assert.deepEqual(await p.locator("#"+side+" option").evaluateAll(es=>es.map(e=>e.value)),d.fixtures.map(f=>f.id));for(const f of d.fixtures){await p.locator("#"+side).selectOption(f.id);
 const native=await p.locator("#"+side+"Canvas").evaluate(c=>({w:c.width,h:c.height,v:Array.from(c.getContext("2d").getImageData(0,0,c.width,c.height).data)}));
 assert.equal(native.w,f.resolution);assert.equal(native.h,f.resolution);assert.deepEqual(native.v,f.pixels.flatMap(v=>[v,v,v,255]));
 assert.match(await p.locator("#"+side+"Stats").textContent(),new RegExp("captured "+f.captured+"/"+f.pixels.length));
 const a=await p.locator("#"+side+"Download").getAttribute("href");assert.equal(a,f.file);const bytes=await (await p.request.get(new URL(a,url).href)).body();assert.equal(crypto.createHash("sha256").update(bytes).digest("hex"),f.sha256);
 }}assert.equal(await p.locator("#benchmark").textContent(),d.benchmark);
 await p.locator("#spectralStatus").filter({hasText:"order 6"}).waitFor();
 assert.equal(d.spectral.length,305);
 // Exercise the whole bounded selector domain in the actual browser. The
 // representative cases below also inspect exact table/plot/download bytes.
 const all=await p.evaluate(captures=>{
  const rule=document.getElementById("rule"),order=document.getElementById("order"),power=document.getElementById("power"),status=document.getElementById("spectralStatus");
  const change=(el,value)=>{el.value=String(value);el.dispatchEvent(new Event("change",{bubbles:true}));};
  let count=0;
  for(const c of captures){
   change(rule,c.rule);change(order,c.order);change(power,c.power);
   if(order.value!==String(c.order)||power.value!==String(c.power)||!status.textContent.includes("order "+c.order+" · x^"+c.power+" · "+c.nodes.length+" nodes")||document.querySelectorAll("#spectralRows tr").length!==c.nodes.length)throw Error("Selector mismatch "+JSON.stringify([c.rule,c.order,c.power]));
   const displayed=Array.from(document.querySelectorAll("#spectralRows tr"),tr=>Array.from(tr.cells,td=>Number(td.dataset.value)));
   if(JSON.stringify(displayed)!==JSON.stringify(c.nodes))throw Error("Native row mismatch "+JSON.stringify([c.rule,c.order,c.power]));
   count++;
  }
  return count;
 },d.spectral);
 assert.equal(all,305);
 const cases=[["gl",0,0],["gl",16,16],["lgl",1,0],["lgl",16,16],["gl",6,4],["lgl",8,3]];
 for(const [rule,order,power] of cases){
  await p.locator("#rule").selectOption(rule);
  await p.locator("#order").selectOption(String(order));
  await p.locator("#power").selectOption(String(power));
  const c=d.spectral.find(f=>f.rule===rule&&f.order===order&&f.power===power);
  assert.ok(c);
  assert.deepEqual(await p.locator("#order option").evaluateAll(es=>es.map(e=>Number(e.value))),Array.from({length:17-(rule==="gl"?0:1)},(_,i)=>i+(rule==="gl"?0:1)));
  assert.deepEqual(await p.locator("#power option").evaluateAll(es=>es.map(e=>Number(e.value))),Array.from({length:order+1},(_,i)=>i));
  assert.match(await p.locator("#spectralStatus").textContent(),new RegExp("order "+order+" · x\\^"+power+" · "+(order+1)+" nodes"));
  assert.deepEqual(await p.locator("#spectralRows tr").evaluateAll(es=>es.map(tr=>Array.from(tr.cells,td=>Number(td.dataset.value)))),c.nodes.map(row=>row.map(v=>Number(String(v)))));
  assert.deepEqual(await p.locator("#spectralRows tr").evaluateAll(es=>es.map(tr=>Array.from(tr.cells,td=>td.textContent))),c.nodes.map(row=>row.map((v,i)=>i===0?String(v):v.toPrecision(9))));
  assert.equal(await p.locator("#spectralLine").getAttribute("points"),c.evaluations.map(r=>(180+150*r[1])+","+(110-90*r[2])).join(" "));
  assert.equal(await p.locator("#spectralNodes circle").count(),order+1);
  assert.deepEqual(await p.locator("#weightBars rect").evaluateAll(es=>es.map(e=>Number(e.getAttribute("height")))),c.nodes.map(r=>90*r[2]));
  assert.equal(await p.locator("#spectralDownload").evaluate(async a=>await(await fetch(a.href)).text()),c.csv);
 }
 await p.locator("#rule").selectOption("lgl");await p.locator("#order").selectOption("16");await p.locator("#power").selectOption("16");
 await p.locator("#order").selectOption("1");assert.equal(await p.locator("#power").inputValue(),"1");
 await p.locator("#spectralReset").click();assert.equal(await p.locator("#rule").inputValue(),"gl");assert.equal(await p.locator("#order").inputValue(),"6");assert.equal(await p.locator("#power").inputValue(),"4");
 assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true);assert.deepEqual(errors,[]);await p.close();}
const unavailable=await browser.newPage();await unavailable.route("**/capture.json",r=>r.abort());await unavailable.goto(url);await unavailable.locator("#spectralStatus").filter({hasText:"unavailable"}).waitFor();assert.equal(await unavailable.locator("#rule").isDisabled(),true);assert.equal(await unavailable.locator("#spectralDownload").getAttribute("href"),null);await unavailable.close();}finally{await browser.close()}
console.log("Umbra: native ray masks and spectral cases, exact plots/tables/CSV, reset and unavailable capture on desktop/mobile verified");
