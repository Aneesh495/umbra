import assert from "node:assert/strict";import fs from "node:fs";import crypto from "node:crypto";import {chromium} from "playwright";const d=JSON.parse(fs.readFileSync(process.argv[2],"utf8")),url=process.argv[3],browser=await chromium.launch({headless:true});
try{for(const viewport of [{width:1280,height:800},{width:375,height:812}]){const p=await browser.newPage({viewport});let errors=[];p.on("pageerror",e=>errors.push(String(e)));await p.goto(url);await p.locator("#left option").first().waitFor({state:"attached"});
 for(const side of ["left","right"]){assert.deepEqual(await p.locator("#"+side+" option").evaluateAll(es=>es.map(e=>e.value)),d.fixtures.map(f=>f.id));for(const f of d.fixtures){await p.locator("#"+side).selectOption(f.id);
 const native=await p.locator("#"+side+"Canvas").evaluate(c=>({w:c.width,h:c.height,v:Array.from(c.getContext("2d").getImageData(0,0,c.width,c.height).data)}));
 assert.equal(native.w,f.resolution);assert.equal(native.h,f.resolution);assert.deepEqual(native.v,f.pixels.flatMap(v=>[v,v,v,255]));
 assert.match(await p.locator("#"+side+"Stats").textContent(),new RegExp("captured "+f.captured+"/"+f.pixels.length));
 const a=await p.locator("#"+side+"Download").getAttribute("href");assert.equal(a,f.file);const bytes=await (await p.request.get(new URL(a,url).href)).body();assert.equal(crypto.createHash("sha256").update(bytes).digest("hex"),f.sha256);
 }}assert.equal(await p.locator("#benchmark").textContent(),d.benchmark);assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true);assert.deepEqual(errors,[]);await p.close();}}finally{await browser.close()}
console.log("Umbra: native ray masks, exact canvas pixels, raw downloads and benchmark on both viewports verified");
