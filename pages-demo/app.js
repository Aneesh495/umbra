"use strict";const $=id=>document.getElementById(id);
const names={"zero-equator":"Spin 0 · edge-on · 16²","spin-sixty":"Spin 0.9375 · 60° · 16²","spin-equator":"Spin 0.9375 · edge-on · 16²","zero-equator-fine":"Spin 0 · edge-on · 32²"};
function render(side,f){
  const canvas=$(side+"Canvas");canvas.width=f.resolution;canvas.height=f.resolution;const context=canvas.getContext("2d"),img=context.createImageData(f.resolution,f.resolution);
  f.pixels.forEach((value,i)=>{img.data.set([value,value,value,255],4*i)});context.putImageData(img,0,0);
  $(side+"Stats").textContent="Spin "+f.spin+" · inclination "+f.inclination+"° · "+f.resolution+"×"+f.resolution+" · captured "+f.captured+"/"+f.pixels.length;
  $(side+"Download").href=f.file;
}
const svgNS="http://www.w3.org/2000/svg";
let spectralUrl;
function svgElement(tag,attributes) {
 const el=document.createElementNS(svgNS,tag);
 for(const [key,value] of Object.entries(attributes))el.setAttribute(key,String(value));
 return el;
}
function options(id, min, max, selected) {
 const select=$(id);
 select.replaceChildren();
 for(let i=min;i<=max;i++){const opt=document.createElement("option");opt.value=String(i);opt.textContent=String(i);select.append(opt);}
 select.value=String(Math.max(min,Math.min(max,selected)));
}
function initSpectral(cases){
 const byKey=new Map(cases.map(c=>[c.rule+":"+c.order+":"+c.power,c]));
 if(cases.length!==305||byKey.size!==305)throw Error("Incomplete spectral capture");
 for(const rule of ["gl","lgl"])for(let order=rule==="gl"?0:1;order<=16;order++)for(let power=0;power<=order;power++){
  const c=byKey.get(rule+":"+order+":"+power);
  if(!c||c.nodes.length!==order+1||c.evaluations.length!==17||typeof c.csv!=="string")throw Error("Invalid spectral capture");
 }
 function show(){
  const c=byKey.get($("rule").value+":"+$("order").value+":"+$("power").value);
  if(!c)throw Error("Unknown spectral case");
  const label=c.rule==="gl"?"Gauss–Legendre":"Gauss–Lobatto";
  $("spectralStatus").textContent=label+" · order "+c.order+" · x^"+c.power+" · "+c.nodes.length+" nodes · 17 evaluations";
  $("spectralLine").setAttribute("points",c.evaluations.map(r=>(180+150*r[1])+","+(110-90*r[2])).join(" "));
  $("spectralNodes").replaceChildren(...c.nodes.map(r=>svgElement("circle",{cx:180+150*r[1],cy:110-90*r[3],r:4})));
  const width=Math.min(16,270/c.nodes.length);
  $("weightBars").replaceChildren(...c.nodes.map(r=>svgElement("rect",{x:180+150*r[1]-width/2,y:200-90*r[2],width,height:90*r[2],rx:1})));
  $("spectralRows").replaceChildren(...c.nodes.map(row=>{
   const tr=document.createElement("tr");
   row.forEach((v,i)=>{const cell=document.createElement("td");cell.textContent=i===0?String(v):v.toPrecision(9);cell.dataset.value=String(v);tr.append(cell);});return tr;
  }));
  if(spectralUrl)URL.revokeObjectURL(spectralUrl);
  spectralUrl=URL.createObjectURL(new Blob([c.csv],{type:"text/csv"}));
  $("spectralDownload").href=spectralUrl;
  $("spectralDownload").download="spectral-"+c.rule+"-"+c.order+"-"+c.power+".csv";
  $("spectralDownload").removeAttribute("aria-disabled");
 }
 function changeBounds(order,power){
  options("order",$("rule").value==="gl"?0:1,16,order);
  options("power",0,Number($("order").value),power);
  show();
 }
 $("rule").onchange=()=>changeBounds(Number($("order").value),Number($("power").value));
 $("order").onchange=()=>{options("power",0,Number($("order").value),Number($("power").value));show();};
 $("power").onchange=show;
 $("spectralReset").onclick=()=>{$("rule").value="gl";changeBounds(6,4);};
 for(const id of ["rule","order","power","spectralReset"])$(id).disabled=false;
 $("spectralReset").click();
}
fetch("capture.json").then(r=>{if(!r.ok)throw Error();return r.json()}).then(d=>{
 if(d.schema!=="umbra-shadow-pages-v2"||d.fixtures.length!==4)throw Error();
 $("source").textContent="Native source "+d.source.slice(0,12)+" · four original masks · 305 spectral fixtures";
 $("benchmark").textContent=d.benchmark;
 for(const [index,side] of ["left","right"].entries()){
  for(const f of d.fixtures){const o=document.createElement("option");o.textContent=names[f.id];o.value=f.id;$(side).append(o);}
  $(side).value=d.fixtures[index].id;$(side).onchange=()=>render(side,d.fixtures.find(f=>f.id===$(side).value));render(side,d.fixtures[index]);
 }
 initSpectral(d.spectral);
}).catch(()=>{$("source").textContent="Native evidence unavailable. Refresh to retry.";$("left").disabled=$("right").disabled=true;$("spectralStatus").textContent="Native spectral evidence unavailable. Refresh to retry.";for(const id of ["rule","order","power","spectralReset"])$(id).disabled=true;$("spectralDownload").removeAttribute("href");$("spectralDownload").setAttribute("aria-disabled","true");});
