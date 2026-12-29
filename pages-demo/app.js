"use strict";const $=id=>document.getElementById(id);
const names={"zero-equator":"Spin 0 · edge-on · 16²","spin-sixty":"Spin 0.9375 · 60° · 16²","spin-equator":"Spin 0.9375 · edge-on · 16²","zero-equator-fine":"Spin 0 · edge-on · 32²"};
function render(side,f){
  const canvas=$(side+"Canvas");canvas.width=f.resolution;canvas.height=f.resolution;const context=canvas.getContext("2d"),img=context.createImageData(f.resolution,f.resolution);
  f.pixels.forEach((value,i)=>{img.data.set([value,value,value,255],4*i)});context.putImageData(img,0,0);
  $(side+"Stats").textContent="Spin "+f.spin+" · inclination "+f.inclination+"° · "+f.resolution+"×"+f.resolution+" · captured "+f.captured+"/"+f.pixels.length;
  $(side+"Download").href=f.file;
}
fetch("capture.json").then(r=>{if(!r.ok)throw Error();return r.json()}).then(d=>{
 if(d.schema!=="umbra-shadow-pages-v1"||d.fixtures.length!==4)throw Error();
 $("source").textContent="Native source "+d.source.slice(0,12)+" · four original masks";
 $("benchmark").textContent=d.benchmark;
 for(const [index,side] of ["left","right"].entries()){
  for(const f of d.fixtures){const o=document.createElement("option");o.textContent=names[f.id];o.value=f.id;$(side).append(o);}
  $(side).value=d.fixtures[index].id;$(side).onchange=()=>render(side,d.fixtures.find(f=>f.id===$(side).value));render(side,d.fixtures[index]);
 }
}).catch(()=>{$("source").textContent="Native evidence unavailable. Refresh to retry.";$("left").disabled=$("right").disabled=true;});
