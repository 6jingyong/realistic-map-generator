"use strict";
const $ = id => document.getElementById(id);
const worlds = globalThis.ENVIRONMENT_WORLDS ?? {};
const spans = { medium:[60,40], large:[150,100], huge:[360,180] };
const layers = {
  terrain: [[-4000,-2000,-200,0,150,650,1500,2800,4300], ["#142c4b","#22476b","#3e7097","#8ab9bb","#9eb986","#759762","#a4a075","#b39777","#a4847c","#eee0cc"], ["深海","海盆","陆坡","浅海","低地","丘陵","高地","高原","山岭","高山"]],
  sun: [[100,185,260,330,410], ["#343b59","#555983","#8780a5","#bf9d94","#e1bc7c","#f2e1a3"], ["< 100","100–185","185–260","260–330","330–410","> 410 W/m²"]],
  air: [[-25,-10,0,10,20,27], ["#3e3674","#466193","#6a9ec2","#a5d0ce","#e1da9c","#e1ac76","#c6685e"], ["< −25","−25–−10","−10–0","0–10","10–20","20–27","> 27 °C"]],
  sst: [[0,6,12,18,24,29], ["#a9d9df","#659eae","#3d818d","#4e9a84","#a5ac74","#d5a367","#c97058"], ["< 0","0–6","6–12","12–18","18–24","24–29","> 29 °C"]],
  rain: [[100,250,500,850,1400,2200], ["#d4a771","#c5be82","#a8ba89","#74a990","#448e91","#426da4","#775590"], ["< 100","100–250","250–500","500–850","850–1400","1400–2200","> 2200 mm/年"]],
  runoff: [[1,40,150,400,850,1400], ["#92796b","#b89b71","#a3ae83","#78a58f","#51999d","#497cac","#786abe"], ["< 1","1–40","40–150","150–400","400–850","850–1400","> 1400 mm/年"]],
  snow: [[1,70,190,400,750], ["#40594f","#6d8490","#839eab","#a6c7d0","#cce0e4","#eafaef"], ["< 1","1–70","70–190","190–400","400–750","> 750 mm/年当量"]],
  biome: [[], ["#254666","#c8d9e1","#989c9f","#bea072","#91a572","#38786b","#648880","#57855b"], ["海洋","冰寒","苔原","荒漠","草原与疏林","热带湿润植被","寒带林","温带林"]],
};
const waterKey = [["#9cd8ef","常流水道"],["#7b9fb7","季节性水道"],["#e8c27b","通航候选"],["#478ab1","湖泊"],["#799b68","洪泛候选"],["#f2cb75","三角洲潜势"]];
const ds = new Map();
const scene = {};
let active, generation = 0, selected = -1, center = [0,0], visible, season = -1;

function rgb(hex) { return hex.slice(1).match(/../g).map(c => parseInt(c,16)); }
const rgbScales = Object.fromEntries(Object.entries(layers).map(([k,v]) => [k,v[1].map(rgb)]));
const seaRain = rgbScales.rain.map(a=>a.map((c,i)=>Math.round(c*.68+[34,73,102][i]*.32)));
const water = rgb("#234966"), dry = rgb("#40594f"), darkDry = rgb("#2d4843");
function wrap(lon) { return ((lon+180)%360+360)%360-180; }
function base64(x, kind) {
  const raw=atob(x);
  const bytes=new Uint8Array(raw.length);
  for (let i=0; i<raw.length; i++) bytes[i]=raw.charCodeAt(i);
  return new kind(bytes.buffer);
}
const types={
  z:Int16Array, temperature:Int16Array, sea_temperature:Int16Array, rain:Uint16Array, runoff:Uint16Array,
  insolation:Uint16Array, snowfall:Uint16Array,snowmelt:Uint16Array,wind_east:Int8Array,wind_north:Int8Array,current_east:Int16Array,current_north:Int16Array,
  vegetation:Uint8Array, sea:Uint8Array, lake:Uint8Array, channel:Uint8Array, strahler:Uint8Array,
  freshwater:Uint8Array, basin:Int32Array, receiver:Int32Array, discharge:Uint16Array, slope:Uint16Array, catchment:Uint32Array, outlet:Uint8Array
};
function options(node, list, chosen) {
  node.replaceChildren(...list.map(([v,label])=>new Option(label,v)));
  if(list.some(([v])=>String(v)===String(chosen))) node.value=chosen;
}
async function reset(keepPosition) {
  const id=++generation;
  const key = $("seed").value + "-" + $("width").value;
  if(!ds.has(key)) {
    const path=worlds[$("seed").value][$("width").value];
    $("status").textContent="正在读取 "+$("width").value+" 宽度的世界…";
    try {
      if(!globalThis.ENVIRONMENT_DATA?.[key]) await new Promise((resolve,reject)=>{
        const script=document.createElement("script");
        script.src=path;script.onload=resolve;script.onerror=reject;
        document.head.append(script);
      });
      if (id!==generation) return;
      let row=globalThis.ENVIRONMENT_DATA[key];
      if (typeof row==="string") {
        const raw=Uint8Array.from(atob(row),c=>c.charCodeAt(0));
        const stream=new Blob([raw]).stream().pipeThrough(new DecompressionStream("gzip"));
        row=JSON.parse(await new Response(stream).text());
        if(id!==generation) return;
      }
      const fields=Object.fromEntries(Object.entries(row.layers).map(([k,v])=>[k,base64(v,types[k])]));
      ds.set(key,{...row, fields,w:+$("width").value,h:(+$("width").value)/2});
      delete globalThis.ENVIRONMENT_DATA[key];
      delete ds.get(key).layers;
    } catch(error) {
      if(id===generation) $("status").textContent="世界加载失败。请核对解压目录内的世界数据文件。";
      return;
    }
  }
  active=ds.get(key);
  active.n = active.w*active.h;
  if (!keepPosition) center=[...point(active.cases[0]?.cell ?? (active.n/2))];
  selected=-1;
  scene.path=[];
  options($("cases"), [["","选择区域"],...active.cases.map((r,i)=>[i,r.label])],"");
  $("caseInfo").textContent="";
  $("status").textContent="种子 "+$("seed").value+" · "+(active.mode==="old"?"守门回退 · V0.17 地形":"采用 V0.22 宏观裂谷地形")+" · "+active.w+" × "+active.h;
  stat($("stats"), [["常流水道",active.counts.perennial_cells+" 个采样格"],
                    ["通航入海候选",active.counts.navigable_mouths+" 处"],
                    ["三角洲潜势",active.counts.delta_candidates+" 处"],
                    ["终端湖候选",active.counts.terminal_lakes_ge_100_km2+" 处"]]);
  inspect();
  draw();
}
function stat(node, rows) {
  node.replaceChildren(...rows.flatMap(([k,v])=>{
    const dt=document.createElement("dt"), dd=document.createElement("dd");
    dt.textContent=k; dd.textContent=v; return [dt,dd];
  }));
}
function index(lon,lat) {
  const col=Math.min(active.w-1,Math.floor((wrap(lon)+180)/360*active.w));
  const row=Math.max(0,Math.min(active.h-1,Math.floor((90-lat)/180*active.h)));
  return row*active.w+col;
}
function point(i) {
  return [(i%active.w+.5)*360/active.w-180,90-(Math.floor(i/active.w)+.5)*180/active.h];
}
function value(key,i) {
  const a=active.fields[key];
  if(season>=0) return a[season*active.n+i];
  return (a[i]+a[active.n+i])/2;
}
function q(i) {
  const a=active.fields.discharge;
  const decode=x=>Math.expm1(x/2048);
  return season<0?(decode(a[i])+decode(a[i+active.n]))/2:decode(a[i+season*active.n]);
}
function pickColor(name,t) {
  const breaks=layers[name][0];
  let k=0;
  while(k<breaks.length && t>=breaks[k]) k++;
  return rgbScales[name][k];
}
function paint(i, layer) {
  const f=active.fields, sea=f.sea[i];
  const z=f.z[i];
  if(layer==="terrain") return pickColor(layer,z);
  if(layer==="sun") return pickColor(layer,value("insolation",i));
  if(layer==="air") return pickColor(layer,value("temperature",i)/10);
  if(layer==="rain") {
    const p=value("rain",i);
    if(!sea) return pickColor(layer,p);
    let k=0;
    while(k<layers.rain[0].length && p>=layers.rain[0][k]) k++;
    return seaRain[k];
  }
  if(layer==="snow") return sea?water:pickColor(layer,value("snowfall",i));
  if(layer==="runoff") return sea?water:pickColor(layer,value("runoff",i));
  if(layer==="sst"||layer==="current") return sea?pickColor("sst",value("sea_temperature",i)/10):dry;
  if(layer==="biome") return rgbScales.biome[f.vegetation[i]];
  if(layer==="wind") return sea?water:dry;
  if(sea) return water;
  if(layer==="fresh") return scene.fresh[f.freshwater[i]];
  if(f.lake[i]) return scene.lake;
  if(selected>=0 && f.basin[i]===f.basin[selected]) return scene.selected;
  if(layer==="basin" && f.catchment[f.basin[i]-1]>=12000) return scene.basins[((f.basin[i]*17)^Math.floor(f.basin[i]/13))&7];
  if(layer==="game" && (f.channel[i]&4)) return scene.flood;
  return z>1200?darkDry:dry;
}
scene.basins=["#536a55","#5b726d","#626c53","#686651","#4e6c67","#596b7b","#616878","#72745c"].map(rgb);
scene.fresh=["#3d534a","#6ea69c","#9bd9d0"].map(rgb);
scene.lake=rgb("#478ab1"); scene.flood=rgb("#799b68"); scene.selected=rgb("#a7995f");

function project(i, frame, cv) {
  const [lon,lat]=point(i);
  const distance=((lon-frame.left)%360+360)%360;
  return [distance/frame.w*cv.width,(frame.top-lat)/frame.h*cv.height];
}
function riverLines(ctx,cv,frame,layer) {
  const f=active.fields;
  const colors=["#7b9fb7","#9cd8ef","#e8c27b"];
  for(let kind=0;kind<3;kind++) {
    ctx.beginPath();
    for(let i=0;i<active.n;i++) {
      const tag=f.channel[i], j=f.receiver[i];
      if (!(tag&1)||j<0) continue;
      // Scope display to main trunks and continuous navigation at world scale.
      // Smaller physical reaches remain available in inspection and the data.
      if (!(tag&2) && f.strahler[i]<2 && f.catchment[i]<18000) continue;
      if (layer==="water" && season>=0 && !(tag&16) && q(i)<9) continue;
      const traversable=!!(tag&2);
      const group=traversable?2:(tag&16)?1:0;
      if(group!==kind) continue;
      const a=project(i,frame,cv), b=project(j,frame,cv);
      if(a[0]>cv.width+12||a[1]<-12||a[1]>cv.height+12) continue;
      if(Math.abs(a[0]-b[0])>cv.width/2) continue;
      ctx.moveTo(...a);
      ctx.lineTo(...b);
    }
    ctx.strokeStyle=colors[kind];
    ctx.lineWidth=kind===2?1.65:kind===1?1.0:.62;
    ctx.stroke();
  }
  if(layer==="game") {
    ctx.fillStyle="#ffce78";
    for(const i of active.delta) {
      const [x,y]=project(i,frame,cv);
      ctx.beginPath();ctx.moveTo(x,y-4);ctx.lineTo(x+4,y+3);ctx.lineTo(x-4,y+3);ctx.closePath();ctx.fill();
    }
  }
}
function arrows(ctx,cv,frame,mode) {
  const ocean=mode==="current", step=mode==="wind"?34:28;
  ctx.strokeStyle=ocean?"#f4ede3":"#f8e2a2";
  ctx.lineWidth=.9;
  ctx.beginPath();
  for(let y=step/2;y<cv.height;y+=step) for(let x=step/2;x<cv.width;x+=step) {
    const i=index(frame.left+x/cv.width*frame.w,frame.top-y/cv.height*frame.h);
    if(ocean&&!active.fields.sea[i]) continue;
    const u=value(ocean?"current_east":"wind_east",i)/(ocean?100:4);
    const v=value(ocean?"current_north":"wind_north",i)/(ocean?100:4);
    const speed=Math.hypot(u,v);
    if(speed<(ocean?.055:1.1)) continue;
    const len=Math.min(step*.65,4+speed*(ocean?15:1.3));
    const a=u*len/speed, b=-v*len/speed, xx=x+a/2, yy=y+b/2;
    ctx.moveTo(x-a/2,y-b/2);ctx.lineTo(xx,yy);
    ctx.lineTo(xx-a*.34-b*.24,yy-b*.34+a*.24);
    ctx.moveTo(xx,yy);ctx.lineTo(xx-a*.34+b*.24,yy-b*.34-a*.24);
  }
  ctx.stroke();
}
function map(canvas,frame,name,w,overview=false) {
  canvas.width=w; canvas.height=Math.round(w*frame.h/frame.w);
  const ctx=canvas.getContext("2d"), out=ctx.createImageData(canvas.width,canvas.height);
  for(let y=0;y<canvas.height;y++) {
    const lat=frame.top-(y+.5)*frame.h/canvas.height;
    const row=Math.max(0,Math.min(active.h-1,Math.floor((90-lat)/180*active.h)));
    for(let x=0;x<canvas.width;x++) {
      const lon=wrap(frame.left+(x+.5)*frame.w/canvas.width);
      const col=Math.min(active.w-1,Math.floor((lon+180)/360*active.w));
      const k=(x+y*canvas.width)*4,c=paint(row*active.w+col,name);
      out.data[k]=c[0];out.data[k+1]=c[1];out.data[k+2]=c[2];out.data[k+3]=255;
    }
  }
  ctx.putImageData(out,0,0);
  if(!overview && (name==="water"||name==="basin"||name==="game")) riverLines(ctx,canvas,frame,name);
  if(!overview && (name==="current"||name==="wind")) arrows(ctx,canvas,frame,name);
  if(!overview&&selected>=0) {
    ctx.strokeStyle="#ffe49b";ctx.lineWidth=1.3;ctx.beginPath();
    let last=null;
    for(const j of scene.path) {
      const p=project(j,frame,canvas);
      if(!last||Math.abs(p[0]-last[0])>canvas.width/2) ctx.moveTo(...p); else ctx.lineTo(...p);
      last=p;
    }
    ctx.stroke();
    const [x,y]=project(selected,frame,canvas);
    ctx.beginPath();ctx.arc(x,y,4,0,2*Math.PI);ctx.stroke();
  }
  return ctx;
}
function draw() {
  if(!active) return;
  const l=$("layer").value, [w,h]=spans[$("scale").value];
  const lat=Math.max(-90+h/2,Math.min(90-h/2,center[1]));
  visible={left:w===360?-180:center[0]-w/2,top:lat+h/2,w,h};
  map($("map"),visible,l,active.w);
  const ov=map($("overview"),{left:-180,top:90,w:360,h:180},"terrain",360,true);
  if(w!==360) {
    const x=wrap(visible.left)+180,y=90-visible.top;
    ov.strokeStyle="#ffe29b";ov.lineWidth=2;ov.strokeRect(x,y,w,h);
    if(x+w>360) ov.strokeRect(x-360,y,w,h);
  }
  const entries=l==="current" ? [["#6a9ec2","底色为海温"],["#f4ede3","箭头为表层流向"]]
    : l==="wind" ? [["#f8e2a2","箭头为近地面风向"]]
    : l==="fresh" ? [["#9bd9d0","常流水源候选"],["#6ea69c","相邻格"],["#3d534a","其他陆地"]]
    : layers[l] ? layers[l][1].map((c,i)=>[c,layers[l][2][i]]) : waterKey;
  $("legend").replaceChildren(...entries.map(([hex,label])=>{
    const li=document.createElement("li"), swatch=document.createElement("span");
    swatch.className="swatch";swatch.style.backgroundColor=hex;li.append(swatch,label);return li;
  }));
}
function inspect() {
  $("outlet").disabled=selected<0 || !active.fields.basin[selected];
  if(selected<0) { stat($("inspect"),[["地图", "点击查看气候、流域与河段"]]);return; }
  const f=active.fields, i=selected;
  const name=point(i).map(v=>v.toFixed(2)+"°").join(" / ");
  const c=f.channel[i], t=f.lake[i];
  const items=[["经纬度",name],["高程",f.z[i]+" m"],["气温",(value("temperature",i)/10).toFixed(1)+" °C"],
    ["降水",Math.round(value("rain",i))+" mm/年当量"]];
  if(f.sea[i]) items.push(["海温",(value("sea_temperature",i)/10).toFixed(1)+" °C"],
    ["表层流速",(Math.hypot(value("current_east",i),value("current_north",i))/100).toFixed(2)+" m/s"]);
  else {
    const outlet=f.basin[i]-1;
    items.push(["固态降水 / 融雪",Math.round(value("snowfall",i))+" / "+Math.round(value("snowmelt",i))+" mm/年当量"],
      ["本地径流",Math.round(value("runoff",i))+" mm/年当量"],
      ["流域",String(f.basin[i])+" · "+(f.outlet[outlet]===2?"内流终点":"入海外流")],
      ["上游集水面",f.catchment[i].toLocaleString("zh-CN")+" km²"],
      ["河段流量",q(i).toFixed(1)+" m³/s"],
      ["下游坡度",(f.slope[i]/100).toFixed(2)+" m/km"],
      ["水源候选",["—","邻近","本格"][f.freshwater[i]]],
      ["斯特拉勒河序",f.strahler[i]?String(f.strahler[i]):"—"],
      ["河段条件",[c&2?"通航候选":c&16?"常流":c&1?"季节性水道":"",c&4?"洪泛候选":"",c&8?"三角洲潜势":"",t===1?"终端湖":t===2?"溢流湖":""].filter(Boolean).join(" · ")||"—"]);
  }
  stat($("inspect"),items);
}
function select(i) {
  selected=i;scene.path=[i];
  const f=active.fields;
  let j=i;
  while(f.receiver[j]>=0 && scene.path.length<active.n) {
    j=f.receiver[j];scene.path.push(j);
    if(f.sea[j]) break;
  }
  inspect();draw();
}
function clickPoint(event,cv,frame) {
  const box=cv.getBoundingClientRect();
  return [wrap(frame.left+(event.clientX-box.left)/box.width*frame.w),
          frame.top-(event.clientY-box.top)/box.height*frame.h];
}
$("map").addEventListener("click",event=>{if(active) select(index(...clickPoint(event,$("map"),visible)));});
$("overview").addEventListener("click",event=>{
  if(!active) return;
  center=clickPoint(event,$("overview"),{left:-180,top:90,w:360,h:180});
  if($("scale").value==="huge") $("scale").value="medium";
  draw();
});
$("overview").addEventListener("keydown",event=>{
  const p={ArrowLeft:[-5,0],ArrowRight:[5,0],ArrowUp:[0,5],ArrowDown:[0,-5]}[event.key];
  if(!p||!active)return;
  event.preventDefault(); center=[wrap(center[0]+p[0]),center[1]+p[1]];
  if($("scale").value==="huge")$("scale").value="medium";
  draw();
});
$("cases").addEventListener("change",()=>{
  if($("cases").value==="") return;
  const item=active.cases[Number($("cases").value)];
  center=point(item.cell);$("scale").value="medium";$("layer").value="water";
  $("caseInfo").textContent=item.details;select(item.cell);
});
$("outlet").addEventListener("click",()=>{
  if(selected<0||!active.fields.basin[selected])return;
  const i=active.fields.basin[selected]-1;center=point(i);$("scale").value="medium";select(i);
});
$("seed").addEventListener("change",()=>{
  const current=$("width").value;
  options($("width"),Object.keys(worlds[$("seed").value]).map(w=>[w,w+" × "+w/2]),current);
  reset(false);
});
$("width").addEventListener("change",()=>reset(true));
for(const item of ["scale","layer"]) $(item).addEventListener("change",draw);
$("season").addEventListener("change",()=>{season=$("season").value==="annual"?-1:Number($("season").value);inspect();draw();});
if(Object.keys(worlds).length) {
  options($("seed"),Object.keys(worlds).map(k=>[k,k]),314159);
  $("seed").dispatchEvent(new Event("change"));
} else $("status").textContent="请解压全部文件，保留同目录内的 worlds.js。";
