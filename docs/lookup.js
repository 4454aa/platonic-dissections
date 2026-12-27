"use strict";
const base = "https://github.com/yingqi-z20/platonic-dissections/blob/v0.2.0/";
const solids = {
  T: ["正四面体",24,[16,5,7,15,32,40,56,64,88]],
  C: ["正方体",48,[5,7,11,17,23,31]],
  O: ["正八面体",48,[27,5,7,11,13,21,22,51]],
  D: ["正十二面体",120,[50,14,16,18,32,42,80,160]],
  I: ["正二十面体",120,[14,16,18,32,42,50,54,80,160]]
};
const levels=["未要求连通","闭集路径连通","删去一维豪斯多夫零测集后仍路径连通","内部路径连通"];
const motions=["允许反向","只需旋转和平移"];
function matches(s,n) {
  const key=s+n.toString(), rows=[];
  const add=(label,desc,path,data)=>rows.push({label,desc,path,data});
  const family=(why,level,proper,path)=>add("证明稿",why+" · "+levels[level]+" · "+motions[Number(proper)],path);
  for(const r of examples[key]||[]){
    add("有限证书",r.kind+" · "+levels[r.topology]+" · "+motions[Number(r.proper)],r.proof,r.data);
  }
  if(s==="C")add("直接构造","沿一条棱等距切成平行的长方体薄层，靠平移重合。","README.md");
  else if(BigInt(solids[s][1])%n===0n)
    add("对称构造","份数整除全对称群的阶 "+solids[s][1]+"，可用基本域分组。","decidability/common-point.md");
  if(s==="T" && (n===32n || n===64n || (n%8n===0n && n>=80n && n!==120n)))
    family("交叉格子",3,false,"connected/grid-family.md");
  if(s==="T"||s==="O"){
    if(n%6n===0n)family("6 的倍数",3,true,"general/connected-6k.md");
    if(s==="O"&&n%4n===0n)family("4 的倍数",3,true,"general/connected-4k-O.md");
    if(s==="T"&&n%8n===4n)family("4 的奇数倍",3,false,"unbounded/connected_odd.md");
    if(s==="T"&&n%8n===0n)family("8 的倍数",0,false,"unbounded/even.md");
  }
  if(s==="D"||s==="I"){
    if(n%15n===0n)family("15 的倍数",0,true,"golden/fifteen.md");
    if(n%12n===0n)family("12 的倍数",0,false,"golden/"+s.toLowerCase()+"12.md");
    if(n%6n===0n)family("6 的倍数",0,false,"smallgold/"+s+"6.md");
    if(key==="D50")family("五点杆与七十点环",0,true,"smallgold/D50.md");
    if(key==="D32")family("三脚星与跨板校正",0,false,"golden/d32.md");
    if(key==="I14")family("七点图与柱形拼接",0,true,"golden/i14.md");
    if(key==="I42")family("独立的 42 份构造",0,false,"smallgold/I42.md");
    if(n===18n)family("18 份的局部模板与拼接",0,true,"smallgold/"+s+"18.md");
    if(n===45n)family("45 份的直杆构造",0,true,"fortyfive/README.md");
    if([16n,48n,240n].includes(n))family("匹配构造",0,false,"golden/README.md");
    if(s==="I"&&n===32n)family("跨板校正",0,false,"golden/i32.md");
    if(n===80n)family("保向放置",0,true,"golden/proper.md");
    if(n===160n)family("四点星",0,false,"golden/star160.md");
  }
  if(key==="T5"){
    add("仍未解决","若存在，母体的四个顶点须各由一份独占。拉回原型后只有两个不同的顶点原像，两个顶角的法线系必须不同。","orientation.md");
    add("必要条件","相对运动生成的群的闭包须包含全部保向欧氏运动。","arcs/dense.md");
  }
  if(key==="T7")add("限定结论","本例七个放置无法实现内部连通。保向七等分仍未解决。","tetra7/INDEX.md");
  if(key==="T11")add("仍未解决","已有半空间铺法及一条棱的局部构造，尚未接成整个正四面体。","unbounded/t11_wall.md");
  if(key==="T40"||key==="T56")add("尚待加强","本版尚未找到内部路径连通的构造。","问题清单.md");
  if(key==="D14")add("仍未解决","383 张局部模板已核验，顶端和跨层拼接仍未完成。","golden/small/d14_breakpoint.md");
  if(key==="I50")add("仍未解决","正十二面体的 50 份构造尚未推广到正二十面体。","问题清单.md");
  if(key==="O51")add("限定结论","这组放置无法给出内部连通的原型。其他放置仍待研究。","octa5/正八面体五十一等分.md");
  if(s==="O" && n>=5n && n%2n && ![5n,7n,9n,11n,15n,21n,27n,51n].includes(n))
    add("限定结论","在相对朝向均为母体对称、母体中心恰有两个不同原像的模型内已排除。一般问题本版未决。",n===13n?"octa5/pairs13/README.md":"octa5/两组奇数排除.md");
  if(!rows.length)add("本版未决","本版没有匹配的构造。能否等分仍需单独判断。","问题清单.md");
  return rows;
}
const get=id=>document.getElementById(id);
let solid="T";
const count=get("count"), results=get("results");
function el(tag,txt,cls){
  const node=document.createElement(tag);
  if(txt)node.textContent=txt;
  if(cls)node.className=cls;
  return node;
}
function link(name,path){
  const a=el("a",name);
  a.href=base+path;
  return a;
}
function show(){
  const raw=count.value.trim();
  results.replaceChildren();
  for(const b of get("grid").children)
    b.setAttribute("aria-pressed",String(b.textContent===raw));
  for(const button of get("presets").children)
    button.setAttribute("aria-pressed",String(button.textContent===raw));
  if(!/^[1-9][0-9]{0,39}$/.test(raw)){
    results.append(el("p","请输入不带前导零的正整数，最多 40 位。"));
    return;
  }
  if(location.protocol==="https:"||location.protocol==="http:")
    history.replaceState(null,"","#"+solid+raw);
  results.append(el("h2",solids[solid][0]+" · "+raw+" 份"));
  for(const {label,desc,path,data} of matches(solid,BigInt(raw))){
    const div=el("div",null,"hit");
    div.append(el("b",label,/未|限定|必要|尚待/.test(label)?"note":""),el("span",desc));
    div.append(link(/本版未决|直接构造/.test(label)?"总览":"论证",path));
    if(data)div.append(link("数据",data));
    if(path==="connected/T16.md"){
      const view=el("a","看截面");
      view.href="t16.html";
      div.append(view);
    }
    results.append(div);
  }
}
function range(s){
  const section=get("grid");
  section.replaceChildren();
  let total=0;
  for(let k=1;k<=120;k++){
    const labels=matches(s,BigInt(k)).map(x=>x.label);
    const group=labels.includes("有限证书")?"finite":
      labels.includes("直接构造")||labels.includes("对称构造")?"classic":
      labels.includes("证明稿")?"family":"unknown";
    total+=Number(group!=="unknown");
    const button=el("button",String(k),group);
    const name=solids[s][0]+" "+k+" 份，"+document.querySelector(".legend ."+group).textContent;
    button.title=name;
    button.setAttribute("aria-label",name);
    button.onclick=()=>{
      count.value=k;
      show();
      results.scrollIntoView({block:"nearest"});
    };
    section.append(button);
  }
  get("subtotal").textContent=solids[s][0]+" · 已收录 "+total+" 项";
}
function select(s,n){
  solid=s;
  range(s);
  count.value=n||solids[s][2][0];
  for(const button of get("solids").children)
    button.setAttribute("aria-pressed",String(button.dataset.id===s));
  const row=get("presets");
  row.replaceChildren();
  for(const k of solids[s][2]){
    const button=el("button",k);
    button.onclick=()=>{count.value=k;show()};
    row.append(button);
  }
  show();
}
for(const [s,[label]] of Object.entries(solids)){
  const button=el("button");
  const end=label==="正方体"?1:2;
  button.append(el("span",label.slice(0,-end)),el("span",label.slice(-end)));
  button.setAttribute("aria-label",label);
  button.dataset.id=s;
  button.onclick=()=>select(s);
  get("solids").append(button);
}
count.oninput=show;
function openLink(){
  const q=/^#([TCODI])([1-9][0-9]{0,39})$/.exec(location.hash);
  if(q)select(q[1],q[2]);else select("T");
}
window.addEventListener("hashchange",openLink);
openLink();
