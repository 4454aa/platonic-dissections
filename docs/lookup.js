"use strict";
const base = "https://github.com/yingqi-z20/platonic-dissections/blob/main/";
const solids = {
  T: ["正四面体",24,[7,5,9,15,16,20,48]],
  C: ["正方体",48,[5,7,11,17,23,31]],
  O: ["正八面体",48,[5,7,9,11,15,21,22]],
  D: ["正十二面体",120,[18,16,42,45,48,80,160]],
  I: ["正二十面体",120,[32,16,18,36,45,80,160]]
};
const levels=["未要求连通","闭集路径连通","删去一维豪斯多夫零测集后仍路径连通","内部路径连通"];
const motions=["允许反向","只需旋转和平移"];
function matches(s,n) {
  const key=s+n.toString(), rows=[];
  const add=(label,desc,path,data)=>rows.push({label,desc,path,data});
  const family=(why,level,proper,path)=>add("证明稿",why+" · "+levels[level]+" · "+motions[Number(proper)],path);
  for(const r of examples[key]||[]){
    add("完整实例",r.kind+" · "+levels[r.topology]+" · "+motions[Number(r.proper)],r.proof,r.data);
  }
  if(s==="C")add("直接构造","沿一条棱等距切成平行的长方体薄层，靠平移重合。","README.md");
  else if(BigInt(solids[s][1])%n===0n)
    add("对称构造","份数整除全对称群的阶 "+solids[s][1]+"，可用基本域分组。","decidability/common-point.md");
  if(s==="T"||s==="O"){
    if(n%6n===0n)family("6 的倍数",3,true,"general/connected-6k.md");
    if(s==="O"&&n%4n===0n)family("4 的倍数",3,true,"general/connected-4k-O.md");
    if(s==="T"&&n%8n===4n)family("4 的奇数倍",3,false,"unbounded/connected_odd.md");
    if(s==="T"&&n%8n===0n)family("8 的倍数",0,false,"unbounded/even.md");
  }
  if(s==="D"||s==="I"){
    if(n%15n===0n)family("15 的倍数",0,true,"golden/fifteen.md");
    if(n%12n===0n)family("12 的倍数",0,false,"golden/"+s.toLowerCase()+"12.md");
    if(s==="D"&&n%6n===0n)family("6 的倍数",0,false,"smallgold/D6.md");
    if(n===18n)family("18 份的局部模板与拼接",0,true,"smallgold/"+s+"18.md");
    if(n===45n)family("45 份的直杆构造",0,true,"fortyfive/README.md");
    if([16n,48n,240n].includes(n))family("匹配构造",0,false,"golden/README.md");
    if(s==="I"&&n===32n)family("跨板校正",0,false,"golden/i32.md");
    if(n===80n)family("保向放置",0,true,"golden/proper.md");
    if(n===160n)family("四点星",0,false,"golden/star160.md");
  }
  if(key==="T5")add("仍未解决","若存在，四个顶点须各由一份独占，相对运动群的闭包须包含全部保向欧氏运动。","arcs/README.md");
  if(key==="T7")add("限定结论","本例七个放置无法实现内部连通。其他放置是否可行仍待研究。","connected/T7-obstruction.md");
  if(key==="T11")add("限定结论","只有对指定放置模型的限制。本版没有一般解或一般排除。","unbounded/t11_reduction.md");
  if(!rows.length)add("未收录","本版没有匹配的构造。能否等分仍需单独判断。","README.md");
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
    div.append(el("b",label,/未|限定/.test(label)?"note":""),el("span",desc));
    div.append(link(/未收录|直接构造/.test(label)?"总览":"论证",path));
    if(data)div.append(link("数据",data));
    results.append(div);
  }
}
function select(s,n){
  solid=s;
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
  const button=el("button",label);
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
