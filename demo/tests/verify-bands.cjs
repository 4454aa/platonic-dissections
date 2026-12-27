// Verify the actual displayed geometry against the integer seed. No DOM required.
const assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path'),vm=require('node:vm'),zlib=require('node:zlib');
const source=file=>fs.readFileSync(path.join(__dirname,'../js',file+'.js'),'utf8');
const [g,b,ray,data]=vm.runInThisContext(['geometry','seed','bands','ray'].map(source)
  .concat('[geometry,bands,bandRay,interiorData]').join('\n'));
const {poses,vertices,mul,sub,add,scale,cross,dot}=g;
const seed=zlib.inflateSync(Buffer.from(data.seed,'base64'));
assert.equal(seed.length,15980);
const report=b.verify(data.masks);
const {owners,...stats}=report;
assert.deepEqual(stats,{regions:19176,flags:102336,components:1,tetra:5648,octa:3001,
  support:8649,supportFlags:279600,blocks:1228032,targets:575280});
const centers=b.enumerate(), labels=b.ranks.map(r=>r.join(''));
const key=u=>b.index4(b.coordinates(u));
const examples=new Map();
const faceMap=new Map(),adjacent=new Map();
let checked=0;
for (let i=0;i<seed.length;i++) {
  const u=centers[i];
  const r=40-b.coordinates(u).reduce((x,y)=>x+y);
  if (!examples.has(r) || Math.hypot(...u)<Math.hypot(...examples.get(r))) examples.set(r,u);
  if (!seed[i]) continue;
  // Independently compute physical shared triangles using integer vertices.
  const vv=vertices(u);
  const joins=[];
  adjacent.set(i,joins);
  for (const [j,a] of vv.entries()) for (let k=0;k<j;k++) for (let l=0;l<k;l++) {
    const tri=[a,vv[k],vv[l]];
    if (tri.some((v,n)=>{const d=sub(v,tri[(n+1)%3]);return dot(d,d)!==2;})) continue;
    const face=tri.map(String).sort().join('|');
    if (faceMap.has(face)) {
      const other=faceMap.get(face);
      joins.push(other);
      adjacent.get(other).push(i);
    } else faceMap.set(face,i);
  }
  // Check all placements directly from the bytes that users download.
  for (let rank=0;rank<6;rank++) if ((seed[i]>>rank)&1) {
    for (let band=0;band<6;band++) {
      const changed=b.ranks[rank].map(x=>b.ranks[band][x]);
      poses.forEach(({matrix,shift},piece)=>{
        const dest=key(add(mul(matrix,u),scale(shift,2)));
        const targetRank=labels.indexOf(mul(matrix,changed).map(Math.abs).join(''));
        assert.equal((owners[6*dest+targetRank]>>>(3*band))&7,piece+1);
        checked++;
      });
    }
  }
}
assert.equal(checked,575280);
const visited=new Set([adjacent.keys().next().value]);
for (const index of visited) for (const next of adjacent.get(index)) visited.add(next);
assert.equal(visited.size,8649);
console.log('PASS  all 575,280 band assignments from seed5.z, 8,649 cells connected via actual triangular faces');

const globalView=[[1,0,0],[0,1,0],[0,0,1]];
const trace=ray.prepare(owners,globalView,31,null);
const tracePart=poses.map((_,i)=>ray.prepare(owners,globalView,1<<i,null));
const det=(a,b,c,d)=>dot(sub(b,a),cross(sub(c,a),sub(d,a)));
const volume=Array(6).fill(0);
const byType=Array.from({length:4},()=>[]);
const triangles=[[0,1,2,5],[0,1,4,5],[0,3,4,5]];
let count=0;
for (const flag of b.flags.list) {
  const {r,rank,vv}=flag;
  const u=examples.get(r), center=scale(u,.5);
  const base=Math.abs(det(...vv));
  assert.equal(base,r===2?288:144);
  const legal=vertices(u).map(v=>scale(sub(v,center),12));
  assert.ok(legal.some(v=>String(v)===String(vv[0])));
  assert.equal(legal.length,r===2?6:4);
  const average=vv.reduce(add);
  const absolute=average.map(Math.abs);
  const sorted=absolute.slice().sort((a,c)=>c-a);
  assert.equal(labels[rank],absolute.map(x=>sorted.indexOf(x)).join(''));
  for (const {matrix,shift} of poses) {
    const dest=add(mul(matrix,u),scale(shift,2));
    const type=40-b.coordinates(dest).reduce((a,c)=>a+c);
    const image=vv.map(v=>mul(matrix,v));
    assert.ok(b.flags.list.some(other=>other.r===type && String(other.vv)===String(image)));
  }
  for (let j=0;j<6;j++) {
    let whole=0;
    for (const start of [0,2]) {
      const [a,c,d,e]=[0,1,2,3].map(t=>vv[(start+t)%4]);
      const hull=[];
      for (const t of b.boundaries.slice(j,j+2)) {
        const p=add(scale(a,t),scale(c,600-t));
        hull.push(scale(p,2),add(p,scale(d,600)),add(p,scale(e,600)));
      }
      for (const tetra of triangles) whole+=Math.abs(det(...tetra.map(i=>hull[i])));
      // The mean of the six vertices is strictly interior to the half-band.
      const point=add(center,scale(hull.reduce(add),1/(6*12*1200)));
      const hit=trace(...point,0,1e-7);
      assert.ok(hit);
      assert.equal(hit.band,j);
      assert.equal(hit.rank,rank);
      assert.equal(hit.cell,key(u));
      const who=((owners[6*key(u)+rank]>>>(3*j))&7)-1;
      assert.equal(hit.owner,who);
      for (let i=0;i<5;i++) assert.equal(!!tracePart[i](...point,0,1e-7),who===i);
      count++;
    }
    assert.equal(whole,base*1200**3*(b.boundaries[j+1]-b.boundaries[j])/600);
    volume[j]+=whole;
  }
  byType[r].push(flag);
}
for (const r of [1,2,3]) {
  const n=r===2?48:24;
  assert.equal(byType[r].length,n);
  for (let rank=0;rank<6;rank++) assert.equal(byType[r].filter(x=>x.rank===rank).length,n/6);
}
assert.equal(volume.reduce((a,c)=>a+c),12**3*1200**3*2*(4+1+1));
assert.equal(count,1152);
console.log('PASS  96 flag geometries under all five motions, exact hull volumes and 1,152 half-band interior samples');

let state=71;
function random() {state=(Math.imul(1664525,state)+1013904223)>>>0;return state/4294967296;}
const unit=v=>scale(v,1/Math.hypot(...v));
const cuts=[null,...Array.from({length:79},(_,i)=>i/2-19.5)];
let rays=0;
for (const cut of cuts) {
  const eye=unit([random()-.5,random()-.5,random()+.05]);
  const right=unit(cross([0,0,1],eye)), up=cross(eye,right), cam=[right,up,eye];
  const all=ray.prepare(owners,cam,31,cut);
  const parts=poses.map((_,i)=>ray.prepare(owners,cam,1<<i,cut));
  for (let trial=0;trial<35;trial++) {
    const z=cut??0, radius=(20-Math.abs(z))*.49;
    const p=[radius*(2*random()-1),radius*(2*random()-1),z];
    const front=all(...p);
    assert.ok(front);
    if (cut!==null) assert.ok(Math.abs(front.t)<1e-7);
    const hits=parts.map(f=>f(...p));
    assert.ok(Math.abs(front.t-Math.min(...hits.map(x=>x?x.t:Infinity)))<1e-7);
    assert.ok(Math.abs(front.t-hits[front.owner].t)<1e-7);
    rays++;
  }
}
console.log('PASS ',rays,'sightlines through the solid and all 79 cut heights');
