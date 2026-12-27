// Interior-connected partition. Only integer coordinates, ranks and cell
// incidences enter the coverage proof. Rendering uses the derived lookup tables.
const bands=(()=>{
  const {poses,add,sub,mul,dot,cross,scale}=geometry;
  const boundaries=[0,296,298,300,302,304,600]; // denominator 600
  const strides=[8000,400,20,1];
  const index4=b=>b[0]*8000+b[1]*400+b[2]*20+b[3];
  const permutations=a=>a.length===0?[[]]:a.flatMap(x=>
    permutations(a.filter(y=>y!==x)).map(p=>[x,...p]));
  const ranks=permutations([0,1,2]);
  const rankIndex=r=>ranks.findIndex(q=>q.every((n,i)=>n===r[i]));
  // In band j the labels of a seed rank r are replaced by h_j composed with r.
  const relabel=ranks.map(h=>ranks.map(r=>rankIndex(r.map(v=>h[v]))));
  const rankMap=poses.map(({matrix})=>ranks.map(r=>rankIndex(mul(matrix,r).map(Math.abs))));
  const alphabet='ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/';

  function coordinates(u) {
    const s=(40+u[0]+u[1]+u[2])%4;
    const i=(40+u[0]+u[1]+u[2]-s)/4;
    return [i,...u.map(x=>(x-s)/2+20-i)];
  }
  function enumerate() {
    const centers=[];
    for (let i=-39;i<=39;++i) for (let j=-39;j<=39;++j) {
      if ((i^j)&1) continue;
      const m=39-Math.abs(i)-Math.abs(j);
      for (let k=-m;k<=m;k++) {
        if ((i^k)&1) continue;
        if ((i&1) || ((i+j+k)&3)===2) centers.push([i,j,k]);
      }
    }
    return centers;
  }

  function verify(encoded) {
    const centers=enumerate();
    if (encoded.length!==centers.length) throw Error('种子数据长度不符');
    const support=new Set(), valid=new Set(), target=[];
    const owners=new Uint32Array(20**4*6);
    const checked=(test,message)=>{if (!test) throw Error(message);};
    for (const u of centers) {
      const b=coordinates(u), id=index4(b);
      checked(!valid.has(id) && b.every(x=>Number.isInteger(x)&&x>=0&&x<20),'整数部错误');
      valid.add(id);
      target.push(id);
    }
    let regions=0,flags=0,tetra=0,octa=0;
    for (let index=0;index<centers.length;index++) {
      const mask=alphabet.indexOf(encoded[index]);
      checked(mask>=0,'无效掩码');
      if (!mask) continue;
      const u=centers[index], cell=target[index], isTetra=u[0]&1;
      support.add(cell);
      if (isTetra) tetra++; else octa++;
      const destinations=poses.map(({matrix,shift})=>{
        const q=add(mul(matrix,u),scale(shift,2));
        checked(q.reduce((s,x)=>s+Math.abs(x),0)<40,'放置越界');
        const id=index4(coordinates(q));
        checked(valid.has(id),'胞体坐标错误');
        return id;
      });
      for (let r=0;r<6;r++) if (mask&(1<<r)) {
        regions++;
        flags+=isTetra?4:8;
        // Three bits per band store its owner (1..5). Upper bits give all
        // owners present in this rank, used only for skipping empty rays.
        for (let i=0;i<5;i++) for (let j=0;j<6;j++) {
          const rank=rankMap[i][relabel[j][r]], k=destinations[i]*6+rank;
          checked(rank===relabel[j][rankMap[i][r]],'重编号不交换');
          checked(!(owners[k] & (7<<(3*j))),'带重复覆盖');
          owners[k]|=((i+1)<<(3*j))|(1<<(18+i));
        }
      }
    }
    for (const id of valid) for (let r=0;r<6;r++) {
      const code=owners[id*6+r];
      for (let j=0;j<6;j++) checked((code>>(3*j))&7,'缺少带');
      checked(!!((code>>18)&1)===support.has(id),'重编号未遍历该胞体的全部旗');
    }
    const seen=new Set(),queue=[];
    let components=0;
    for (const id of support) {
      if (seen.has(id)) continue;
      components++;
      queue.push(id); seen.add(id);
      while (queue.length) {
        const u=queue.pop();
        for (const stride of strides) {
          const digit=Math.floor(u/stride)%20;
          for (const step of [-1,1]) {
            if (digit+step<0 || digit+step>=20) continue;
            const v=u+step*stride;
            if (support.has(v) && !seen.has(v)) { queue.push(v); seen.add(v); }
          }
        }
      }
    }
    checked(components===1,'支撑胞体未按公共面连通');
    return {owners,regions,flags,components,tetra,octa,support:support.size,
      supportFlags:tetra*24+octa*48,blocks:2*6*flags,targets:centers.length*6*6};
  }

  // Key of a strict fractional-coordinate ordering. Ties on a cutting plane
  // go to the increasing coordinate index.
  function order(a,b,c,d) {
    return (a>b) | ((a>c)<<1) | ((a>d)<<2) | ((b>c)<<3) | ((b>d)<<4) | ((c>d)<<5);
  }
  const project=([a,b,c,d])=>[(a+b-c-d)/2,(a-b+c-d)/2,(a-b-c+d)/2];
  const diagram=[
    [[0,0,0,12],[0,0,6,6],[0,4,4,4],[3,3,3,3]],
    [[0,0,12,12],[0,6,6,12],[0,8,8,8],[6,6,6,6]]
  ];
  // All 96 flag shapes (24+48+24), translated to their cell centre.
  // The four vertices are the lattice vertex, midpoint, face and cell centres.
  function makeFlags() {
    const byKey=[], list=[];
    for (const p of permutations([0,1,2,3])) {
      const idx=[0,1,2,3].map(i=>p.indexOf(i));
      const rank=rankIndex([1,2,3].map(i=>[1,2,3].filter(j=>
        i!==j && (idx[i]-idx[j])*(idx[0]-idx[6-i-j])<0).length));
      for (const [r,flip] of [[1,0],[2,0],[2,1],[3,1]]) {
        const key=128*r+64*flip+order(...idx);
        const vv=diagram[(flip?4-r:r)-1].map(v=>
          project(idx.map(i=>flip?12-v[3-i]:v[i])));
        const det=dot(sub(vv[1],vv[0]),cross(sub(vv[2],vv[0]),sub(vv[3],vv[0])));
        if (Math.abs(det)!==(r===2?288:144)) throw Error('旗体积不符');
        // Negative orientation uses pairs (0,2),(1,3) instead of (0,1),(2,3).
        if (det<0) [vv[1],vv[2]]=[vv[2],vv[1]];
        const [a,b,c]=vv;
        const k=12/dot(a,cross(b,c));
        const grad=[scale(cross(b,c),k),scale(cross(c,a),k),scale(cross(a,b),k)];
        grad.push(scale(grad.reduce(add),-1));
        const flag={rank,r,p,flip,key,negative:det<0,vv,grad};
        byKey[key]=flag;
        list.push(flag);
      }
    }
    return {list,byKey};
  }
  const flags=makeFlags();
  return {verify,order,flags,boundaries,coordinates,index4,ranks,rankMap,relabel,enumerate};
})();
