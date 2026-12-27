// Orthographic intersection with the actual half-bands, without materialising
// six million polyhedra. In a flag all four barycentric coordinates vary
// linearly along a ray. Each candidate half-band adds just three inequalities.
function createTracer(geometry,bands) {
  const {dot,scale,add,sub}=geometry;
  const {flags,order,boundaries}=bands;
  const knots=boundaries.map(x=>x/600);
  const diagonal=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]].map(n=>scale(n,.5));
  const eps=1e-9, infinity=1e30;
  function unit(v) { return scale(v,1/Math.hypot(...v)); }
  // Inward normals of the four flag faces and of the three extra half-spaces.
  const shapes=flags.list.map(flag=>{
    const normals=flag.grad.map(unit);
    for (const a of [0,2]) {
      const g=flag.grad[a], sum=add(g,flag.grad[a+1]);
      normals.push(unit(sum));
      for (const t of knots) normals.push(unit(sub(g,scale(sum,t))));
    }
    return {...flag,normals};
  });

  function prepare(owners,basis,visible,cut) {
    const [right,up,eye]=basis, dir=scale(eye,-1);
    const sun=add(add(scale(right,-.606),scale(up,.722)),scale(eye,.337));
    const rate=diagonal.map(n=>dot(n,dir));
    const reciprocal=rate.map(x=>Math.abs(x)<1e-14?0:1/x);
    const light=diagonal.map(n=>dot(unit(n),sun));
    const lookup=[];
    for (const shape of shapes) {
      lookup[shape.key]={rank:shape.rank,negative:shape.negative,grad:shape.grad,
        speed:shape.grad.map(n=>dot(n,dir)),lit:shape.normals.map(n=>-dot(n,sun))};
    }
    const X=new Float64Array(4), lambda=new Float64Array(4);
    // Results use one reusable record shared by consecutive rays.
    const hit={t:0,owner:0,shade:0,edge:0,band:0,rank:0,cell:0};
    function trace(x,y,z,near=-infinity,far=infinity) {
      // The octahedron is 0 <= X_i <= 20 in the hyperplane sum X_i=40.
      X[0]=10+.5*(x+y+z); X[1]=10+.5*(x-y-z);
      X[2]=10+.5*(y-x-z); X[3]=10+.5*(z-x-y);
      let normal=0;
      for (let i=0;i<4;i++) {
        const inv=reciprocal[i];
        if (inv===0) { if (X[i]<0 || X[i]>20) return null; continue; }
        const t=((inv>0?0:20)-X[i])*inv;
        if (t>near) { near=t; normal=inv>0?-light[i]:light[i]; }
        far=Math.min(far,t+20*Math.abs(inv));
      }
      if (cut!==null) {
        if (Math.abs(dir[2])<1e-14) { if (z>cut) return null; }
        else if (dir[2]>0) far=Math.min(far,(cut-z)/dir[2]);
        else {
          const t=(cut-z)/dir[2];
          if (t>near) { near=t; normal=sun[2]; }
        }
      }
      let t=near+eps;
      // A line crosses at most 80 integer walls across the four coordinates.
      // Each resulting cell contains at most 48 convex flags. Bound grazing
      // cases as well, even if a nearly parallel ray loses floating precision.
      for (let steps=0;t<far && steps<81*48;steps++) {
        const a=X[0]+rate[0]*t, b=X[1]+rate[1]*t, c=X[2]+rate[2]*t, d=X[3]+rate[3]*t;
        const i=Math.floor(a), j=Math.floor(b), k=Math.floor(c), l=Math.floor(d);
        const cell=8000*i+400*j+20*k+l, r=40-i-j-k-l;
        // Relabelling is transitive, so the union of owners is the same
        // for every rank. Skip the entire cell if none is being drawn.
        if (!((owners[cell*6]>>>18)&visible)) {
          let exit=far;
          for (let s=0;s<4;s++) {
            const inv=reciprocal[s];
            if (!inv) continue;
            const base=s===0?i:s===1?j:s===2?k:l;
            exit=Math.min(exit,(base+(inv>0?1:0)-X[s])*inv);
          }
          t=Math.max(exit,t)+eps;
          continue;
        }
        const f=a-i,g=b-j,h=c-k,u=d-l;
        const flipped=r===3 || (r===2 && Math.min(f,g,h,u)+Math.max(f,g,h,u)>1);
        const shape=lookup[128*r+64*flipped+order(f,g,h,u)];
        if (!shape) return null; // tangent at a lattice vertex
        const code=owners[cell*6+shape.rank];
        const px=f+g-r*.5, py=f+h-r*.5, pz=f+u-r*.5;
        let exit=far-t, wall=0;
        for (let s=0;s<4;s++) {
          const n=shape.grad[s];
          const v=n[0]*px+n[1]*py+n[2]*pz+(s===3?1:0);
          lambda[s]=v;
          if (v<lambda[wall]) wall=s;
          if (shape.speed[s]<-1e-13) exit=Math.min(exit,-v/shape.speed[s]);
        }
        const p=lambda[0]+lambda[1]>=.5?0:2;
        const ratio=lambda[p]/(lambda[p]+lambda[p+1]);
        let band=0;
        while (band<5 && ratio>=knots[band+1]) band++;
        const owner=(code>>>(3*band))&7;
        if (visible&(1<<(owner-1))) {
          hit.t=t-eps;
          hit.shade=t===near+eps ? normal : shape.lit[wall];
          hit.edge=lambda[shape.negative?1:2]*.40824829;
          hit.owner=owner-1; hit.band=band; hit.rank=shape.rank; hit.cell=cell;
          return hit;
        }
        // The ray starts in another piece. Intersect the remaining segment
        // with all selected half-bands and take the first nonempty interval.
        let best=exit;
        for (let m=0;m<6;m++) {
          const piece=(code>>>(3*m))&7;
          if (!(visible&(1<<(piece-1)))) continue;
          for (let q=0;q<=2;q+=2) {
            const sum=lambda[q]+lambda[q+1], ds=shape.speed[q]+shape.speed[q+1];
            let lo=0,hi=best,side=0;
            for (let plane=0;plane<3;plane++) {
              let v=sum-.5,w=ds;
              if (plane===1) {v=lambda[q]-knots[m]*sum; w=shape.speed[q]-knots[m]*ds;}
              if (plane===2) {v=knots[m+1]*sum-lambda[q]; w=knots[m+1]*ds-shape.speed[q];}
              if (w>1e-13) {
                if (-v/w>lo) {lo=-v/w;side=plane;}
              } else if (w<-1e-13) hi=Math.min(hi,-v/w);
              else if (v<0) hi=-1;
              if (lo>=hi) break;
            }
            if (lo<hi) {
              best=lo;
              const start=4+4*q;
              hit.shade=side===0?shape.lit[start]:
                side===1?shape.lit[start+1+m]:-shape.lit[start+2+m];
              hit.t=t+lo; hit.edge=1;
              hit.owner=piece-1; hit.band=m; hit.rank=shape.rank; hit.cell=cell;
            }
          }
        }
        if (best<exit) return hit;
        // Always advance past the limiting face, even for a grazing ray.
        t+=Math.max(0,exit)+eps;
      }
      return null;
    }
    return trace;
  }
  return {prepare};
}
const bandRay=createTracer(geometry,bands);

// The orientation and the owner mask are constant for an entire view.
// Interleaved scanlines balance the cost of tracing through the middle.
function paintLines(tracer,owners,palette,job,first,step) {
  const {width,height,ratio,items,cut,mask,together}=job;
  const rows=Math.ceil((height-first)/step);
  const pixels=new Uint8ClampedArray(rows*width*4);
  const depth=items.length>1?new Float32Array(rows*width).fill(-100):null;
  for (const item of items) {
    const {basis,shift,size}=item;
    const right=basis[0],up=basis[1];
    const trace=tracer.prepare(owners,basis,together?mask:1,cut);
    const scale=ratio*size, cx=ratio*item.x+scale*shift[0], cy=ratio*item.y-scale*shift[1];
    const xmin=Math.max(0,Math.floor(cx-scale*20));
    const xmax=Math.min(width,Math.ceil(cx+scale*20));
    for (let y=first,row=0;y<height;y+=step,row++) {
      const v=(cy-y-.5)/scale;
      if (Math.abs(v)>20) continue;
      for (let x=xmin;x<xmax;x++) {
        const u=(x+.5-cx)/scale, n=row*width+x;
        const hit=trace(right[0]*u+up[0]*v,right[1]*u+up[1]*v,right[2]*u+up[2]*v,
          -25,depth?shift[2]-depth[n]:25);
        if (!hit) continue;
        const z=shift[2]-hit.t;
        if (depth) depth[n]=z;
        const rgb=palette[together?hit.owner:item.index];
        const relief=mask===31 && together ? 1 : .70+.30*Math.min(1,Math.max(0,(z+6)/19));
        const value=(.86+.33*hit.shade+.0042*v)*relief;
        const dim=Math.min(value,1), cool=Math.max(0,1-value);
        const edge=cut===null && mask===31 && together ? .5*Math.max(0,1-hit.edge*size*1.55) : 0;
        const highlight=Math.max(0,value-.96)*.88;
        const white=highlight+edge*(1-highlight);
        const light=dim*(1-white);
        const out=4*n;
        pixels[out]=rgb[0]*light*(1-cool*.29)+255*white;
        pixels[out+1]=rgb[1]*light*(1-cool*.24)+255*white;
        pixels[out+2]=rgb[2]*light+255*white;
        pixels[out+3]=255;
      }
    }
  }
  return pixels;
}

function makeBandRenderer(canvas,owners,colors) {
  const ctx=canvas.getContext('2d');
  const palette=colors.map(s=>s.slice(1).match(/../g).map(x=>parseInt(x,16)));
  const workers=[];
  let active=null,pending=null,settle=0;
  // Keep everything inside the HTML for file:// and offline use. A restricted
  // browser can use exactly the same intersection code on the main thread.
  function workerMain() {
    let tracer,owners,palette;
    self.onmessage=({data})=>{
      if (data.init) {
        tracer=createTracer(math,{flags:data.flags,boundaries:data.knots,order});
        owners=data.owners;
        palette=data.palette;
        return;
      }
      const pixels=paintLines(tracer,owners,palette,data.job,data.first,data.step);
      self.postMessage(pixels,[pixels.buffer]);
    };
  }
  function received(lines,i,step) {
    const {job,image}=active, bytes=4*job.width;
    for (let j=i,k=0;j<job.height;j+=step,k+=bytes) {
      image.data.set(lines.subarray(k,k+bytes),j*bytes);
    }
    if (--active.left) return;
    if (canvas.width!==job.width || canvas.height!==job.height) {
      canvas.width=job.width; canvas.height=job.height;
    }
    ctx.putImageData(image,0,0);
    active=null;
    if (pending) schedule(pending);
  }
  function fallback() {
    for (const worker of workers) worker.terminate();
    workers.length=0;
    const last=pending || active?.job;
    active=null;
    if (last) schedule(last);
  }
  function schedule(job) {
    if (active) {pending=job;return;}
    pending=null;
    const image=ctx.createImageData(job.width,job.height);
    const step=workers.length || 1;
    active={job,image,left:step};
    if (workers.length) workers.forEach((worker,first)=>worker.postMessage({job,first,step}));
    else received(paintLines(bandRay,owners,palette,job,0,1),0,1);
  }

  const concurrency=Math.min(5,Math.max(1,(navigator.hardwareConcurrency||4)-1));
  const source=[
    'const math={'+['dot','scale','add','sub'].map(k=>k+':'+geometry[k]).join(',')+'};',
    bands.order.toString(),createTracer.toString(),paintLines.toString(),
    '('+workerMain.toString()+')();'
  ].join('\n');
  const url=URL.createObjectURL(new Blob([source],{type:'text/javascript'}));
  try {
    for (let i=0;i<concurrency;i++) {
      const worker=new Worker(url);
      worker.onmessage=e=>{if(workers[i]===worker)received(e.data,i,concurrency);};
      worker.onerror=e=>{e.preventDefault();if(workers.length)fallback();};
      worker.postMessage({init:true,owners,palette,flags:{list:bands.flags.list},knots:bands.boundaries});
      workers.push(worker);
    }
  } catch { fallback(); }
  finally { URL.revokeObjectURL(url); }

  return (w,h,items,cut,together,camera,mask)=>{
    const objects=together ? [{...items[0],basis:camera,shift:[0,0,0]}] : items;
    const area=objects.reduce((sum,obj)=>sum+Math.min(w*h,(40*obj.size)**2),0);
    const solid=together && mask===31;
    function frame(detail) {
      const budget=detail?(solid?2600000:1350000):(solid?165000:62000)*(workers.length||1);
      const ratio=Math.min(detail?Math.max(2,Math.min(2.5,window.devicePixelRatio||1)):1.15,
        Math.sqrt(budget/area),Math.sqrt(6000000/(w*h)));
      const width=Math.max(1,Math.round(w*ratio)),height=Math.max(1,Math.round(h*ratio));
      schedule({width,height,ratio,items:objects,cut,mask,together});
    }
    clearTimeout(settle);
    frame(false);
    settle=setTimeout(()=>frame(true),115);
  };
}
