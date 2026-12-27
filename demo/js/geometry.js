// All lattice tests use integers. Only the drawing and intermediate animation
// frames use non-lattice coordinates.
const geometry = (() => {
  const add = (a,b) => [a[0]+b[0], a[1]+b[1], a[2]+b[2]];
  const sub = (a,b) => [a[0]-b[0], a[1]-b[1], a[2]-b[2]];
  const scale = (v,k) => [v[0]*k, v[1]*k, v[2]*k];
  const dot = (a,b) => a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
  const cross = (a,b) => [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];
  const mul = (m,v) => [dot(m[0],v), dot(m[1],v), dot(m[2],v)];
  const matmul = (a,b) => a.map(row => [
    row[0]*b[0][0] + row[1]*b[1][0] + row[2]*b[2][0],
    row[0]*b[0][1] + row[1]*b[1][1] + row[2]*b[2][1],
    row[0]*b[0][2] + row[1]*b[1][2] + row[2]*b[2][2]
  ]);
  const norm1 = v => Math.abs(v[0])+Math.abs(v[1])+Math.abs(v[2]);
  const identity = [[1,0,0],[0,1,0],[0,0,1]];
  const poses = [
    {name:'P',   matrix:identity,                       shift:[0,0,0]},
    {name:'RP',  matrix:[[0,1,0],[0,0,1],[1,0,0]],    shift:[0,0,0]},
    {name:'R²P', matrix:[[0,0,1],[1,0,0],[0,1,0]],    shift:[0,0,0]},
    {name:'TP',  matrix:[[-1,0,0],[0,-1,0],[0,0,1]],  shift:[-1,1,0]},
    {name:'UTP', matrix:[[1,0,0],[0,0,-1],[0,1,0]],   shift:[1,0,-1]}
  ];

  // Interpolate the actual rotation, never individual vertices or matrix entries.
  function poseAt(index,t) {
    const pose = poses[index];
    if (t === 1 || index === 0) return pose;
    if (t === 0) return poses[0];
    const m = pose.matrix;
    const theta = Math.acos((m[0][0]+m[1][1]+m[2][2]-1)/2);
    const axis = theta === Math.PI ? [0,0,1] :
      scale([m[2][1]-m[1][2],m[0][2]-m[2][0],m[1][0]-m[0][1]], 0.5/Math.sin(theta));
    const [x,y,z] = axis, s = Math.sin(t*theta), c = Math.cos(t*theta), d = 1-c;
    return {
      matrix: [
        [c+x*x*d, x*y*d-z*s, x*z*d+y*s],
        [y*x*d+z*s, c+y*y*d, y*z*d-x*s],
        [z*x*d-y*s, z*y*d+x*s, c+z*z*d]
      ],
      shift:scale(pose.shift,t)
    };
  }

  // A doubled center determines every vertex. Unit cube corners are retained
  // only when the sum of their integer coordinates is even.
  const signs = [-1,1];
  function vertices(u) {
    const c = scale(u,0.5), result = [];
    if (u[0] & 1) {
      for (const x of signs) for (const y of signs) for (const z of signs) {
        const p = [c[0]+x/2,c[1]+y/2,c[2]+z/2];
        if ((p[0]+p[1]+p[2]) % 2 === 0) result.push(p);
      }
    } else {
      for (const e of identity) for (const s of signs) result.push(add(c,scale(e,s)));
    }
    return result;
  }
  const id = ([i,j,k]) => ((40+i)*81+40+j)*81+40+k;

  // Independent enumeration and multiplicities, plus vertex-incidence union-find.
  function verify(rows) {
    const wanted = new Set(), seen = new Set(), owner = new Map();
    let octa=0, tetra=0, repeated=0, extra=0, components=rows.length;
    for (let i=-39; i<=39; ++i) for (let j=-39; j<=39; ++j) {
      const limit = 39-Math.abs(i)-Math.abs(j);
      for (let k=-limit; k<=limit; ++k) {
        if (((i^j)&1) || ((j^k)&1)) continue;
        if ((i&1) || ((i+j+k)&3)===2) wanted.add(id([i,j,k]));
      }
    }
    const parents = rows.map((_,i) => i);
    function root(a) {
      while (parents[a] !== a) a = parents[a] = parents[parents[a]];
      return a;
    }
    rows.forEach((u,i) => {
      if (u.length!==3 || !u.every(Number.isInteger)) throw Error('无效的双倍中心');
      if (u[0]&1) tetra++; else octa++;
      for (const {matrix,shift} of poses) {
        const v = add(mul(matrix,u),scale(shift,2)), key=id(v);
        if (norm1(v)>=40 || !wanted.has(key)) extra++;
        else if (seen.has(key)) repeated++;
        else seen.add(key);
      }
      for (const v of vertices(u)) {
        const key=id(v);
        if (!owner.has(key)) owner.set(key,i);
        const a=root(i), b=root(owner.get(key));
        if (a!==b) { parents[a]=b; components--; }
      }
    });
    const missing=wanted.size-seen.size;
    const proper = poses.every(({matrix:m}) => dot(cross(m[0],m[1]),m[2])===1 &&
      matmul(m,identity.map(e=>mul(m,e))).every((row,i)=>row.every((v,j)=>v===identity[i][j])));
    const ok=proper && !missing && !repeated && !extra && components===1;
    return {ok,proper,octa,tetra,total:wanted.size,missing,repeated,extra,components};
  }

  const tetraFaces = [[0,1,2],[0,1,3],[0,2,3],[1,2,3]];
  const octaFaces = [];
  for (let i=0; i<8; i++) octaFaces.push([i&1,2+((i>>1)&1),4+((i>>2)&1)]);
  // Cancel faces shared inside the same copy, retaining interfaces with the
  // other four copies so each can also be displayed on its own.
  function makeModel(rows) {
    const incidence = new Map();
    const cells = rows.map(u => {
      const points = vertices(u), c=scale(u,0.5);
      const faces = points.length===6 ? octaFaces : tetraFaces;
      for (const [i,j,k] of faces) {
        const a=points[i], b=points[j], d=points[k];
        const key = [id(a),id(b),id(d)].sort((x,y)=>x-y).join(',');
        if (incidence.delete(key)) continue;
        const forward=dot(cross(sub(b,a),sub(d,a)),sub(a,c))>0;
        incidence.set(key,forward ? [a,b,d] : [a,d,b]);
      }
      return points;
    });
    const shell = [...incidence.values()];
    // A triangular face lies on the exterior iff its centroid is on the boundary.
    const outside = poses.map(({matrix,shift}) => shell.filter(([a,b,c]) =>
      norm1(add(mul(matrix,add(a,add(b,c))),scale(shift,3)))===60
    ));

    // For z <= height the clipped side faces and the new horizontal polygons
    // are generated in prototype space. Their winding points out of the solid.
    function section(index,height,onlyOuter) {
      const {matrix,shift} = poses[index];
      const up = matrix[2], h=height-shift[2], polygons=[];
      const crossing = (a,b,da,db) => add(a,scale(sub(b,a),da/(da-db)));
      for (const face of onlyOuter ? outside[index] : shell) {
        const ds = face.map(p => dot(p,up)-h);
        if (Math.max(...ds)<=0) { polygons.push(face); continue; }
        if (Math.min(...ds)>=0) continue;
        const poly=[];
        for (let i=0; i<3; i++) {
          const j=(i+1)%3;
          if (ds[i]<=0) poly.push(face[i]);
          if (ds[i]*ds[j]<0) poly.push(crossing(face[i],face[j],ds[i],ds[j]));
        }
        polygons.push(poly);
      }
      for (const points of cells) {
        const ds=points.map(p => dot(p,up)-h);
        if (Math.min(...ds)>=0 || Math.max(...ds)<=0) continue;
        const ring=[];
        for (let i=0; i<points.length; ++i) {
          if (ds[i]===0) ring.push(points[i]);
          for (let j=0; j<i; ++j) {
            // Opposite octahedron vertices do not form an edge.
            if (points.length===6 && (i>>1)===(j>>1)) continue;
            if (ds[i]*ds[j]<0) ring.push(crossing(points[i],points[j],ds[i],ds[j]));
          }
        }
        const center=scale(ring.reduce(add,[0,0,0]),1/ring.length);
        const angle=p=>Math.atan2(dot(sub(p,center),matrix[1]),dot(sub(p,center),matrix[0]));
        ring.sort((a,b)=>angle(a)-angle(b));
        polygons.push(ring);
      }
      return polygons;
    }
    return {shell,outside,section};
  }

  return {add,sub,scale,dot,cross,mul,matmul,poses,poseAt,vertices,makeModel,verify};
})();
