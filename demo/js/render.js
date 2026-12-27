// Orthographic, z-buffered rendering. No external libraries or remote assets.
function makeRenderer(canvas, model, colors) {
  const {sub,dot,cross,scale,add,mul} = geometry;
  const gl = canvas.getContext('webgl2', {alpha:true, antialias:true, depth:true});
  const palette = colors.map(hex => hex.slice(1).match(/../g).map(x=>parseInt(x,16)/255));
  const uniforms = {};

  if (gl) {
    const program=gl.createProgram();
    function shader(type,src) {
      const s=gl.createShader(type);
      gl.shaderSource(s,src);
      gl.compileShader(s);
      if (!gl.getShaderParameter(s,gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(s));
      gl.attachShader(program,s);
      gl.deleteShader(s);
    }
    shader(gl.VERTEX_SHADER,`#version 300 es
      layout(location=0) in vec3 position;
      layout(location=1) in vec3 normal;
      layout(location=2) in vec3 bary;
      layout(location=3) in float variation;
      uniform mat3 basis;
      uniform vec3 shift;
      uniform vec2 center, display;
      uniform float size;
      out vec3 edge;
      out vec3 surface;
      out vec3 loc;
      out float grain;
      void main() {
        vec3 p = basis * position + shift;
        gl_Position = vec4((p.xy*size+center)*2./display,-p.z/64.,1.);
        edge = bary;
        surface = basis * normal;
        loc = p;
        grain = variation;
      }`);
    shader(gl.FRAGMENT_SHADER,`#version 300 es
      precision highp float;
      in vec3 edge;
      in vec3 surface;
      in vec3 loc;
      in float grain;
      uniform vec3 pigment;
      uniform float pixelRatio, outline, relief;
      out vec4 frag;
      void main() {
        vec3 n = normalize(surface);
        float key = dot(n, normalize(vec3(-0.63,0.75,0.35)));
        float light = 0.865 + 0.33*key + 0.0042*loc.y + grain;
        vec3 shadow = vec3(0.77,0.79,0.98);
        float depth = smoothstep(-8.,14.,loc.z);
        light *= mix(1.,0.64+0.36*depth,relief);
        vec3 color = pigment * min(1.,light) * mix(shadow,vec3(1.),smoothstep(0.34,1.,light));
        color += max(0.,light-0.96) * (1.-color) * 0.94;
        color += 0.085*pow(max(0.,dot(n,normalize(vec3(-.3,.7,.72)))),10.);
        // Screen-space distances to the three real polygon sides. An omitted
        // side has constant barycentric coordinate 1 (a fan diagonal).
        vec3 dx=dFdx(edge), dy=dFdy(edge);
        vec3 dist = abs(edge)/max(sqrt(dx*dx+dy*dy),vec3(0.00001));
        float d = min(dist.x,min(dist.y,dist.z))/pixelRatio;
        float rim = 1.-smoothstep(0.,0.95,d);
        color = mix(color,vec3(.99,1.,1.),rim*outline);
        frag = vec4(color,1.);
      }`);
    gl.linkProgram(program);
    if (!gl.getProgramParameter(program,gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(program));
    gl.useProgram(program);
    for (const key of ['basis','shift','center','display','size','pixelRatio','pigment','outline','relief'])
      uniforms[key]=gl.getUniformLocation(program,key);
    gl.enable(gl.DEPTH_TEST);
    gl.enable(gl.CULL_FACE);
    gl.clearColor(0,0,0,0);
  }

  function createMesh(polygons) {
    if (!gl) return polygons;
    const count=polygons.reduce((sum,f)=>sum+3*(f.length-2),0);
    const data=new Float32Array(count*10);
    let offset=0;
    function vertex(p,n,x,y,z,v) {
      data.set(p,offset); data.set(n,offset+3);
      data[offset+6]=x; data[offset+7]=y; data[offset+8]=z; data[offset+9]=v;
      offset+=10;
    }
    for (const face of polygons) {
      const [a,b,c]=face;
      const normal=cross(sub(b,a),sub(c,a));
      const grain=Math.sin(dot(add(a,add(b,c)),[13.73,47.5,9.34]))*0.028;
      for (let j=1; j<face.length-1; ++j) {
        // Every triangle fan diagonal is invisible, including on the cut.
        const hideY=+(j!==face.length-2), hideZ=+(j!==1);
        vertex(a,normal,1,hideY,hideZ,grain);
        vertex(face[j],normal,0,1,hideZ,grain);
        vertex(face[j+1],normal,0,hideY,1,grain);
      }
    }
    const buffer=gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER,buffer);
    gl.bufferData(gl.ARRAY_BUFFER,data,gl.STATIC_DRAW);
    return {buffer,count};
  }

  const exterior=model.outside.map(createMesh);
  let body=null, cutKey='', cuts=[];
  function meshes(cut,outerOnly) {
    if (cut!==null) {
      const key=cut+':'+outerOnly;
      if (key!==cutKey) {
        if (gl) for (const mesh of cuts) gl.deleteBuffer(mesh.buffer);
        cuts=geometry.poses.map((_,i)=>createMesh(model.section(i,cut,outerOnly)));
        cutKey=key;
      }
      return cuts;
    }
    if (outerOnly) return exterior;
    if (!body) body=createMesh(model.shell);
    return geometry.poses.map(()=>body);
  }

  // Plain Canvas is a fallback on machines without WebGL 2. The same outward
  // polygons and camera are used in both renderers.
  const ctx=gl ? null : canvas.getContext('2d');
  function paint(items,buffers,dpr,w,h) {
    ctx.setTransform(dpr,0,0,dpr,0,0);
    ctx.clearRect(0,0,w,h);
    const projected=[];
    for (const {index,basis,shift,x,y,size,relief,outline} of items) {
      for (const face of buffers[index]) {
        const normal=mul(basis,cross(sub(face[1],face[0]),sub(face[2],face[0])));
        if (normal[2]<=0) continue;
        const points=face.map(p=>add(mul(basis,p),shift));
        const z=points.reduce((s,p)=>s+p[2],0)/points.length;
        const light=0.83+0.31*dot(normal,[-.43,.68,.6])/Math.hypot(...normal);
        const factor=light*(1-relief*Math.min(.36,Math.max(0,(14-z)*.017)));
        const rgb=palette[index].map(c=>Math.round(255*(factor<1?c*factor:c+(1-c)*(factor-1))));
        projected.push({z,points,x,y,size,outline,fill:'rgb('+rgb.join(',')+')'});
      }
    }
    projected.sort((a,b)=>a.z-b.z);
    ctx.lineJoin='round';
    for (const {points,x,y,size,outline,fill} of projected) {
      ctx.beginPath();
      for (const p of points) ctx.lineTo(x+p[0]*size,y-p[1]*size);
      ctx.closePath();
      ctx.fillStyle=fill;
      ctx.fill();
      ctx.strokeStyle=fill;
      ctx.lineWidth=0.68;
      ctx.stroke();
      ctx.strokeStyle='rgba(255,255,255,'+outline+')';
      ctx.lineWidth=.64;
      ctx.stroke();
    }
  }

  return function draw(w,h,items,cut,outerOnly) {
    const dpr=Math.min(window.devicePixelRatio||1,2.5);
    const width=Math.round(w*dpr),height=Math.round(h*dpr);
    if (canvas.width!==width || canvas.height!==height) {
      canvas.width=width;
      canvas.height=height;
    }
    const buffers=meshes(cut,outerOnly);
    if (!gl) return paint(items,buffers,dpr,w,h);
    gl.viewport(0,0,width,height);
    gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
    gl.uniform2f(uniforms.display,w,h);
    gl.uniform1f(uniforms.pixelRatio,dpr);
    for (const {index,basis,shift,x,y,size,relief,outline} of items) {
      const {buffer,count}=buffers[index];
      gl.bindBuffer(gl.ARRAY_BUFFER,buffer);
      for (let i=0; i<4; i++) {
        gl.enableVertexAttribArray(i);
        gl.vertexAttribPointer(i,i===3?1:3,gl.FLOAT,false,40,12*i);
      }
      gl.uniformMatrix3fv(uniforms.basis,false,[0,1,2].flatMap(j=>basis.map(row=>row[j])));
      gl.uniform3fv(uniforms.shift,shift);
      gl.uniform2f(uniforms.center,x-w/2,h/2-y);
      gl.uniform1f(uniforms.size,size);
      gl.uniform1f(uniforms.relief,relief);
      gl.uniform1f(uniforms.outline,outline);
      gl.uniform3fv(uniforms.pigment,palette[index]);
      gl.drawArrays(gl.TRIANGLES,0,count);
    }
  };
}
