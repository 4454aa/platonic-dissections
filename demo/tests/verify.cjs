// Run from any directory with "node tests/verify.cjs". No browser or dependencies.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const source = file => fs.readFileSync(path.join(__dirname,'../js',file),'utf8');
const [rows,g] = vm.runInThisContext([
  source('prototype.js'), source('geometry.js'), '[prototypeCenters, geometry]'
].join('\n'));

const {add,mul,scale,dot,cross,poses,poseAt,vertices} = g;
assert.deepEqual(g.verify(rows), {
  ok:true, proper:true, octa:1068, tetra:2128, total:15980,
  missing:0, repeated:0, extra:0, components:1
});
const changed = [...rows];
changed[1]=rows[0];
assert.equal(g.verify(changed).ok,false);
console.log('PASS  3,196 connected cells × 5 = 15,980 distinct targets');

const model=g.makeModel(rows);
assert.deepEqual(model.outside.map(x=>x.length),[800,800,800,400,400]);
for (const [i,{matrix,shift}] of poses.entries()) {
  const place=p=>add(mul(matrix,p),shift);
  assert.equal(poseAt(i,0).matrix,poses[0].matrix);
  assert.equal(poseAt(i,1).matrix,matrix);
  for (const t of [.1,.5,.9,.9999999999]) {
    const m=poseAt(i,t).matrix;
    assert.ok(Math.abs(dot(m[0],cross(m[1],m[2]))-1)<1e-12);
    for (const [r,v] of m.entries()) for (const [c,w] of m.entries()) {
      assert.ok(Math.abs(dot(v,w)-Number(r===c))<1e-12);
      if (t>.9999) assert.ok(Math.abs(v[c]-matrix[r][c])<1e-8);
    }
  }
  // Moving a whole cell must agree with looking up its transformed center.
  for (const u of rows) {
    const target=add(mul(matrix,u),scale(shift,2));
    assert.deepEqual(vertices(u).map(place).map(String).sort(),vertices(target).map(String).sort());
  }
  const volume6=model.shell.reduce((sum,[a,b,c])=>sum+dot(place(a),cross(place(b),place(c))),0);
  assert.equal(volume6,12800);
}
console.log('PASS  All vertex images, rotation paths, surface counts and signed volumes');

// Area of the z-section is 2(20−|z|)^2. Integrate it to check the volume of
// the retained solid. Twice areas and six times volumes are exact in binary
// for all slider heights (integer or half-integer).
for (let h=-19.5; h<=19.5; h+=.5) {
  const r=20-Math.abs(h);
  const expectedVolume6=h<=0 ? 4*r**3 : 64000-4*r**3;
  for (const outerOnly of [true,false]) {
    let area2=0, volume6=0;
    for (const [i,{matrix,shift}] of poses.entries()) {
      for (const face of model.section(i,h,outerOnly)) {
        const points=face.map(p=>add(mul(matrix,p),shift));
        assert.ok(points.length>=3 && points.every(p=>p[2]<=h));
        const a=points[0];
        for (let k=2; k<points.length; ++k) {
          const b=points[k-1], c=points[k];
          volume6+=dot(a,cross(b,c));
          if (a[2]===h && b[2]===h && c[2]===h) {
            const signed=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
            assert.ok(signed>0);
            area2+=signed;
          }
        }
      }
    }
    assert.equal(area2,4*r*r,'section area at z = '+h);
    assert.equal(volume6,expectedVolume6,'volume at z = '+h);
  }
}
console.log('PASS  79 section areas and retained volumes for both full and individual meshes');
