/* Test the actual slicing code embedded in the standalone T16 viewer, without a DOM. */
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const assert = require("node:assert/strict");
const read = name=>fs.readFileSync(path.resolve(__dirname,"..",name),"utf8");
const html = read("docs/t16.html");
const payload = html.match(/id="coordinates">([^<]+)<\/script>/)[1];
assert.deepEqual(JSON.parse(payload),JSON.parse(read("connected/examples/T16.json")));
const code = html.split("<script>")[1].split("function paint()")[0];
class Path2D {
  moveTo(x,y) {assert.ok(Number.isFinite(x) && Number.isFinite(y))}
  lineTo(x,y) {this.moveTo(x,y)}
  closePath() {}
}
const {prepareSlice,axisSigns} = vm.runInNewContext(code +
  "\n({prepareSlice: n=>{axis=n;prepare();return slice},axisSigns: signs})",{
  document:{getElementById:id=>id==="coordinates"?{textContent:payload}:{getContext:()=>({})}},
  Path2D, Math, JSON
});
assert.equal(axisSigns.filter(s=>s===1).length,8);
assert.equal(axisSigns.filter(s=>s===-1).length,8);
let worst = 0, count = 0;
for(let n=0;n<3;n++){
  const section=prepareSlice(n);
  for(let j=-576;j<576;j++){
    const h=j+0.5;
    const {images,total}=section(h);
    assert.equal(images.length,16);
    for(const image of images)assert.ok(image.count ? image.area>0 : image.area===0);
    // In the projected (x+y, x-y) coordinates the rectangle has side lengths
    // 2*(576+h) and 2*(576-h). This is an area regression test only.
    worst=Math.max(worst,Math.abs(1-total/(4*(576*576-h*h))));
    count++;
  }
}
assert.ok(worst<1e-10);
console.log("PASS",count,"T16 plane sections, maximum relative error",worst);
