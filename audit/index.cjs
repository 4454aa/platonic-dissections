/* Run in a distribution with Node.js. --compare additionally reads the local Git tag. */
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const {execFileSync} = require('node:child_process');
const assert = require('node:assert/strict');
const root = path.resolve(__dirname,'..');
const read = f => fs.readFileSync(path.resolve(root,f),'utf8');
function collect(readSource) {
  const src = readSource("docs/examples.js")+"\n"+readSource("docs/lookup.js").split('const get=')[0];
  const matches = vm.runInNewContext(src+"\nmatches");
  const keys = [], short = [], files = new Set();
  for(const s of 'TCODI') {
    for(let i=1; i<=500; i++){
      const rows = matches(s,BigInt(i));
      const labels = rows.map(r=>r.label);
      const complete = labels.some(l=>['有限证书','完整实例'].includes(l));
      if(complete)short.push(s+i);
      if(i<=120 && (complete || labels.some(l=>['直接构造','对称构造','证明稿'].includes(l))))keys.push(s+i);
      for(const row of rows){
        files.add(row.path);
        if(row.data)files.add(row.data);
      }
    }
  }
  return {keys,short,files};
}

const table = read('份数表.csv').trim().split(/\r?\n/).slice(1).map(r=>r.split(','));
assert.equal(table.length,600);
for(const [i, row] of table.entries()){
  assert.equal(row.length,8);
  assert.equal(row[0],'TCODI'[Math.floor(i/120)]+String(1+i%120));
  assert(fs.statSync(path.join(root,row[7])).isFile());
}
const now = collect(read);
assert.deepEqual(now.keys,table.filter(r=>r[5]).map(r=>r[0]));
assert.equal(now.keys.length,296);
assert.equal(now.short.length,43);
const catalog = Array.from(read('CATALOG.md').matchAll(/^\| (正四面体|正八面体) \| (\d+) \|/gm),
                           m=>(m[1]==='正四面体'?'T':'O')+m[2]);
assert.deepEqual(now.short,catalog);
assert.equal(table.filter(r=>r[3]==='基准已覆盖').length,170);
assert.equal(table.filter(r=>r[3]==='有构造稿').length,126);
const open = read('问题清单.md').split('\n');
for(const s of 'TCODI'){
  const missing = table.filter(r=>r[0][0]===s && Number(r[2])<=30 && !r[5]).map(r=>r[2]);
  assert.ok(open.includes('| '+s+' | '+(missing.join('、')||'无')+' |'));
}
console.log("PASS catalog keys, baseline 170, additional 126, open lists through 30");
for(const file of now.files) assert(fs.statSync(path.join(root,file)).isFile());
console.log("PASS 600 ordered rows, 296 entries, 43 explicit cases,",now.files.size,"linked files for 1..500");
if(process.argv.includes('--compare')){
  const old = collect(f=>execFileSync('git',['show','v0.1.0:'+f],{cwd:root,encoding:'utf8'}));
  assert.equal(old.keys.length,285);
  assert.equal(old.short.length,41);
  assert(old.keys.every(k=>now.keys.includes(k)) && old.short.every(k=>now.short.includes(k)));
  const extra = now.keys.filter(k=>!old.keys.includes(k));
  assert.deepEqual(extra,'O27 O51 D32 D50 I14 I42 I54 I66 I78 I102 I114'.split(' '));
  assert.deepEqual(now.short.filter(k=>!old.short.includes(k)),['O27','O51']);
  console.log('PASS v0.1.0 to v0.2.0: 285 to 296, 41 to 43. Additions:',extra.join(' '));
}
