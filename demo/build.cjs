// Optional one-file edition for sharing. The source index.html also works directly.
const fs=require('node:fs');
const path=require('node:path');
const read=name=>fs.readFileSync(path.join(__dirname,name),'utf8');
const logo='data:image/svg+xml;base64,'+Buffer.from(read('mark.svg')).toString('base64');
const scripts=[];
const html=read('index.html')
  .replaceAll('="mark.svg"','="'+logo+'"')
  .replace('<link rel="stylesheet" href="styles.css">',()=>'<style>\n'+read('styles.css')+'</style>')
  .replace(/  <script defer src="(.+?)"><\/script>\n/g,(_,file)=>{
    const body=read(file);
    if (/<\/script/i.test(body)) throw Error('Unexpected HTML end tag in '+file);
    scripts.push('<script>\n'+body+'</script>');
    return '';
  })
  .replace('</body>',()=>scripts.join('\n')+'\n</body>');
if (scripts.length!==7 || /<(script|img) [^>]*src="(?!data:)|<link [^>]*href="(?!data:)/i.test(html)) {
  throw Error('Please check the list of local assets');
}
const folder=path.join(__dirname,'../docs');
fs.mkdirSync(folder,{recursive:true});
const target=path.join(folder,'octahedron.html');
fs.writeFileSync(target,html);
console.log(target);
