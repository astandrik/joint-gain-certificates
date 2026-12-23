// Static checks on a local data file and an isolated test of its numeric model.
// No browser, navigation or DOM simulation.
const fs = require("node:fs");
const {join} = require("node:path");
const assert = require("node:assert/strict");
const file = rel => fs.readFileSync(join(__dirname,'..',rel),'utf8');
const html=file('Explorer.html');
const data=JSON.parse(html.split('type="application/json">')[1].split('</script>')[0]);
const source=html.split('<script>')[1].split('</script>')[0];
assert.equal((html.match(/<script/g)||[]).length,2);
assert(!/https?:|XMLHttpRequest|fetch\(|<iframe|\bonload\b/.test(html));
const ids=Array.from(html.matchAll(/\sid="([^"]+)"/g),m=>m[1]);
assert.equal(new Set(ids).size,ids.length);
for(const [_,id] of source.matchAll(/by\('([^']+)'\)/g))assert(ids.includes(id));
const close=(a,b)=>assert(Math.abs(a-b)<1e-8,[a,b]);
const num=s=>s.split('/').map(Number).reduce((a,b)=>a/b);
const rows=file('results/trimming.csv').trim().split(/\r?\n/).slice(1).map(l=>l.split(',').map(num));
const model=(type,omt,r)=>{
 let total=0,nt=0;
 for(let i=4;i<=6;i++)if(i!==+omt){
   let left=1-r;
   for(const [s,weight] of data.costs[type+i]){
     const amt=Math.min(left,weight);
     total+=s*amt;left-=amt;
   }
   nt++;
 }
 return total/nt;
};
const normalize=x=>x.replace(/\s/g,'');
assert(normalize(source).includes('constcalc=type=>'+normalize(String(model)).split('=>')[1]));
let verified=0;
for (let n=1;n<=22;n++) {
 let full=0;
 for(let t=4;t<=6;t++){
  const g=data.groups[t], seq=g[Math.min(n,Math.max(...Object.keys(g).map(Number)))];
  const total=seq.reduce((s,[a,b,c,d,x,m,y,l])=>s+(c-a)*(x/m+y/l-1),0);
  close(total,data.sizes[n-1][t-4]);
  full+=total/3;
  verified++;
 }
 close(full,data.sizes[n-1][3]);
}
for(const [r,p,s] of rows){
 close(model('gain',0,r),p);
 close(model('signed',0,r),s);
}
for(const [key,r] of Object.entries(data.rates))close(model('signed',key,r),0);
for(let i=0;i<=500;i++)for(const j of [0,4,5,6]){
 let p=model('gain',j,i/1000),s=model('signed',j,i/1000);
 assert(p>=s-1e-8 && p>=-1e-8);
}
console.log(JSON.stringify({segmentChoices:verified,rateChecks:rows.length,roots:4,continuousSettings:2004}));

const [fields,...models]=file('results/prefix.csv').trim().split(/\r?\n/).map(r=>r.split(','));
assert.equal(data.censor.length,8);
assert.deepEqual(data.censor,models.map(r=>Object.fromEntries(fields.map((k,i)=>[k,r[i]]))));
for (const line of data.censor) {
  const val=num(line.first_nonpositive_signed);
  assert(val>=0 && val<1);
  if(line.model==='broad')close(val,data.rates[line.omit]);
  else assert(val>=data.rates[line.omit]);
}
console.log('Verified all eight completion rows.');
