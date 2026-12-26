const vm=require('vm'),fs=require('fs'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const e={},get=k=>e[k]||(e[k]={style:{}}),charts={}
const ctx={document:{getElementById:get},Plotly:{react(k,a){for(let t of a)assert(t.x.length&&t.x.length===t.y.length&&t.y.every(v=>v===null||Number.isFinite(v)||typeof v==='string'));charts[k]=a}}}
vm.createContext(ctx);vm.runInContext(script,ctx)
const d=vm.runInContext('data',ctx)
for(let [i,b] of d.summary.entries()){
 get('link').value=String(i);get('link').onchange()
 for(let m of new Set(d.profiles.map(r=>r.model))){
 get('model').value=m;get('model').onchange()
 assert.equal(charts.scan[0].x.length,d.scan.filter(r=>r.x===b.x&&r.y===b.y).length)
 if(b.schedule!=='none')assert(charts.gap[1].y.every(v=>v!==null))
 assert(!get('stats').innerHTML.includes('undefined'))
 }}
console.log('PASS · bridge, model, gap and timing callbacks')
