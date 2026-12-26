const vm=require('vm'),fs=require('fs'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const e={},get=k=>e[k]||(e[k]={style:{}}),charts={}
const ctx={document:{getElementById:get},Plotly:{purge(k){delete charts[k]},react(k,a){for(let t of a)assert(t.x.length&&t.x.length===t.y.length&&t.y.every(v=>v===null||Number.isFinite(v)));charts[k]=a}}}
vm.createContext(ctx);vm.runInContext(script,ctx)
const d=vm.runInContext('data',ctx)
for(let c of new Set(d.limits.map(r=>r.case))){
 get('bank').value=c;get('bank').onchange()
 for(let b of new Set(d.limits.map(r=>r.bound))){get('bound').value=String(b);get('bound').onchange();assert.equal(charts.reach[0].y.length,6)}
 let a=d.links.filter(r=>r.case===c)
 if(!a.length)assert(!charts.roots)
 a.forEach((v,i)=>{get('link').value=String(i);get('link').onchange();assert.equal(charts.roots[0].y.length,129);assert(get('note').textContent.includes(v.status))})
}
console.log('PASS · bank, limits, links, samples and empty sector')
