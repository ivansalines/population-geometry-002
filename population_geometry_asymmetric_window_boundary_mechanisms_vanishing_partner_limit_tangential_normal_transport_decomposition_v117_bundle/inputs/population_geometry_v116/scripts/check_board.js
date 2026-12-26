const vm=require('vm'),fs=require('fs'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const e={},get=k=>e[k]||(e[k]={style:{}}),charts={}
const ctx={document:{getElementById:get},Plotly:{react(k,a){for(let t of a)assert(t.x.length&&t.x.length===t.y.length&&t.y.every(v=>v===null||Number.isFinite(v)||typeof v==='string'));charts[k]=a}}}
vm.createContext(ctx);vm.runInContext(script,ctx)
const d=vm.runInContext('data',ctx)
d.windows.forEach((w,i)=>{get('window').value=String(i);get('window').onchange();assert(charts.edge[0].x.length>=4)})
for(let x of new Set(d.profiles.map(r=>r.x)))for(let m of new Set(d.profiles.map(r=>r.model))){
 get('link').value=String(x);get('model').value=m;get('model').onchange()
 assert(charts.time[0].x.length===charts.arc[0].x.length)
 assert(!get('checks').innerHTML.includes('undefined'))
}
console.log('PASS · windows, ratio, time and arc')
