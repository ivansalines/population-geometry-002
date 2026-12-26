const vm=require('vm'),fs=require('fs'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const e={},get=k=>e[k]||(e[k]={style:{}}),charts={}
const ctx={document:{getElementById:get},Plotly:{react(k,a){for(let t of a)assert(t.x.length===t.y.length&&t.y.every(v=>v===null||v===null||Number.isFinite(v)||typeof v==='string'));charts[k]=a}}}
vm.createContext(ctx);vm.runInContext(script,ctx)
const d=vm.runInContext('data',ctx)
d.laws.forEach((v,i)=>{get('law').value=String(i);get('law').onchange();assert(!get('fit').textContent.includes('undefined'))})
for(let r of d.profiles.filter(r=>r.position===0)){
 get('link').value=String(r.x);get('model').value=r.model;get('mode').value=r.mode
 for(let w of [.05,.1]){get('width').value=String(w);get('width').onchange();assert(charts.curve[0].x.length===r.n+1)}
}
assert(charts.handover.length===3)
console.log('PASS · laws, signed crests, local shapes and handover')
