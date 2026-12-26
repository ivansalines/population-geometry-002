const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const charts={},els={};const el=id=>els[id]||(els[id]={on(k,f){this[k]=f}})
const context={document:{getElementById:el},Plotly:{react(id,data,layout){
 charts[id]=data
 for(let t of data)assert(t.x.length>0&&t.x.length===t.y.length&&[...t.x,...t.y].every(v=>Number.isFinite(v)||typeof v==='string'))
}}}
vm.createContext(context)
vm.runInContext(script,context)
for(const v of vm.runInContext('data.thresholds',context)){
 el('case').value=v.case;el('case').onchange()
 el('arm').value=v.arm;el('tol').value=String(v.bound);el('tol').onchange()
 el('best').onclick();assert.equal(el('target').value,String(v.chosen))
 assert(Math.max(...charts.path[0].y)<=v.bound)
 assert.equal(charts.path[0].y.at(-1),v.error)
 assert(!el('ledger').innerHTML.includes('undefined'))
 el('cheapest').onclick()
}
for(const v of vm.runInContext('data.routes',context)){
 el('case').value=v.case;el('case').onchange()
 el('arm').value=v.arm;el('target').value=String(v.target);el('arm').onchange()
 assert.equal(Math.max(...charts.path[0].y),v.peak)
 assert.equal(charts.path[0].y.length,v.moves+1)
}
console.log('PASS',Object.keys(charts).length,'charts, bounds, policies and selected routes')
