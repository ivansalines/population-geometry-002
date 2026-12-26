const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const charts={},els={};const el=id=>els[id]||(els[id]={on(k,f){this[k]=f}})
const context={document:{getElementById:el},Plotly:{react(id,data,layout){
 charts[id]=data
 for(let t of data)assert(t.x.length>0&&t.x.length===t.y.length&&[...t.x,...t.y].every(v=>Number.isFinite(v)||typeof v==='string'))
}}}
vm.createContext(context)
vm.runInContext(script,context)
for(const v of vm.runInContext('data.criteria',context)){
 el('case').value=v.case;el('tol').value=String(v.tolerance);el('tol').onchange()
 assert.equal(el('target').value,String(v.chosen))
 assert.equal(charts.path[0].x.at(-1),v.path_size)
 assert(Math.max(...charts.path[0].y)<=v.tolerance)
 for(const x of charts.frontier[0].x){
  el('frontier').plotly_click({points:[{x}]})
  assert.equal(charts.path[0].x.at(-1),x)
  assert(!el('ledger').innerHTML.includes('undefined'))
 }
 el('best').onclick()
}
console.log('PASS',Object.keys(charts).length,'charts, all bounds, destination sizes and path ledger')
