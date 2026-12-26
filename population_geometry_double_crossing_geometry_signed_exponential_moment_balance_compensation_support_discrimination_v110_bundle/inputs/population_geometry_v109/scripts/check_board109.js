const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const charts={},els={};const el=id=>els[id]||(els[id]={on(k,f){this[k]=f}})
el('route').value='main'
const context={document:{getElementById:el},Plotly:{react(id,data,layout){
 charts[id]=data
 for(let t of data)assert(t.x.length>0&&t.x.length===t.y.length&&[...t.x,...t.y].every(v=>Number.isFinite(v)||typeof v==='string'))
}}}
vm.runInNewContext(script,context)
let count=0
const S=vm.runInNewContext('data.summary',context)
for(let t of S){
 el('route').value=t.route;el('route').onchange()
 el('contrast').value=t.contrast;el('contrast').onchange()
 el('scales').plotly_click({points:[{x:t.stride}]})
 assert(Math.abs(Number(el('obs').textContent)-t.cos_shift)<.000006)
 for(let p of charts.weights[0].x){
  el('weights').plotly_click({points:[{x:p}]})
  assert(el('movement').textContent.startsWith(p+' '));count++
 }
 for(let id of ['reset','linear','cross']){
  if(id=='cross'&&el(id).disabled)continue
  el(id).onclick()
  assert(Math.abs(charts.weights[0].y.reduce((a,b)=>a+b,0)-100)<1e-8)
 }
}
console.log('PASS',Object.keys(charts).length,'charts,',count,'targets')
