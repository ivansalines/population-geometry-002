const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const charts={},els={};const el=id=>els[id]||(els[id]={on(k,f){this[k]=f}})
el('route').value='main'
const context={document:{getElementById:el},Plotly:{react(id,data,layout){
 charts[id]=data
 for(let t of data)assert(t.x.length>0&&t.x.length===t.y.length&&[...t.x,...t.y].every(v=>Number.isFinite(v)||typeof v==='string'))
}}}
vm.runInNewContext(script,context)
for(let v of ['main','coarse','shape','alt']){
 el('route').value=v;el('route').onchange()
 for(let c of charts.stability[0].x){
  el('contrast').value=c;el('contrast').onchange()
  for(let [i,p] of charts.shifts[0].x.entries()){
   el('shifts').plotly_click({points:[{x:p}]});assert(el('signed').textContent.startsWith(p))
   const a=charts.ledger[0].y
   assert(Math.abs(a[0]+a[1]+a[2]-a[3])<1e-7 && a[4]===charts.shifts[0].y[i])
   if(c==='0 → 0.5')assert(a[4]===charts.responses[2].y[i])
  }
 }
 for(let k of 'ABCDEF'){el('bank').value=k;el('bank').onchange();assert.equal(charts.responses[0].name,k)}
}
console.log('PASS',Object.keys(charts).length,'charts, 360 target selections and 24 bank selections')
