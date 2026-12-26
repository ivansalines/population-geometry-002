const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const charts={},els={};const el=id=>els[id]||(els[id]={on(k,f){this[k]=f}})
el('case').value='shape4';el('model').value='reference';el('power').value='500'
const context={document:{getElementById:el},Plotly:{react(id,data,layout){
 charts[id]=data
 for(let t of data)assert(t.x.length>0&&t.x.length===t.y.length&&[...t.x,...t.y].every(v=>Number.isFinite(v)||typeof v==='string'))
}}}
vm.runInNewContext(script,context)
for(let c of ['shape4','alt23']){
 el('case').value=c;el('case').onchange()
 for(let m of ['reference','back','half_slope']){
  el('model').value=m;el('model').onchange()
  for(let id of ['one','two']){
   el(id).onclick();assert(Math.abs(charts.terms[0].y.reduce((a,b)=>a+b,0))<1e-7)
  }
  for(let id of ['tight','triple']){
   el(id).onclick();assert(!el('sub').textContent.includes('CSV'))
   if(id==='tight')assert(Number(el('err').textContent)<=.01)
   else assert.equal(el('size').value,'3')
  }
 }
}
console.log('PASS',Object.keys(charts).length,'charts, both cases and all models')
