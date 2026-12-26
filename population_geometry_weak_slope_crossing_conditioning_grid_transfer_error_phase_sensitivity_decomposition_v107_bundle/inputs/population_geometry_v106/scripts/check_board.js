const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const charts={},els={};const el=id=>els[id]||(els[id]={on(k,f){this[k]=f}})
el('route').value='main';el('model').value='linear';el('spread').value=100
const context={document:{getElementById:el},Plotly:{react(id,data,layout){
 charts[id]=data
 for(let t of data)assert(t.x.length>0&&t.x.length===t.y.length&&[...t.x,...t.y].every(v=>Number.isFinite(v)||typeof v==='string'))
}}}
vm.runInNewContext(script,context)
for(let v of ['main','coarse','shape','alt'])for(let m of ['linear','quadratic']){
 el('route').value=v;el('model').value=m;el('route').onchange()
 for(let p of charts.seq[0].y){
  el('seq').plotly_click({points:[{y:p}]});assert(el('seqNote').textContent.startsWith(p));assert(!el('errNote').textContent.includes('NaN'))
 }
 el('sync').onclick();assert(el('expNote').textContent.includes('undefined'));assert.equal(charts.experiment[2].y[0],0)
 el('reset').onclick();assert(charts.experiment[2].y[0]>0)
}
assert.equal(Object.keys(charts).length,7);console.log('PASS 7 charts, 120 selections and synchronized control')
