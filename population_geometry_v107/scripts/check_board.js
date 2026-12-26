const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const charts={},els={};const el=id=>els[id]||(els[id]={on(k,f){this[k]=f}})
el('route').value='main';el('offset').value=30
const context={document:{getElementById:el},Plotly:{react(id,data,layout){
 charts[id]=data
 for(let t of data)assert(t.x.length>0&&t.x.length===t.y.length&&[...t.x,...t.y].every(v=>Number.isFinite(v)||typeof v==='string'))
}}}
vm.runInNewContext(script,context)
for(let v of ['main','coarse','shape','alt']){
 el('route').value=v;el('route').onchange()
 for(let p of charts.move[0].x){
  el('stress').plotly_click({points:[{x:p}]});assert(el('moveNote').textContent.startsWith(p));assert(!el('errNote').textContent.includes('NaN'))
  const tot=charts.network[0].y.reduce((a,b)=>a+b,0)
  assert(Math.abs(tot-charts.move[1].y[charts.move[1].x.indexOf(p)])<1e-7)
 }
 for(let d of [-100,0,100]){el('offset').value=d;el('offset').oninput();if(!d)assert(charts.stress[0].y.every(v=>v===0))}
 el('weak').onclick();assert.equal(el('weakest').textContent,el('pair').value)
 el('force').onclick();assert.equal(el('forcing').textContent,el('pair').value)
}
console.log('PASS',Object.keys(charts).length,'charts, 60 pair selections and signed stress controls')
