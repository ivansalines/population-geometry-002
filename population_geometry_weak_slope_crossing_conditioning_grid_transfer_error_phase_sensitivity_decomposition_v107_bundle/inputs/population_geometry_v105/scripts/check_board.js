const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const charts={},els={};const el=id=>els[id]||(els[id]={on(k,f){this[k]=f}})
el('slider').value=0;el('pair').value='CD';el('view').value='h'
const context={document:{getElementById:el},Plotly:{react(id,data,layout){
 assert(Array.isArray(layout.shapes));charts[id]=data
 for(let t of data)assert(t.x.length>0&&t.x.length===t.y.length&&t.y.every(Number.isFinite))
}}}
vm.runInNewContext(script,context)
for(let v of ['h','t','pull']){el('view').value=v;el('view').onchange();assert.equal(charts.banks[0].x.length,6)}
for(let p of charts.bars[0].x){
 el('pair').value=p;el('pair').onchange()
 for(let action of ['start','near','end']){el(action).onclick();assert(!el('read').textContent.includes('NaN'))}
}
el('norm').plotly_click({points:[{pointNumber:2}]});assert.equal(+el('slider').value,2)
assert.equal(Object.keys(charts).length,7);console.log('V105 seven panels and all callback fixtures PASS')
