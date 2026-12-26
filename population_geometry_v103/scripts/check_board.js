const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const charts={},els={view:{value:'hh'},center:{checked:true},cursor:{value:0}}
const el=id=>els[id]||(els[id]={})
const context={document:{getElementById:el},Plotly:{react(id,data){charts[id]=data;for(let t of data){assert(t.x.length===t.y.length&&t.x.every(Number.isFinite)&&t.y.every(v=>Number.isFinite(v)||typeof v==='string'))}},relayout(id,shape){assert(Number.isFinite(shape.shapes[0].x0))}}}
vm.runInNewContext(script,context)
for(let v of ['hh','th','ht','tt','halpha','kappa','half_second']){
 el('view').value=v;el('view').onchange()
 for(let state of [false,true]){el('center').checked=state;el('center').onchange()
 for(let n of [0,200,400]){el('cursor').value=n;el('cursor').oninput();assert(el('rank').textContent.length===13)}
 el('focus').onclick()
 assert.equal(charts.fan[0].x.length,401);assert.equal(charts.law[1].x.length,12)}
}
console.log("Board callbacks PASS · 7 views")
