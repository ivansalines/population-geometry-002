const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const charts={},els={axis:{value:'hh'},zoom:{checked:true},pair:{selectedIndex:0}}
const el=id=>els[id]||(els[id]={})
const context={document:{getElementById:el},Plotly:{react(id,data){charts[id]=data;for(let t of data){assert(t.x.length===t.y.length&&[...t.x,...t.y].every(v=>Number.isFinite(v)||typeof v==='string'))}}}}
vm.runInNewContext(script,context)
for(let v of ['hh','th'])for(let i of [0,1,2])for(let zoom of [true,false]){
 el('axis').value=v;el('pair').selectedIndex=i;el('zoom').checked=zoom;el('axis').onchange()
 assert.equal(charts.pred.length,2);assert.equal(charts.bank[0].x.length,6);assert(!el('summary').textContent.includes('NaN'))
}
console.log('V104 board callbacks PASS')
