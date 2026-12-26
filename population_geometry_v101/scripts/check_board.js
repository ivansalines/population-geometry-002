const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const charts={},options=[],choice={add(x){options.push(x)}}
const context={document:{getElementById(id){return id==='choice'?choice:{}}},Option:function(x){this.label=x},Plotly:{react(id,data){charts[id]=data;for(let t of data){assert(t.x.length===t.y.length&&t.y.length>0&&t.y.every(Number.isFinite))}}}}
vm.runInNewContext(script,context)
assert.equal(options.length,6)
for(let i=0;i<6;i++){choice.selectedIndex=i;choice.onchange();assert.equal(Object.keys(charts).length,4);assert.equal(charts.path[2].x.length,31);assert(Math.abs(charts.parts[0].y.slice(0,4).reduce((a,b)=>a+b)-charts.parts[0].y[4])<1e-8)}
console.log("Board callbacks PASS")
