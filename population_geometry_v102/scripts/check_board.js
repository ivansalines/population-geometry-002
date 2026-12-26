const fs=require('fs'),vm=require('vm'),assert=require('assert')
const script=fs.readFileSync(process.argv[2],'utf8').split('<script>').pop().split('</script>')[0]
const charts={},options=[],choice={add(x){options.push(x)}}
const context={document:{getElementById(id){return id==='choice'?choice:{}}},Option:function(x){this.label=x},Plotly:{react(id,data){charts[id]=data;for(let t of data){assert(t.x.length===t.y.length&&t.y.length>0&&t.y.every(v=>v===null||Number.isFinite(v)))}}}}
vm.runInNewContext(script,context)
assert.equal(options.length,13)
for(let i=0;i<13;i++){choice.selectedIndex=i;choice.onchange();assert.equal(Object.keys(charts).length,4);assert(charts.p[0].x.length>10);assert(charts.c.length===2)}
console.log("Board callbacks PASS")
