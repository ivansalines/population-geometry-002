/* Exercise the chart callbacks on generated output, substituting a trace validator for the renderer. */
const fs = require('fs'),vm = require('vm'), assert = require('assert');
const source = fs.readFileSync(process.argv[2],'utf8');
const code = source.split('<script id="pg99">')[1].split('</script>')[0];
const elements = {}, plots = new Set();
const sandbox = {document:{getElementById(id) {
  assert(source.includes('id="'+id+'"'));
  if(!elements[id])elements[id]={add(){},replaceChildren(){},value:id==='offset'?'16':'0'};
  return elements[id];
}}, Option:function(label,value){this.label=label;this.value=value},Plotly:{react(id,traces,layout,config) {
  assert(config.responsive && source.includes('id="'+id+'"'));plots.add(id);
  for (const t of traces){
    assert(t.x.length===t.y.length && t.x.length>0);
    for(const n of [...t.x,...t.y])assert(typeof n==='string'||n===null||Number.isFinite(n));
  }
}},assert};
vm.runInNewContext(code+`
for(let i=0;i<runs.length;++i){
  el('run').value=i;el('run').onchange();
  for(let j=0;j<run.banks.length;++j){
    el('bank').value=j;el('bank').onchange();
    assert(el('wins').innerHTML.split('<tr>').length===5);
    for(let k=0;k<30;++k){
      el('offset').value=k;el('offset').oninput();
      assert(!/undefined|NaN/.test(el('readout').textContent));
    }
  }
}`,sandbox);
assert.equal(plots.size,7);
console.log('V99 BOARD CALLBACKS PASS', [...plots]);
