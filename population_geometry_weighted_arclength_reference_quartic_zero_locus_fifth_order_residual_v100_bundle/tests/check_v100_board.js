/* Validate every generated chart and selector without a browser. */
const fs = require('fs'), vm = require('vm'), assert = require('assert');
const source = fs.readFileSync(process.argv[2],'utf8');
assert(source.includes('plotly.js v') && !source.includes('@@DATA@@'));
const code = source.split('<script id="pg100">')[1].split('</script>')[0];
const markup=source.split('</script>')[1].split('<script id="pg100">')[0];
const elements = {}, plots = new Set();
const sandbox = {document:{getElementById(id) {
  assert(markup.includes('id="'+id+'"'),id);
  if(!elements[id])elements[id]={add(){},replaceChildren(){},setAttribute(){},checked:false,value:'0'};
  return elements[id];
}}, Option:function(label,value){this.label=label;this.value=value},Plotly:{react(id,traces,layout,config) {
  assert(config.responsive && markup.includes('id="'+id+'"'));plots.add(id);
  for (const t of traces){
    assert(t.x.length===t.y.length && t.x.length>0,id+'  '+t.name);
    for(const n of [...t.x,...t.y])assert(typeof n==='string'||Number.isFinite(n));
  }
}},assert};
vm.runInNewContext(code+`
for(let i=0;i<runs.length;++i){
  el('run').value=i;el('run').onchange();
  for(let j=0;j<run.cases.length;++j){
    el('bank').value=j;el('bank').onchange();
    for(let k=0;k<c.roots.length;k++){
      el('root').value=k;el('root').onchange();
      assert.equal(el('wins').innerHTML.split('<tr>').length,7);
      const frozen=el('lock').textContent;
      for(const check of [true,false]){
        el('full').checked=check;el('full').onchange();
        for(const v of [0,5,199,5000,9700,10000]){
          el('a').value=v;el('a').oninput();
          assert(!/undefined|NaN/.test(el('four').textContent+el('five').textContent));
          assert.equal(frozen,el('lock').textContent);
        }
        el('to4').onclick();assert(Math.abs(+el('four').textContent)<1e-7);
        el('to5').onclick();assert(Math.abs(+el('five').textContent)<1e-7);
      }
    }
  }
}`,sandbox);
assert.equal(plots.size,6);
console.log('V100 BOARD CALLBACKS PASS', [...plots]);
