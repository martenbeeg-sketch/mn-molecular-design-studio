const assert = require('node:assert/strict');
const {test} = require('node:test');
const {readFileSync} = require('node:fs');
const {resolve} = require('node:path');
const {JSDOM} = require('jsdom');

const dir = resolve(__dirname, '../../mn_molecular_design_studio/components/protein_comparison');
const read = file=>readFileSync(resolve(dir,file),'utf8');

function fixture(overlay) {
  const {window} = new JSDOM(read('alignment.html'),{runScripts:'outside-only'});
  const el = id=>window.document.getElementById(id);
  const groups = [], markers = new Set();
  const models = [[0,1,2],[0,null,1]].map((columns,i)=>({
    columns,chain:'X',name:'<img>',description:'test',pdb:'saved',
    sites: Array.from(i?'AG':'ACG',(aa,j)=>({aa,label:'X '+(12+j),ca:j+1,serials:[j+1]}))
  }));
  el('comparison-data').textContent=JSON.stringify({models,reference:0,overlay});
  window.$3Dmol={createViewer:()=>({
    zoomTo(){},render(){},addSphere(marker){markers.add(marker);return marker;},removeShape(marker){markers.delete(marker);},
    addModel(){
      const group = {
        setStyle(){},setClickable(sel,val,callback){this.pick=callback;},hide(){},show(){},
        selectedAtoms:()=>[1,2,3].map(serial=>({serial,atom:'CA',x:serial,y:0,z:0})),
      };
      groups.push(group);
      return group;
    }
  })};
  window.eval(read('alignment.js'));
  return {el,groups,markers,window};
}

test('corresponding 3D picks use the correct aligned column, gaps receive no marker',()=>{
  const {el,groups,markers,window} = fixture(true);
  el('next').click();
  assert.match(el('selection').textContent,/Column 2.*Model B · Gap/);
  assert.equal(markers.size,1);
  groups[1].pick({serial:2});
  assert.match(el('selection').textContent,/Column 3.*X 14.*X 13/);
  assert.equal(markers.size,2);
  el('legend').querySelector('input').click();
  assert.equal(markers.size,1);
  assert.equal(window.document.querySelector('img'),null);
});

test('sequence letters, arrow keys and difference navigation highlight both tracks',()=>{
  const {el,markers,window} = fixture(false);
  assert.equal(el('models').children.length,2);
  const sequence = el('sequence');
  sequence.querySelector('button').click();
  assert.equal(markers.size,2);
  sequence.dispatchEvent(new window.KeyboardEvent('keydown',{key:'ArrowRight'}));
  assert.equal(sequence.querySelectorAll('button.active').length,2);
  assert.equal(markers.size,1);
  el('previous').click();
  assert.match(el('selection').textContent,/Column 2/);
});
