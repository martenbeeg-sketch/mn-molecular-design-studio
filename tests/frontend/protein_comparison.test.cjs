const assert = require('node:assert/strict');
const {test} = require('node:test');
const {readFileSync} = require('node:fs');
const {resolve} = require('node:path');
const {JSDOM} = require('jsdom');

const assets = resolve(__dirname, '../../mn_molecular_design_studio/components/protein_comparison');
const source = readFileSync(resolve(assets, 'compare.js'), 'utf8');
const template = readFileSync(resolve(assets, 'index.html'), 'utf8');

function fixture(unavailable = false) {
  const {window} = new JSDOM(template, {runScripts:'outside-only'});
  const get = id=>window.document.getElementById(id);
  const viewers = [];
  const models = [1,2].map(n=>({name:'<img src=x>', description:'Tool · Model '+n, id:n, pdb:'saved'}));
  const rows = [
    {source:'Native',field:'ptm',label:'pTM',values:[0.5,null]},
    {source:'BinderScope',field:'count',label:'H-bonds',values:[0,2]},
  ];
  get('comparison-data').textContent = JSON.stringify({models,rows});
  window.$3Dmol = {createViewer() {
    if (unavailable && viewers.length) throw Error('Cannot create a WebGL context');
    const view = viewers.length ? [100,7,9,50,0,0,0,1] : [1,2,3,100,0,0,0,1];
    const camera = {
      home:view, view, sets:0, getPerceivedDistance(){return 150-this.view[3];},
      getView(){return this.view.slice();},
      setViewChangeCallback(callback){this.changed=callback;},
      setView(next){this.view=next; this.sets++; this.changed(next);},
      addModel(){}, render(){}, zoomTo(){},
      selectedAtoms(){return [{atom:'N',chain:'A'},{atom:'CA',chain:'B'}];},
      setStyle(_,style){if (style.cartoon) this.color = style.cartoon.colorfunc;},
    };
    viewers.push(camera);
    return camera;
  }};
  window.eval(source);
  return {get, viewers, window};
}

test('linking preserves centers and relative pan/zoom, unlinks and relinks from the latest view', () => {
  const {get,viewers:[a,b]} = fixture();
  a.setView([6,1,3,125,1,0,0,0]);
  assert.deepEqual(b.view,[110,5,9,100,1,0,0,0]);
  assert.equal(b.sets,1);
  assert.equal(a.sets,1);
  get('link').click();
  b.setView([102,7,19,0,0,0,1,0]);
  assert.deepEqual(a.view,[6,1,3,125,1,0,0,0]);
  get('link').click();
  assert.deepEqual(a.view,[2,2,8,75,0,0,1,0]);
  get('reset').click();
  assert.deepEqual(a.view,a.home);
  assert.deepEqual(b.view,b.home);
  assert.notEqual(a.color({chain:'A'}),b.color({chain:'A'}));
  get('chains').click();
  assert.equal(a.color({chain:'B'}),b.color({chain:'B'}));
  assert.notEqual(a.color({chain:'A'}),b.color({chain:'B'}));
});

test('filter on shared values and measurement or source without discarding zero', () => {
  const {get,window} = fixture();
  const [first,second] = get('metrics').rows;
  assert.equal(window.document.querySelector('img'),null);
  assert.match(get('columns').textContent,/Model 1.*Model 2/);
  assert.equal(first.cells[2].textContent,'—');
  assert.equal(second.cells[1].textContent,'0');
  get('common').click();
  assert.equal(get('count').textContent,'1 of 2');
  assert.ok(first.hidden && !second.hidden);
  for (const term of ['binderScope','count','H-bonds','ptm']) {
    get('search').value=term;
    get('search').dispatchEvent(new window.Event('input'));
    assert.equal(get('empty').hidden,term!=='ptm');
  }
  get('common').click();
  assert.ok(!first.hidden && second.hidden);
});

test('one unavailable 3D view leaves the other view and both measurement columns usable', () => {
  const {get,viewers} = fixture(true);
  assert.ok(get('link').disabled && !get('link').checked);
  assert.ok(!get('reset').disabled && viewers.length===1);
  assert.match(get('views').textContent,/3D rendering unavailable/);
  assert.equal(get('metrics').rows[1].cells[2].textContent,'2');
});
