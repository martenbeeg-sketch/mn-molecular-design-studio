const assert = require('node:assert/strict');
const {test} = require('node:test');
const {readFileSync} = require('node:fs');
const {resolve} = require('node:path');
const {JSDOM} = require('jsdom');

const assets = resolve(__dirname, '../../mn_molecular_design_studio/components/binderscope_inspector');
const source = readFileSync(resolve(assets, 'inspector.js'), 'utf8');
const sections = readFileSync(resolve(assets, 'sections.js'), 'utf8');
const template = readFileSync(resolve(assets, 'index.html'), 'utf8');

function fixture(confirmed = true) {
  const residue = (side, number) => ({id:`${side}:${number}`, side, number, aa:'A', label:`A${number + 300}`,
    author:`${side}:${number + 300}`, xyz:[number, 0, 0], confidence:side === 'B' && confirmed ? 80 : null,
    burial:20, ss:'H', interface:true});
  return {title:'Saved design', target_label:'Saved target', source_sha256:'verified', limitation:'One conformation',
    target_caption:'Saved numbering', hbond_basis:'computed', extra_chains:0, unmapped_interactions:0,
    confidence_confirmed:confirmed, residues:{A:[residue('A',1),residue('A',2)], B:[residue('B',1),residue('B',2)]},
    contacts:[{target:'A:1',binder:'B:1',kind:'H-bond + salt bridge',distance:3,pairs:3},
      {target:'A:1',binder:'B:2',kind:'Contact',distance:4,pairs:1}],
    interactions:[{kind:'H-bond',start:[0,0,0],end:[3,0,0]}, {kind:'Salt bridge',start:[0,0,0],end:[0,3,0]}],
    hotspots:[{id:'A:2',requested:'X302',status:'missed',minimum_distance_angstrom:6.84}],
    hotspot_status:'assessed', polar:[{id:'B:2',atom:'N'}],
    patches:[{area:30,res:[1]}], liabilities:[{kind:'Test motif',pos:2,reason:'Recorded warning',sev:'warn'}],
    reference:{status:'unavailable',reason:'No fixed original reference'}, pdb:'display-copy'};
}

function inspector(payload = fixture()) {
  const dom = new JSDOM(template, {runScripts:'outside-only'});
  const {window} = dom;
  window.document.getElementById('assessment-data').textContent = JSON.stringify(payload);
  const calls = {cylinders:[], surfaces:[], zooms:[], styles:[], renders:0};
  const model = {setStyle:(selection,style)=>calls.styles.push({selection,style})};
  const viewer = {
    addModel:()=>model, selectedAtoms:()=>[{x:0,y:0,z:0}],
    removeAllShapes:()=>{calls.cylinders=[];}, removeAllLabels:()=>{}, removeAllSurfaces:()=>{},
    removeShape:()=>{}, removeLabel:()=>{}, addSphere:()=>({}), addLabel:()=>({}),
    addCylinder:shape=>{calls.cylinders.push(shape);return shape;},
    addSurface:(type,style,selection)=>{calls.surfaces.push({type,style,selection});return Promise.resolve();},
    render:()=>{calls.renders++;}, zoomTo:selection=>calls.zooms.push(selection), zoom:()=>{},
    setHoverable:()=>{}, setClickable:()=>{}, resize:()=>{}, pngURI:()=>''
  };
  window.$3Dmol = {SurfaceType:{VDW:1},createViewer:()=>viewer};
  window.ResizeObserver = class {observe() {}};
  window.eval(payload.inline ? sections + '\n' + source : source);
  const document = window.document;
  return {window,document,calls,close:()=>window.close()};
}

test('all analysis views switch locally without changing the measurements', () => {
  const view = inspector();
  for (const name of ['findings','confidence','footprint','interface']) {
    view.document.getElementById('tab-'+name).click();
    assert.equal(view.document.getElementById('tab-'+name).getAttribute('aria-selected'), 'true');
    assert.equal(view.document.getElementById('panel-'+name).hidden, false);
    assert.equal([...view.document.querySelectorAll('[role=tabpanel]')].filter(panel=>!panel.hidden).length, 1);
  }
  assert.match(view.document.getElementById('findings').textContent, /1 intended hotspot not contacted/);
  assert.equal(view.document.querySelectorAll('.network-edge').length, 2);
  assert.equal(view.document.getElementById('viewer').dataset.ready, 'true');
  view.close();
});

test('residue hover and keyboard selection link sequence, network and exact 3D selection', () => {
  const view = inspector();
  const cell = view.document.querySelector('.track-cell[data-residue="B:1"]');
  cell.dispatchEvent(new view.window.Event('pointerenter'));
  assert.match(view.document.getElementById('selection').textContent, /saved B:301/);
  assert(view.document.querySelector('.network-edge[data-binder="B:1"]').classList.contains('picked'));
  cell.click();
  assert.deepEqual(JSON.parse(JSON.stringify(view.calls.zooms.at(-1))), {or:[{chain:'B',resi:1}]});
  const pair = view.document.querySelector('g.edge');
  pair.dispatchEvent(new view.window.KeyboardEvent('keydown', {key:'Enter',bubbles:true}));
  assert.match(view.document.getElementById('selection').textContent, /H-bond \+ salt bridge/);
  assert.deepEqual(JSON.parse(JSON.stringify(view.calls.zooms.at(-1))), {or:[{chain:'A',resi:1},{chain:'B',resi:1}]});
  assert.match(view.document.getElementById('selection').textContent, /not a chemical bond/);
  view.close();
});

test('ProteinScope links one exact pair or all neighbors of a residue across panels', () => {
  const view = inspector({...fixture(),inline:true,contacts_recorded:true});
  const doc = view.document;
  doc.getElementById('nav-interface').click();
  assert.equal(doc.querySelectorAll('#section-interface [role=tab]').length,4);
  doc.getElementById('tab-pairs').click();
  const filter = doc.getElementById('pair-filter');
  filter.value = 'b:302';
  filter.dispatchEvent(new view.window.Event('input'));
  const visible = doc.querySelectorAll('[data-pair]:not([hidden])');
  assert.equal(visible.length,1);
  visible[0].click();
  assert.deepEqual(JSON.parse(JSON.stringify(view.calls.zooms.at(-1))),{or:[{chain:'A',resi:1},{chain:'B',resi:2}]});
  assert.match(doc.getElementById('selection').textContent,/B:302.*4\.00 Å/);
  doc.getElementById('tab-map').click();
  assert.equal(doc.querySelectorAll('.network-edge.picked').length,1);
  assert.equal(doc.querySelector('.network-edge.picked').dataset.binder,'B:2');
  doc.getElementById('tab-burial').click();
  doc.querySelector('.bar-row[data-residue="A:1"]').click();
  assert.equal(doc.querySelectorAll('.network-edge.picked').length,2);
  doc.getElementById('tab-sequence').click();
  assert.equal(doc.querySelector('.track-cell.picked').dataset.residue,'A:1');
  doc.getElementById('reset-view').click();
  assert.equal(doc.querySelectorAll('.picked').length,0);
  view.close();
});

test('one pinned selection links overview, confidence, properties, context and contact map', () => {
  const payload = {...fixture(),inline:true,contacts_recorded:true,details:{
    recorded:['patches','liab','buns','hbonds'],flags:[],chemistry:{hbonds:[{t:1,b:2,ta:'O',ba:'N',d:3}]},
    termini:{applies:true,n:{d:0,conf:'ok',tags:{his6:{s:'free'}}},c:{d:1,tags:{}}},
    hotspot_summary:{contacted_count:0,requested_count:1}
  }};
  payload.reference={status:'assessed',target_ca_rmsd_angstrom:0,mapped_residues:2};
  const view = inspector(payload);
  const doc = view.document;
  const find = selector => doc.querySelector(selector);
  const canvas = find('#viewer');
  const navigate = name => {
    find('#nav-'+name).click();
    assert.equal(find('.section-view:not([hidden])').id,'section-'+name);
    assert.equal(doc.querySelectorAll('.section-view:not([hidden])').length,1);
    assert.equal(find('#viewer'),canvas);
  };
  assert.equal(doc.querySelectorAll('[data-section]').length,5);
  assert.equal(find('.section-view:not([hidden])').id,'section-overview');
  assert.match(find('#section-overview').textContent,/0 of 1 hotspot contacted/);
  find('.profile-cell[data-residue="B:2"]').click();
  doc.querySelectorAll('.summary-link')[1].click();
  assert.equal(find('.section-view:not([hidden])').id,'section-confidence');
  assert.equal(find('.mini-plot .picked').dataset.residue,'B:2');
  find('.mini-plot circle').dispatchEvent(new view.window.KeyboardEvent('keydown',{key:'Enter'}));
  assert.equal(find('.profile-cell.picked').dataset.residue,'B:1');
  navigate('properties');
  assert.match(find('#section-properties .reading.picked').textContent,/Patch 1/);
  find('#section-properties .reading[data-members="A:1 B:2"]').click();
  assert.equal(find('.network-edge.picked').dataset.binder,'B:2');
  navigate('context');
  assert.match(find('#section-context').textContent,/0\.000 Å/);
  assert.match(find('#section-context').textContent,/His6free/);
  find('#section-context button[data-residue="B:2"]').click();
  assert.deepEqual(JSON.parse(JSON.stringify(view.calls.zooms.at(-1))),{or:[{chain:'B',resi:2}]});
  find('#section-context button[data-residue="A:2"]').click();
  navigate('interface');
  assert.equal(find('#sequence-tracks .picked').dataset.residue,'A:2');
  assert.match(find('#selection').textContent,/missed/);
  assert.equal(find('#viewer'),canvas);
  view.close();
});

test('ProteinScope keeps unverified findings readable without linking guessed residues', () => {
  const payload = {...fixture(false),inline:true,contacts_recorded:true,details:{
    recorded:['buns','patches','liab','salt'],termini:{applies:false},chemistry:{salt:[]}
  }};
  payload.polar=[{id:null,atom:'N'}];
  payload.patches=[{area:10,res:[1,80]}];
  payload.hotspots=[{id:'A:2',requested:'Unknown',status:'unmapped'}];
  payload.liabilities=[{kind:'<script>unsafe()</script>',pos:99,reason:'Missing position'}];
  const view = inspector(payload);
  const doc = view.document;
  assert.equal(doc.querySelectorAll('#section-properties button.reading, #section-context button.reading').length,0);
  assert.equal(doc.querySelectorAll('#section-properties script').length,0);
  assert.match(doc.getElementById('section-context').textContent,/Not applicable/);
  assert.match(doc.getElementById('section-properties').textContent,/3D mapping unavailable/);
  assert.match(doc.getElementById('section-properties').textContent,/Hydrogen bondsUnavailable/);
  assert.match(doc.getElementById('section-properties').textContent,/Salt bridges0/);
  assert.equal(doc.querySelector('.profile-shade'),null);
  assert.equal(doc.querySelector('.mini-plot'),null);
  assert.match(doc.getElementById('section-confidence').textContent,/No confirmed/);
  doc.getElementById('show-polar').click();
  assert.equal(doc.getElementById('viewer').dataset.ready,'true');
  view.close();
});

test('a zero burial profile is distinct from absent measurements and still selects residues', () => {
  const payload = {...fixture(false),inline:true,contacts_recorded:true};
  for (const row of payload.residues.B) row.burial = 0;
  const view = inspector(payload);
  assert.match(view.document.querySelector('.profile-key').textContent,/0 Å²/);
  view.document.querySelector('.profile-cell').click();
  assert.match(view.document.getElementById('selection').textContent,/0\.0 Å² buried/);
  view.close();
  for (const row of payload.residues.B) row.burial = null;
  const missing = inspector(payload);
  assert.equal(missing.document.querySelector('.profile-cell'),null);
  missing.close();
});

test('ProteinScope distinguishes absent contacts from an empty saved list', () => {
  for (const recorded of [true,false]) {
    const view = inspector({...fixture(),inline:true,contacts:[],contacts_recorded:recorded});
    assert.match(view.document.getElementById('panel-map').textContent,recorded ? /No residue pairs/ : /No contact list/);
    assert.equal(view.document.getElementById('tab-pairs').disabled,true);
    assert.equal(view.document.getElementById('viewer').dataset.ready,'true');
    view.close();
  }
});

test('the inline pairs list includes contacts beyond the full report preview and preserves insertion codes', () => {
  const payload = fixture();
  for (let number = 3; number <= 18; number++) {
    payload.residues.B.push({...payload.residues.B[0],id:'B:'+number,number,label:'A'+number+'A',author:'Y:'+number+'A'});
    payload.contacts.push({target:'A:2',binder:'B:'+number,kind:'Contact',distance:3.4,pairs:1});
  }
  const view = inspector({...payload,inline:true,contacts_recorded:true});
  const doc = view.document;
  doc.getElementById('tab-pairs').click();
  assert.equal(doc.querySelectorAll('[data-pair]').length,18);
  const filter = doc.getElementById('pair-filter');
  filter.value = 'Y:18A';
  filter.dispatchEvent(new view.window.Event('input'));
  const row = doc.querySelector('[data-pair]:not([hidden])');
  assert.equal(row.dataset.binder,'B:18');
  row.dispatchEvent(new view.window.KeyboardEvent('keydown',{key:'Enter'}));
  assert.match(doc.getElementById('selection').textContent,/Y:18A/);
  view.close();
});

test('overlays use supplied atom geometry and proteins stay cartoons', async () => {
  const view = inspector();
  assert.equal(view.calls.cylinders.length, 2);
  assert.deepEqual(JSON.parse(JSON.stringify(view.calls.cylinders[0].end)), {x:3,y:0,z:0});
  const checkbox = view.document.getElementById('show-hbonds');
  checkbox.checked = false;
  checkbox.dispatchEvent(new view.window.Event('change'));
  assert.equal(view.calls.cylinders.length, 1);
  view.document.getElementById('show-footprint').click();
  await Promise.resolve();
  assert.equal(view.document.getElementById('show-surface').checked, true);
  assert.equal(view.calls.surfaces.length, 1);
  assert.deepEqual(JSON.parse(JSON.stringify(view.calls.surfaces[0].selection)), {chain:'A'});
  assert.match(view.calls.surfaces[0].style.colorfunc({chain:'A',resi:1}), /^#[0-9a-f]{6}$/);
  assert(view.calls.styles.every(call=>call.style.cartoon && !call.style.stick));
  view.close();
});

test('unknown confidence is not inferred; confirmed confidence applies only to binder', () => {
  const unknown = inspector(fixture(false));
  assert.equal(unknown.document.querySelector('[data-color="confidence"]').disabled, true);
  assert.match(unknown.document.getElementById('confidence-panel').textContent, /No confirmed per-residue binder pLDDT/);
  unknown.close();
  const confirmed = inspector();
  confirmed.document.querySelector('[data-color="confidence"]').click();
  const color = confirmed.calls.styles.at(-1).style.cartoon.colorfunc;
  assert.equal(color({chain:'A',resi:1}), '#477aa9');
  assert.equal(color({chain:'B',resi:1}), '#70b9d1');
  confirmed.close();
});

test('untrusted names remain text, not markup or script', () => {
  const payload = fixture();
  payload.title = '<img src=x onerror="bad()">';
  payload.target_label = '<script>bad()</script>';
  const view = inspector(payload);
  assert.equal(view.document.getElementById('design-title').textContent, payload.title);
  assert.equal(view.document.getElementById('design-title').children.length, 0);
  assert.equal(view.document.getElementById('target-label').children.length, 0);
  view.close();
});
