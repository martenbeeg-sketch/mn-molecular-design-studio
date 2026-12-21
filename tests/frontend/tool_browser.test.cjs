const assert = require('node:assert/strict');
const {test} = require('node:test');
const {readFileSync} = require('node:fs');
const {resolve} = require('node:path');
const {JSDOM} = require('jsdom');

const source = readFileSync(resolve(__dirname, '../../mn_molecular_design_studio/tool_browser_ui.js'), 'utf8');
const item = (title, family, input) => ({
  id:title, title, family, inputs:[input], summary:'', description:'', category:'',
  functions:[], modalities:[], nodes:[], keywords:[], modes:[], references:[],
});

function catalog(t, restore={}) {
  const {window} = new JSDOM('<section class="browser"></section>', {runScripts:'outside-only'});
  t.after(() => window.close());
  window.HTMLElement.prototype.scrollIntoView = () => {};
  const doc = window.document;
  const items = [item('First', 'Docking', 'File'), item('Second', 'Analysis', 'File'),
                 item('Third', 'Analysis', 'Table')];
  let submitted;
  window.eval(source.replace('export default function', 'window.render = function'));
  window.render({parentElement:doc, data:{items, restore}, setTriggerValue:(_, action) => submitted = action});
  const get = selector => doc.querySelector(selector);
  return {get, current:() => doc.activeElement, submitted:() => submitted};
}

test('Expanding a task search keeps the query and filters on launch', t => {
  const app = catalog(t, {family:'Docking', query:'Second', filters:{inputs:['File']}});
  assert.equal(app.get('.empty button').textContent, 'Show 1 tool across tasks');
  app.get('.empty button').click();
  assert.equal(app.current(), app.get('.launch'));
  assert.equal(app.submitted(), undefined);
  app.get('.launch').click();
  const {view, id} = app.submitted();
  assert.equal(id, 'Second');
  assert.equal(view.family, '');
  assert.equal(view.query, 'Second');
  assert.deepEqual([...view.inputs], ['File']);
});

test('Clear filters only leaves the selected task and search intact', t => {
  const app = catalog(t, {family:'Analysis', query:'Third', filters:{inputs:['File']}});
  assert.equal(app.get('.empty button').textContent, 'Clear filters only');
  app.get('.empty button').click();
  assert.equal(app.get('.options input').checked, false);
  assert.equal(app.get('.search input').value, 'Third');
  assert.match(app.get('.tab[aria-pressed=true]').textContent, /Analysis/);
  assert.equal(app.get('.launch').dataset.id, 'Third');
});

test('A mistyped query can be cleared without discarding scope', t => {
  const app = catalog(t, {family:'Analysis', query:'unknown', filters:{inputs:['File']}});
  assert.equal(app.get('.empty button').textContent, 'Clear search only');
  app.get('.empty button').click();
  assert.equal(app.current(), app.get('.search input'));
  assert.equal(app.get('.launch').dataset.id, 'Second');
  assert.equal(app.get('.launch').closest('article').nextElementSibling, null);
});

test('Filter panel shows a live count and returns focus to results or search recovery', t => {
  const app = catalog(t);
  app.get('.bar button').click();
  app.get('.options input').click();
  assert.equal(app.get('.filter-actions .primary').textContent, 'Show 2 tools');
  app.get('.filter-actions .primary').click();
  assert.ok(app.get('.filters').hidden);
  assert.equal(app.current(), app.get('.launch'));
  assert.equal(app.submitted(), undefined);
});
