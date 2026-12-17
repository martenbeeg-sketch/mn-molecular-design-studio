import test from 'node:test';
import assert from 'node:assert/strict';
import {canvasRecord, recoverCanvas} from '../src/draftRecovery.js';

const position = {x: 2, y: 3};
const data = {kind: 'source', label: 'Source', params: {path: 'private-input.pdb'}};
const saved = {name: 'Old', nodes: [{id: 'a', position, data}], edges: []};
const catalog = {source: {label: 'Source', fields: [{name:'path', default:''}]}};

test('recovery restores wires and duplicates using saved settings without caching input data', () => {
  const local = {...saved, name: 'Latest', nodes: [...saved.nodes, {id:'b', position, data}],
    edges: [{id:'ab', source:'a', target:'b'}]};
  const record = canvasRecord(local, saved, 'revision-1');
  assert.equal(JSON.stringify(record).includes('private-input.pdb'), false);
  const draft = recoverCanvas(record, saved, 'revision-1', catalog);
  assert.equal(draft.name, 'Latest');
  assert.deepEqual(draft.edges, local.edges);
  assert.equal(draft.nodes[1].data, data);
  assert.equal(recoverCanvas(record, saved, 'revision-2', catalog), null);
  assert.equal(recoverCanvas(record, saved, '', catalog), null);
});

test('recovery rejects broken topology and ignores injected form values', () => {
  const record = canvasRecord(saved, saved, '1');
  record.nodes[0].data = {params:{path:'untrusted'}};
  assert.equal(recoverCanvas(record, saved, '1', catalog).nodes[0].data, data);
  record.nodes.push({id:'c', position, kind:'source', data});
  assert.equal(recoverCanvas(record, saved, '1', catalog).nodes[1].data.params.path, '');
  record.edges.push({source:'a',target:'missing'});
  assert.equal(recoverCanvas(record, saved, '1', catalog), null);
});
