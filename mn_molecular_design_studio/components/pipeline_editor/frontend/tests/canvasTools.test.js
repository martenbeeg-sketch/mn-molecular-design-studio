import test from 'node:test';
import assert from 'node:assert/strict';
import {guidedHint, pendingSteps, stepContext, connectionProblem, arrangeNodes, monitorLayout, downwardWire, fitsCanvas, freePosition, matchesStep, missingInputs, nextStepPosition, pasteOffset, uid, wireActionAnchor} from '../src/canvasTools.js';

const step = (id, y, height = 220) => ({
  id, position: {x: 100, y}, measured: {height}, data: {kind: 'test'},
});

test('open inputs respect optional sockets and the default inlet', () => {
  const inputs = [
    {id: 'in', required: true},
    {id: 'extra', required: true, multiple: true},
    {id: 'optional'},
  ];
  const catalog = {test: {capabilities: {inputs}}};
  const nodes = [step('a', 100), step('b', 500)];
  const edges = [{target: 'a'}, {target: 'b', targetHandle: 'extra'}];
  assert.deepEqual(missingInputs(nodes, edges, catalog).map(({node, port}) => [node.id, port.id]),
    [['a', 'extra'], ['b', 'in']]);
});

test('arrange places dependencies below the tallest parent row and ignores feedback', () => {
  const nodes = [step('a', 140), step('b', 100, 495), step('c', 180)];
  const edges = [{source: 'b', target: 'c'}, {source: 'c', target: 'b', loop_back: true}];
  const [a, b, c] = arrangeNodes(nodes, edges);
  assert.equal(a.position.y, b.position.y);
  assert.ok(a.position.x > b.position.x + 278);
  assert.ok(c.position.y > b.position.y + 495);
  assert.equal(c.position.x, (a.position.x + b.position.x) / 2);
  assert.equal(nodes[0].position.y, 140);
  assert.deepEqual(arrangeNodes([a, b, c], edges), [a, b, c]);
});

test('adding a downstream step uses the row below and leaves room for sibling branches', () => {
  const source = step('source', 100, 160);
  const first = nextStepPosition(source, [source]);
  assert.deepEqual(first, {x: 100, y: 324});
  const sibling = nextStepPosition(source, [source, {...step('first', 324), position: first}]);
  assert.equal(sibling.y, first.y);
  assert.ok(sibling.x > first.x + 278);
});

test('downward wires use a direct right-angle path or bypass an intervening card', () => {
  const wire = {sourceX: 100, sourceY: 100, targetX: 150, targetY: 500};
  assert.deepEqual(downwardWire(wire, []), ['M100 100L100 300L150 300L150 500', 125, 300]);
  const card = {left: 80, right: 200, top: 190, bottom: 370};
  assert.deepEqual(downwardWire(wire, [card]), ['M100 100L100 120L80 120L80 480L150 480L150 500', 80, 300]);
  assert.equal(downwardWire({...wire, targetY: 50}, [card]), null);
});

test('wire removal is centered on a straight run rather than a bend', () => {
  assert.deepEqual(wireActionAnchor('M10 15L10 30L10 30L10 85'), {x: 10, y: 50});
  assert.deepEqual(wireActionAnchor('M10 0L10 30L110 30L110 240'), {x: 60, y: 30});
  assert.deepEqual(wireActionAnchor('M10 0L 10,40Q 10,40 10,40L 14,40Q 14,40 14,40L14 150'), {x: 14, y: 95});
});

test('new cards clear a stack of obstacles without drifting sideways', () => {
  const stack = Array.from({length: 16}, (_, i) => step(String(i), 100 + i * 252));
  const result = freePosition({x: 120, y: 120}, stack);
  assert.equal(result.x, 120);
  assert.ok(result.y > stack.at(-1).position.y + 220);
  assert.deepEqual(freePosition({x: 510, y: 120}, stack), {x: 510, y: 120});
});

test('batch additions respect both graph limits', () => {
  const nodes = Array(99), edges = Array(249);
  assert.equal(fitsCanvas(nodes, edges, 1, 1), true);
  assert.equal(fitsCanvas(nodes, edges, 2, 1), false);
  assert.equal(fitsCanvas(nodes, edges, 1, 2), false);
});

test('identifiers only require the random bytes API', () => {
  const source = globalThis.crypto;
  try {
    Object.defineProperty(globalThis, 'crypto', {configurable: true, value: {
      getRandomValues: bytes => bytes.fill(15),
    }});
    assert.equal(uid(), '0f'.repeat(16));
  } finally {
    Object.defineProperty(globalThis, 'crypto', {configurable: true, value: source});
  }
});

test('repeated paste preserves a branch and clears tall neighbors', () => {
  const original = [step('a', 0), {...step('b', 60),position:{x:500,y:60}}];
  const occupied = [...original, step('neighbor', 270, 350)];
  for (let i=0;i<5;i++) {
    const {x,y} = pasteOffset(original, occupied);
    const pasted = original.map(node => ({...node,position:{x:node.position.x+x,y:node.position.y+y}}));
    assert.equal(pasted[1].position.y-pasted[0].position.y, 60);
    for (const copy of pasted) for (const existing of occupied) {
      assert.ok(Math.abs(copy.position.x - existing.position.x) >= 286 + 32 ||
        copy.position.y >= existing.position.y + existing.measured.height + 36 ||
        existing.position.y >= copy.position.y + copy.measured.height + 36);
    }
    occupied.push(...pasted);
  }
});

test('step search includes renamed tools, IDs and open inputs in any order', () => {
  const node = {id:'item_123',data:{label:'Invoices',kind:'file_input'}};
  const match = text => matchesStep(node, text, {file_input:{label:'Read CSV'}}, new Map([['item_123',['Source rows']]]));
  assert.ok(match('123 INVOICES csv'));
  assert.ok(match('rows File_input'));
  assert.ok(!match('missing 123'));
});

import {connectRoute, splitReport, starter, visibleDecisions} from '../src/outcomeFlow.js';

test('report splits preserve the upstream source and both outcome branches', () => {
  const initial=starter(0,0,'step-id');
  assert.equal(initial.nodes[0].step,'step-id');
  const nested=splitReport(initial,initial.nodes.at(-1).id,'while');
  assert.equal(nested.nodes.length,6);
  assert.deepEqual(nested.edges.map(edge=>edge.port),['out','then','else','matched','remaining']);
  const gate=nested.nodes.find(node=>node.kind==='while');
  const root=nested.nodes.find(node=>node.kind==='if');
  assert.equal(connectRoute(nested,{source:gate.id,sourceHandle:'matched',target:root.id}),null);
  const target=nested.nodes.at(-1).id;
  const rewired=connectRoute(nested,{source:gate.id,sourceHandle:'matched',target});
  assert.equal(rewired.edges.length,nested.edges.length);
  assert.equal(rewired.edges.find(edge=>edge.port==='matched').target,target);
});

test('presets only narrow additions, retaining the catalog for placed nodes', async () => {
  const {canAddTool, canCopySteps, libraryTools} = await import('../src/canvasTools.js');
  const catalog = Object.freeze({a:{key:'a'}, b:{key:'b'}, old:{key:'old',hidden:true}});
  const preset = {nodes:['b','old','missing']};
  const branch = {inlets:{a:[],old:[]}};
  assert.deepEqual(libraryTools(catalog,null,null),[catalog.a,catalog.b]);
  assert.deepEqual(libraryTools(catalog,preset,null),[catalog.b]);
  assert.deepEqual(libraryTools(catalog,preset,branch),[]);
  assert.deepEqual(libraryTools(catalog,null,branch),[catalog.a]);
  assert.deepEqual(libraryTools(catalog,{nodes:[]},null),[]);
  assert.equal(canAddTool(catalog.a,preset),false);
  assert.equal(canAddTool(catalog.old,preset),false);
  assert.equal(canAddTool(undefined,preset),false);
  assert.equal(canAddTool(catalog.b,preset),true);
  const copies = [{data:{kind:'b'}}, {data:{kind:'a'}}];
  assert.equal(canCopySteps(copies,preset),false);
  assert.equal(canCopySteps(copies.slice(0,1),preset),true);
  assert.equal(canCopySteps(copies,null),true);
  assert.ok(catalog.a && !catalog.a.hidden);
});

test('decision starters never insert controls outside the selected view', () => {
  const available = visibleDecisions({decisions:['report']});
  assert.deepEqual(available,['report']);
  const flow = starter(1,2,'step',available);
  assert.deepEqual(flow.nodes.map(n => n.kind),['step','report']);
  assert.equal(flow.edges[0].target,flow.nodes[1].id);
  assert.deepEqual(starter(1,2,'',[]),{nodes:[],edges:[]});
  assert.deepEqual(visibleDecisions({decisions:['report','while']}),['while','report']);
  assert.ok(starter(1,2,'',visibleDecisions(null)).nodes.some(n => n.kind==='if'));
});

test('disabled and reused steps do not request open inputs', () => {
  const nodes = [step('a'), step('b')];
  nodes[0].data.enabled = false;
  nodes[1].data.retained_run_dir = 'existing';
  assert.deepEqual(missingInputs(nodes, [], {test: {capabilities: {inputs: [{id:'in',required:true}]}}}), []);
});

test('wire feedback distinguishes type, duplicate, occupancy and cycle and uses registered sequence support', () => {
  const nodes = [step('a'), step('b'), step('c')];
  nodes[0].data = {kind:'target', params:{target_input:'idr'}};
  const catalog = {test:{capabilities:{inputs:[{id:'in', artifact_types:['x'], label:'Input'}]}}};
  const matrix = {wires:{target:{out:{test:{in:'x'}}}}, sequence_target_steps:[]};
  const wire = {source:'a', target:'b', sourceHandle:'out', targetHandle:'in'};
  const problem = (edges=[], type='x') => connectionProblem(wire, nodes, edges, catalog, matrix, () => [type]);
  assert.match(problem(), /needs a structure/);
  matrix.sequence_target_steps.push('test');
  assert.equal(problem(), '');
  assert.match(problem([], 'y'), /cannot supply/);
  assert.match(problem([wire]), /already connected/);
  assert.match(problem([{...wire,source:'c'}]), /one wire/);
  assert.match(problem([{source:'b',target:'a'}]), /cycle/);
  assert.equal(problem([{source:'b',target:'a',loop_back:true}]), '');
});

test('inspecting a step traces only direct connections and keeps both sides of the branch', () => {
  const edges = [{id:'ab',source:'a',target:'b'}, {id:'bc',source:'b',target:'c'},
    {id:'bd',source:'b',target:'d'}, {id:'de',source:'d',target:'e'}];
  const context = stepContext('b', edges);
  assert.deepEqual([...context.wires], ['ab','bc','bd']);
  assert.deepEqual(context.neighbors, new Set(['a','b','c','d']));
});

test('step search includes port labels and authoritative issues replace pending wire hints', () => {
  const node=step('a');
  const pending=pendingSteps([node], [{node,port:{label:'Input'}}], {a:{issues:['Choose a file']}});
  assert.deepEqual(pending.get('a'),['Choose a file']);
  assert.equal(matchesStep(node,'file',{},pending), true);
  assert.equal(matchesStep(node,'ligand',{test:{capabilities:{inputs:[{label:'Ligand file'}]}}},pending), true);
});

test('adding a source uses registered outputs and places it above the receiving step', async () => {
  const {compatibleSources} = await import('../src/canvasTools.js');
  const output = {id:'records',artifact_types:['table']};
  const source = {key:'source',capabilities:{outputs:[output,{id:'chart',artifact_types:['chart']}]}};
  const catalog = {source, other:{...source,key:'other'}, hidden:{...source,key:'hidden',hidden:true}};
  const ports = {records:{sink:{data:true}},chart:{sink:{data:true}}};
  const wires = {source:ports, hidden:ports};
  const matches = compatibleSources(catalog,wires,'sink',{id:'data',artifact_types:['table']});
  assert.deepEqual(matches,{source:[output]});
  const sink = step('sink',500);
  const position = nextStepPosition(sink,[sink,step('block',210)],true);
  assert.ok(position.y < 500);
  assert.notEqual(position.x,sink.position.x);
});

test('direct tool name matches rank above substring and description matches', async () => {
  const {toolRank} = await import('../src/canvasTools.js');
  const rank = label => toolRank({key:'example',label},' Results ');
  assert.ok(rank('Results') < rank('Results viewer'));
  assert.ok(rank('Results viewer') < rank('Collect results'));
  assert.ok(rank('Collect results') < rank('Analysis'));
});

test('overview keeps batch sizes, rules and requested or actual counts distinct', async () => {
  const {overviewLines} = await import('../src/canvasTools.js');
  const facts = {counts:['4 sequence–compound pairs in','20 predictions requested','1 planned job']};
  assert.deepEqual(overviewLines({facts}),['4 pairs in','20 requested']);
  assert.deepEqual(overviewLines({facts,count:15}),['15 candidates','20 requested']);
  assert.deepEqual(overviewLines({facts,readiness:{status:'Disabled'}}),['Disabled']);
  assert.deepEqual(overviewLines({batching:['Compounds per distributed batch · 10,000']}),['10,000 per batch']);
  assert.deepEqual(overviewLines({batching:['50 candidates per scheduler batch · Inherited from parent']}),['50 per batch']);
  assert.deepEqual(overviewLines({kind:'filter',facts:{name:'Model',settings:['score > 0.8']}}),['Model','score > 0.8']);
});

test('overlap guidance ignores group frames, hidden steps and cards sharing an edge', async () => {
  const {cardsOverlap} = await import('../src/canvasTools.js');
  const nodes = [step('a',100),step('b',320),{...step('frame',90),type:'frame'},{...step('h',102),hidden:true}];
  assert.equal(cardsOverlap(nodes),false);
  nodes[0].measured.height += 2;
  assert.equal(cardsOverlap(nodes),true);
  nodes[1].position.x += 278;
  assert.equal(cardsOverlap(nodes),false);
});

test('tool and placed step searches share aliases and rank public engine names above internal keys',async()=>{
  const {searchMatches,toolRank,taskProblem}=await import('../src/canvasTools.js');
  const spec={label:'AlphaFold3 JAX · OpenFold3 P2 weights',key:'prediction_openfold3_jax'};
  for(const [name,alias] of [[spec.label,'AF3 JAX'],['RFD4-Proteina','RF4'],['RF4','RFD4'],
    ['Rosetta Ligand','RosettaLigand'],['Uni-Dock Pro','UniDock'],['AlphaFold 3 (CUDA)','af3 cuda']]){
    assert.ok(searchMatches([name],alias));
    assert.ok(matchesStep({id:'s',data:{kind:'model',label:'Renamed'}},alias,{model:{label:name}},new Map()));
  }
  assert.ok(toolRank(spec,'AF3 JAX') < toolRank({key:'tile_af3_jax',label:'ColabFold'},'AF3 JAX'));
  const exact={label:'BoltzGen Fold'},variant={label:'BoltzGen Fold · candidate refolding',tile_labels:[exact.label]};
  assert.ok(toolRank(exact,exact.label)<toolRank(variant,exact.label));
  const model={label:'Model',molecule_tasks:['protein_ligand'],ligand_input_formats:['ccd']};
  assert.match(taskProblem({task_type:'protein'},model),/does not support/);
  const params={task_type:'protein_ligand',ligand_input_type:'ccd'};
  assert.equal(taskProblem(params,model),'');
  assert.match(taskProblem(params,model,[{targetHandle:'compounds'}]),/SMILES/);
});

test('monitor keeps parallel tools above the merge without modifying the saved draft', () => {
  const nodes = ['a','b','c','join','predict','score','result'].map((id,i)=>({
    id, position:{x:i,y:0}, width:232, height:92,
  }));
  const edges = [['a','join'],['b','join'],['join','predict'],['c','score'],
                 ['predict','result'],['score','result']].map(([source,target])=>({source,target}));
  const placed = Object.fromEntries(monitorLayout(nodes,edges).map(n=>[n.id,n.position]));
  assert.equal(placed.score.y, placed.predict.y);
  assert.notEqual(placed.predict.x, placed.score.x);
  assert.ok(edges.every(e=>placed[e.source].y < placed[e.target].y));
  assert.ok(nodes.every(n=>n.position.y===0));
});

test('compact guidance uses the next actionable problem before offering review', () => {
  const node = {id:'item',data:{label:'Source'}};
  const problems = new Map([['item', ['Select data.']]]);
  assert.equal(guidedHint([],[],problems,[],false),null);
  const missing = [{node,port:{label:'a structure'}}];
  assert.equal(guidedHint([node],missing,problems,[],false).action,'connect');
  assert.equal(guidedHint([node],[],problems,[],false).action,'configure');
  assert.equal(guidedHint([node],[],new Map(),['Invalid connection'],true).action,'issues');
  assert.equal(guidedHint([node],[],new Map(),[],false).action,'steps');
  assert.equal(guidedHint([node],[],new Map(),[],true).action,'review');
});

test('the next step opens the source port, never the settings of a valid input',async()=>{
  const {guidedHint}=await import('../src/canvasTools.js');
  const next={id:'a',label:'Target',port:'target'};
  const nodes=[{id:'a',data:{label:'Target'}}];
  const action=guidedHint(nodes,[],new Map(),[],false,next);
  assert.deepEqual([action.action,action.id,action.port],['append','a','target']);
  assert.equal(guidedHint(nodes,[],new Map([['a',['Check settings']]]),[],false,next).action,'configure');
});

import {wireTracks, cardStatus, socketLabel} from '../src/canvasTools.js';
const placed = (id, x, y) => ({id,position:{x,y}});

test('parallel outputs get independent tracks and branch removal stays near the inlet', () => {
  const sources = [placed('a',100,0), placed('b',450,0)];
  const targets = [placed('p',0,200), placed('q',350,200), placed('r',700,200)];
  const edges = sources.flatMap(({id}) => targets.map(t => ({id:id+t.id,source:id,target:t.id,targetHandle:id})));
  const tracks = wireTracks([...sources,...targets], edges);
  assert.equal(tracks.size, 6);
  assert.equal(tracks.get('ap').fraction, tracks.get('ar').fraction);
  assert.ok(tracks.get('ap').fraction < tracks.get('bp').fraction);
  const anchors = edges.map(edge => {
    const track = tracks.get(edge.id);
    const targetX = targets.find(t => t.id === edge.target).position.x + (edge.source === 'a' ? 65 : 195);
    const [path] = downwardWire({sourceX:edge.source === 'a' ? 235 : 585, sourceY:140, targetX, targetY:200}, [], track.fraction);
    const anchor = wireActionAnchor(path,track);
    assert.ok(Math.abs(anchor.x - targetX) <= 28);
    return anchor;
  });
  for (const [i,a] of anchors.entries()) for (const b of anchors.slice(i+1)) {
    assert.ok(Math.hypot(a.x-b.x,a.y-b.y)>32);
  }
  assert.equal(wireTracks(sources, [{id:'loop',source:'a',target:'b',loop_back:true}]).size, 0);
});

test('result links use their independent long runs and do not stack remove controls', () => {
  const edges = ['a','b'].map(source => ({source, target:'r', id:source+'r'}));
  const tracks = wireTracks([placed('a',0,0),placed('b',300,0),placed('r',300,300)], edges);
  assert.deepEqual(wireActionAnchor('M10 15L10 35L20 35L20 275L310 275L310 295',tracks.get('ar')), {x:20,y:155});
  assert.deepEqual(wireActionAnchor('M310 245L310 295',tracks.get('br')), {x:310,y:270});
});

test('short prompts preserve server status and distinguish multiple molecular inputs', () => {
  assert.equal(cardStatus({readiness:{status:'Needs attention',issues:['Set the docking box center for X.']}}),'Set docking box');
  assert.equal(cardStatus({readiness:{status:'Invalid',issues:['Unknown value']}}),'Invalid');
  assert.equal(cardStatus({readiness:{status:'Ready',issues:[]}}),'Ready');
  assert.equal(socketLabel('Target structure',2), 'Target structure');
  assert.notEqual(socketLabel('Target structure',4),socketLabel('Target sequences',4));
});

import {stepLabels, nextIssue} from '../src/canvasTools.js';

test('replacing one input checks its exact port and rejects unchanged, stale or cyclic sources', () => {
  const nodes = ['a','b','c'].map(id=>step(id,0));
  const port = {id:'in',artifact_types:['x'],label:'Input'};
  const catalog = {test:{capabilities:{inputs:[port]}}};
  const matrix = {wires:{test:{out:{test:{in:'x'}}}}};
  const original = {id:'ab',source:'a',target:'b',sourceHandle:'out',targetHandle:'in'};
  const replacement = {source:'c',target:'b',sourceHandle:'out',targetHandle:'in'};
  const check = (wire, replace, extra=[], emitted='x') =>
    connectionProblem(wire,nodes,[original,...extra],catalog,matrix,()=>[emitted],replace);
  assert.match(check(replacement), /one wire/);
  assert.equal(check(replacement,'ab'),'');
  assert.match(check(replacement,'missing'), /changed/);
  assert.match(check({...replacement,targetHandle:'another'},'ab'), /changed/);
  assert.match(check(original,'ab'), /already connected/);
  assert.match(check(replacement,'ab',[{source:'b',target:'c'}]),/cycle/);
  assert.match(check(replacement,'ab',[],'y'),/cannot supply/);
  assert.equal(original.source,'a');
});

test('step names and issue navigation distinguish repeated tools and skip ready steps', () => {
  const nodes = ['a','b','c'].map((id,i)=>({id,data:{label:i===1?'Results':'Tool',kind:'test'}}));
  const labels = stepLabels(nodes);
  assert.deepEqual([...labels.values()],['Tool · 1','Results','Tool · 2']);
  const pending = new Map([['a',['missing']],['c',['missing']]]);
  assert.equal(nextIssue(nodes,pending,'a').id,'c');
  assert.equal(nextIssue(nodes,pending,'c').id,'a');
  pending.delete('c');
  assert.equal(nextIssue(nodes,pending,'a'),undefined);
  nodes[0].data.facts={name:'Demo selection'};
  assert.ok(matchesStep(nodes[0],'demo',{},pending));
});
