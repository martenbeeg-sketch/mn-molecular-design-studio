import test from 'node:test';
import {connectionProblem,taskProblem} from '../src/canvasTools.js';
import {comparisonOptions,comparisonSteps} from '../src/comparisons.js';
import assert from 'node:assert/strict';
import {assemblyOptions,assemblyRoute,assemblySteps,activityFor,companionInputs,groupActivities,chosenWires,planAddition,suggestedInputs} from '../src/guidedSteps.js';

const port=(id,type=id)=>({id,label:id,artifact_types:[type]});
const target=port('target'), compounds=port('compounds','compound_set');
const dock={key:'dock',category:'Molecular Docking',capabilities:{inputs:[target,compounds]}};
const source={key:'source',capabilities:{outputs:[port('out','compound_set')]}};
const item={id:'a',data:{label:'Library',kind:'source'}};
const context={catalog:{dock,source},nodes:[item],edges:[],emittedTypes:()=>['compound_set'],
  matrix:{wires:{source:{out:{dock:{compounds:'compound_set'}}}}}};

test('activities rank compatible combinations, and never infer compatibility from a category',()=>{
  const pred={key:'p',category:'Structure prediction'};
  const matches=companionInputs(context,dock,target);
  assert.deepEqual(groupActivities([pred,dock],{dock:matches}).map(a=>[a.id,a.source]),
    [['dock','Library'],['predict',undefined]]);
  assert.deepEqual(companionInputs({...context,matrix:{wires:{}}},dock,target),[]);
  assert.deepEqual(companionInputs({...context,nodes:[{...item,data:{...item.data,enabled:false}}]},dock,target),[]);
  assert.equal(activityFor({key:'x',category:'Custom',palette:{functions:['Inverse Folding']}}),'sequence');
  assert.equal(activityFor({key:'future'}),'other');
  assert.equal(activityFor({key:'filter',category:'Analysis'}),'filter');
});

test('select only a unique input and leave ambiguity or opt-outs disconnected',()=>{
  const unique=suggestedInputs(context,dock);
  assert.deepEqual(chosenWires(unique),[{source:'a',sourceHandle:'out',targetHandle:'compounds'}]);
  assert.deepEqual(chosenWires(unique,{compounds:''}),[]);
  const several={...context,nodes:[item,{...item,id:'b'}]};
  const inputs=companionInputs(several,dock,target);
  assert.deepEqual(chosenWires(inputs),[]);
  assert.equal(chosenWires(inputs,{compounds:'b/out'})[0].source,'b');
  assert.deepEqual(suggestedInputs(several,dock),[]);
});

test('reject incomplete edits as a unit and preserve independent defaults',()=>{
  const library={...item,position:{x:0,y:0}};
  const ctx={...context,nodes:[library],catalog:{...context.catalog,dock:{...dock,fields:[{name:'size',default:7}]}}};
  const add={kind:'dock',position:{x:0,y:300},wires:chosenWires(suggestedInputs(ctx,dock))};
  let seq=0;
  const plan=steps=>planAddition(ctx,steps,undefined,()=>String(++seq));
  assert.match(plan([add,{...add,wires:[...add.wires,...add.wires]}]).error,/already connected/);
  const result=plan([add,add]);
  assert.equal(result.edges.length,2);
  assert.equal(result.focus.data.params.size,7);
  assert.notEqual(result.created[0].data.params,result.created[1].data.params);
  assert.notDeepEqual(result.created[0].position,result.created[1].position);
  assert.deepEqual(ctx.edges,[]);
  assert.deepEqual(ctx.nodes,[library]);
  assert.match(planAddition({...ctx,preset:{nodes:[]}},[add]).error,/preset/);
  assert.match(planAddition({...ctx,edges:Array(250).fill({})},[add]).error,/250/);
});

function predictionGraph(){
  const targetNode={id:'target',position:{x:0,y:0},data:{kind:'target',label:'Example'}};
  const sourceSpec={key:'target',capabilities:{outputs:[port('out','target')]}};
  const adapter={key:'cofold_input',label:'Assembly',fields:[],
    capabilities:{inputs:[target,compounds],outputs:[port('out','molecule_task')]}};
  const model={key:'model',label:'Model',molecule_tasks:['protein_ligand'],fields:[{name:'setting',default:2}],
    capabilities:{inputs:[port('in','molecule_task')]}};
  const catalog={source,target:sourceSpec,cofold_input:adapter,model};
  const matrix={wires:{target:{out:{cofold_input:{target:'target'}}},source:{out:{cofold_input:{compounds:'compound_set'}}},
    cofold_input:{out:{model:{in:'molecule_task'}}}}};
  const ctx={catalog,nodes:[targetNode,{...item,position:{x:500,y:0}}],edges:[],matrix,
    emittedTypes:node=>catalog[node.data.kind].capabilities.outputs[0].artifact_types};
  return {ctx,branch:{node:targetNode,inlets:{cofold_input:[target]},port:'out'}};
}

test('assembly follows both registry hops and preserves tool defaults and the primary source',()=>{
  const {ctx,branch}=predictionGraph();
  const options=assemblyOptions(ctx,branch);
  const route=assemblyRoute(ctx,options);
  assert.equal(route.task,'protein_ligand');
  const steps=assemblySteps(ctx,branch,route,'model');
  let id=0;
  const {created,edges,focus}=planAddition(ctx,steps,1,()=>String(++id));
  assert.equal(edges.length,3);
  assert.deepEqual(edges.map(edge=>edge.source),['target','a',created[0].id]);
  assert.deepEqual(edges.map(edge=>edge.targetHandle),['target','compounds','in']);
  assert.equal(created[0].data.params.task_type,'protein_ligand');
  assert.equal(focus.data.params.setting,2);
  assert.equal(assemblyRoute(ctx,options,'').wires.length,1);
  assert.ok(assemblyRoute(ctx,assemblyOptions(ctx,branch,'protein')).blocked.model);
  assert.deepEqual(assemblyRoute({...ctx,preset:{nodes:['cofold_input']}},options).models,{});
  assert.equal(assemblyOptions({...ctx,preset:{nodes:['model']}},branch),null);
  assert.equal(assemblyOptions(ctx,{...branch,inlets:{}}),null);
});

function dockingGraph(){
  const {ctx,branch}=predictionGraph();
  const {catalog,matrix}=ctx;
  catalog.results={key:'results',fields:[],capabilities:{inputs:[{...port('in','docking_result'),multiple:true}]}};
  catalog.compound_set_input={...source,key:'compound_set_input',fields:[]};
  matrix.wires.compound_set_input={out:{}};
  for(const key of ['one','two']){
    catalog[key]={key,label:key,category:'Molecular Docking',fields:[{name:'setting',default:key}],
      capabilities:{inputs:[target,compounds],outputs:[port('out','docking_result')]}};
    matrix.wires[key]={out:{results:{in:'docking_result'}}};
    matrix.wires.target.out[key]={target:'target'};
    matrix.wires.compound_set_input.out[key]=matrix.wires.source.out[key]={compounds:'compound_set'};
    branch.inlets[key]=[target];
  }
  return {ctx,branch};
}

test('comparisons share sources, keep independent defaults and join a single Results step',()=>{
  const {ctx,branch}=dockingGraph();
  const options=comparisonOptions(ctx,branch,'dock');
  const methods=['one','two'];
  assert.deepEqual(comparisonSteps(ctx,branch,options,['one']),[]);
  const steps=comparisonSteps(ctx,branch,options,methods);
  assert.equal(steps[0].position.y,steps[1].position.y);
  assert.notEqual(steps[0].position.x,steps[1].position.x);
  assert.ok(steps.at(-1).position.y>steps[1].position.y);
  let id=0;
  const {created,edges,focus}=planAddition(ctx,steps,undefined,()=>String(++id));
  assert.deepEqual(created.map(n=>n.data.params.setting),['one','two',undefined]);
  assert.deepEqual(edges.map(e=>e.source),['target','a','target','a',created[0].id,created[1].id]);
  assert.equal(focus.data.kind,'results');
  assert.equal(edges.filter(e=>e.target===focus.id).length,2);
  assert.equal(ctx.edges.length,0);
  assert.equal(comparisonOptions({...ctx,preset:{nodes:methods}},branch,'dock'),null);
  delete ctx.matrix.wires.two.out.results;
  assert.equal(comparisonOptions(ctx,branch,'dock'),null);
});

test('ambiguous shared inputs require a choice and new inputs are created only once',()=>{
  const {ctx,branch}=dockingGraph();
  ctx.nodes.push({...ctx.nodes[1],id:'b'});
  const options=comparisonOptions(ctx,branch,'dock');
  const build=source=>comparisonSteps(ctx,branch,options,['one','two'],source);
  assert.deepEqual(build(),[]);
  assert.deepEqual(build('b/out').slice(0,2).map(step=>step.wires[1].source),['b','b']);
  const steps=build('new');
  assert.equal(steps[0].kind,'compound_set_input');
  let id=0;
  const {created,edges}=planAddition(ctx,steps,undefined,()=>String(++id));
  assert.equal(created.length,4);
  assert.equal(edges.filter(e=>e.source===created[0].id).length,2);
  assert.equal(edges.filter(e=>e.target===created[3].id).length,2);
});

test('models share precisely one assembly and reuse the task-filtered list',()=>{
  const {ctx,branch}=predictionGraph();
  const {catalog,matrix}=ctx;
  catalog.results={key:'results',fields:[],capabilities:{inputs:[{...port('in','prediction'),multiple:true}]}};
  for(const key of ['model','other','unavailable']){
    catalog[key]={...catalog.model,key,category:'Structure Prediction',label:key,
      capabilities:{inputs:[port('in','molecule_task')],outputs:[port('out','prediction')]}};
    matrix.wires.cofold_input.out[key]={in:'molecule_task'};
    matrix.wires[key]={out:{results:{in:'prediction'}}};
  }
  catalog.unavailable.molecule_tasks=['protein'];
  const route=assemblyRoute(ctx,assemblyOptions(ctx,branch));
  const options=comparisonOptions(ctx,branch,'predict',route);
  assert.deepEqual(options.methods.map(m=>m.spec.key),['model','other']);
  const steps=comparisonSteps(ctx,branch,options,['model','other']);
  let id=0;
  const {created,edges}=planAddition(ctx,steps,undefined,()=>String(++id));
  assert.deepEqual(created.map(n=>n.data.kind),['cofold_input','model','other','results']);
  assert.deepEqual(edges.map(e=>e.source),['target','a',created[0].id,created[0].id,created[1].id,created[2].id]);
});

test('a crowded canvas leaves a clear footprint for all methods and Results',()=>{
  const {ctx,branch}=dockingGraph();
  const options=comparisonOptions(ctx,branch,'dock');
  const build=()=>comparisonSteps(ctx,branch,options,['one','two']);
  const before=build();
  const occupied=before.at(-1).position;
  ctx.nodes.push({position:occupied});
  const after=build();
  assert.equal(after[0].position.y,after[1].position.y);
  assert.notDeepEqual(after.at(-1).position,occupied);
  assert.equal(after.at(-1).position.x,(after[0].position.x+after[1].position.x)/2);
  assert.ok(after.at(-1).position.y>after[0].position.y);
});

test('existing and proposed assemblies both reject target collections for fixed-structure models',()=>{
  const {ctx,branch}=predictionGraph();
  const {catalog,matrix,emittedTypes}=ctx;
  const model=catalog.model;
  model.molecule_tasks=['protein_protein'];
  model.requires_target_structure=true;
  const params={task_type:'protein_protein'};
  const source={id:'assembly',data:{kind:'cofold_input',params}};
  const nodes=[source,{id:'fixed',data:{kind:'model'}}];
  const wire={source:'assembly',sourceHandle:'out',target:'fixed',targetHandle:'in'};
  const inputs=[{target:'assembly',targetHandle:'sequences'}];
  assert.match(connectionProblem(wire,nodes,inputs,catalog,matrix,emittedTypes),/fixed target structure/);
  assert.deepEqual(suggestedInputs({...ctx,nodes:[source],edges:inputs},model),[]);
  assert.match(taskProblem({...params,sequence_file:'collection'},model),/fixed target structure/);
  assert.equal(taskProblem(params,model,[{targetHandle:'target'},{targetHandle:'partners'}]),'');
  const fromTarget=assemblyOptions(ctx,branch,'protein_protein');
  assert.ok(assemblyRoute(ctx,fromTarget).models.model);
  const fromCollection={...fromTarget,wire:{...fromTarget.wire,targetHandle:'sequences'}};
  assert.match(assemblyRoute(ctx,fromCollection).blocked.model,/fixed target structure/);
});
