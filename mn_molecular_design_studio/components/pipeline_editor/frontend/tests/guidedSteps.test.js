import test from 'node:test';
import assert from 'node:assert/strict';
import {activityFor,companionInputs,groupActivities,chosenWires,planAddition,suggestedInputs} from '../src/guidedSteps.js';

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
