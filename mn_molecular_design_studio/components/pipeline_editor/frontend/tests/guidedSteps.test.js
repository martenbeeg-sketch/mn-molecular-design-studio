import test from 'node:test';
import assert from 'node:assert/strict';
import {activityFor,companionInputs,groupActivities} from '../src/guidedSteps.js';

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
