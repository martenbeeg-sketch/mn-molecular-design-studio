import {acceptsTarget, taskProblem, canAddTool, connectionProblem, fitsCanvas, freePosition, nextStepPosition, uid} from './canvasTools.js';

// Discovery groups are display hints. Only registered ports determine eligibility.
export const activities = {
  design:'Design a binder', sequence:'Redesign the sequence', predict:'Predict a complex',
  dock:'Dock compounds', prepare:'Prepare for molecular dynamics', analyze:'Analyze the structure',
  generate:'Generate compounds', simulate:'Run molecular dynamics', assemble:'Assemble molecular inputs',
  filter:'Filter or rank results', collect:'Collect results', other:'Other tools',
};

export function activityFor(spec) {
  const tags = [spec.category, ...(spec.palette?.functions || [])].join(' ').toLowerCase();
  if (spec.key === 'cofold_input') return 'assemble';
  if (spec.key === 'results') return 'collect';
  if (['filter','shared_filter'].includes(spec.key) || tags.includes('collection')) return 'filter';
  if (tags.includes('molecular docking') || spec.key.startsWith('tile_docking_')) return 'dock';
  if (/sequence design|inverse folding/.test(tags)) return 'sequence';
  if (/structure prediction|cofolding/.test(tags)) return 'predict';
  if (/de novo binder design|antibody design|design engine|design pipeline/.test(tags)) return 'design';
  if (/complex preparation|structure preparation/.test(tags)) return 'prepare';
  if (/ligand generation/.test(tags)) return 'generate';
  if (/molecular dynamics/.test(tags)) return 'simulate';
  if (/analysis|detection|scoring|quality|affinity|sampling|binderscope/.test(tags)) return 'analyze';
  return 'other';
}

export function sourcesForInput(context, spec, input) {
  const {nodes, edges, catalog, matrix, emittedTypes} = context;
  return nodes.flatMap(node => {
    const {kind, enabled, params} = node.data;
    const outputs = catalog[kind]?.capabilities?.outputs || [];
    if (enabled === false || !acceptsTarget(node, spec.key, matrix)) return [];
    if (kind === 'cofold_input' && taskProblem(params,spec,
      edges.some(edge => edge.target === node.id && edge.targetHandle === 'compounds'))) return [];
    return outputs.filter(port => matrix.wires[kind]?.[port.id]?.[spec.key]?.[input.id] &&
      emittedTypes(node,port.id,edges,nodes).some(type => input.artifact_types.includes(type)) &&
      matrix.screening_feedback?.join('/') !== [kind,port.id,spec.key,input.id].join('/'))
      .map(port => ({node,port}));
  });
}

// Only suggest wiring independent data inputs. Never choose a second branch
// of results, a reference/optional template or a feedback wire by proximity.
export function companionInputs(context, spec, fixed) {
  const inputs = spec.capabilities.inputs;
  if (!fixed || !['target','compounds'].includes(fixed.id) || spec.key === 'cofold_input') return [];
  const other = inputs.find(input => input.id === (fixed.id === 'target' ? 'compounds' : 'target'));
  if (!other || !inputs.some(input=>input.id==='target' && input.artifact_types.includes('target')) ||
      !inputs.some(input=>input.id==='compounds' && input.artifact_types.includes('compound_set'))) return [];
  const choices = sourcesForInput(context,spec,other);
  return choices.length ? [{input:other, choices}] : [];
}

export function groupActivities(specs, companions) {
  const groups = Object.keys(activities).map(id => {
    const tools = specs.filter(spec=>activityFor(spec)===id);
    const matches = tools.flatMap(spec => companions[spec.key] || []);
    const fit = matches.find(item=>item.choices.length===1);
    return {id,label:activities[id],tools,source:fit?.choices[0].node.data.label};
  });
  return groups.filter(group=>group.tools.length).sort((a,b)=>Number(!!b.source)-Number(!!a.source));
}

// A free-standing addition may have one unambiguous role, or independent
// target and compound roles. Leave multi-input results and templates explicit.
export function suggestedInputs(context,spec) {
  const inputs=spec.capabilities.inputs;
  if (spec.screening_stage || spec.key==='cofold_input') return [];
  const pair=inputs.some(port=>port.id==='target') && inputs.some(port=>port.id==='compounds');
  const possible=pair ? inputs.filter(port=>['target','compounds'].includes(port.id)) :
    inputs.length===1 && !inputs[0].multiple ? inputs : inputs.filter(port=>port.required&&!port.multiple);
  return possible.map(input=>({input,choices:sourcesForInput(context,spec,input)}))
    .filter(({choices})=>choices.length===1);
}

export const choiceKey=({node,port})=>node.id+'/'+port.id;

export function selectedSource({choices},value) {
  return value===undefined && choices.length===1 ? choices[0] :
    choices.find(choice=>choiceKey(choice)===value);
}

export function chosenWires(inputs,values={}) {
  return inputs.flatMap(item=>{
    const choice=selectedSource(item,values[item.input.id]);
    return choice ? [{source:choice.node.id,sourceHandle:choice.port.id,targetHandle:item.input.id}] : [];
  });
}

// Build the complete edit first. A rejected edge must never leave a partial
// branch on the canvas. fromStep refers to a preceding addition in this edit.
export function planAddition(context, additions, focusIndex=additions.length-1, makeId=uid) {
  const {catalog,matrix,emittedTypes,preset}=context;
  const nodes=[...context.nodes],edges=[...context.edges],created=[];
  const total=additions.reduce((sum,step)=>sum+step.wires.length,0);
  if(!fitsCanvas(nodes,edges,additions.length,total))return {error:'A pipeline supports up to 100 steps and 250 connections.'};
  for(const [index,step] of additions.entries()){
    const {kind,position,wires}=step;
    const spec=catalog[kind];
    if(!canAddTool(spec,preset))return {error:'This tool is unavailable in the current preset.'};
    if(spec.screening_stage && nodes.some(n=>n.data.kind===kind)){
      return {error:spec.label+' is already on the canvas. Connect to its existing input.'};
    }
    const params=Object.fromEntries(spec.fields.map(field=>[field.name,field.default]));
    if(kind==='cofold_input'){
      if(step.task)params.task_type=step.task;
      if(wires.some(w=>w.targetHandle==='compounds' && !w.target))params.task_type='protein_ligand';
    }
    const node={id:kind+'-'+makeId().slice(0,10),type:'studio',position:freePosition(position,nodes),
      selected:index===focusIndex,data:{kind,label:spec.label,params}};
    nodes.push(node);
    for(const {source,fromStep,sourceHandle,target,targetHandle} of wires){
      const wire={source:fromStep==null ? source || node.id : created[fromStep]?.id,
        target:target||node.id,sourceHandle,targetHandle};
      const error=connectionProblem(wire,nodes,edges,catalog,matrix,emittedTypes);
      if(error)return {error};
      const kindOf=id=>nodes.find(n=>n.id===id).data.kind;
      if(matrix.screening_feedback?.join('/')===[kindOf(wire.source),sourceHandle,kindOf(wire.target),targetHandle].join('/')){
        wire.loop_back=true;
      }
      edges.push({...wire,id:'edge-'+makeId()});
    }
    created.push(node);
  }
  return {created,edges,focus:created[focusIndex],wireCount:total};
}

export const molecularTasks = {
  protein_ligand:'Protein + compounds',protein_protein:'Protein + partner',protein:'Protein only',
};

// Offer an adapter only for explicitly registered source → assembly → model
// paths. A direct structure input can be a template, not the model's main input.
export function assemblyOptions(context,branch,requestedTask,role) {
  const {catalog,matrix,preset}=context;
  const adapter=catalog.cofold_input;
  if(!branch || branch.upstream || !branch.inlets.cofold_input || !canAddTool(adapter,preset))return null;
  const handles=branch.inlets.cofold_input.map(port=>port.id);
  const fixed=handles.includes('compounds')?'compounds':handles.includes('target')?'target':
    handles.includes('sequences')?'sequences':null;
  if(!fixed)return null;
  const ports=adapter.capabilities.inputs;
  const otherSources=id=>{
    const port=ports.find(input=>input.id===id);
    return port ? sourcesForInput(context,adapter,port).filter(c=>c.node.id!==branch.node.id) : [];
  };
  const compoundFirst=fixed==='compounds';
  const tasks=compoundFirst?['protein_ligand']:Object.keys(molecularTasks);
  const task=tasks.includes(requestedTask)?requestedTask:
    compoundFirst || otherSources('compounds').length===1?'protein_ligand':
      otherSources('partners').length===1?'protein_protein':'protein';
  const partner=task==='protein_protein';
  const reversible=partner && handles.includes('partners') && fixed==='sequences';
  const anchor=reversible && role==='partners'?'partners':fixed;
  const second=anchor==='compounds'||anchor==='partners'?['target','sequences']:
    task==='protein_ligand'?['compounds']:partner?['partners']:[];
  const choices=second.flatMap(id=>otherSources(id).map(choice=>({...choice,handle:id})));
  const label=second.length===2?'Target structure or sequences':ports.find(input=>input.id===second[0])?.label;
  const additional=second.length ? {input:{id:'other',label},choices} : null;
  return {adapter,task,tasks,anchor,reversible,additional,
    wire:{source:branch.node.id,sourceHandle:branch.port,targetHandle:anchor}};
}

export function assemblyRoute(context,options,choice) {
  if(!options)return null;
  const {catalog,matrix,preset}=context;
  const {adapter,wire,task,additional}=options;
  const wires=[wire];
  const chosen=additional && selectedSource(additional,choice);
  if(chosen)wires.push({source:chosen.node.id,sourceHandle:chosen.port.id,targetHandle:chosen.handle});
  const fixed=wires.some(link=>link.targetHandle==='target');
  const output=adapter.capabilities.outputs.find(port=>port.artifact_types.includes('molecule_task'));
  if(!output)return null;
  const models={},blocked={};
  for(const [kind,ports] of Object.entries(matrix.wires[adapter.key]?.[output.id]||{})){
    const spec=catalog[kind];
    if(!canAddTool(spec,preset) || !spec.molecule_tasks?.length)continue;
    const inputs=spec.capabilities.inputs.filter(port=>ports[port.id] && port.artifact_types.includes('molecule_task'));
    if(inputs.length!==1)continue;
    const problem=taskProblem({task_type:task},spec) || (spec.requires_target_structure && !fixed &&
      spec.label+' needs a fixed target structure. Start from a structure or use the collection as partner sequences.');
    if(problem)blocked[kind]=problem;
    else models[kind]=inputs;
  }
  return {...options,wires,models,blocked,output};
}

export function assemblySteps(context,branch,route,kind) {
  const first=nextStepPosition(branch.node,context.nodes);
  const next=nextStepPosition({position:first},context.nodes);
  return [
    {kind:route.adapter.key,task:route.task,position:first,wires:route.wires},
    {kind,position:next,wires:[{fromStep:0,sourceHandle:route.output.id,targetHandle:route.models[kind][0].id}]},
  ];
}
