import React, {memo, useCallback, useEffect, useRef, useState} from 'react';
import {createRoot} from 'react-dom/client';
import {ReactFlow, ReactFlowProvider, Background, BaseEdge, ConnectionLineType, Controls, EdgeLabelRenderer, MiniMap, Handle, Position, getSmoothStepPath, applyNodeChanges, applyEdgeChanges, addEdge, useReactFlow, useStore, useNodesInitialized, useUpdateNodeInternals} from '@xyflow/react';
import {frameBounds, originalConnection, projectGroups, pruneGroups} from './canvasGroups.js';
import {acceptsTarget, canCopySteps, taskProblem, compatibleSources, connectionProblem, arrangeNodes, cardsOverlap, downwardWire, fitsCanvas, guidedHint, missingInputs, overviewLines, pendingSteps, stepContext, nextStepPosition, nodeSize, pasteOffset, uid, wireActionAnchor} from './canvasTools.js';
import {companionInputs, planAddition} from './guidedSteps.js';
import {cardStatus, socketLabel, stepLabels, wireTracks} from './canvasTools.js';
import {canvasRecord, readRecovery, writeRecovery} from './draftRecovery.js';
import {visibleDecisions} from './outcomeFlow.js';
import {OutcomeCanvas} from './outcomeCanvas.jsx';
import {RunMonitor} from './runMonitor.jsx';
import {Icon, MoreActions} from './editorToolbar.jsx';
import {ConnectionPanel} from './connectionPanel.jsx';
import {ToolPalette, artifactLabel, compatibleInlets, portsFor} from './toolPalette.jsx';
import {CollapsedGroup, Frame, RoundOutline} from './workspaceBlocks.jsx';
import {applyStudioTheme} from './studioTheme.js';
import '@xyflow/react/dist/style.css';
import './style.css';

const post=(type,data={})=>window.parent.postMessage({isStreamlitMessage:true,type,...data},'*');
const copy=x=>JSON.parse(JSON.stringify(x));
const changeKey = graph => JSON.stringify({...graph, viewport: null});
const limitNotice = 'A pipeline supports up to 100 steps and 250 connections.';
let catalog={};
const emittedTypes=(node,handle,edges,nodes,seen=new Set())=>{
  if(!node||seen.has(node.id))return [];
  const spec=catalog[node.data.kind]||{},port=(spec.capabilities?.outputs||spec.outputs||[]).find(item=>item.id===handle);
  if(node.data.kind!=='filter')return port?(port.artifact_types||[port.type].filter(Boolean)):[];
  seen.add(node.id);
  const parents=edges.filter(edge=>edge.target===node.id);
  const inherited=parents.flatMap(edge=>emittedTypes(nodes.find(item=>item.id===edge.source),edge.sourceHandle||'out',edges,nodes,new Set(seen)));
  return [...new Set(inherited.length?inherited:(port?.artifact_types||[port?.type].filter(Boolean)))];
};
const authored=(nodes,edges,base,viewport)=>({...base,nodes:nodes.map(n=>({id:n.id,type:'studio',position:n.position,data:{kind:n.data.kind,label:n.data.label,...(n.data.description?{description:n.data.description}:{}),params:n.data.params,...Object.fromEntries(['enabled','retained_run_dir','execution','evidence_namespace','interface_overrides'].filter(k=>k in n.data).map(k=>[k,n.data[k]]))}})),edges:edges.map(e=>({id:e.id,source:e.source,target:e.target,sourceHandle:e.sourceHandle||'out',targetHandle:e.targetHandle||'in',...(e.loop_back?{loop_back:true}:{})})),viewport});
const statusLabels={completed:'Complete',cached:'Reused',running:'Running',queued:'Queued',failed:'Failed',blocked:'Blocked',pending:'Pending'};

function SocketList({ports, side, counts, onBranch}) {
  const input = side === 'input';
  if (!ports.length) return null;
  return <div className={'node-socket-band ' + side} role="group" aria-label={input ? 'Inputs' : 'Outputs'}>
    {ports.map(port => {
      const types = port.artifact_types.map(artifactLabel);
      const detail = input ? (port.multiple ? 'Multiple links' : !port.required ? 'Wire or configure' : '') : '';
      const count = counts?.[port.id] || 0;
      return <div key={port.id} className="node-socket-row" data-port-id={port.id} data-linked={count > 0} data-missing={input && port.required && !count}>
        <Handle id={port.id} type={input ? 'target' : 'source'} position={input ? Position.Top : Position.Bottom}
          className="typed-socket" title={port.label + (types.length ? ' · ' + types.join(', ') : '')}/>
        <span className="node-socket-text">
          <strong title={[port.label, ...types, detail].filter(Boolean).join(' · ')}>
            {socketLabel(port.label, ports.length)}{count > 1 && ' · ' + count}
          </strong>
        </span>
        {!input && onBranch && <button className="socket-branch nodrag nopan" type="button" title={'Add step after ' + port.label}
          aria-label={'Add step after ' + port.label} onClick={event => {event.stopPropagation();onBranch(port.id);}}>+</button>}
      </div>;
    })}
  </div>;
}

const StudioNode=memo(({id,data,selected})=>{
  const updateNodeInternals=useUpdateNodeInternals();
  useEffect(()=>updateNodeInternals(id),[id,data.kind,updateNodeInternals]);
  const overview=useStore(state=>state.transform[2]<.54);
  const spec=catalog[data.kind];
  const label=data.displayLabel||data.label||spec.label;
  const status=data.readiness?.status;
  const facts=data.facts;
  return <div className={'studio-node flow-card'+(selected?' is-selected':'')+(overview?' overview-card':'')}
    data-dimmed={data.dimmed} data-status={status} style={{'--node-color':spec.color}}
    title={[label,status,...(data.readiness?.issues||[]),facts?.name,...(facts?.settings||[]),
      ...(facts?.counts||[]),...(data.batching||[])].filter(Boolean).join(' · ')}>
    <SocketList ports={portsFor(spec, 'inputs')} side="input" counts={data.inputCounts}/>
    <div className="card-title-row">
      <div className="node-title">{label}</div>
      {data.configure && <button className="configure-icon nodrag nopan" title="Configure step"
        aria-label={'Configure '+label} onClick={event=>{event.stopPropagation();data.configure();}}>
        <Icon name="edit"/>
      </button>}
    </div>
    {facts && <div className="card-facts">
      {facts.name && facts.name!==label && <div className="source-name">{facts.name}</div>}
      {facts.sequence && <code>{facts.sequence}</code>}
      {facts.settings.map(setting=><span key={setting}>{setting}</span>)}
      {!!facts.counts.length && <div className="planned-counts">{facts.counts.join(' · ')}</div>}
    </div>}
    <div className="card-status">
      {status && <span className="step-readiness" data-status={status}>{cardStatus(data)}</span>}
      {data.status&&<span className={'node-status '+data.status}>{statusLabels[data.status]||data.status}</span>}
    </div>
    {data.batching?.map(detail=><div key={detail} className="node-summary">{detail}</div>)}
    {overview&&<div className="overview-title" aria-hidden="true">
      <span>{label.split(' · ')[0]}</span>
      {overviewLines(data).map(line=><small key={line}>{line}</small>)}
    </div>}
    {data.count!==undefined&&<div className="node-count">{data.count} candidates</div>}
    <SocketList ports={portsFor(spec, 'outputs')} side="output" counts={data.outputCounts} onBranch={data.onBranch}/>
  </div>;
});
const nodeTypes={studio:StudioNode, collapsedGroup:CollapsedGroup, frame:Frame};

function PipelineWire({id, data, selected, label, style, interactionWidth, ...geometry}) {
  const obstacles = data.boxes.filter(box => box.id !== geometry.source && box.id !== geometry.target);
  const [path, x, y] = downwardWire(geometry, obstacles, data.track?.fraction) ?? getSmoothStepPath({...geometry, borderRadius: 0});
  const scale = useStore(state=>Math.max(1,Math.min(2.6,1/state.transform[2])));
  const action = data.disconnect && wireActionAnchor(path, data.track);
  const color = data.track?.lane != null && !selected && !style?.stroke
    ? 'var(--wire-' + data.track.lane % 4 + ')' : undefined;
  const nearLabel = action && Math.abs(action.x - x) < 40 && Math.abs(action.y - y) < 16;
  return <>
    <BaseEdge id={id} path={path} label={label} labelX={x} labelY={y - (nearLabel ? 18 : 0)}
      style={color ? {...style, stroke:color} : style} interactionWidth={interactionWidth}/>
    {action && <EdgeLabelRenderer>
      <button type="button" className="wire-disconnect nodrag nopan" data-selected={Boolean(selected || data.traced)}
        data-dimmed={Boolean(style?.opacity < 1)}
        onMouseEnter={()=>data.trace(id)} onMouseLeave={()=>data.trace(null)}
        onFocus={()=>data.trace(id)} onBlur={()=>data.trace(null)}
        aria-label={data.removeLabel} title={data.removeLabel}
        style={{transform: `translate(-50%, -50%) translate(${action.x}px, ${action.y}px) scale(${scale})`}}
        onClick={event=>{event.stopPropagation();data.disconnect(id);}}><span aria-hidden="true">×</span></button>
    </EdgeLabelRenderer>}
  </>;
}
const edgeTypes = {wire: PipelineWire};

function downloadGraph(json) {
  const url = URL.createObjectURL(new Blob([json], {type: 'application/json'}));
  const link = document.createElement('a');
  link.href = url;
  link.download = 'pipeline.json';
  link.click();
  URL.revokeObjectURL(url);
}

function SchemaDialog({json, close, apply, pending, error, clearError}) {
  const dialog = useRef(null);
  const source = useRef(null);
  const [text, setText] = useState(json);
  const [message, setMessage] = useState('');
  useEffect(() => {dialog.current.showModal();}, []);
  const copyJson = async () => {
    try {
      await navigator.clipboard.writeText(text);
      setMessage('JSON copied.');
    } catch {
      source.current.focus();
      source.current.select();
      setMessage('Use your keyboard shortcut to copy the selected JSON.');
    }
  };
  return <dialog ref={dialog} className="schema-dialog" aria-labelledby="pipeline-schema-title" onClose={close}
    onCancel={event => {if (pending) event.preventDefault();}}>
    <header>
      <h2 id="pipeline-schema-title">Pipeline schema</h2>
      <button type="button" aria-label="Close schema" disabled={pending} onClick={() => dialog.current.close()}>×</button>
    </header>
    {apply && <p className="schema-help" id="schema-help">Paste or edit Studio graph JSON. Use Configure step for saved inputs and specialized settings.</p>}
    <textarea ref={source} aria-label="Pipeline JSON" aria-describedby={apply ? 'schema-help' : undefined}
      aria-invalid={Boolean(error)} readOnly={!apply || pending} spellCheck={false} value={text}
      onChange={event => {setText(event.target.value); setMessage(''); clearError();}}/>
    {error && <p className="schema-error" role="alert">{error}</p>}
    <footer>
      <span role="status">{message}</span>
      <button type="button" onClick={copyJson}>Copy JSON</button>
      <button type="button" onClick={() => downloadGraph(text)}>Download JSON</button>
      {apply && <button type="button" className="schema-apply" disabled={pending || !text.trim() || text === json}
        onClick={() => apply(text)}>{pending ? 'Applying…' : 'Apply to canvas'}</button>}
    </footer>
  </dialog>;
}

function RecoveryDialog({draft, choose}) {
  const dialog=useRef(null);
  useEffect(()=>{dialog.current.showModal();},[]);
  return <dialog ref={dialog} className="recovery-dialog" aria-labelledby="recover-title" onCancel={e=>e.preventDefault()}>
    <h2 id="recover-title">Recover unsaved canvas edits?</h2>
    <p>This tab has a newer edit to {draft.name} ({draft.nodes.length} steps, {draft.edges.length} connections).</p>
    <p>Restore the name, layout, steps and wires. Step settings come from the saved draft.</p>
    <button onClick={()=>choose(true)}>Recover edits</button>
    <button onClick={()=>choose(false)}>Keep saved draft</button>
  </dialog>;
}

const matrixEmpty={wires:{},handoffs:{}};

function Editor({args}){
  catalog=args.catalog;
  const initial=args.graph;
  const readOnly=Boolean(args.template_read_only);
  const compact=Boolean(args.compact_view);
  const manualWiring=!readOnly && !compact;
  const startingPoints=args.starting_points||[];
  const startingPoint=startingPoints.find(point=>point.routes.some(route=>route.id===args.template_id));
  const matrix=args.connections || matrixEmpty;
  const feedback = (source, output, target, input) => matrix.screening_feedback?.join('/') === [source, output, target, input].join('/');
  const fitPadding=.10;
  // A saved overview should fill the current canvas. Preserve closer, intentional views.
  const fitOverview=!args.restore_viewport || initial.viewport?.zoom<.54;
  const [nodes,setNodes]=useState(initial.nodes),[edges,setEdges]=useState(initial.edges);
  const [hoverWire, setHoverWire] = useState(null);
  const [groups,setGroups]=useState(initial.layout_groups || []);
  const [decisions,setDecisions]=useState(false);
  const [schemaOpen,setSchemaOpen]=useState(false);
  useEffect(()=>{
    if(compact){setSchemaOpen(false);setDecisions(false);}
  },[compact]);
  const [schemaRequest,setSchemaRequest]=useState(null);
  const [schemaError,setSchemaError]=useState('');
  const [panel,setPanel]=useState('');
  const [pipelineName,setPipelineName]=useState(initial.name||'Untitled pipeline');
  const [notice,setNotice]=useState(''),[selection,setSelection]=useState(null),[branch,setBranch]=useState(null);
  const [startWithInput,setStartWithInput]=useState(false);
  const [palette,setPalette]=useState(false),[focus,setFocus]=useState(false),[historyTick,setHistoryTick]=useState(0),[helpOpen,setHelpOpen]=useState(false),[showMap,setShowMap]=useState(false);
  const [fullscreen,setFullscreen]=useState(false),shellRef=useRef(null);
  const base=useRef(initial),viewport=useRef(initial.viewport||{x:0,y:0,zoom:1}),reset=useRef(args.reset_token),lastSent=useRef(null),pipelineNameRef=useRef(pipelineName);
  pipelineNameRef.current=pipelineName;
  const state=useRef({nodes,edges,groups}),history=useRef({past:[],future:[]}),clipboard=useRef(null),dragSnapshot=useRef(null);
  const groupEndpoints=useRef(new Map());
  const rf=useReactFlow(), initialized=useNodesInitialized(), fitPending=useRef(fitOverview); state.current={nodes,edges,groups};
  const arrangePending = useRef(!args.restore_viewport && initial.edges.length > 0);
  const snapshot=useCallback(()=>authored(state.current.nodes,state.current.edges,{...base.current,name:pipelineNameRef.current,layout_groups:pruneGroups(state.current.groups,state.current.nodes)},viewport.current),[]);
  const restoring=useRef(false);
  const recoveryKey=args.recovery_scope && 'studio.canvas.v1.'+args.recovery_scope;
  const [recovery,setRecovery]=useState(()=>readRecovery(recoveryKey,initial,args.draft_revision,catalog));
  const pendingSave=useRef(null);
  const [saveState,setSaveState]=useState('');
  useEffect(()=>{
    if(!pendingSave.current || pendingSave.current!==args.save_ack)return;
    pendingSave.current=null;
    if(changeKey(snapshot())===lastSent.current){
      writeRecovery(recoveryKey,null);
      setSaveState('');
    }
  },[args.save_ack,recoveryKey,snapshot]);
  useEffect(()=>{
    if(saveState!=='Saving…')return;
    const timer=setTimeout(()=>setSaveState('Save unconfirmed'),10000);
    return()=>clearTimeout(timer);
  },[saveState]);
  const emit=useCallback((action=null)=>{
    const actionType=typeof action==='string'?action:action?.type;
    if(['save','save_as','save_template','use_template','template_route'].includes(actionType))viewport.current=rf.getViewport();
    const graph=snapshot();
    const next=changeKey(graph);
    const needsAck=args.autosave && (actionType==='save' || pendingSave.current || next!==lastSent.current || restoring.current);
    const sync_id=needsAck ? uid() : undefined;
    if(needsAck && !['save_as','save_template'].includes(actionType)){
      pendingSave.current=sync_id;
      setSaveState('Saving…');
    }
    lastSent.current=next;
    const restore_settings=restoring.current;
    restoring.current=false;
    post('streamlit:setComponentValue',{value:{graph,restore_settings,sync_id,...(action?{action:{...(typeof action==='string'?{type:action}:action),id:uid()}}:{})}});
  },[rf,snapshot,args.autosave]);
  const editingName=useRef(false);
  const pushHistory=useCallback((snap=null)=>{
    const h=history.current;
    h.past.push(snap||snapshot());
    if(h.past.length>60)h.past.shift();
    h.future=[];
    setNotice(current=>current?.undo?'':current);
    setHistoryTick(x=>x+1);
  },[snapshot]);
  const restore=useCallback((g, syncBack=true)=>{restoring.current=syncBack;setSelection(null);setBranch(null);setPanel('');setNotice('');base.current={...base.current,name:g.name,candidate_execution:g.candidate_execution};setPipelineName(g.name||'Untitled pipeline');setNodes(copy(g.nodes));setEdges(copy(g.edges));setGroups(copy(g.layout_groups||[]));if(g.viewport){viewport.current=g.viewport;rf.setViewport(g.viewport);}},[rf]);
  const undo=useCallback(()=>{const h=history.current;if(!h.past.length)return;h.future.push(snapshot());restore(h.past.pop());setHistoryTick(x=>x+1);},[snapshot,restore]);
  const redo=useCallback(()=>{const h=history.current;if(!h.future.length)return;h.past.push(snapshot());restore(h.future.pop());setHistoryTick(x=>x+1);},[snapshot,restore]);
  const applySchema = text => {
    const request = {id: uid(), pipeline_id: base.current.id, text};
    setSchemaError('');
    setSchemaRequest(request.id);
    post('streamlit:setComponentValue', {value: {schema_edit: request}});
  };
  useEffect(() => {
    const response = args.schema_response;
    if (!schemaRequest || response?.id !== schemaRequest) return;
    setSchemaRequest(null);
    if (response.error) {
      setSchemaError(response.error);
      return;
    }
    if (response.applied) {
      const graph = args.graph;
      pushHistory();
      lastSent.current = changeKey(authored(graph.nodes, graph.edges, {...graph, layout_groups: graph.layout_groups || []}, graph.viewport));
      restore(graph, false);
      setNotice('Pipeline JSON applied. Undo restores the previous graph.');
    }
    setSchemaOpen(false);
  }, [args.schema_response, args.graph, schemaRequest, pushHistory, restore]);
  useEffect(()=>{
    if(reset.current!==args.reset_token){reset.current=args.reset_token;restoring.current=false;lastSent.current=null;base.current=args.graph;setPipelineName(args.graph.name||'Untitled pipeline');setNodes(copy(args.graph.nodes));setEdges(copy(args.graph.edges));setGroups(copy(args.graph.layout_groups||[]));history.current={past:[],future:[]};setSelection(null);viewport.current=args.graph.viewport;fitPending.current=fitOverview;arrangePending.current=!args.restore_viewport&&args.graph.edges.length>0;if(args.restore_viewport&&viewport.current)rf.setViewport(viewport.current);}

  },[args.reset_token,rf]);
  const settingsApplied=useRef(args.settings_update?.id);
  useEffect(()=>{
    const change=args.settings_update;
    if(!change||settingsApplied.current===change.id)return;
    settingsApplied.current=change.id;
    if(change.nodes){
      pushHistory();
      base.current={...base.current,candidate_execution:change.candidate_execution};
      setNodes(prev=>prev.map(n=>change.nodes[n.id]?{...n,data:copy(change.nodes[n.id])}:n));
      return;
    }
    const current=state.current.nodes.find(n=>n.id===change.node_id);
    const data=change.data||Object.fromEntries(['params','label','kind','description','execution','enabled','retained_run_dir','evidence_namespace','interface_overrides'].filter(k=>k in change).map(k=>[k,change[k]]));
    if(!current)return;
    const updated=change.replace_data?copy(data):{...current.data,...copy(data)};
    if(JSON.stringify(current.data)===JSON.stringify(updated))return;
    pushHistory();
    setNodes(prev=>prev.map(n=>n.id===change.node_id?{...n,data:updated}:n));
  },[args.settings_update?.id,pushHistory]);
  useEffect(()=>{
    if(!args.input_contexts)return;
    setNodes(prev=>prev.map(n=>args.input_contexts[n.id]?{...n,data:{...n.data,params:{...n.data.params,...args.input_contexts[n.id]}}}:n));
  },[JSON.stringify(args.input_contexts)]);
  useEffect(()=>{
    if(readOnly||decisions||schemaOpen||recovery)return;
    // Pan, zoom and selecting a node are local interactions. Include the
    // latest viewport with the next actual edit or explicit save.
    if(lastSent.current===null) lastSent.current=changeKey(authored(initial.nodes,initial.edges,
      {...initial,layout_groups:initial.layout_groups||[]},viewport.current));
    const graph=snapshot();
    if(!restoring.current && changeKey(graph)===lastSent.current){
      if(!pendingSave.current && !args.save_warning){
        setSaveState('');
        writeRecovery(recoveryKey,null);
      }
      return;
    }
    if(args.autosave){
      setSaveState('Unsaved changes');
      if(recoveryKey)writeRecovery(recoveryKey,canvasRecord(graph,initial,args.draft_revision));
    }
    const timer=setTimeout(()=>{
      if(restoring.current||changeKey(snapshot())!==lastSent.current)emit();
    },500);
    return()=>clearTimeout(timer);
  },[nodes,edges,groups,pipelineName,readOnly,snapshot,emit,decisions,schemaOpen,recovery,recoveryKey,args.draft_revision]);
  const chooseRecovery=accept=>{
    if(accept){
      pushHistory();
      restore(recovery,false);
    }else writeRecovery(recoveryKey,null);
    setRecovery(null);
  };
  useEffect(()=>{
    if (!initialized || !fitPending.current) return;
    if (arrangePending.current) {
      arrangePending.current = false;
      setNodes(current => arrangeNodes(current, state.current.edges));
      return;
    }
    const id = requestAnimationFrame(() => {
      rf.fitView({padding: fitPadding, maxZoom: 1});
      fitPending.current = false;
    });
    return () => cancelAnimationFrame(id);
  },[initialized,nodes,rf,args.reset_token,fitPadding,focus]);
  const checkedViewport=useRef(false), focusAdded=useRef(null);
  useEffect(()=>{
    // A saved desktop viewport can put the entire pipeline off a smaller screen.
    // Refit on a real window resize, never on a pan, drag or inspector toggle.
    if(!initialized)return;
    const narrow=()=>window.innerWidth<570;
    let timer;
    function fitVisibleSteps(){
      if(narrow())setPalette(false);
      clearTimeout(timer);
      timer=setTimeout(()=>rf.fitView({padding:fitPadding,maxZoom:1}),100);
    }
    if(!checkedViewport.current && args.restore_viewport && !focusAdded.current && window.innerWidth<760){
      const region=shellRef.current?.querySelector('.flow-region');
      const boxes=region?.querySelectorAll('.react-flow__node');
      const bounds=region?.getBoundingClientRect();
      if(boxes&&Array.from(boxes).some(node=>{
        const rect=node.getBoundingClientRect();
        return rect.right<bounds.left||rect.left>bounds.right||rect.top>bounds.bottom||rect.bottom<bounds.top||
          (narrow()&&(rect.right>bounds.right||rect.left<bounds.left));
      }))fitVisibleSteps();
    }
    checkedViewport.current=true;
    window.addEventListener('resize',fitVisibleSteps);
    return()=>{clearTimeout(timer);window.removeEventListener('resize',fitVisibleSteps);};
  },[rf,initialized,args.reset_token,fitPadding]);
  useEffect(()=>{post('streamlit:setFrameHeight',{height:focus?950:760});},[focus]);
  useEffect(()=>{
    const updateFullscreen=()=>{
      const active=(document.fullscreenElement||document.webkitFullscreenElement)===shellRef.current;
      setFullscreen(active);
      requestAnimationFrame(()=>rf.fitView({padding:fitPadding,duration:180}));
    };
    document.addEventListener('fullscreenchange',updateFullscreen);
    document.addEventListener('webkitfullscreenchange',updateFullscreen);
    return()=>{document.removeEventListener('fullscreenchange',updateFullscreen);document.removeEventListener('webkitfullscreenchange',updateFullscreen);};
  },[rf,fitPadding]);
  useEffect(()=>{if(notice){const t=setTimeout(()=>setNotice(''),5500);return()=>clearTimeout(t);}},[notice]);
  const draggedTool=useRef(null);
  const addSteps=(additions,focusIndex)=>{
    if(readOnly)return;
    const plan=planAddition({...state.current,catalog,matrix,emittedTypes,preset:args.tool_preset},additions,focusIndex);
    if(plan.error){setNotice(plan.error);return;}
    pushHistory();
    fitPending.current=false;
    focusAdded.current={id:plan.focus.id,created:plan.created};
    setNodes(prev=>[...prev.map(n=>({...n,selected:false})),...plan.created]);
    setEdges(plan.edges);
    setBranch(null);
    setPalette(false);
    setSelection(plan.focus.id);
    setPanel('connections');
    const added=plan.created.length>1 ? plan.created.length+' steps' : plan.focus.data.label;
    setNotice(plan.wireCount ? added+' added · '+plan.wireCount+
      (plan.wireCount===1?' connection':' connections') : '');
  };
  const addNode=(kind,position,wires=[])=>{
    const suggested=args.screening_positions?.[kind];
    const pos=position||(suggested&&{x:suggested.x,y:suggested.y})||
      rf.screenToFlowPosition({x:window.innerWidth*.49,y:330});
    addSteps([{kind,position:pos,wires}]);
  };
  const normalizeConnection=connection=>{
    const current=originalConnection(connection,groupEndpoints.current);
    return {...current,sourceHandle:current.sourceHandle||'out',targetHandle:current.targetHandle||'in'};
  };
  const problem=(connection,replaceId)=>connectionProblem(normalizeConnection(connection),
    state.current.nodes,state.current.edges,catalog,matrix,emittedTypes,replaceId);
  const compatible=connection=>!problem(connection);
  const explainDrop=(_,result)=>{
    if(result.isValid || !result.fromHandle || !result.toHandle)return;
    const [from,to]=result.fromHandle.type==='source'
      ? [result.fromHandle,result.toHandle] : [result.toHandle,result.fromHandle];
    setNotice(problem({source:from.nodeId,sourceHandle:from.id,target:to.nodeId,targetHandle:to.id})
      || 'Connect an output to an input.');
  };
  const changeConnection=(c,replaceId)=>{
    if(readOnly)return;
    if(!replaceId&&!fitsCanvas(nodes,edges,0,1)){setNotice(limitNotice);return;}
    const reason=problem(c,replaceId);
    if(reason){setNotice(reason);return;}
    pushHistory();
    const wire=normalizeConnection(c);
    const source=nodes.find(node=>node.id===wire.source), target=nodes.find(node=>node.id===wire.target);
    if(feedback(source.data.kind,wire.sourceHandle,target.data.kind,wire.targetHandle))wire.loop_back=true;
    if(replaceId){
      // One edit and one history entry. Never autosave a disconnected intermediate graph.
      setEdges(prev=>prev.map(edge=>edge.id===replaceId?{...wire,id:replaceId}:edge));
      setNotice({message:'Source changed · '+endpoints(wire),undo:true});
    }else{
      setEdges(prev=>addEdge({...wire,id:`edge-${uid()}`},prev));
    }
    return true;
  };
  const onConnect=c=>changeConnection(c);
  const groupedMembers=new Set(groups.flatMap(group=>group.members));
  const selectionMembers=nodes.filter(node=>node.selected&&!groupedMembers.has(node.id));
  const selectedGroup=groups.find(group=>group.id===selection);
  const groupSelection=()=>{
    if(selectionMembers.length<2||groups.length>=50)return;
    pushHistory();
    const id='group-'+uid();
    setGroups(items=>[...items,{id,name:'New group',members:selectionMembers.map(node=>node.id),collapsed:false}]);
    setSelection(id);showPanel('group');
  };
  const updateGroup=(id,values)=>{
    pushHistory();setGroups(items=>items.map(item=>item.id===id?{...item,...values}:item));
  };
  const removeGroup=id=>{
    pushHistory();setGroups(items=>items.filter(item=>item.id!==id));setSelection(null);setPanel('');
  };
  const duplicateGroup=group=>{
    const members=new Set(group.members);
    const originals=nodes.filter(node=>members.has(node.id));
    if(!canCopySteps(originals,args.tool_preset)){
      setNotice('This group includes a tool outside your current menu.');return;
    }
    const internal=edges.filter(edge=>members.has(edge.source)&&members.has(edge.target));
    if(groups.length>=50||!fitsCanvas(nodes,edges,originals.length,internal.length)){
      setNotice('This group would exceed the pipeline size limit.');return;
    }
    const ids=new Map(originals.map(node=>[node.id,node.data.kind+'-'+uid().slice(0,10)]));
    const groupId='group-'+uid();
    const offset=group.collapsed?318:frameBounds(originals).width+35;
    pushHistory();
    setNodes(previous=>[...previous.map(node=>({...node,selected:false})),...originals.map(node=>({
      ...copy(node),id:ids.get(node.id),selected:false,position:{x:node.position.x+offset,y:node.position.y},
    }))]);
    setEdges(previous=>[...previous,...internal.map(edge=>({...edge,id:'edge-'+uid(),source:ids.get(edge.source),target:ids.get(edge.target)}))]);
    setGroups(previous=>[...previous,{...group,id:groupId,members:[...ids.values()]}]);
    setSelection(groupId);
  };
  const changeCanvasNodes=changes=>{
    const real=changes.filter(change=>nodes.some(node=>node.id===change.id));
    const shifts=changes.filter(change=>change.type==='position'&&change.position&&groups.some(group=>group.id===change.id));

    if(!real.length&&!shifts.length)return;
    setNodes(previous=>{
      let next=applyNodeChanges(real,previous);
      for(const shift of shifts){
        const group=groups.find(item=>item.id===shift.id);
        const members=next.filter(node=>group.members.includes(node.id));
        if(members.length<2)continue;
        const {position}=frameBounds(members), dx=shift.position.x-position.x, dy=shift.position.y-position.y;
        next=next.map(node=>group.members.includes(node.id)?{...node,position:{x:node.position.x+dx,y:node.position.y+dy}}:node);
      }
      return next;
    });
    if(real.some(change=>change.type==='remove')){
      const remaining=nodes.filter(node=>!real.some(change=>change.id===node.id&&change.type==='remove'));
      setGroups(items=>pruneGroups(items,remaining));
      if(!remaining.some(node=>node.id===selection))setSelection(null);
    }
  };
  const copySelection=useCallback(()=>{
    const selected=state.current.nodes.filter(node=>node.selected);
    const ids=new Set(selected.map(node=>node.id));
    return {nodes:copy(selected),edges:copy(state.current.edges.filter(edge=>ids.has(edge.source)&&ids.has(edge.target)))};
  },[]);
  const paste=useCallback(content=>{
    if(readOnly||!content?.nodes.length)return;
    if(!canCopySteps(content.nodes,args.tool_preset)){
      setNotice('Select steps from your current tool menu to make a copy.');return;
    }
    if(!fitsCanvas(state.current.nodes,state.current.edges,content.nodes.length,content.edges.length)){
      setNotice(limitNotice);
      return;
    }
    const ids=new Map(content.nodes.map(node=>[node.id,node.data.kind+'-'+uid().slice(0,10)]));
    pushHistory();
    const offset=pasteOffset(content.nodes,state.current.nodes);
    const clones=content.nodes.map(node=>({...copy(node),id:ids.get(node.id),
      position:{x:node.position.x+offset.x,y:node.position.y+offset.y},selected:true}));
    setNodes(prev=>[...prev.map(node=>({...node,selected:false})),...clones]);
    setEdges(prev=>[...prev,...content.edges.map(edge=>({...copy(edge),id:'edge-'+uid(),
      source:ids.get(edge.source),target:ids.get(edge.target)}))]);
    setSelection(clones[0].id);
    requestAnimationFrame(()=>rf.fitView({nodes:clones,padding:.32,maxZoom:1,duration:180}));
    setNotice(clones.length===1?'Copied one step.':`Copied ${clones.length} steps and ${content.edges.length} connections.`);
  },[pushHistory,readOnly,rf,args.tool_preset]);
  const openCanvasDialog=useCallback(async action=>{
    if((document.fullscreenElement||document.webkitFullscreenElement)===shellRef.current){
      const exit=document.exitFullscreen||document.webkitExitFullscreen;
      if(exit)await exit.call(document);
    }
    emit(action);
  },[emit]);
  useEffect(()=>{
    if(decisions || schemaOpen || recovery)return;
    const handler=e=>{
      const mod=e.ctrlKey||e.metaKey;
      if(mod&&e.key.toLowerCase()==='s'&&!readOnly){
        e.preventDefault();
        if(!args.shared_template || nodes.length)openCanvasDialog('save');
        return;
      }
      if(['INPUT','TEXTAREA','SELECT'].includes(e.target.tagName)||e.target.isContentEditable)return;
      if(mod&&e.key.toLowerCase()==='f'){
        e.preventDefault();
        setSelection(null);
        setPanel('connections');
        setPalette(false);
        setFocus(false);
        setBranch(null);
        setHelpOpen(false);
        requestAnimationFrame(()=>shellRef.current?.querySelector('.connection-list input')?.select());
        return;
      }
      if(!e.metaKey&&!e.ctrlKey&&!e.altKey&&e.key.toLowerCase()==='f'){e.preventDefault();rf.fitView({padding:fitPadding,maxZoom:1,duration:250});}
      if(e.key==='Escape'){setSelection(null);setPanel('');setBranch(null);setPalette(false);setHelpOpen(false);}
      if(readOnly)return;
      if(mod&&e.key.toLowerCase()==='z'){e.preventDefault();e.shiftKey?redo():undo();}
      if(mod&&e.key.toLowerCase()==='y'){e.preventDefault();redo();}
      if(mod&&e.key.toLowerCase()==='d'){e.preventDefault();paste(copySelection());}
      if(mod&&e.key.toLowerCase()==='c'&&!window.getSelection()?.toString())clipboard.current=copySelection();
      if(mod&&e.key.toLowerCase()==='v'&&clipboard.current?.nodes.length){e.preventDefault();paste(clipboard.current);}
    };window.addEventListener('keydown',handler);return()=>window.removeEventListener('keydown',handler);
  },[decisions,schemaOpen,recovery,undo,redo,copySelection,paste,rf,fitPadding,readOnly,openCanvasDialog,args.shared_template,nodes.length]);
  const layout=()=>{
    pushHistory();
    fitPending.current = true;
    setNodes(arrangeNodes(state.current.nodes,state.current.edges));
  };
  const toggleFullscreen=async()=>{
    const element=shellRef.current;
    if(!element)return;
    try{
      if((document.fullscreenElement||document.webkitFullscreenElement)===element){
        const exit=document.exitFullscreen||document.webkitExitFullscreen;
        if(exit)await exit.call(document);
      }else{
        if(element.requestFullscreen)await element.requestFullscreen({navigationUI:'hide'});
        else if(element.webkitRequestFullscreen)element.webkitRequestFullscreen();
        else setNotice('Fullscreen is not supported by this browser.');
      }
    }catch{
      setNotice('Fullscreen could not be opened. Check that the browser allows fullscreen for this page.');
    }
  };
  // Keep the node library visible while fullscreen. Node forms are rendered by
  // Streamlit outside this iframe, so clicking a node first exits fullscreen.
  const canvasOnly=focus&&!fullscreen;
  const openBranch = (nodeId, port, upstream=false) => {
    if(!previousView.current)previousView.current=rf.getViewport();
    setStartWithInput(false);
    setBranch({nodeId, port, upstream});
    setPalette(true);
    setFocus(false);
    setSelection(nodeId);
    setPanel('');
    setHelpOpen(false);
  };
  const source = nodes.find(node => node.id === branch?.nodeId);
  let branchData = null;
  if(source && branch.upstream){
    const input=portsFor(catalog[source.data.kind],'inputs').find(port=>port.id===branch.port);
    if(input){
      const inlets=compatibleSources(catalog,matrix.wires,source.data.kind,input);
      branchData={...branch,node:source,inlets,input};
    }
  }else if(source && portsFor(catalog[source.data.kind], 'outputs').some(port => port.id === branch.port)){
    const inlets=compatibleInlets(catalog,matrix.wires,source.data.kind,branch.port,
      emittedTypes(source,branch.port,edges,nodes));
    const blocked={};
    const incoming=edges.filter(e=>e.target===source.id);
    for(const kind of Object.keys(inlets)){
      if(!acceptsTarget(source,kind,matrix))blocked[kind]=catalog[kind].label+' needs a structure, but the selected target is a sequence.';
      else if(source.data.kind==='cofold_input')blocked[kind]=taskProblem(source.data.params,catalog[kind],incoming);
      if(blocked[kind])delete inlets[kind];
    }
    const existing=nodes.flatMap(target => (inlets[target.data.kind] || []).flatMap(port => {
      const wire={source:source.id,sourceHandle:branch.port,target:target.id,targetHandle:port.id};
      return compatible(wire) ? [{wire,label:target.data.label,kind:target.data.kind,port:port.label}] : [];
    }));
    const context={nodes,edges,catalog,matrix,emittedTypes};
    const companions={};
    for(const [kind,ports] of Object.entries(inlets)){
      if(ports.length===1)companions[kind]=companionInputs(context,catalog[kind],ports[0]);
    }
    branchData={...branch,node:source,inlets,existing,blocked,companions};
  }
  const usedStages = new Set(nodes.filter(node=>catalog[node.data.kind].screening_stage).map(node=>node.data.kind));
  const inspected=panel==='connections' && !canvasOnly && nodes.find(node=>node.id===selection);
  const traced = hoverWire && edges.find(edge=>edge.id===hoverWire);
  const context=traced ? {neighbors:new Set([traced.source,traced.target]),wires:new Set([traced.id])}
    : inspected ? stepContext(inspected.id,edges) : null;
  const labels=stepLabels(nodes);
  const kindById = new Map(nodes.map(node => [node.id, node.data.kind]));
  const endpoints = edge => {
    const port = portsFor(catalog[kindById.get(edge.target)], 'inputs')
      .find(port=>port.id===(edge.targetHandle||'in'));
    return labels.get(edge.source)+' → '+labels.get(edge.target)+(port?' · '+port.label:'');
  };
  const displayEdges=edges.map(edge => {
    const linked=context?.wires.has(edge.id);
    const style=edge.loop_back ? {stroke:'#ab641f',strokeWidth:2.5,strokeDasharray:'6 4'} : {strokeWidth:1.75};
    if(linked)Object.assign(style,{stroke:'var(--studio-accent)',strokeWidth:3.5});
    else if(context&&!edge.selected)style.opacity=.27;
    const removeLabel='Remove connection from '+labels.get(edge.source)+' to '+labels.get(edge.target);
    return {...edge,style,zIndex:linked?1:0,data:{removeLabel, trace:setHoverWire, traced:traced?.id===edge.id},
      ...(edge.loop_back?{label:'Next round'}:{})};
  });
  const inputCounts = Object.create(null), outputCounts = Object.create(null);
  for (const edge of edges) {
    const input = inputCounts[edge.target] ||= {};
    const output = outputCounts[edge.source] ||= {};
    const targetPort = edge.targetHandle || 'in', sourcePort = edge.sourceHandle || 'out';
    input[targetPort] = (input[targetPort] || 0) + 1;
    output[sourcePort] = (output[sourcePort] || 0) + 1;
  }
  const parentsById = new Map();
  for (const edge of edges) {
    if (!parentsById.has(edge.target)) parentsById.set(edge.target, []);
    parentsById.get(edge.target).push(kindById.get(edge.source));
  }
  const displayNodes=nodes.map(n=>{
    const incomingKinds=parentsById.get(n.id) || [];
    const hasSurfaceAnalysis=incomingKinds.includes('surface_analysis');
    const hasOtherResults=incomingKinds.some(kind=>kind&&kind!=='surface_analysis');
    const hasMDAnalysis=incomingKinds.includes('md_analysis');
    const mdStep=['md_source','md_analysis'].includes(n.data.kind)||(n.data.kind==='results'&&hasMDAnalysis);
    const mdCount=n.data.params?.md_selections?.length || (n.data.params?.option_id ? 1 : 0);
    const summary=n.data.kind==='md_source'
      ? mdCount>1?`${mdCount} recorded trajectories · read-only`:mdCount?'One recorded segment · read-only':'Choose recorded MD trajectories'
      : n.data.kind==='md_analysis'?'RMSD · RMSF · Rg · contacts'
      : n.data.kind==='results'&&hasMDAnalysis?'MD plots · tables · source provenance'
      : n.data.kind==='results'&&hasSurfaceAnalysis
      ? hasOtherResults?'Candidates + surface evidence':'Residue consensus · surface view'
      : undefined;
    return {...n,data:{...n.data,status:args.execution?.[n.id]?.status,
      readiness:args.readiness?.[n.id],
      dimmed:context && !context.neighbors.has(n.id),
      configure:readOnly?undefined:()=>openSettings(n.id),
      count:mdStep?undefined:args.execution?.[n.id]?.candidate_count,
      summary:summary || args.round_outline?.screen?.step_details[n.id],
      facts:args.step_facts?.[n.id],
      displayLabel:labels.get(n.id),
      batching:args.step_batches?.[n.id],
      inputCounts:inputCounts[n.id],outputCounts:outputCounts[n.id],
      onBranch:readOnly?undefined:port=>openBranch(n.id,port)}};
  });
  const projection=projectGroups(displayNodes,displayEdges,edges,groups,catalog);
  const tracks = wireTracks(projection.nodes, projection.edges);
  const wireObstacles = projection.nodes.filter(node => node.type !== 'frame').map(node => {
    const {x, y} = node.position;
    const {width, height} = nodeSize(node);
    const margin = 12;
    return {id: node.id, left: x - margin, right: x + width + margin, top: y - margin, bottom: y + height + margin};
  });
  groupEndpoints.current=projection.endpoints;
  const focusedNode=displayNodes.find(node=>node.id===selection);
  const missing=missingInputs(nodes,edges,catalog);
  const pending=pendingSteps(nodes,missing,args.readiness||{});
  const generalIssues=nodes.length ? args.general_issues || [] : [];
  const issueCount=generalIssues.length + nodes.reduce((n,node)=>n+(args.readiness?.[node.id]?.issues?.length||0),0);
  const next=nodes.find(node=>args.readiness?.[node.id]?.status==='Choose next step' &&
    !edges.some(edge=>edge.source===node.id));
  const port=next && portsFor(catalog[next.data.kind],'outputs')[0];
  const guide=compact && !readOnly && !args.shared_template &&
    guidedHint(nodes,missing,pending,generalIssues,args.review_ready,
      port && {id:next.id,label:next.data.label,port:port.id});
  const previousView=useRef(null);
  const locating=useRef(null);
  const locate=(id,created)=>{
    if(id && !previousView.current)previousView.current=rf.getViewport();
    locating.current=id;
    setSelection(id);
    setNodes(prev=>prev.map(node=>({...node,selected:node.id===id})));
    const group=groups.find(group=>group.collapsed&&group.members.includes(id));
    const target=created?.length>1 ? frameBounds(created) :
      projection.nodes.find(node=>node.id===(group?.id||id));
    if(target)requestAnimationFrame(()=>{
      const region=shellRef.current?.querySelector('.flow-region')?.getBoundingClientRect();
      if(!region)return;
      const panelBox=shellRef.current.querySelector('.connection-panel')?.getBoundingClientRect();
      const available=Math.min(region.right,panelBox?.left??Infinity)-region.left;
      const {width,height}=nodeSize(target);
      const zoom=Math.min(1,available>170?(available-24)/width:1,(region.height-24)/height);
      rf.setViewport({x:(available>170?available:region.width)/2-(target.position.x+width/2)*zoom,
        y:region.height/2-(target.position.y+height/2)*zoom,zoom},{duration:180});
    });
  };
  useEffect(()=>{
    if(!initialized || !focusAdded.current)return;
    const {id,created}=focusAdded.current;
    focusAdded.current=null;
    if(selection===id && panel==='connections'){
      // Frame the entire edit in the area left beside the inspector.
      locate(id,created);
      // The old viewport may not include the new branch.
      previousView.current='fit';
    }
  },[initialized,selection,panel]);
  // A docked picker reduces the width of the canvas. Keep the whole overview
  // visible, and keep a closer view centered on the output being extended.
  useEffect(()=>{
    if(!palette || !branch?.nodeId || !initialized)return;
    const frame=requestAnimationFrame(()=>{
      if(rf.getZoom()<.54){
        rf.fitView({padding:fitPadding,maxZoom:1,duration:160});
      }else{
        const node=rf.getNode(branch.nodeId);
        if(!node || node.hidden)return;
        const {width,height}=nodeSize(node);
        rf.setCenter(node.position.x+width/2,node.position.y+height/2,{zoom:rf.getZoom(),duration:160});
      }
    });
    return ()=>cancelAnimationFrame(frame);
  },[palette,branch?.nodeId,initialized,rf,fitPadding]);
  const lastLocation=useRef(null);
  useEffect(()=>{
    const request=args.locate_step;
    if(!request || request.id===lastLocation.current || (!initialized && nodes.length))return;
    lastLocation.current=request.id;
    setFocus(false);
    setPalette(false);
    setPanel('connections');
    locate(request.node_id);
  },[args.locate_step,initialized]);
  const disconnect=id=>{
    if(readOnly)return;
    setHoverWire(null);
    pushHistory();
    const edge = edges.find(edge=>edge.id===id);
    setEdges(prev=>prev.filter(edge=>edge.id!==id));
    setNotice({message:edge ? 'Disconnected ' + endpoints(edge) : 'Connection removed.',undo:true});
  };
  // The step list needs the entire graph, while a selected step only needs
  // to stay visible. Restore the original viewport when leaving the panel.
  useEffect(()=>{
    if(panel!=='connections'||canvasOnly){
      if(previousView.current && branch)return;
      if(previousView.current==='fit')rf.fitView({padding:fitPadding,maxZoom:1,duration:180});
      else if(previousView.current)rf.setViewport(previousView.current,{duration:180});
      previousView.current=null;
      locating.current=null;
      return;
    }
    if(!selection){
      if(!initialized)return;
      previousView.current ||= rf.getViewport();
      const frame=requestAnimationFrame(()=>rf.fitView({padding:fitPadding,maxZoom:1,duration:180}));
      return ()=>cancelAnimationFrame(frame);
    }
    if(locating.current===selection){
      locating.current=null;
      return;
    }
    const frame=requestAnimationFrame(()=>{
      const region=shellRef.current?.querySelector('.flow-region');
      const element=region?.querySelector('.react-flow__node[data-id="'+CSS.escape(selection)+'"]');
      if(!element)return;
      const bounds=region.getBoundingClientRect(), box=element.getBoundingClientRect();
      const panelBox=shellRef.current.querySelector('.connection-panel')?.getBoundingClientRect();
      const width=Math.min(bounds.right,panelBox?.left??Infinity)-bounds.left;
      if(width<90||!box.width||!box.height)return;
      if(box.left>=bounds.left&&box.right<=bounds.left+width&&box.top>=bounds.top&&box.bottom<=bounds.bottom)return;
      const point=rf.screenToFlowPosition({x:box.x+box.width/2,y:box.y+box.height/2});
      const zoom=rf.getZoom()*Math.min(1,(width-24)/box.width,(bounds.height-24)/box.height);
      rf.setViewport({x:width/2-point.x*zoom,y:bounds.height/2-point.y*zoom,zoom},{duration:180});
    });
    return()=>cancelAnimationFrame(frame);
  },[panel,selection,canvasOnly,rf,branch,initialized,fitPadding]);
  const fitLinks=()=>{
    const visibleId=groups.find(group=>group.collapsed&&group.members.includes(selection))?.id||selection;
    const neighborhood=stepContext(visibleId,projection.edges);
    const linked=projection.nodes.filter(node=>neighborhood.neighbors.has(node.id));
    if(!linked.length)return;
    previousView.current ||= rf.getViewport();
    rf.fitView({nodes:linked,padding:fitPadding,maxZoom:1,duration:180});
  };
  const openSettings=id=>openCanvasDialog({type:'edit_node',node_id:id});
  // React Flow may replace the selection on pointer down before a modified
  // click reaches this iframe. Toggle against the set from before that change.
  const beforeClick=useRef(new Set());
  const rememberSelection=()=>{
    beforeClick.current=new Set(state.current.nodes.filter(node=>node.selected).map(node=>node.id));
  };
  // Opening the inspector moves the card, especially in overview. Give a
  // second click the same target before changing the viewport or panel.
  const inspectTimer=useRef(null);
  const cancelInspect=useCallback(()=>clearTimeout(inspectTimer.current),[]);
  useEffect(()=>{
    document.addEventListener('pointerdown',cancelInspect,true);
    document.addEventListener('keydown',cancelInspect,true);
    return ()=>{
      cancelInspect();
      document.removeEventListener('pointerdown',cancelInspect,true);
      document.removeEventListener('keydown',cancelInspect,true);
    };
  },[cancelInspect,args.reset_token]);
  const clickNode=(event,node)=>{
    if(event.target.closest('.react-flow__handle,button'))return;
    setHelpOpen(false);
    if(node.type==='frame'||node.type==='collapsedGroup'){
      setSelection(node.id);setPanel('group');return;
    }
    const id=node.id;
    if(event.shiftKey||event.ctrlKey||event.metaKey){
      const selected=beforeClick.current;
      setNodes(current=>current.map(item=>({...item,selected:item.id===id?!selected.has(id):selected.has(item.id)})));
      setSelection(null);
      showPanel('');
      return;
    }
    const inspect=()=>{
      setSelection(id);
      showPanel('connections');
      if(rf.getZoom()<.54)locate(id);
    };
    if(readOnly || !event.detail)inspect();
    else if(event.detail===1)inspectTimer.current=setTimeout(inspect,400);
  };
  const showPanel=next=>{
    setPanel(next);
    setFocus(false);
    setPalette(false);
    setBranch(null);
    setHelpOpen(false);
  };
  const showTools=()=>{
    const close=palette&&!branch&&!canvasOnly;
    showPanel('');
    setStartWithInput(false);
    setPalette(!close);
  };
  const saveLabel=args.shared_template?'Shared template':args.save_warning?'Unsaved changes':
    !args.autosave?'Unsaved pipeline':saveState || (args.draft_saved?'Saved':'Not saved yet');
  const decisionKinds=visibleDecisions(args.tool_preset);
  const showDecisions=!compact && args.routing && (args.routing.flow.nodes.length > 0 || decisionKinds.includes('report'));
  if(decisions && showDecisions)return <ReactFlowProvider>
    <OutcomeCanvas key={args.graph.id} args={args} steps={nodes} selected={selection}
      send={decision=>post('streamlit:setComponentValue',{value:{decision}})}
      back={()=>{setDecisions(false);fitPending.current=true;}}/>
  </ReactFlowProvider>;
  return <div ref={shellRef} className={`editor-shell ${focus?'focus-mode':''} ${fullscreen?'fullscreen-mode':''}`}>
    <header className="editor-toolbar builder-toolbar">
      <div className="editor-heading">
        <div className="toolbar-title">
          <button className="library-back" aria-label="Pipeline library" title="Back to pipeline library" onClick={()=>emit('library')}>
            <Icon name="back"/><span>Pipelines</span>
          </button>
          <input className="pipeline-name-input" aria-label={args.shared_template?'Template name':'Pipeline name'} value={pipelineName} readOnly={readOnly}
            onChange={event=>{
              if(!editingName.current)pushHistory();
              editingName.current=true;
              setPipelineName(event.target.value);
            }}
            onBlur={()=>{editingName.current=false;setPipelineName(name=>name.trim()||'Untitled pipeline');}} title={args.shared_template?'Template name':'Pipeline name'}/>
          <span role="status" className={'draft-chip'+(args.save_warning||saveState==='Save unconfirmed'?' save-warning':'')}>
            {saveLabel==='Saved' && <Icon name="check"/>}{saveLabel}
          </span>
        </div>
        <div className="toolbar-actions primary-actions">
          {!readOnly && <>
            <div className="history-buttons">
              <button aria-label="Undo canvas edit" title="Undo canvas edit (Ctrl+Z)" disabled={!history.current.past.length} onClick={undo}><Icon name="undo"/></button>
              <button aria-label="Redo canvas edit" title="Redo canvas edit (Ctrl+Shift+Z)" disabled={!history.current.future.length} onClick={redo}><Icon name="redo"/></button>
            </div>
            <button className="add-step" aria-pressed={palette&&!canvasOnly&&!branch} onClick={showTools}>
              <Icon name="plus"/>Add step
            </button>
          </>}
          <button aria-pressed={panel==='connections'&&!canvasOnly} onClick={()=>{
            showPanel(panel==='connections'&&!selection&&!canvasOnly?'':'connections');
            setSelection(null);
          }} title="Find steps and inspect connections (Ctrl+F)">
            <Icon name="steps"/>Steps{issueCount>0&&<span className="port-count">{issueCount} {issueCount===1?'issue':'issues'}</span>}
          </button>
          {!args.shared_template && !readOnly && <>
            <button aria-label={compact?'View run settings':'Pipeline settings'} title={compact?'View run settings':'Pipeline settings · batching and resources'}
              onClick={()=>openCanvasDialog('resources')}><Icon name="settings"/><span className="settings-title">{compact?'Run settings':'Settings'}</span></button>
            {(args.save_warning || saveState==='Save unconfirmed') && <button onClick={()=>openCanvasDialog('save')}>Retry save</button>}
          </>}
          <MoreActions>
            {!args.shared_template && <section>
              <strong>Pipeline</strong>
              <button onClick={()=>openCanvasDialog('save')}>Save <kbd>Ctrl S</kbd></button>
              <button onClick={()=>openCanvasDialog('save_as')}>Save as…</button>
              {!readOnly && <button disabled={!nodes.length} onClick={()=>openCanvasDialog('save_template')}>Save as template…</button>}
              <button onClick={()=>openCanvasDialog('versions')}>Versions</button>
              <button onClick={()=>openCanvasDialog('runs')}>Runs</button>
            </section>}
            <section>
              <strong>Canvas</strong>
              {!readOnly && <>
                <button onClick={layout} disabled={!nodes.length}>Arrange steps</button>
                <button disabled={selectionMembers.length<2} onClick={groupSelection} title="Shift-select at least two steps">Group selected steps</button>
              </>}
              <button onClick={()=>rf.fitView({padding:fitPadding,maxZoom:1,duration:200})}>Fit to screen <kbd>F</kbd></button>
              <button aria-pressed={showMap} onClick={()=>setShowMap(!showMap)}>{showMap?'Hide map':'Show map'}</button>
              <button onClick={()=>{setFocus(!focus);fitPending.current=true;}}>{focus?'Exit focus':'Focus canvas'}</button>
              <button onClick={toggleFullscreen}>{fullscreen?'Exit fullscreen':'Fullscreen'}</button>
            </section>
            {!compact && <section>
              <strong>Advanced</strong>
              {!args.shared_template && !readOnly && <button onClick={()=>openCanvasDialog('campaign')}>Campaign</button>}
              {args.round_outline?.screen && <button onClick={()=>showPanel('round')}>Screening round</button>}
              {!args.shared_template && showDecisions && <button disabled={!nodes.length || args.save_warning} onClick={()=>setDecisions(true)}>
                Decisions{args.routing.flow.nodes.length ? ' · '+args.routing.flow.nodes.length : ''}
              </button>}
              <button aria-haspopup="dialog" onClick={()=>{setSchemaError('');setSchemaOpen(true);}}>View schema</button>
              <button onClick={()=>downloadGraph(JSON.stringify(snapshot(),null,2))}>Export graph</button>
            </section>}
            <button onClick={()=>{showPanel('');setHelpOpen(true);setSelection(null);}}>Help and shortcuts</button>
          </MoreActions>
          {args.shared_template ? <>
            <button className={readOnly?'run-button':undefined} disabled={!nodes.length} onClick={()=>openCanvasDialog('use_template')}>Use template</button>
            {!readOnly&&<button className="run-button" disabled={!nodes.length} onClick={()=>emit('save')}>Save template</button>}
          </> : <button className="run-button" disabled={readOnly||!nodes.length} title={!nodes.length?'Add a step before running':'Review inputs and run the pipeline'}
              onClick={()=>openCanvasDialog('run')}><Icon name="play"/>Run</button>}
        </div>
      </div>
      {guide && !canvasOnly && <div className="canvas-guide">
        <strong>Next</strong>
        <span title={guide.text}>{guide.text}</span>
        <button onClick={()=>{
          if(guide.action==='review')openCanvasDialog('run');
          else if(guide.action==='append')openBranch(guide.id,guide.port);
          else if(guide.action==='configure')openSettings(guide.id);
          else {showPanel('connections');locate(guide.id || null);}
        }}>{guide.label}</button>
      </div>}
      {startingPoint && <div className="template-starting-points">
        <label>Starting point
          <select value={startingPoint.routes[0].id}
            onChange={event=>emit({type:'template_route',template_id:event.target.value})}>
            {startingPoints.map(point=><option key={point.routes[0].id} value={point.routes[0].id}>{point.label}</option>)}
          </select>
        </label>
        {startingPoint.routes.length>1 && <label>Target workflow
          <select value={args.template_id} onChange={event=>emit({type:'template_route',template_id:event.target.value})}>
            {startingPoint.routes.map(route=><option key={route.id} value={route.id}>{route.label}</option>)}
          </select>
        </label>}
      </div>}
    </header>
    <div className="workspace">
      {!readOnly && palette && !canvasOnly && <ToolPalette key={JSON.stringify([branchData?.nodeId,branchData?.port,branchData?.upstream,args.tool_preset?.id,args.tool_preset?.level,args.tool_preset?.nodes,Object.values(catalog).map(s=>s.category)])}
        preset={args.tool_preset}
        onSteps={addSteps} onToolDrag={step=>{draggedTool.current=step;}}
        context={{nodes,edges,catalog,matrix,emittedTypes,preset:args.tool_preset}} catalog={catalog} startWithInput={startWithInput} branch={branchData} usedStages={usedStages}
        onConnect={wire=>{if(onConnect(wire)){showPanel('connections');locate(wire.target);}}}
        onBranchPort={port=>setBranch({...branch,port})}
        onClearBranch={()=>setBranch(null)} onClose={()=>showPanel(branch?'connections':'')}
        onDesignBinder={args.binder_picker ? id=>openCanvasDialog({type:'binder_picker',node_id:id}) : undefined}
        onAdd={(kind,handle,otherWires) => {
          if(!branchData){
            const parent=nodes.find(node=>node.id===otherWires[0]?.source);
            return addNode(kind,parent && nextStepPosition(parent,nodes),otherWires);
          }
          const {node,port,upstream}=branchData;
          const wire=upstream ? {target:node.id,targetHandle:port,sourceHandle:handle}
            : {source:node.id,sourceHandle:port,targetHandle:handle};
          addNode(kind,nextStepPosition(node,nodes,upstream),[wire,...otherWires]);
        }}/>}
      <main className="flow-region" onPointerDownCapture={rememberSelection} onDragOver={readOnly?undefined:e=>{e.preventDefault();e.dataTransfer.dropEffect='move';}}
        onDrop={readOnly?undefined:e=>{
          e.preventDefault();
          const kind=e.dataTransfer.getData('application/studio-node');
          const dragged=draggedTool.current;
          if(dragged && dragged.kind===kind)addNode(kind,rf.screenToFlowPosition({x:e.clientX,y:e.clientY}),dragged.wires);
          draggedTool.current=null;
        }}>
        <ReactFlow nodes={readOnly?projection.nodes.map(node=>({...node,draggable:false})):projection.nodes}
          edges={projection.edges.map(edge => ({...edge, data: {...edge.data, boxes: wireObstacles,
            track:tracks.get(edge.id), disconnect: readOnly ? undefined : disconnect}}))}
          onEdgeMouseEnter={(_,edge)=>setHoverWire(edge.id)} onEdgeMouseLeave={()=>setHoverWire(null)}
          nodeTypes={nodeTypes} edgeTypes={edgeTypes} nodesConnectable={manualWiring}
          onNodesChange={changeCanvasNodes}
          onBeforeDelete={async ({nodes:removed,edges:wires})=>{
            if(readOnly)return false;
            if(removed.length||wires.length){
              pushHistory();
              setNotice({message:removed.length?'Selection removed.':'Connection removed.',undo:true});
            }
            return true;
          }}
          onEdgesChange={changes=>setEdges(prev=>applyEdgeChanges(changes,prev))}
          onNodeDragStart={()=>{dragSnapshot.current=snapshot();}} onNodeDragStop={()=>{if(dragSnapshot.current){pushHistory(dragSnapshot.current);dragSnapshot.current=null;}}}
          onConnect={manualWiring?onConnect:undefined} isValidConnection={compatible} onConnectEnd={manualWiring?explainDrop:undefined}
          onNodeClick={clickNode}
          onNodeDoubleClick={(event,node)=>{
            cancelInspect();
            if(!readOnly && node.type==='studio' && !event.target.closest('.react-flow__handle,button'))openSettings(node.id);
          }}
          onPaneClick={()=>{setSelection(null);if(panel==='group'||panel==='connections')setPanel('');}}
          onMoveEnd={(_,v)=>{viewport.current=v;}} minZoom={.18} maxZoom={2} defaultViewport={initial.viewport} snapToGrid snapGrid={[12,12]} selectionKeyCode="Shift" multiSelectionKeyCode="Shift" panOnDrag={[0,1,2]} deleteKeyCode={readOnly?null:['Backspace','Delete']} connectionRadius={28}
          connectionLineType={ConnectionLineType.Step}
          defaultEdgeOptions={{type:'wire',style:{stroke:'#8ca99b',strokeWidth:2.2},interactionWidth:22}}>
          <Background gap={24} size={1.2} color="var(--studio-border)"/><Controls showInteractive={false} fitViewOptions={{padding:fitPadding,maxZoom:1}}/>{showMap&&<MiniMap style={{pointerEvents:'none'}} nodeColor={n=>catalog[n.data.kind]?.color||'#799687'} maskColor="color-mix(in srgb, var(--studio-surface) 72%, transparent)"/>}
        </ReactFlow>
        {!nodes.length&&!palette&&!panel&&!readOnly&&<div className="canvas-empty"><h2>Start your pipeline</h2>
          <p>Choose an input, then use + on its output to add a compatible step.</p>
          <button onClick={()=>{setStartWithInput(true);setPalette(true);}}>Choose input</button>
          {args.guided_setup&&<button onClick={()=>openCanvasDialog('guided_setup')}>Guided setup</button>}
        </div>}
        {notice&&<div className="canvas-notice" role="status">
          {notice.message || notice}
          {notice.undo && <button type="button" onClick={undo}>Undo</button>}
        </div>}
      </main>
      {!canvasOnly&&panel==='connections'&&<ConnectionPanel key={focusedNode?.id||'empty'}
        node={focusedNode} nodes={displayNodes} edges={edges} pending={pending} generalIssues={generalIssues} locate={locate}
        editBatches={compact||readOnly||args.shared_template?undefined:()=>openCanvasDialog('resources')} readiness={args.readiness || {}}
        connect={readOnly?undefined:changeConnection} compatible={(wire,id)=>!problem(wire,id)}
        disconnect={readOnly?undefined:disconnect} catalog={catalog} matrix={matrix} preset={args.tool_preset}
        decisions={showDecisions && !args.save_warning ? {
          canBranch:decisionKinds.includes('if'),
          existing:args.routing.flow.nodes.length>0,open:()=>setDecisions(true)} : null}
        close={()=>setPanel('')} configure={readOnly?undefined:openSettings}
        branch={readOnly?undefined:(port,upstream)=>openBranch(focusedNode.id,port,upstream)}/>}
      {!canvasOnly&&panel==='round'&&<RoundOutline program={args.round_outline}
        configure={readOnly?id=>{setSelection(id);setPanel('connections');}:openSettings} close={()=>setPanel('')}/>}
      {!canvasOnly&&panel==='group'&&selectedGroup&&<aside className="node-inspector group-panel" aria-label="Group settings">
        <div className="panel-heading"><span>{readOnly?selectedGroup.name:'Group settings'}</span><button aria-label="Close group settings" onClick={()=>setPanel('')}>×</button></div>
        {!readOnly&&<label>Group name<input key={selectedGroup.id+selectedGroup.name} defaultValue={selectedGroup.name} maxLength={80}
          onKeyDown={event=>{if(event.key==='Enter')event.currentTarget.blur();}}
          onBlur={event=>{const name=event.target.value.trim()||'Group';if(name!==selectedGroup.name)updateGroup(selectedGroup.id,{name});}}/></label>}
        <button onClick={()=>{
          const collapsed=!selectedGroup.collapsed;
          if(readOnly)setGroups(items=>items.map(item=>item.id===selectedGroup.id?{...item,collapsed}:item));
          else updateGroup(selectedGroup.id,{collapsed});
        }}>{selectedGroup.collapsed?'Open group':'Collapse group'}</button>
        {!readOnly&&<>
          <button onClick={()=>duplicateGroup(selectedGroup)}>Duplicate group</button>
          <button onClick={()=>removeGroup(selectedGroup.id)}>Ungroup steps</button>
        </>}
      </aside>}
      {!canvasOnly&&helpOpen&&readOnly&&<aside className="node-inspector help-panel" aria-label="Template help">
        <div className="panel-heading"><span>Template canvas</span><button onClick={()=>setHelpOpen(false)} title="Close help">×</button></div>
        <p>Select a step to view its settings and connections. Pan by dragging the background and zoom by scrolling.</p>
      </aside>}
      {!canvasOnly&&helpOpen&&!readOnly&&<aside className="node-inspector help-panel" aria-label="Help and shortcuts">
        <div className="panel-heading"><span>Help and shortcuts</span>
          <button onClick={()=>setHelpOpen(false)} aria-label="Close help">×</button>
        </div>
        <div className="inspector-welcome">
          <h2>Build a pipeline</h2>
          <p>Use <strong>Add step</strong> to find a tool. Choose <strong>Inputs</strong> to start with data.</p>
          <p>Click a card to trace its wires. Click the × on a wire to disconnect it. Use Undo to restore it.</p>
          <p>Choose <strong>Add new source</strong> for an open input or
            <strong> Add next step</strong> for an output.{manualWiring && ' You can also drag between sockets.'}</p>
          <p>Use an output’s <strong>+</strong> to choose an activity. Choose <strong>Compare</strong> where available
            to connect several methods to shared inputs and one Results step.</p>
          <p>Double-click or use the pencil to configure a step. Open <strong>Steps</strong> to find missing inputs.</p>
          {compact && <p>Use <strong>Next</strong> to find the next missing input. Switch to Full for manual wiring and batch editing.</p>}
          {!args.shared_template && <p>{!compact && <>Open <strong>Settings</strong> to edit batching. </>}<strong>Run</strong> opens
            a review before submission. The number of results can differ from the requested count.</p>}
          <dl>
            <dt>Pan</dt><dd>Drag the background</dd>
            <dt>Zoom</dt><dd>Scroll</dd>
            <dt>Fit canvas</dt><dd>F</dd>
            <dt>Find a step</dt><dd>Ctrl + F</dd>
            <dt>Select several</dt><dd>Shift + click or drag</dd>
            <dt>Duplicate</dt><dd>Ctrl + D</dd>
            <dt>Remove wire</dt><dd>Select it, then use ×</dd>
            <dt>Undo / redo</dt><dd>Ctrl + Z / Ctrl + Shift + Z</dd>
            <dt>Save</dt><dd>Ctrl + S</dd>
          </dl>
        </div>
      </aside>}
    </div>
    <footer className="canvas-footer">
      <span>{nodes.length} {nodes.length===1?'step':'steps'} · {edges.length} {edges.length===1?'connection':'connections'}</span>
      {traced ? <span className="trace-label" title={endpoints(traced)}>{endpoints(traced)}</span>
        : !readOnly && selectionMembers.length>1
        ? <button className="footer-action" onClick={groupSelection}>Group {selectionMembers.length} selected steps</button>
        : !readOnly && initialized && !inspected && !palette && cardsOverlap(projection.nodes)
        ? <button className="footer-action" onClick={layout}
            title="Arrange all steps by their connections. Undo restores the previous layout.">
            Cards overlap · Arrange steps
          </button>
        : inspected&&context.wires.size ? <button className="footer-action" onClick={fitLinks}>Fit connected steps</button>
        : <span>{args.shared_template?'Use template creates a separate pipeline.':inspected?'No connections yet.':
          nodes.length?'Click to inspect · Double-click to configure · F to fit':''}</span>}
      {focus&&<button onClick={()=>setFocus(false)}>Exit focus</button>}
    </footer>
    {recovery && <RecoveryDialog draft={recovery} choose={chooseRecovery}/>}
    {!compact && schemaOpen && <SchemaDialog json={JSON.stringify(snapshot(),null,2)} close={()=>setSchemaOpen(false)}
      apply={readOnly ? undefined : applySchema} pending={Boolean(schemaRequest)} error={schemaError} clearError={()=>setSchemaError('')}/>}
  </div>;
}

const root=createRoot(document.getElementById('root'));
window.addEventListener('message', event => {
  if (event.source !== window.parent || event.data?.type !== 'streamlit:render') return;
  applyStudioTheme(event.data.theme);
  const {args} = event.data;
  root.render(<ReactFlowProvider>{args.monitor
    ? <RunMonitor monitor={args.monitor} post={post}/>
    : <Editor args={args}/>}</ReactFlowProvider>);
});
post('streamlit:componentReady',{apiVersion:1});post('streamlit:setFrameHeight',{height:760});
