import React, {useEffect, useMemo, useRef, useState} from 'react';
import {Background, Controls, Handle, Position, ReactFlow, useReactFlow} from '@xyflow/react';
import {uid} from './canvasTools.js';
import {block, connectRoute, outputs, splitReport, starter, visibleDecisions} from './outcomeFlow.js';

const titles = {all:'Step outcomes',step:'Step outcomes',if:'If / Else',while:'While',report:'Report'};
const labels = {then:'Then',else:'Else',matched:'Matched',remaining:'Remaining',out:'Outcomes'};
const colors = {then:'#19865c',else:'#b96223',matched:'#19865c',remaining:'#b96223',out:'#587992'};

function OutcomeNode({data}) {
  const {node,steps,tests,edit,remove,split,allowed} = data;
  const {kind} = node;
  const source = kind==='all'||kind==='step';
  return <section className={'outcome-node outcome-'+kind}>
    {!source && <Handle type="target" position={Position.Left} id="in"/>}
    <header><strong>{titles[kind]}</strong>
      {!source && <button className="nodrag" aria-label={'Remove '+titles[kind]} onClick={remove}>×</button>}
    </header>
    {source && <select className="nodrag" aria-label="Read outcome from" value={node.step || ''}
      onChange={event => {
        const {step, ...rest} = node;
        edit(event.target.value ? {...rest,kind:'step',step:event.target.value} : {...rest,kind:'all'});
      }}>
      <option value="">All steps ({steps.length})</option>
      {node.step && !steps.some(step=>step.id===node.step) && <option value={node.step}>Missing step · choose again</option>}
      {steps.map(step=><option key={step.id} value={step.id}>{step.data.label} · {step.id.slice(-6)}</option>)}
    </select>}
    {node.test && <select className="nodrag" aria-label="Outcome condition" value={node.test}
      onChange={event=>edit({...node,test:event.target.value})}>
      {Object.entries(tests).map(([id,label])=><option key={id} value={id}>{label}</option>)}
    </select>}
    {kind==='while' && <>
      <label>Limit <input className="nodrag" type="number" min={1} max={100} value={node.limit}
        onChange={event=>edit({...node,limit:event.target.value==='' ? '' : Number(event.target.value)})}/></label>
      <small>Take steps in order until the first mismatch or the limit.</small>
    </>}
    {kind==='report' && <>
      <input className="nodrag" aria-label="Report name" value={node.label} maxLength={60}
        onChange={event=>edit({...node,label:event.target.value})}/>
      <div className="outcome-split nodrag">
        {allowed.includes('if') && <button onClick={()=>split('if')}>+ If / Else</button>}
        {allowed.includes('while') && <button onClick={()=>split('while')}>+ While</button>}
      </div>
    </>}
    {outputs[kind].map(port=><div key={port} className="outcome-port" style={{'--branch':colors[port]}}>
      {labels[port]}<Handle type="source" position={Position.Right} id={port}/>
    </div>)}
  </section>;
}
const routeTypes = {outcome: OutcomeNode};
const edgeID = edge => edge.source+'/'+edge.port;

export function OutcomeCanvas({args,steps,selected,back,send}) {
  const {routing,decision_response:response} = args;
  const rf = useReactFlow();
  const allowed = visibleDecisions(args.tool_preset);
  const first = useMemo(()=>routing.flow.nodes.length ? routing.flow :
    starter(0,120,steps.some(node=>node.id===selected) ? selected : '',allowed),[]);
  const [flow,setFlow]=useState(first);
  const [revision,setRevision]=useState(routing.revision);
  const [saved,setSaved]=useState(JSON.stringify(routing.flow));
  const [request,setRequest]=useState(null);
  const [notice,setNotice]=useState('');
  const [preview,setPreview]=useState(null);
  const [history,setHistory]=useState([]);
  const [confirm,setConfirm]=useState('');
  const drag = useRef(null);
  const dirty = saved!==JSON.stringify(flow);
  const fit = () => requestAnimationFrame(()=>rf.fitView({padding:.15,maxZoom:1,duration:160}));
  useEffect(()=>{
    const timer=setTimeout(()=>rf.fitView({padding:.15,maxZoom:1,duration:150}),100);
    return ()=>clearTimeout(timer);
  },[Boolean(preview),rf]);
  useEffect(()=>{
    if(!request)return;
    const timeout=setTimeout(()=>{
      setNotice('No reply. Check your connection before retrying.');setRequest(null);
    },20000);
    return ()=>clearTimeout(timeout);
  },[request]);
  const change = (next,center=false) => {
    if (!next || next.nodes.length>40) {setNotice(next?'Limit of 40 reporting nodes.':'Choose an input without a cycle.');return;}
    setHistory(items=>[...items.slice(-39),flow]);
    setConfirm('');setPreview(null);setNotice('');setFlow(next);
    if(center)fit();
  };
  const submit = (action, data=flow) => {
    const event={id:uid(),pipeline:args.graph.id,revision,action,flow:data};
    setNotice('');setRequest(event);send(event);
  };
  useEffect(()=>{
    if(!request || response?.id!==request.id)return;
    if(response.error)setNotice(response.error);
    else {
      if(request.action==='save') {
        setRevision(response.revision);setSaved(JSON.stringify(request.flow));setConfirm('');
        setNotice(request.flow.nodes.length?'Decision nodes saved.':'Decision nodes removed.');
        if(!request.flow.nodes.length) {back();return;}
      }
      if(JSON.stringify(flow)===JSON.stringify(request.flow))setPreview(response.preview);
    }
    setRequest(null);
  },[response?.id,request]);
  const remove = id=>change({nodes:flow.nodes.filter(n=>n.id!==id),edges:flow.edges.filter(e=>e.source!==id&&e.target!==id)});
  const add=(kind,position)=>{
    if(!allowed.includes(kind))return;
    const {x,y}=position||{x:Math.max(...flow.nodes.map(n=>n.x))+305,y:120};
    change({...flow,nodes:[...flow.nodes,block(kind,x,y)]},!position);
  };
  const nodes=flow.nodes.map(node=>({id:node.id,type:'outcome',position:{x:node.x,y:node.y},
    data:{node,steps,allowed,tests:routing.tests,remove:()=>remove(node.id),
      edit:updated=>change({...flow,nodes:flow.nodes.map(other=>other.id===node.id?updated:other)}),
      split:kind=>allowed.includes(kind)&&change(splitReport(flow,node.id,kind),true)}}));
  const edges=flow.edges.map(edge=>({...edge,id:edgeID(edge),selectable:true,sourceHandle:edge.port,targetHandle:'in',
      style:{stroke:colors[edge.port],strokeWidth:2.5}}));
  return <div className="editor-shell outcome-editor">
    <header className="editor-toolbar">
      <div className="editor-heading">
        <div className="toolbar-title">
          <button onClick={()=>dirty ? setConfirm('back') : back()} disabled={!!request}>← Pipeline</button>
          <strong>Decisions · {args.graph.name}</strong>
        </div>
        <div className="toolbar-actions">
          <button disabled={!history.length} onClick={()=>{
            setFlow(history.at(-1));setHistory(history.slice(0,-1));setPreview(null);setNotice('');setConfirm('');fit();
          }}>Undo</button>
          {revision && <button disabled={!!request} onClick={()=>setConfirm('remove')}>Remove all</button>}
          <button disabled={!!request} onClick={()=>submit('preview')}>Preview</button>
          <button className="run-button" disabled={!dirty||!!request} onClick={()=>submit('save')}>Save decisions</button>
        </div>
      </div>
      <div className="toolbar-actions">
        {allowed.map(kind=><button key={kind} draggable
          onDragStart={event=>event.dataTransfer.setData('application/studio-decision',kind)}
          onClick={()=>add(kind)}>+ {titles[kind]}</button>)}
        <span>{allowed.length > 1 ? 'Drag a node onto the canvas or split a report.' :
          'Change the preset or experience level above the editor to see more choices.'} Double-click a wire to disconnect it.</span>
      </div>
    </header>
    <div className="workspace">
      <main className="flow-region" onDragOver={event=>event.preventDefault()} onDrop={event=>{
        event.preventDefault();
        add(event.dataTransfer.getData('application/studio-decision'),rf.screenToFlowPosition({x:event.clientX,y:event.clientY}));
      }}>
        <ReactFlow nodes={nodes} edges={edges} nodeTypes={routeTypes} nodesDraggable
          fitView fitViewOptions={{padding:.15,maxZoom:1}} minZoom={.12} maxZoom={1.5}
          deleteKeyCode={null} elementsSelectable={false}
          onNodesChange={changes=>{
            const moves=new Map(changes.filter(item=>item.type==='position'&&item.position).map(item=>[item.id,item.position]));
            if(moves.size)setFlow(before=>({...before,nodes:before.nodes.map(n=>moves.has(n.id)?{...n,...moves.get(n.id)}:n)}));
          }}
          onNodeDragStart={()=>{drag.current=flow;}} onNodeDragStop={()=>{
            const prior=drag.current;if(prior)setHistory(items=>[...items.slice(-39),prior]);drag.current=null;
          }}
          onConnect={wire=>change(connectRoute(flow,wire))}
          onEdgeDoubleClick={(_,edge)=>change({...flow,edges:flow.edges.filter(item=>edgeID(item)!==edge.id)})}
          proOptions={{hideAttribution:true}}>
          <Background gap={24} size={1.2} color="var(--studio-border)"/><Controls showInteractive={false}/>
        </ReactFlow>
      </main>
      {preview && <aside className="node-inspector decision-preview">
        <div className="panel-heading">Preview<button aria-label="Close preview" onClick={()=>setPreview(null)}>×</button></div>
        <p>{preview.source}</p>
        {preview.rows.map(row=><section key={row['Step ID']}>
          <strong>{row.Step} · {row.Status}</strong><small>{row.Route}</small><b>{row.Report}</b>
        </section>)}
      </aside>}
    </div>
    <footer className="canvas-footer">
      {confirm ? <>
        <span>{confirm==='back'?'Discard unsaved decisions?':'Remove all saved decisions for this pipeline?'}</span>
        <button onClick={()=>setConfirm('')}>Cancel</button>
        <button disabled={!!request} onClick={()=>confirm==='back'?back():submit('save',{nodes:[],edges:[]})}>
          {confirm==='back'?'Discard':'Remove decisions'}</button>
      </> : <>
        <span role="status">{notice || (request?'Checking…':dirty?'Unsaved decisions':'Saved decisions')}</span>
        <span>Private to this workstation. Routes recorded outcomes to reports without starting jobs.</span>
      </>}
    </footer>
  </div>;
}
