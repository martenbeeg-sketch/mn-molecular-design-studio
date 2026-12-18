import React, {useEffect} from 'react';
import {Background, Controls, Handle, Position, ReactFlow} from '@xyflow/react';
import {monitorLayout, uid} from './canvasTools.js';

function RunCard({data}) {
  const title = [data.label, data.status, data.detail].filter(Boolean).join(' · ');
  return <div className="run-card" data-tone={data.tone}>
    <Handle type="target" position={Position.Top}/>
    <button className="nodrag nopan" title={title} aria-label={title} onClick={data.inspect}>
      <strong>{data.label}</strong>
      <span className="run-state">{data.status}</span>
      <span className="run-count">{data.detail}</span>
      {data.fraction != null && <progress aria-label="Completed inputs" max={1} value={data.fraction}/>}
    </button>
    <Handle type="source" position={Position.Bottom}/>
  </div>;
}

const nodeTypes = {run: RunCard};

export function RunMonitor({monitor, post}) {
  const edges = monitor.edges.map((e, i) => ({
    ...e, id:'edge-'+i, type:'smoothstep', animated:false,
    style:e.loop_back ? {strokeDasharray:'4 4'} : {},
  }));
  const nodes = monitorLayout(monitor.cards.map((card, i) => ({
    id:card.id, type:'run', position:{x:i, y:0}, width:232, height:92,
    data:{...card, inspect:()=>post('streamlit:setComponentValue', {
      value:{step:card.id, event:uid()},
    })},
  })), edges);
  const height = Math.min(510, Math.max(275, 125 + Math.max(...nodes.map(n=>n.position.y))));
  useEffect(()=>post('streamlit:setFrameHeight',{height}),[height, post]);
  return <div className="run-monitor" style={{height}}>
    <ReactFlow nodes={nodes} edges={edges} nodeTypes={nodeTypes} nodesDraggable={false}
      nodesConnectable={false} elementsSelectable={false} nodesFocusable={false}
      edgesFocusable={false} fitView fitViewOptions={{padding:.08, maxZoom:1.04}}
      minZoom={.12} maxZoom={1.6} zoomOnScroll={false} zoomOnDoubleClick={false}
      proOptions={{hideAttribution:true}}>
      <Background gap={20} size={1}/>
      <Controls showInteractive={false} orientation="horizontal"/>
    </ReactFlow>
  </div>;
}
