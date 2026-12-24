import React, {useState} from 'react';
import {matchesStep, nextIssue} from './canvasTools.js';
import {Icon} from './editorToolbar.jsx';
import {artifactLabel, portsFor} from './toolPalette.jsx';

function StepList({nodes, pending, generalIssues, locate, catalog, close, readiness, configure}) {
  const [query, setQuery] = useState('');
  const [issuesOnly, setIssuesOnly] = useState(false);
  const visible = nodes.filter(node => (!issuesOnly || pending.has(node.id)) && matchesStep(node, query, catalog, pending));
  visible.sort((a, b) => Number(pending.has(b.id)) - Number(pending.has(a.id)));
  return <section className="connection-list">
    <input aria-label="Find a step" placeholder="Find a step or input…" value={query} onChange={event => setQuery(event.target.value)}
      onKeyDown={event => {
        if (event.nativeEvent.isComposing) return;
        if (event.key === 'Enter' && visible.length) locate(visible[0].id);
        if (event.key === 'Escape') query ? setQuery('') : close();
      }}/>
    {generalIssues.map(message=><p key={message} className="missing-input">{message}</p>)}
    {pending.size>0 && <button aria-pressed={issuesOnly} onClick={()=>setIssuesOnly(!issuesOnly)}>
      {issuesOnly?'Show all steps':'To finish · '+pending.size}
    </button>}
    {visible.map(({id,data}) => <div key={id} className="step-entry">
      <button onClick={() => locate(id)} className="step-choice" title="Show on canvas"
              style={{'--tool-color':catalog[data.kind].color}}>
        <strong>{data.displayLabel}</strong>
        {data.facts?.name && data.facts.name!==data.label && <small>{data.facts.name}</small>}
        {pending.has(id) ? <small className="missing-input">{pending.get(id)[0]}</small>
          : <small>{readiness[id]?.status}</small>}
      </button>
      {configure && <button className="quick-edit" title={'Configure '+data.displayLabel}
        aria-label={'Open settings for '+data.displayLabel} onClick={()=>configure(id)}><Icon name="edit"/></button>}
    </div>)}
    {!visible.length && <p>{nodes.length ? 'No matching steps.' : 'Use Add step to start.'}</p>}
  </section>;
}

function ToolDetails({spec, node}) {
  const details = [
    node.data.description || node.data.summary || spec.description,
    spec.tile_labels?.length && 'Tiles · ' + spec.tile_labels.join(' · '),
    {native:'Hotspots supported',local:'Hotspots supported',conditional:'Hotspots depend on task',unsupported:'Hotspots not supported'}[spec.hotspot_support],
    {native:'Coldspots supported',mapped:'Coldspots supported · mapped',unsupported:'Coldspots not supported'}[spec.coldspot_support],
    spec.target_context_support==='structure_only' && 'Only the structure and chains are used. Interface annotations are ignored.',
  ].filter(Boolean);
  return details.length>0 && <details className="step-details">
    <summary>About this tool</summary>
    {details.map(detail=><p key={detail}>{detail}</p>)}
  </details>;
}

function SourcePicker({node, port, nodes, catalog, compatible, connect, replaceId}) {
  const options = nodes.flatMap(source => portsFor(catalog[source.data.kind], 'outputs').flatMap(output => {
    const wire = {source: source.id, sourceHandle: output.id, target: node.id, targetHandle: port.id};
    if (!compatible(wire,replaceId)) return [];
    const label = source.data.displayLabel + ' · ' + output.label +
      (source.data.facts?.name ? ' · ' + source.data.facts.name : '');
    return [{wire, label}];
  }));
  if (!options.length) return null;
  const labels = new Map();
  for (const {label} of options) labels.set(label, 1 + (labels.get(label) || 0));
  return <select aria-label={replaceId?'Change source for '+port.label:'Connect '+port.label+' from'} value=""
    onChange={event => connect(options[Number(event.target.value)].wire,replaceId)}>
    <option value="" disabled>{replaceId?'Change source…':'Connect from…'}</option>
    {options.map(({wire, label}, index) => <option key={wire.source + '/' + wire.sourceHandle} value={index}>
      {label}{labels.get(label) > 1 ? ' · ' + wire.source.slice(-6) : ''}
    </option>)}
  </select>;
}

export function ConnectionPanel({node, nodes, edges, pending, generalIssues, editBatches, locate, readiness, connect, compatible, disconnect, catalog, matrix, preset, close, configure, branch, decisions}) {
  const [handoffsOpen, setHandoffsOpen] = useState(false);
  const spec = node && catalog[node.data.kind];
  const next = node && nextIssue(nodes,pending,node.id);
  const inputs = portsFor(spec, 'inputs');
  const outputs = portsFor(spec, 'outputs');
  const handoffs = spec ? [...new Set([spec.workflow, ...(spec.workflow_aliases || [])])]
    .flatMap(workflow => matrix.handoffs[workflow] || [])
    .filter(item => !preset || preset.workflows.includes(item.target)) : [];
  function labels(ports, input) {
    if (!ports.length) return <li className="panel-hint">None</li>;
    return ports.map(port => {
      const links = edges.filter(edge => input
        ? edge.target === node.id && (edge.targetHandle || 'in') === port.id
        : edge.source === node.id && (edge.sourceHandle || 'out') === port.id);
      return <li key={port.id}>
        <strong>{port.label}</strong>
        {input && links.length>0 && <small className="connected-state">Connected{port.multiple?' · '+links.length:''}</small>}
        {!links.length && (port.artifact_types.length>2 ? <details><summary>Accepted data types</summary>
          <small>{port.artifact_types.map(artifactLabel).join(', ')}</small></details> :
          port.artifact_types.map(artifactLabel).join(', ').toLowerCase()!==port.label.toLowerCase() &&
            <small>{port.artifact_types.map(artifactLabel).join(', ')}</small>)}
        {input && !links.length && node.data.enabled !== false && !node.data.retained_run_dir && <small className={port.required ? 'missing-input' : ''}>
          {port.required ? 'Required connection missing' : 'Optional · Connect or configure in the step'}
        </small>}
        {input && connect && (!links.length || port.multiple) && <>
          <SourcePicker {...{node, port, nodes, catalog, compatible, connect}}/>
          {branch && <button className="next-action" aria-label={'Add source for '+port.label}
            onClick={()=>branch(port.id,true)}>+ Add new source</button>}
        </>}
        {links.map(edge => {
          const peer = nodes.find(item => item.id === (input ? edge.source : edge.target));
          if (!peer) return null;
          const detail = input ? peer.data.facts?.name :
            portsFor(catalog[peer.data.kind],'inputs').find(p=>p.id===(edge.targetHandle||'in'))?.label;
          return <div key={edge.id} className="connection-link">
            <button onClick={() => locate(peer.id)} title="Show on canvas">
              {input ? 'From' : 'To'} {peer.data.displayLabel}
              {detail && detail!==peer.data.label && <small>{detail}</small>}
            </button>
            {disconnect && <button aria-label={'Disconnect ' + peer.data.displayLabel + ' from ' + port.label}
              title="Disconnect this wire" onClick={() => disconnect(edge.id)}>×</button>}
          </div>;
        })}
        {input && connect && links.length===1 && !port.multiple &&
          <SourcePicker {...{node, port, nodes, catalog, compatible, connect}} replaceId={links[0].id}/>}
        {!input && branch && <button className="next-action" onClick={()=>branch(port.id)}>+ Add next step</button>}
      </li>;
    });
  }
  return <aside className="node-inspector connection-panel" aria-label="Connections">
    <div className="panel-heading">
      {spec ? <button className="all-steps" onClick={()=>locate(null)}>← All steps</button> : <span>Steps · {nodes.length}</span>}
      {next && <button className="all-steps" title={'Show '+next.data.displayLabel}
        onClick={()=>locate(next.id)}>Next issue →</button>}
      <button onClick={close} aria-label="Close connections">×</button>
    </div>
    {!spec ? <StepList {...{readiness, nodes, pending, generalIssues, locate, catalog, close, configure}}/> : <>
      <div className="port-summary">
        <small>{spec.category}</small>
        <h2>{node.data.displayLabel}</h2>
        {node.data.facts?.name && node.data.facts.name!==node.data.label && <small>{node.data.facts.name}</small>}
        {readiness[node.id] && <strong className="step-readiness" data-status={readiness[node.id].status}>{readiness[node.id].status}</strong>}
        {pending.get(node.id)?.map(message => <p key={message} className="missing-input">{message}</p>)}
        {configure ? <button className="configure-step" onClick={()=>configure(node.id)}>Configure step</button> : <details>
          <summary>Step settings</summary>
          {Object.entries(node.data.params || {}).filter(([,value])=>value!==''&&value!=null).map(([key,value])=><div className="readonly-setting" key={key}>
            <span>{spec.fields?.find(field=>field.name===key)?.label || key.replaceAll('_',' ')}</span>
            <strong>{typeof value==='object'?JSON.stringify(value):String(value)}</strong>
          </div>)}
        </details>}
        {node.data.batching?.length>0 && <div className="batch-details">
          {node.data.batching.map(text=><p key={text}>{text}</p>)}
          {editBatches&&<button onClick={editBatches}>Edit batching</button>}
        </div>}
        <dl>
          {!!inputs.length && <><dt>Inputs</dt><dd><ul>{labels(inputs, true)}</ul></dd></>}
          {!!outputs.length && <><dt>Outputs</dt><dd><ul>{labels(outputs, false)}</ul></dd></>}
        </dl>
        <ToolDetails spec={spec} node={node}/>
        {decisions && <button className="outcome-settings" onClick={decisions.open}>
          {decisions.existing ? 'Open decision nodes' :
            decisions.canBranch ? 'Add If / Else for this outcome' : 'Report this outcome'}
        </button>}
      </div>
      {!!handoffs.length && <section className="standalone-handoffs">
        <button aria-expanded={handoffsOpen} onClick={() => setHandoffsOpen(!handoffsOpen)}>Saved-result handoffs</button>
        {handoffsOpen && <ul>{handoffs.map(item => <li key={`${item.source}/${item.target}`}>
          <strong>{Object.values(catalog).find(row => row.workflow === item.target)?.label || item.target}</strong>
          <small>{artifactLabel(item.artifact_type)} via {item.transfer === 'source_job' ? 'saved job' : 'manifest'}</small>
          {!!item.additional_inputs.length && <small>Also needs {item.additional_inputs.map(artifactLabel).join(', ')}</small>}
        </li>)}</ul>}
      </section>}
    </>}
  </aside>;
}
