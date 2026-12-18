import React, {useState} from 'react';
import {matchesStep} from './canvasTools.js';
import {artifactLabel, portsFor} from './toolPalette.jsx';

function StepList({nodes, pending, generalIssues, locate, catalog, close, readiness}) {
  const [query, setQuery] = useState('');
  const [issuesOnly, setIssuesOnly] = useState(false);
  const visible = nodes.filter(node => (!issuesOnly || pending.has(node.id)) && matchesStep(node, query, catalog, pending));
  const counts = new Map();
  for (const {data} of nodes) counts.set(data.label, (counts.get(data.label) || 0) + 1);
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
      {issuesOnly?'Show all steps':'Needs attention · '+pending.size}
    </button>}
    {visible.map(node => <button key={node.id} onClick={() => locate(node.id)} className="step-choice"
        style={{'--tool-color':catalog[node.data.kind].color}}>
      <strong>{node.data.label}</strong>{counts.get(node.data.label) > 1 && <small> · {node.id.slice(-6)}</small>}
      {pending.has(node.id) ? <small className="missing-input">{pending.get(node.id)[0]}</small>
        : <small>{readiness[node.id]?.status}</small>}
    </button>)}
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

function SourcePicker({node, port, nodes, catalog, compatible, connect}) {
  const options = nodes.flatMap(source => portsFor(catalog[source.data.kind], 'outputs').flatMap(output => {
    const wire = {source: source.id, sourceHandle: output.id, target: node.id, targetHandle: port.id};
    if (!compatible(wire)) return [];
    const label = source.data.label + ' · ' + output.label;
    return [{wire, label}];
  }));
  if (!options.length) return null;
  const labels = new Map();
  for (const {label} of options) labels.set(label, 1 + (labels.get(label) || 0));
  return <select aria-label={'Connect ' + port.label + ' from'} value=""
    onChange={event => connect(options[Number(event.target.value)].wire)}>
    <option value="" disabled>Connect from…</option>
    {options.map(({wire, label}, index) => <option key={wire.source + '/' + wire.sourceHandle} value={index}>
      {label}{labels.get(label) > 1 ? ' · ' + wire.source.slice(-6) : ''}
    </option>)}
  </select>;
}

export function ConnectionPanel({node, nodes, edges, pending, generalIssues, editBatches, locate, readiness, connect, compatible, disconnect, catalog, matrix, preset, close, configure, branch, decisions}) {
  const [handoffsOpen, setHandoffsOpen] = useState(false);
  const spec = node && catalog[node.data.kind];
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
        {input && <small>{port.required ? 'Required' : 'Optional connection'}{port.multiple?' · Multiple links':''}</small>}
        {port.artifact_types.length>2 ? <details><summary>Accepted data types</summary>
          <small>{port.artifact_types.map(artifactLabel).join(', ')}</small></details> :
          port.artifact_types.map(artifactLabel).join(', ').toLowerCase()!==port.label.toLowerCase() &&
            <small>{port.artifact_types.map(artifactLabel).join(', ')}</small>}
        {input && !links.length && node.data.enabled !== false && !node.data.retained_run_dir && <small className={port.required ? 'missing-input' : ''}>
          {port.required ? 'Required connection missing' : 'Connect or configure in the step'}
        </small>}
        {input && connect && (!links.length || port.multiple) && <>
          <SourcePicker {...{node, port, nodes, catalog, compatible, connect}}/>
          {branch && <button className="next-action" aria-label={'Add source for '+port.label}
            onClick={()=>branch(port.id,true)}>+ Add new source</button>}
        </>}
        {!input && branch && <button className="next-action" onClick={()=>branch(port.id)}>+ Add next step</button>}
        {links.map(edge => {
          const peer = nodes.find(item => item.id === (input ? edge.source : edge.target));
          if (!peer) return null;
          return <div key={edge.id} className="connection-link">
            <button onClick={() => locate(peer.id)}>{input ? 'From' : 'To'} {peer.data.label}</button>
            {disconnect && <button aria-label={'Disconnect ' + peer.data.label + ' from ' + port.label}
              title="Disconnect this wire" onClick={() => disconnect(edge.id)}>×</button>}
          </div>;
        })}
      </li>;
    });
  }
  return <aside className="node-inspector connection-panel" aria-label="Connections">
    <div className="panel-heading">
      {spec ? <button className="all-steps" onClick={()=>locate(null)}>← All steps</button> : <span>Steps · {nodes.length}</span>}
      <button onClick={close} aria-label="Close connections">×</button>
    </div>
    {!spec ? <StepList {...{readiness, nodes, pending, generalIssues, locate, catalog, close}}/> : <>
      <div className="port-summary">
        <small>{spec.category}</small>
        <h2>{node.data.label}</h2>
        {readiness[node.id] && <strong className="step-readiness" data-status={readiness[node.id].status}>{readiness[node.id].status}</strong>}
        {pending.get(node.id)?.map(message => <p key={message} className="missing-input">{message}</p>)}
        {configure ? <button className="configure-step" onClick={configure}>Configure step</button> : <details>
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
