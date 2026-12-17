import React, {useState} from 'react';
import {matchesStep} from './canvasTools.js';
import {artifactLabel, portsFor} from './toolPalette.jsx';

function StepList({nodes, missing, locate, catalog, close, readiness}) {
  const [query, setQuery] = useState('');
  const pending = new Map();
  for (const {node, port} of missing) {
    if (!pending.has(node.id)) pending.set(node.id, []);
    pending.get(node.id).push(port.label);
  }
  for (const node of nodes) {
    if (readiness[node.id]?.issues.length) pending.set(node.id, readiness[node.id].issues);
  }
  const visible = nodes.filter(node => matchesStep(node, query, catalog, pending));
  const counts = new Map();
  for (const {data} of nodes) counts.set(data.label, (counts.get(data.label) || 0) + 1);
  visible.sort((a, b) => Number(pending.has(b.id)) - Number(pending.has(a.id)));
  return <section className="connection-list">
    <strong>{missing.length ? `${missing.length} required input${missing.length === 1 ? '' : 's'} open` : 'Pipeline steps'}</strong>
    <p>Choose a step to locate it and inspect its connections.</p>
    <input aria-label="Find a step" placeholder="Find a step or input…" value={query} onChange={event => setQuery(event.target.value)}
      onKeyDown={event => {
        if (event.nativeEvent.isComposing) return;
        if (event.key === 'Enter' && visible.length) locate(visible[0].id);
        if (event.key === 'Escape') query ? setQuery('') : close();
      }}/>
    {visible.map(node => <button key={node.id} onClick={() => locate(node.id)}>
      {node.data.label}{counts.get(node.data.label) > 1 && <small> · {node.id.slice(-6)}</small>}
      {pending.has(node.id) && <small className="missing-input">{pending.get(node.id).join(" · ")}</small>}
    </button>)}
    {!visible.length && <p>{nodes.length ? 'No matching steps.' : 'Add a step from the tool library.'}</p>}
  </section>;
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

export function ConnectionPanel({node, nodes, edges, missing, locate, readiness, connect, compatible, disconnect, catalog, matrix, preset, close, configure, branch, decisions}) {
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
        <small>{input && (port.required ? 'Required · ' : 'Optional wire · ')}{port.artifact_types.map(artifactLabel).join(', ')}</small>
        {input && !links.length && node.data.enabled !== false && !node.data.retained_run_dir && <small className={port.required ? 'missing-input' : ''}>
          {port.required ? 'Required connection missing' : 'Connect or configure in the step'}
        </small>}
        {input && port.multiple && <small>Accepts multiple links</small>}
        {input && connect && (!links.length || port.multiple) &&
          <SourcePicker {...{node, port, nodes, catalog, compatible, connect}}/>}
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
    <div className="panel-heading"><span>Connections</span><button onClick={close} aria-label="Close connections">×</button></div>
    {!spec ? <StepList readiness={readiness} nodes={nodes} missing={missing} locate={locate} catalog={catalog} close={close}/> : <>
      <button className="all-steps" onClick={() => locate(null)}>← All steps{missing.length ? ` · ${missing.length} open input${missing.length === 1 ? '' : 's'}` : ''}</button>
      <div className="port-summary">
        <h2>{node.data.label}</h2>
        {readiness[node.id] && <strong>{readiness[node.id].status}</strong>}
        {readiness[node.id]?.issues.map(message => <p key={message} className="missing-input">{message}</p>)}
        {spec.tile_labels?.length > 0 && <p className="palette-linked-tiles">
          {spec.tile_labels.length === 1 ? 'Tile' : 'Tiles'} · {spec.tile_labels.join(' · ')}
        </p>}
        {configure ? <button onClick={configure}>Configure step</button> : <details>
          <summary>Step settings</summary>
          {Object.entries(node.data.params || {}).filter(([,value])=>value!==''&&value!=null).map(([key,value])=><div className="readonly-setting" key={key}>
            <span>{spec.fields?.find(field=>field.name===key)?.label || key.replaceAll('_',' ')}</span>
            <strong>{typeof value==='object'?JSON.stringify(value):String(value)}</strong>
          </div>)}
        </details>}
        {decisions && <button className="outcome-settings" onClick={decisions.open}>
          {decisions.existing ? 'Open decision nodes' :
            decisions.canBranch ? 'Add If / Else for this outcome' : 'Report this outcome'}
        </button>}
        <dl><dt>Inputs</dt><dd><ul>{labels(inputs, true)}</ul></dd><dt>Outputs</dt><dd><ul>{labels(outputs, false)}</ul></dd></dl>
      </div>
      {branch && outputs.length > 0 && <section className="connection-options">
        <h3>Add next step</h3>
        <ul>{outputs.map(port => <li key={port.id}>
          <button onClick={() => branch(port.id)}>Add from {port.label}</button>
        </li>)}</ul>
      </section>}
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
