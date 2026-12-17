import React, {useState} from 'react';
import {assemblyOptions, assemblyRoute, assemblySteps, molecularTasks, activities, activityFor, groupActivities, suggestedInputs, choiceKey, selectedSource, chosenWires} from './guidedSteps.js';
import {comparisonOptions, comparisonSteps} from './comparisons.js';
import {libraryTools, searchMatches, toolRank} from './canvasTools.js';

const artifactNames = {
  target: 'Target structure', molecule_task: 'Molecular inputs', candidates: 'Candidates',
  backbone: 'Backbones', sequence: 'Sequences', prediction: 'Predicted structures',
  compound_set: 'Compound set', ligand_sdf: 'Ligand SDF', docking_result: 'Docking results',
  fingerprint_manifest: 'Fingerprints', centroid_manifest: 'Centroids',
  prepared_complex: 'Prepared complex', md_trajectory: 'Trajectory + topology',
  md_analysis: 'MD measurements', analysis: 'Analysis results', tool_result: 'Saved results',
  active_learning_state: 'Screening state', screening_run: 'Completed screening run',
  ligand_pose_evidence: 'Ligand-pose evidence',
};
export const artifactLabel = type => artifactNames[type] || type.replaceAll('_', ' ');
export const portsFor = (spec, side) => spec?.capabilities?.[side] || [];

export function compatibleInlets(catalog, wires, sourceKind, output, types) {
  const options = {};
  const destinations = wires[sourceKind]?.[output] || {};
  for (const [kind, inlets] of Object.entries(destinations)) {
    const spec = catalog[kind];
    if (!spec || spec.hidden) continue;
    const matches = portsFor(spec, 'inputs').filter(port =>
      inlets[port.id] && port.artifact_types.some(type => types.includes(type)));
    if (matches.length) options[kind] = matches;
  }
  return options;
}

const unique = items => [...new Set(items)].sort((a, b) => a.localeCompare(b));
const modalityLabel = value => value === 'Ligand' ? 'Small molecule' : value;
const artifactsFor = (spec, side) => unique(portsFor(spec, side).flatMap(port => port.artifact_types));
const filterFields = [
  ['category', 'Category', spec => [spec.category], value => value],
  ['modality', 'Modality', spec => spec.palette?.modalities || [], modalityLabel],
  ['function', 'Function', spec => spec.palette?.functions || [], value => value],
  ['input', 'Input artifact', spec => artifactsFor(spec, 'inputs'), artifactLabel],
  ['output', 'Output artifact', spec => artifactsFor(spec, 'outputs'), artifactLabel],
];
const groupOrder = ['Input', 'Target inputs', 'Cofolding input', 'Library screening', 'Docking', 'Ligand library',
  'Structure prediction', 'Molecular dynamics', 'Analysis', 'Collection', 'Results'];
const groupRank = group => groupOrder.includes(group) ? groupOrder.indexOf(group) : groupOrder.length;

export function InputChoice({item,value,onChange,toolLabel}) {
  const {input,choices}=item;
  const chosen=selectedSource(item,value);
  const label=input.label+' for '+toolLabel;
  if(choices.length===1){
    const first=choices[0];
    return <label className="wire-choice" title={first.node.data.label}>
      <input type="checkbox" aria-label={'Connect '+label} checked={!!chosen}
        onChange={event=>onChange(event.target.checked ? choiceKey(first) : '')}/>
      <span>{input.label} ← {first.node.data.label}</span>
    </label>;
  }
  return <label className="wire-select">{input.label}
    <select aria-label={label} value={chosen ? choiceKey(chosen) : ''} onChange={event=>onChange(event.target.value)}>
      <option value="">Choose a source…</option>
      {choices.map(choice=><option key={choiceKey(choice)} value={choiceKey(choice)}>
        {choice.node.data.label} · {choice.port.label}{choices.filter(other=>other.node.data.label===choice.node.data.label).length>1 ?
          ' · '+choice.node.id.slice(-6) : ''}
      </option>)}
    </select>
  </label>;
}

function ToolCard({spec, inlets, upstream, assembled, onAdd, suggestions, values, onSelect, onToolDrag}) {
  const direction = upstream ? 'from' : 'to';
  const inputs = portsFor(spec, 'inputs');
  const outputs = portsFor(spec, 'outputs');
  const description = spec.palette?.description || spec.description;
  const preview = ports => ports.map(port => port.label).join(' · ');
  const add = () => onAdd(spec.key, inlets?.[0]?.id);
  const drag = event => {
    event.dataTransfer.setData('application/studio-node', spec.key);
    onToolDrag({kind:spec.key,wires:chosenWires(suggestions,values)});
  };
  const content = <>
    <span className="palette-card-header"><strong>{spec.label}</strong>
      {(!inlets || inlets.length === 1) && <span className="palette-add" aria-hidden="true">+</span>}
    </span>
    {spec.tile_labels?.length > 0 && <span className="palette-linked-tiles">
      {spec.tile_labels.length === 1 ? 'Tile' : 'Tiles'} · {spec.tile_labels.join(' · ')}
    </span>}
    {description && <span className="palette-card-description" title={description}>{description}</span>}
    <span className="palette-card-ports">
      {inputs.length > 0 && <span><b>IN</b><span>{preview(inputs)}</span></span>}
      {outputs.length > 0 && <span><b>OUT</b><span>{preview(outputs)}</span></span>}
    </span>
  </>;
  return <article className="palette-card" style={{'--tool-color':spec.color}}>
    {inlets?.length > 1 ? <div className="palette-card-content">{content}</div> :
      <button className="palette-card-content" aria-label={'Add ' + spec.label}
        draggable={!inlets} onDragStart={drag} onDragEnd={()=>onToolDrag(null)} onClick={add}>{content}</button>}
    {inlets?.length > 0 && <div className="palette-inlets">
      {assembled ? <small>Via Molecular inputs</small> : inlets.length === 1 ? <small>Connects {direction} {inlets[0].label}</small> : inlets.map(inlet =>
        <button key={inlet.id} onClick={() => onAdd(spec.key, inlet.id)}>Connect {direction} {inlet.label}</button>)}
    </div>}
    {suggestions.map(item=><InputChoice key={item.input.id} item={item} toolLabel={spec.label}
      value={values?.[item.input.id]} onChange={value=>onSelect(item.input.id,value)}/>)}
  </article>;
}

function AssemblyControls({route,setMode,mode,compare}) {
  const {task,tasks,reversible,anchor,additional}=route;
  const chosen=additional && selectedSource(additional,mode.source);
  return <section className="assembly-options">
    <strong>Insert Molecular inputs</strong>
    {tasks.length>1 ? <label>Prediction task
      <select value={task} onChange={event=>setMode({task:event.target.value})}>
        {tasks.map(key=><option key={key} value={key}>{molecularTasks[key]}</option>)}
      </select>
    </label> : <small>{molecularTasks[task]}</small>}
    {reversible && <label>Use this collection as
      <select value={anchor} onChange={event=>setMode({task,role:event.target.value})}>
        <option value="sequences">Target sequences</option><option value="partners">Partner sequences</option>
      </select>
    </label>}
    {additional?.choices.length>0 && <InputChoice item={additional} value={mode.source}
      toolLabel="Molecular inputs" onChange={source=>setMode({...mode,source})}/>}
    {additional && !chosen && <small>{additional.choices.length?'Choose a source or configure':'Configure'} {additional.input.label.toLowerCase()} in Molecular inputs.</small>}
    <small>{compare ? 'All models will share one Molecular inputs step.' :
      'Models marked “Via Molecular inputs” add both steps and their wires.'}</small>
  </section>;
}

function ComparisonPicker({context,branch,options,mode,setMode,onSteps,onBack,onClose}) {
  const {label,methods,assembly,shared}=options;
  const [selected,setSelected]=useState([]);
  const [source,setSource]=useState(undefined);
  const choice=shared && selectedSource(shared,source);
  const key=choice ? choiceKey(choice) : source ?? (!shared?.choices.length && shared?.create ? 'new' : '');
  const steps=comparisonSteps(context,branch,options,selected,key);
  const wires=steps.reduce((count,step)=>count+step.wires.length,0);
  const count=methods.filter(({spec})=>selected.includes(spec.key)).length;
  return <aside className="node-library tool-palette comparison-picker" aria-label={label}
    onKeyDown={event=>{if(event.key==='Escape')onBack();}}>
    <div className="panel-heading">
      <button autoFocus onClick={onBack}>‹ Back</button>
      <button onClick={onClose} aria-label="Hide library">×</button>
    </div>
    <h3 className="activity-title">{label}</h3>
    <section className="assembly-options">
      <strong>Shared inputs</strong>
      <span>{branch.node.data.label}</span>
      {shared && <label>{shared.input.label}
        <select value={key} onChange={event=>setSource(event.target.value)}>
          <option value="" disabled>Choose a source…</option>
          {shared.choices.map(item=><option key={choiceKey(item)} value={choiceKey(item)}>
            {item.node.data.label}{shared.choices.filter(c=>c.node.data.label===item.node.data.label).length>1 ?
              ' · '+item.node.id.slice(-6) : ''}
          </option>)}
          {shared.create && <option value="new">+ New {shared.create.label}</option>}
        </select>
      </label>}
      {shared && !key && <small>{shared.choices.length ? 'Choose one source for every method.' :
        'Add a compatible '+shared.input.label.toLowerCase()+' to the canvas first.'}</small>}
      {key==='new' && <small>Configure the new input once for all methods.</small>}
    </section>
    {assembly && <AssemblyControls route={assembly} mode={mode} setMode={value=>{
      setMode(value);setSelected([]);
    }} compare/>}
    <fieldset>
      <legend>Choose two or more methods</legend>
      {methods.map(({spec})=><label key={spec.key}>
        <input type="checkbox" checked={selected.includes(spec.key)}
          onChange={event=>setSelected(event.target.checked ? [...selected,spec.key] :
            selected.filter(kind=>kind!==spec.key))}/>
        {spec.label}
      </label>)}
    </fieldset>
    <footer>
      <strong>{count} selected → 1 new Results step</strong>
      <small>{steps.length ? steps.length+' steps · '+wires+' connections' : 'Each method has its own settings.'}</small>
      <button className="primary" disabled={!steps.length} onClick={()=>onSteps(steps)}>Add comparison</button>
    </footer>
  </aside>;
}

export function ToolPalette({context, onSteps, onToolDrag, catalog, preset, startWithInput, branch, usedStages, onConnect, onBranchPort, onClearBranch, onAdd, onClose, onDesignBinder}) {
  const [activity,setActivity]=useState(null);
  const [comparing,setComparing]=useState(false);
  const [selections,setSelections]=useState({});
  const suggestions=spec=>branch ? branch.companions?.[spec.key]||[] : suggestedInputs(context,spec);
  const [mode,setMode]=useState({});
  const options=assemblyOptions(context,branch,mode.task,mode.role);
  const route=assemblyRoute(context,options,mode.source);
  const [query, setQuery] = useState('');
  const [filters, setFilters] = useState({});
  const [inputsOnly, setInputsOnly] = useState(startWithInput);
  const [compact, setCompact] = useState(true);
  const [advanced, setAdvanced] = useState(false);
  const [openGroups, setOpenGroups] = useState({});
  const searching = Boolean(query.trim());
  const via=route && (activity==='predict' || searching) ? route.models : {};
  const add=(kind,handle)=>via[kind] ? onSteps(assemblySteps(context,branch,route,kind)) :
    onAdd(kind,handle,chosenWires(suggestions(catalog[kind]),selections[kind]));
  const available = libraryTools(catalog,preset,branch && {...branch,inlets:{...branch.inlets,...via}});
  const index = available.map(spec => {
    const haystack = [spec.label, spec.description, spec.palette?.description, spec.category,
      ...(spec.tile_labels || []), ...(spec.palette?.functions || []), ...(spec.palette?.modalities || []).map(modalityLabel),
      ...portsFor(spec, 'inputs').map(port => port.label),
      ...portsFor(spec, 'outputs').map(port => port.label) ];
    return {spec, haystack};
  });
  const searched = searching
    ? index.filter(({spec,haystack})=>searchMatches(haystack,query) ||
      spec.key.includes(query.trim().toLowerCase())).map(item=>item.spec)
    : available;
  const matches = (spec, except) => filterFields.every(([key, , get]) =>
    key === except || !filters[key] || get(spec).includes(filters[key]));
  const matching = searched.filter(spec => matches(spec));
  const eligible = matching.filter(spec => !usedStages.has(spec.key) && (branch || !inputsOnly ||
    (!portsFor(spec,'inputs').length && portsFor(spec,'outputs').length)));
  const downstream = branch && !branch.upstream;
  const indirect=Object.keys(route?.models||{}).filter(kind=>!available.includes(catalog[kind])).map(kind=>catalog[kind]);
  const actions = downstream ? groupActivities([...eligible,...indirect],branch.companions) : [];
  const filtered = Object.values(filters).some(Boolean);
  const choosing = downstream && !searching && !filtered && !advanced && !activity && actions.length>1;
  const scope = !searching && !filtered && activity && activity!=='all' ? activity : null;
  const family=scope || (actions.length===1 ? actions[0].id : null);
  const comparison=comparisonOptions(context,branch,family,route);
  if(comparing && comparison)return <ComparisonPicker context={context} branch={branch} options={comparison}
    mode={mode} setMode={setMode} onSteps={onSteps} onBack={()=>setComparing(false)} onClose={onClose}/>;
  const shown = eligible.filter(spec=>!scope || activityFor(spec)===scope);
  const showAssembly=route && (scope==='predict' || shown.some(spec=>via[spec.key]) ||
    (searching && !shown.length && Object.keys(route.blocked).some(k=>searchMatches([catalog[k].label,k],query))));
  const total = shown.length + (choosing ? indirect.length : 0);
  const existing = (branch?.existing || []).filter(option => {
    const spec = catalog[option.kind];
    if(scope && activityFor(spec)!==scope)return false;
    return matching.includes(spec) || (matches(spec)
      && searchMatches([option.label,spec.label,spec.key],query));
  });
  const unavailable = branch && searching && !shown.length && !existing.length
    ? libraryTools(catalog,preset,null).filter(spec=>searchMatches([spec.label,spec.key,...(spec.tile_labels||[])],query)
      && !available.includes(spec)).sort((a,b)=>toolRank(a,query)-toolRank(b,query))[0] : null;
  const grouped = new Map();
  for (const spec of shown) {
    const group=via[spec.key]?'Models via Molecular inputs':spec.category;
    if (!grouped.has(group)) grouped.set(group, []);
    grouped.get(group).push(spec);
  }
  const rank = spec => searching ? toolRank(spec, query) : via[spec.key] ? -2 :
    branch?.companions?.[spec.key]?.some(item=>item.choices.length===1) ? -1 : 0;
  for (const group of grouped.values()) group.sort((a,b)=>rank(a)-rank(b)||a.label.localeCompare(b.label));
  const groups = [...grouped.keys()].sort((a, b) => rank(grouped.get(a)[0])-rank(grouped.get(b)[0]) ||
    groupRank(a) - groupRank(b) || a.localeCompare(b));
  const filterCount = Object.values(filters).filter(Boolean).length;
  const revealGroups = Boolean(searching || filterCount || branch || inputsOnly);
  return <aside className={'node-library tool-palette' + (compact ? ' is-compact' : '')} aria-label="Tool library">
    <div className="palette-controls">
      <div className="panel-heading">
        <span title={preset?.name} style={{overflowWrap:'anywhere'}}>{downstream ? 'Next step' : preset ? [preset.name,preset.level==='Beginner'?'Compact':'Full'].filter(Boolean).join(' · ') : 'Tool library'}</span><button onClick={onClose} title="Hide library" aria-label="Hide library">‹</button>
      </div>
      {!branch && <div role="group" aria-label="Library view" className="palette-modes">
        <button type="button" aria-pressed={!inputsOnly} onClick={() => setInputsOnly(false)}>{preset ? 'Preset tools' : 'All tools'}</button>
        <button type="button" aria-pressed={inputsOnly} onClick={() => setInputsOnly(true)}>Inputs</button>
      </div>}
      {branch && <div className="palette-branch">
        <div className="palette-branch-heading"><strong>{branch.node.data.label}</strong>
          <button type="button" title="Leave this connection to browse the library" onClick={() => {setFilters({});onClearBranch();}}>{preset ? 'Preset' : 'All tools'}</button></div>
        {branch.upstream ? <small>Source for {branch.input.label}</small> : portsFor(catalog[branch.node.data.kind], 'outputs').length===1 ?
          <small>From {portsFor(catalog[branch.node.data.kind],'outputs')[0].label}</small> : <label>Branch from output
          <select aria-label="Branch from output" value={branch.port} onChange={event => {setFilters({});onBranchPort(event.target.value);}}>
            {portsFor(catalog[branch.node.data.kind], 'outputs').map(port =>
              <option key={port.id} value={port.id}>{port.label}</option>)}
          </select>
        </label>}
      </div>}
      <input autoFocus aria-label="Search pipeline tools" placeholder={inputsOnly ? "Search inputs…" : "Search tools…"} value={query}
        onChange={event => setQuery(event.target.value)}
        onKeyDown={event=>{
          if(event.key==='Escape') query ? setQuery('') : activity ? setActivity(null) : onClose();
          if(event.key==='Enter' && !choosing && shown.length===1 && !existing.length && !event.nativeEvent.isComposing){
            const key=shown[0].key, ports=via[key]||branch?.inlets[key];
            if(!ports || ports.length===1)add(key,ports?.[0]?.id);
          }
        }}/>
      <div className="palette-filter-bar">
        {downstream && activity && <button type="button" onClick={()=>{setActivity(null);setFilters({});setQuery('');setAdvanced(false);}}>← Activities</button>}
        <button type="button" aria-expanded={advanced} onClick={() => setAdvanced(!advanced)}>
          Filters{filterCount ? ' (' + filterCount + ')' : ''}
        </button>
        {!choosing && <button type="button" aria-pressed={!compact}
          title="Toggle tool descriptions and sockets" onClick={() => setCompact(!compact)}>Details</button>}
        {(filterCount > 0 || searching) && <button type="button"
          onClick={() => {setQuery('');setFilters({});}}>Clear</button>}
        <span role="status">{total} {total === 1 ? 'tool' : 'tools'}
          {existing.length > 0 && ' · ' + existing.length + ' existing'}</span>
      </div>
      {advanced && <div className="palette-filters">
        {filterFields.map(([key, label, get, format]) => {
          const values = unique(searched.filter(spec => matches(spec, key)).flatMap(get));
          const selected = filters[key] || '';
          if (selected && !values.includes(selected)) values.unshift(selected);
          return <label key={key}>{label}
            <select aria-label={label} value={selected} onChange={event => setFilters({...filters, [key]:event.target.value})}>
              <option value="">All</option>
              {values.map(value => <option key={value} value={value}>{format(value)}</option>)}
            </select>
          </label>;
        })}
      </div>}
    </div>
    {choosing ? <section className="next-activities">
      <h3>Choose an activity</h3>
      {actions.map(({id,label,tools,source})=>
        <button key={id} aria-label={label} onClick={()=>setActivity(id)}>
          <span>{label}</span><small>{tools.length} ›</small>
          {comparisonOptions(context,branch,id,route) && <small className="activity-compare">Choose one or compare</small>}
          {source && <small className="activity-fit" title={source}>Can use {source}</small>}
        </button>)}
      <button className="browse-compatible" onClick={()=>setActivity('all')}>Browse all compatible tools</button>
    </section> : <>
    {scope && <h3 className="activity-title">{activities[scope]}</h3>}
    {comparison && !searching && !filtered &&
      <button className="guided-binder compare-methods" onClick={()=>setComparing(true)}>{comparison.label}</button>}
    {showAssembly && <AssemblyControls route={route} mode={mode} setMode={setMode}/>}
    {downstream && onDesignBinder && branch.node.data.kind==='target' && scope==='design' &&
      <button className="guided-binder" onClick={()=>onDesignBinder(branch.node.id)}>Guided binder setup…</button>}
    {unavailable && <p className="palette-empty" role="status">{route?.blocked[unavailable.key] || branch.blocked?.[unavailable.key] ||
      (branch.upstream
        ? unavailable.label+' has no compatible output for '+branch.input.label+'.'
        : unavailable.label+' cannot use this output directly. '+(portsFor(unavailable,'inputs').length
          ? 'Accepted inputs include '+artifactsFor(unavailable,'inputs').slice(0,4).map(artifactLabel).join(', ')+'.'
          : 'This is a source step.'))}</p>}
    {!unavailable && !groups.length && !existing.length && <p className="palette-empty">{preset && !available.length
      ? 'No matching nodes in this view. Try a different preset or view above the editor.'
      : branch && !available.length ? 'No available tools can connect here.' : 'No tools match these filters.'}
      {inputsOnly && <button onClick={()=>setInputsOnly(false)}>Search all tools</button>}</p>}
    {groups.map(group => {
      const groupKey = (revealGroups ? query + JSON.stringify(filters) : '') + group;
      const opened = openGroups[groupKey] ?? (revealGroups || groupRank(group) < 3);
      return <section key={group}>
        <button className="palette-group" aria-expanded={opened}
          onClick={() => setOpenGroups({...openGroups, [groupKey]:!opened})}>
          <span>{opened ? '▾' : '▸'} {group}</span><span>{grouped.get(group).length}</span>
        </button>
        {opened && grouped.get(group).map(spec =>
          <ToolCard key={spec.key} spec={spec} onToolDrag={onToolDrag} assembled={!!via[spec.key]} inlets={via[spec.key]||branch?.inlets[spec.key]} upstream={branch?.upstream} onAdd={add}
            suggestions={suggestions(spec)} values={selections[spec.key]} onSelect={(id,value)=>
              setSelections(prev=>({...prev,[spec.key]:{...prev[spec.key],[id]:value}}))}/>)}
      </section>;
    })}
    </>}
    {existing.length > 0 && <details open={searching || !shown.length} className="palette-existing">
      <summary>Connect an existing step · {existing.length}</summary>
      {existing.map(({wire, label, port}) => <button key={wire.target + '/' + wire.targetHandle}
        onClick={() => onConnect(wire)}>Connect to {label} · {port}</button>)}
    </details>}
  </aside>;
}
