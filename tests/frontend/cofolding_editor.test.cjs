const assert = require('node:assert/strict');
const {test} = require('node:test');
const {readFileSync} = require('node:fs');
const {resolve} = require('node:path');
const {JSDOM} = require('jsdom');

const assets = resolve(__dirname, '../../mn_molecular_design_studio/components/cofolding_editor');
const source = readFileSync(resolve(assets, 'editor.js'), 'utf8');
const template = readFileSync(resolve(assets, 'index.html'), 'utf8');

function editor(t, capabilities, settings, initial = {}) {
  const {window} = new JSDOM(template, {runScripts: 'outside-only', pretendToBeVisual: true});
  t.after(() => window.close());
  const events = [];
  window.postMessage = message => {
    if (message.type === 'streamlit:setComponentValue') events.push(JSON.parse(JSON.stringify(message.value)));
  };
  window.ResizeObserver = class { observe() {} };
  window.eval(source);
  const render = overrides => window.dispatchEvent(new window.MessageEvent('message', {
    data: {type: 'streamlit:render', args: {
      initial: {cards: [], restraints: [], settings, ...initial}, capabilities: {...capabilities, ...overrides},
    }},
  }));
  const control = key => window.document.querySelector(`[data-path="settings.${key}"]`);
  const apply = () => window.document.querySelector('[data-action="submit"]');
  const input = (key, value, event = 'input') => {
    control(key).value = value;
    control(key).dispatchEvent(new window.Event(event, {bubbles: true}));
  };
  render();
  return {events, render, control, apply, input, find: selector => window.document.querySelector(selector)};
}

test('Pipeline editor sends each edit to the parent Save step and preserves numeric choices', t => {
  const form = editor(t, {settings_only: true, pipeline_settings: true, can_submit: true, prediction: {
    sample_min: 2, sample_max: 8, sample_label: 'Samples per candidate', fields: [
      {key: 'mode', label: 'Mode', type: 'select', default: 1, choices: [[1, 'One'], [2, 'Two']]},
      {key: 'num_recycles', label: 'Recycles', type: 'int', default: 3, min: 1, max: 10},
    ],
  }}, {samples: 2, mode: 1, num_recycles: 3});
  assert.equal(form.apply(), null);
  assert.equal(form.find('.request-preview'), null);
  assert.equal(form.control('samples').min, '2');
  form.input('mode', '2', 'change');
  form.input('num_recycles', '3.5');
  assert.equal(form.events.at(-1).settings.num_recycles, 3.5);
  form.input('num_recycles', '4');
  form.input('samples', '6');
  form.render({can_submit: false});
  assert.equal(form.apply(), null);
  form.render({can_submit: true});
  assert.deepEqual(form.events.at(-1).settings, {samples: 6, mode: 2, num_recycles: 4});
  assert.equal(form.events.at(-1).submit_token, undefined);
});

test('Boltz uses the same sampling controls and reserves YAML input for the tile', t => {
  const settings = {samples: 2, seed_count: 1, sampling_steps: 200};
  const tile = editor(t, {settings_only: true, boltz: true, can_submit: true}, settings);
  const canvas = editor(t, {settings_only: true, pipeline_settings: true, boltz: true, can_submit: true,
    prediction: {sample_max: 5, fields: [
      {key: 'seed_count', label: 'Number of seeds', type: 'int', default: 1, min: 1, max: 16},
      {key: 'sampling_steps', label: 'Diffusion steps', type: 'int', default: 200, min: 1, max: 1000},
    ]},
  }, settings);
  assert.equal(tile.apply().textContent, 'Submit');
  assert.equal(canvas.apply(), null);
  assert.ok(tile.control('use_yaml'));
  assert.equal(canvas.control('use_yaml'), null);
  for (const setting of ['sampling_steps', 'seed_count']) {
    assert.equal(canvas.control(setting).max, tile.control(setting).max);
    assert.equal(canvas.control(setting).value, tile.control(setting).value);
  }
});

test('LocalFold retains saved values on rerender and loads the new defaults on an explicit model switch', t => {
  const numeric = (key, min, max) => ({key, label: key, type: 'int', default: min, min, max});
  const af2Models = {key: 'af2_num_models', label: 'AF2 models', type: 'select', default: 1,
    choices: [[1, '1'], [2, '2'], [3, '3'], [4, '4'], [5, 'All 5']]};
  const common = [numeric('num_recycles', 1, 100), numeric('max_msa_seqs', 1, 16384)];
  const prediction = {sample_max: 1000, fields: [...common, numeric('num_sampling_steps', 0, 2000)]};
  const form = editor(t, {
    settings_only: true, pipeline_settings: true, can_submit: true, localfold: true, prediction,
    localfold_model_groups: [['Models', [['openfold3', 'OpenFold3'], ['af2_ptm', 'AF2 pTM']]]],
    localfold_models: {openfold3: {samples: 5}, af2_ptm: {samples: 1, recycles: 3, msa_depth: 512}},
    localfold_profiles: {
      openfold3: {templates: true, prediction},
      af2_ptm: {templates: true, prediction: {sample_max: 1000, fields: [...common, af2Models]}},
    },
  }, {model: 'openfold3', samples: 1, num_recycles: 17, max_msa_seqs: 400, num_sampling_steps: 52, af2_num_models: 1});
  assert.equal(form.find('[data-upload="templates"]'), null);
  form.render({can_submit: false});
  assert.equal(form.control('num_sampling_steps').value, '52');
  assert.equal(form.control('num_recycles').value, '17');
  assert.equal(form.control('max_msa_seqs').value, '400');
  form.input('model', 'af2_ptm', 'change');
  assert.equal(form.control('num_sampling_steps'), null);
  assert.equal(form.control('num_recycles').value, '3');
  assert.equal(form.control('max_msa_seqs').value, '512');
  form.input('af2_num_models', '3', 'change');
  assert.equal(form.events.at(-1).settings.af2_num_models, 3);
  assert.equal(form.events.at(-1).submit_token, undefined);
});

test('legacy RosettaFold3 submits shared settings with its own limits and action', t => {
  const form = editor(t, {settings_only: true, can_submit: true, submit_label: 'Run workflow', prediction: {
    sample_min: 1, sample_max: null,
    fields: [{key: 'num_recycles', label: 'Number of recycles', type: 'int', default: 10, min: 2}],
  }}, {samples: 5, num_recycles: 10});
  assert.equal(form.apply().textContent, 'Run workflow');
  assert.equal(form.control('samples').max, '');
  form.input('num_recycles', '1');
  assert.equal(form.apply().disabled, true);
  form.input('num_recycles', '2');
  form.input('samples', '110');
  form.apply().click();
  assert.deepEqual(form.events.at(-1).settings, {samples: 110, num_recycles: 2});
  assert.ok(form.events.at(-1).submit_token);
});

test('Required controls stay visible and advanced sections retain edits and open state', t => {
  const form = editor(t, {settings_only: true, input_count: 2, can_submit: true, prediction: {
    sample_max: 10, fields: [
      {key: 'accept_terms', type: 'bool', label: 'Terms', required: true, default: false},
      {key: 'hidden', label: 'Hidden', default: 10, hidden: true},
      {key: 'seed_count', label: 'Seeds', type: 'int', default: 1, min: 1},
      {key: 'output_format', label: 'Format', type: 'select', default: 'pdb', choices: [['pdb', 'PDB'], ['mmcif', 'mmCIF']]},
      {key: 'cpu_cores', label: 'Cores', type: 'int', default: 4},
    ]}}, {samples: 2});
  assert.equal(form.control('samples').closest('details'), null);
  assert.equal(form.control('accept_terms').closest('details'), null);
  assert.equal(form.control('hidden'), null);
  assert.equal(form.apply().disabled, true);
  form.control('accept_terms').click();
  assert.equal(form.apply().disabled, false);
  assert.equal(form.control('cpu_cores').closest('details').dataset.section, 'Compute and scheduling');
  assert.equal(form.control('seed_count').closest('details').open, false);
  form.control('seed_count').closest('details').open = true;
  form.input('seed_count', '3');
  form.input('samples', '4');
  form.input('output_format', 'mmcif', 'change');
  assert.equal(form.control('seed_count').closest('details').open, true);
  form.control('seed_count').closest('details').open = false;
  assert.equal(form.find('.request-preview span').textContent, '2 inputs · 4 samples per input · 3 seeds · mmCIF');
  form.apply().click();
  assert.deepEqual(form.events.at(-1).settings, {
    samples: 4, accept_terms: true, hidden: 10, seed_count: 3, output_format: 'mmcif', cpu_cores: 4,
  });
});

test('Empty collections need inputs and do not show a requested output count', t => {
  const form = editor(t, {settings_only: true, input_count: 0, can_submit: false,
    prediction: {fields: []}}, {samples: 5});
  assert.equal(form.find('.request-preview').hidden, true);
  assert.match(form.find('.validation').textContent, /Choose inputs/);
  assert.equal(form.find('.advanced-settings'), null);
  form.render({input_count: 1, can_submit: true});
  assert.equal(form.find('.request-preview span').textContent, '1 input · 5 samples');
});

test('Section warnings use the same bounds as Submit even when step and minimum differ', t => {
  const form = editor(t, {settings_only: true, can_submit: true, prediction: {fields: [
    {key: 'size', type: 'int', label: 'Size', default: 20, min: 1, max: 30, step: 10},
  ]}}, {samples: 1});
  assert.equal(form.find('.section-warning').hidden, true);
  assert.equal(form.apply().disabled, false);
  form.input('size', '31');
  assert.equal(form.find('.section-warning').hidden, false);
  assert.equal(form.apply().disabled, true);
  form.input('size', '30');
  assert.equal(form.find('.section-warning').hidden, true);
  assert.equal(form.apply().disabled, false);
});

test('Compute follows profile and input edits without submitting or modifying settings', t => {
  const fields = [
    {key:'optimization_mode', label:'Mode', type:'select', default:'off', choices:[['off','None'],['big','Big']]},
    {key:'cpu_cores', label:'CPU cores', type:'int', min:1, max:256, default:4},
    {key:'prioritize', label:'Priority', type:'bool', default:false},
  ];
  const form = editor(t, {settings_only:true, can_submit:true, prediction:{fields, gpu_count:{big:2}}},
    {samples:2, cpu_cores:4, optimization_mode:'off'});
  const summary = () => form.find('.compute span').textContent;
  assert.equal(summary(), '4 CPU cores · 1 GPU');
  form.input('optimization_mode', 'big', 'change');
  form.input('cpu_cores','1');
  form.control('prioritize').click();
  assert.equal(summary(), '1 CPU core · 2 GPUs · Priority requested');
  assert.equal(form.events.filter(event => event.submit_token).length, 0);
  form.render({prediction:{fields, gpu_count:{}}});
  assert.equal(summary(), '1 CPU core · 1 GPU · Priority requested');
});

test('Review setting opens the hidden invalid field without submitting', t => {
  const form = editor(t, {settings_only:true, boltz:true, can_submit:true, gpu_count:{big:2}},
    {samples:2, cpu_cores:4, optimization_mode:'big'});
  assert.equal(form.find('.compute span').textContent, '4 CPU cores · 2 GPUs');
  const input = form.control('cpu_cores');
  const panel = input.closest('details');
  form.input('cpu_cores', '1.5');
  assert.equal(form.apply().disabled, true);
  assert.match(form.find('.validation').textContent, /whole number/);
  const review = form.find('.review-setting');
  assert.equal(review.hidden, false);
  assert.equal(panel.open, false);
  review.click();
  assert.equal(panel.open, true);
  assert.equal(input.ownerDocument.activeElement, input);
  assert.equal(form.events.filter(event => event.submit_token).length, 0);
  form.input('cpu_cores', '6');
  assert.equal(form.find('.review-setting').hidden, true);
  assert.equal(form.apply().disabled, false);
  assert.equal(form.find('.compute span').textContent, '6 CPU cores · 2 GPUs');
});

function filledEditor(t) {
  return editor(t, {types: ['protein', 'dna'], examples: true}, {}, {
    cards: [{id: 42, kind: 'protein', value: 'ACDE', copies: 1, plain: true, modifications: []}],
    msa_files: [{name: 'sample.a3m', chain_id: 'A'}],
  });
}

test('Clear lists affected data, leaves it intact on Escape and clears only on confirmation', t => {
  const {find, events} = filledEditor(t);
  const clear = find('[data-action="clear"]');
  clear.click();
  const panel = find('.discard-prompt');
  assert.match(panel.textContent, /inputs.*alignments/);
  const doc = panel.ownerDocument;
  assert.equal(doc.activeElement.textContent, 'Cancel');
  doc.activeElement.dispatchEvent(new doc.defaultView.KeyboardEvent('keydown', {key: 'Escape', bubbles: true}));
  assert.equal(find('.discard-prompt'), null);
  assert.equal(doc.activeElement, clear);
  assert.equal(find('[data-sequence]').value, 'ACDE');
  assert.equal(events.length, 0);
  clear.click();
  find('.confirm').click();
  assert.equal(events.length, 1);
  assert.equal(events[0].cards[0].value, '');
  assert.deepEqual(events[0].msa_files, []);
  assert.equal(events[0].submit_token, undefined);
  find('[data-action="clear"]').click();
  assert.equal(find('.discard-prompt'), null);
});

test('Selecting the current type preserves data, changing type requires a decision', t => {
  const {find, events} = filledEditor(t);
  const choose = kind => {
    find('[data-action="type-menu"]').click();
    find('[data-kind="' + kind + '"]').click();
  };
  choose('protein');
  assert.equal(find('[data-sequence]').value, 'ACDE');
  assert.equal(find('.discard-prompt'), null);
  choose('dna');
  find('.discard-prompt .outline').click();
  assert.equal(find('[data-sequence]').value, 'ACDE');
  assert.equal(events.length, 0);
  choose('dna');
  find('.confirm').click();
  assert.equal(events.at(-1).cards[0].kind, 'dna');
  assert.equal(events.at(-1).cards[0].value, '');
  assert.equal(events.at(-1).submit_token, undefined);
});

test('Loading examples or removing a chain cannot silently replace ongoing edits', t => {
  const {find, events} = filledEditor(t);
  find('[data-action="example"]').click();
  assert.match(find('.discard-prompt').textContent, /Replace/);
  find('[data-action="delete"]').click();
  assert.match(find('.discard-prompt').textContent, /Remove/);
  assert.equal(events.length, 0);
  const field = find('[data-sequence]');
  field.value = 'ACDEF';
  field.dispatchEvent(new field.ownerDocument.defaultView.Event('input', {bubbles: true}));
  assert.equal(find('.discard-prompt'), null);
  find('[data-action="delete"]').click();
  find('.confirm').click();
  assert.equal(events.at(-1).cards[0].value, '');
  assert.equal(events.at(-1).submit_token, undefined);
});

test('A delayed example cannot overwrite newer typing', async t => {
  const {find, events} = filledEditor(t);
  const field = find('[data-sequence]');
  const win = field.ownerDocument.defaultView;
  let finish;
  win.fetch = () => new Promise(resolve => { finish = resolve; });
  find('[data-action="example"]').click();
  find('.confirm').click();
  field.value = 'ACDEF';
  field.dispatchEvent(new win.Event('input', {bubbles: true}));
  finish({json: () => ({'7QF4': {cards: []}})});
  await new Promise(resolve => setImmediate(resolve));
  assert.equal(find('[data-sequence]').value, 'ACDEF');
  assert.equal(events.some(event => event.cards.length === 0), false);
});
