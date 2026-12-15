const assert = require('node:assert/strict');
const {test} = require('node:test');
const {readFileSync} = require('node:fs');
const {resolve} = require('node:path');
const {JSDOM} = require('jsdom');

const assets = resolve(__dirname, '../../mn_molecular_design_studio/components/cofolding_editor');
const source = readFileSync(resolve(assets, 'editor.js'), 'utf8');
const template = readFileSync(resolve(assets, 'index.html'), 'utf8');

function editor(t, capabilities, settings) {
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
      initial: {cards: [], restraints: [], settings}, capabilities: {...capabilities, ...overrides},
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

test('pipeline Apply sends the latest input and preserves numeric choices', t => {
  const form = editor(t, {settings_only: true, pipeline_settings: true, can_submit: true, prediction: {
    sample_min: 2, sample_max: 8, sample_label: 'Samples per candidate', fields: [
      {key: 'mode', label: 'Mode', type: 'select', default: 1, choices: [[1, 'One'], [2, 'Two']]},
      {key: 'num_recycles', label: 'Recycles', type: 'int', default: 3, min: 1, max: 10},
    ],
  }}, {samples: 2, mode: 1, num_recycles: 3});
  assert.equal(form.apply().textContent, 'Apply to pipeline');
  assert.equal(form.control('samples').min, '2');
  form.input('mode', '2', 'change');
  form.input('num_recycles', '3.5');
  assert.equal(form.apply().disabled, true);
  form.input('num_recycles', '4');
  form.input('samples', '6');
  form.render({can_submit: false});
  assert.equal(form.apply().disabled, true);
  form.render({can_submit: true});
  form.apply().click();
  assert.deepEqual(form.events.at(-1).settings, {samples: 6, mode: 2, num_recycles: 4});
  assert.ok(form.events.at(-1).submit_token);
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
  assert.equal(canvas.apply().textContent, 'Apply to pipeline');
  assert.ok(tile.control('use_yaml'));
  assert.equal(canvas.control('use_yaml'), null);
  for (const setting of ['sampling_steps', 'seed_count']) {
    assert.equal(canvas.control(setting).max, tile.control(setting).max);
    assert.equal(canvas.control(setting).value, tile.control(setting).value);
  }
});

test('LocalFold canvas switches models without resetting saved numbers or showing upload controls', t => {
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
  form.input('model', 'af2_ptm', 'change');
  assert.equal(form.control('num_sampling_steps'), null);
  assert.equal(form.control('num_recycles').value, '17');
  assert.equal(form.control('max_msa_seqs').value, '400');
  form.input('af2_num_models', '3', 'change');
  form.apply().click();
  assert.equal(form.events.at(-1).settings.af2_num_models, 3);
  assert.equal(form.events.at(-1).settings.num_sampling_steps, 52);
  assert.ok(form.events.at(-1).submit_token);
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
