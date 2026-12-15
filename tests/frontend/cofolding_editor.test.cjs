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
  return {events, render, control, apply, input};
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
