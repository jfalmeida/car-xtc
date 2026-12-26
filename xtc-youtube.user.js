// ==UserScript==
// @name         XTC for YouTube
// @namespace    xtc-car-test
// @version      2.2
// @description  Applies measured crosstalk-cancellation filters to YouTube, with instant and blind A/B/C
// @match        https://www.youtube.com/*
// @match        https://m.youtube.com/*
// @match        https://music.youtube.com/*
// @grant        GM_getValue
// @grant        GM_setValue
// @downloadURL  https://raw.githubusercontent.com/jfalmeida/car-xtc/main/xtc-youtube.user.js
// @updateURL    https://raw.githubusercontent.com/jfalmeida/car-xtc/main/xtc-youtube.user.js
// @noframes
// ==/UserScript==
(() => {
  'use strict';
  let filter = null, ctx = null, graph = null, mode = 0, blind = null, open = true, clipAt = 0, late = 0, ref = null, calm = 0;
  const trimBy = Object.assign({ t: 0, g: 0, c: 0 }, GM_getValue('trim', {}));   // by ear: t samples and g dB, right side against left; c dB, centre
  let noise = null;                                                               // test noise: { side, stop() }
  const hooked = new WeakMap();

  // ---------- filter file ----------
  function parse(text) {
    const j = JSON.parse(text);
    if (j.type !== 'xtc-filter' || j.fs !== 48000) throw new Error('não é um filtro XTC');
    if (j.version !== 2) throw new Error('filtro antigo, importa um novo');
    const modes = j.modes.map(m => {
      if (!m.ir) return { label: String(m.label), gain: m.gain, ir: null };   // untouched sound
      const b = atob(m.ir), u = new Uint8Array(b.length);
      for (let i = 0; i < b.length; i++) u[i] = b.charCodeAt(i);
      const f = new Float32Array(u.buffer);
      if (!f.length || f.length % 4 || !f.every(Number.isFinite)) throw new Error('ficheiro estragado');
      return { label: String(m.label), gain: m.gain, ir: f };                 // 4 blocks: L>L, L>R, R>L, R>R
    });
    if (modes.length < 2 || modes.length > 8) throw new Error('número de modos errado');
    return { name: String(j.name), delay: j.delay, modes };
  }

  // ---------- audio: video > in > (delay | convolver, one per mode) > own gain > out ----------
  // Only the branch in use is connected. A new one runs silently for WARM seconds, then they crossfade.
  const WARM = 0.25;
  let turn = 0;
  function build() {
    if (!ctx) ctx = new AudioContext({ sampleRate: 48000, latencyHint: 'playback' });
    if (noise) noise.stop();
    if (graph) { graph.input.disconnect(); graph.out.disconnect(); }
    const input = new GainNode(ctx, { channelCount: 2, channelCountMode: 'explicit' }), out = new GainNode(ctx), g = [], n = [];
    const music = new GainNode(ctx); music.connect(input);
    const mid = centre(input);
    filter.modes.forEach((f, m) => {
      if (!f.ir) n[m] = new DelayNode(ctx, { maxDelayTime: 1, delayTime: filter.delay / 48000 });
      else {
        const len = f.ir.length / 4, buf = ctx.createBuffer(4, len, 48000);
        for (let c = 0; c < 4; c++) buf.copyToChannel(f.ir.slice(c * len, (c + 1) * len), c);
        n[m] = ctx.createConvolver(); n[m].normalize = false; n[m].buffer = buf;
      }
      g[m] = new GainNode(ctx, { gain: m === mode ? f.gain : 0 });
      n[m].connect(g[m]);
    });
    // Filtered modes pass through the fine tuning; the untouched sound does not.
    const split = new ChannelSplitterNode(ctx, { numberOfOutputs: 2 }), merge = new ChannelMergerNode(ctx, { numberOfInputs: 2 });
    const side = [0, 1].map(c => {
      const d = new DelayNode(ctx, { maxDelayTime: 0.01 }), a = new GainNode(ctx);
      split.connect(d, c); d.connect(a); a.connect(merge, 0, c); return { d, a };
    });
    filter.modes.forEach((f, m) => g[m].connect(f.ir ? split : out)); merge.connect(out);
    const an = new AnalyserNode(ctx, { fftSize: 2048 });
    out.connect(an); out.connect(ctx.destination);
    graph = { input, music, mid, out, g, n, an, side }; feed(mode).connect(n[mode]); applyTrim(); turn++; late = 0; ref = null;
  }
  // Scales what both channels share (mostly the voice) and leaves their difference alone: L' = aL + bR, R' = bL + aR.
  function centre(input) {
    const s = new ChannelSplitterNode(ctx, { numberOfOutputs: 2 }), out = new ChannelMergerNode(ctx, { numberOfInputs: 2 });
    const own = [], cross = [];
    input.connect(s);
    for (const c of [0, 1]) {
      own[c] = new GainNode(ctx); cross[c] = new GainNode(ctx, { gain: 0 });
      s.connect(own[c], c).connect(out, 0, c); s.connect(cross[c], c).connect(out, 0, 1 - c);
    }
    return { out, own, cross };
  }
  const feed = m => filter.modes[m].ir ? graph.mid.out : graph.input;     // the untouched sound skips the centre control
  function applyTrim() {
    if (!graph) return;
    const v = noise ? 1 : 10 ** (trimBy.c / 20);      // off during the test noise, which must stay on one side
    graph.mid.own.forEach(p => p.gain.setTargetAtTime((v + 1) / 2, ctx.currentTime, 0.02));
    graph.mid.cross.forEach(p => p.gain.setTargetAtTime((v - 1) / 2, ctx.currentTime, 0.02));
    // whole samples only, so the delay does not dull the treble; the louder side is lowered, so nothing clips
    [[Math.max(-trimBy.t, 0), Math.max(-trimBy.g, 0)], [Math.max(trimBy.t, 0), Math.max(trimBy.g, 0)]].forEach(([t, g], c) => {
      graph.side[c].d.delayTime.value = t / 48000;
      graph.side[c].a.gain.setTargetAtTime(10 ** (-g / 20), ctx.currentTime, 0.02);
    });
  }
  function mainVideo() {
    const v = [...document.querySelectorAll('video')].filter(e => e.currentSrc || e.src);
    return v.find(e => !e.paused && !e.muted) || v.find(e => !e.paused) || v[0];
  }
  function hook() {
    const v = mainVideo();
    if (!v || !filter) return !!v;
    if (!graph) build();
    let s = hooked.get(v);
    if (!s) { s = { node: ctx.createMediaElementSource(v), to: null }; hooked.set(v, s); }
    if (s.to !== graph.music) { s.node.disconnect(); s.node.connect(graph.music); s.to = graph.music; }
    return true;
  }
  function select(m) {
    mode = m;
    if (!filter) return say('Importa primeiro o filtro');
    try {
      if (!hook() && !noise) return say('Abre um vídeo primeiro');
      ctx.resume();
      const G = graph, me = ++turn;
      feed(m).connect(G.n[m]);
      setTimeout(() => {
        if (me !== turn || G !== graph) return;
        const t = ctx.currentTime;
        for (const k of G.g.keys()) {
          const p = G.g[k].gain;
          p.cancelScheduledValues(t); p.setValueAtTime(p.value, t); p.linearRampToValueAtTime(k === m ? filter.modes[k].gain : 0, t + 0.03);
        }
        setTimeout(() => {
          if (me !== turn || G !== graph) return;
          for (const k of G.n.keys()) if (k !== m) try { feed(k).disconnect(G.n[k]); } catch (e) { /* was not connected */ }
        }, 300);
      }, WARM * 1000);
      say(noise ? hint() : filter.name);
    } catch (e) { say('Erro: ' + e.message); }
    draw();
  }

  // ---------- test noise: one channel only, 300-3000 Hz, where the filters work ----------
  const hint = () => 'Ruído só no canal ' + (noise.side ? 'direito' : 'esquerdo') + '. Separado: deve ouvir-se ao lado da cabeça. Sala 30°: à frente, a uns 30°. Original: no altifalante.';
  function playNoise(side) {
    if (!filter) return say('Importa primeiro o filtro');
    const again = noise && noise.side === side;
    if (noise) noise.stop();
    if (again) { say(filter.name); return draw(); }
    if (!graph) build();
    ctx.resume();
    const b = ctx.createBuffer(1, 48000 * 5, 48000), x = b.getChannelData(0);
    for (let i = 0; i < x.length; i++) x[i] = Math.random() * 2 - 1;
    const src = new AudioBufferSourceNode(ctx, { buffer: b, loop: true }), to = new ChannelMergerNode(ctx, { numberOfInputs: 2 });
    const last = [['highpass', 300], ['highpass', 300], ['lowpass', 3000], ['lowpass', 3000]].reduce(
      (p, [type, frequency]) => p.connect(new BiquadFilterNode(ctx, { type, frequency, Q: 0.7 })), src);
    last.connect(new GainNode(ctx, { gain: 0.4 })).connect(to, 0, side); to.connect(graph.input);
    graph.music.gain.value = 0; src.start();
    const G = graph;
    noise = { side, stop() { src.stop(); to.disconnect(); G.music.gain.value = 1; noise = null; if (graph === G) applyTrim(); } };
    applyTrim(); say(hint());
    draw();
  }

  // ---------- panel (no innerHTML: YouTube forbids it) ----------
  const el = (tag, css, text) => { const e = document.createElement(tag); e.style.cssText = css; if (text) e.textContent = text; return e; };
  const BTN = 'all:unset;box-sizing:border-box;min-width:44px;height:40px;line-height:40px;padding:0 12px;text-align:center;border-radius:8px;cursor:pointer;font:600 14px/40px sans-serif;color:#fff;background:#3a3f47;';
  const box = el('div', 'position:fixed;left:8px;bottom:72px;z-index:2147483647;background:#15181dee;color:#fff;border-radius:12px;padding:8px;font:13px sans-serif;max-width:calc(100vw - 32px);');
  box.id = 'xtc-panel';
  const row = el('div', 'display:flex;gap:6px;flex-wrap:wrap;'), row2 = el('div', 'display:flex;gap:6px;flex-wrap:wrap;margin-top:6px;'), msg = el('div', 'margin:6px 4px 0;color:#c8ced8;');
  const title = el('button', BTN + 'background:#0b6e5f;', '☰'), btnBox = el('div', 'display:contents');
  let btns = [];
  const bBlind = el('button', BTN), bLoad = el('button', BTN, 'Importar filtro'), bNoise = ['Ruído esq.', 'Ruído dir.'].map(t => el('button', BTN, t)), file = el('input', 'display:none');
  file.type = 'file';
  row.append(title, btnBox); row2.append(bBlind, ...bNoise, bLoad, file);
  bNoise.forEach((b, i) => { b.onclick = () => { try { playNoise(i); } catch (e) { say('Erro: ' + e.message); } }; });
  // The delay slider moves the voice left (right side later) or right (right side earlier).
  const row3 = el('div', 'margin-top:6px;'), sliders = [
    ['t', 8, 1, 'Voz para a direita ou esquerda (tempo)'], ['g', 4, 0.5, 'Voz para a direita ou esquerda (nível)'],
    ['c', 6, 0.5, 'Centro: menos dá mais espaço, com vozes mais recuadas'],
  ].map(([k, lim, step, label]) => {
    const flip = k === 'c' ? 1 : -1, zero = k === 'c' ? 'normal' : 'centro', arrow = v => k === 'c' ? '' : v > 0 ? ' →' : ' ←';
    const l = el('label', 'display:block;margin:4px 4px 0;'), s = el('input', 'display:block;width:100%;height:32px;margin:0;');
    Object.assign(s, { type: 'range', min: -lim, max: k === 'c' ? 0 : lim, step }); s.value = flip * trimBy[k];
    const name = () => { const v = flip * trimBy[k]; l.firstChild.data = label + ': ' + (v ? (k === 'c' ? v : Math.abs(v)) + (k === 't' ? ' passos' : ' dB') + arrow(v) : zero); };
    l.append('', s); name();
    s.oninput = () => { trimBy[k] = flip * Number(s.value) || 0; name(); applyTrim(); GM_setValue('trim', { ...trimBy }); };
    s.ondblclick = () => { s.value = 0; s.oninput(); };
    row3.append(l); return s;
  });
  box.append(row, row2, row3, msg);
  const say = t => { msg.textContent = t; };
  function draw() {
    const all = filter ? filter.modes.map((_, i) => i) : [], list = blind || all;
    if (btns.length !== all.length) {
      btns = all.map(i => { const b = el('button', BTN); b.onclick = () => select(blind ? blind[i] : i); return b; });
      btnBox.replaceChildren(...btns);
    }
    btns.forEach((b, i) => {
      b.textContent = blind ? 'ABCDEFGH'[i] : filter.modes[i].label;
      const on = !!graph && list[i] === mode;
      b.style.background = on ? '#e8eaed' : '#3a3f47'; b.style.color = on ? '#111' : '#fff';
      b.setAttribute('aria-pressed', on); b.style.display = open ? '' : 'none';
    });
    bNoise.forEach((b, i) => { const on = !!noise && noise.side === i; b.style.background = on ? '#e8eaed' : '#3a3f47'; b.style.color = on ? '#111' : '#fff'; b.setAttribute('aria-pressed', on); });
    bBlind.textContent = blind ? 'Revelar' : 'Modo cego';
    row2.style.display = open ? 'flex' : 'none'; row3.style.display = open ? '' : 'none'; msg.style.display = open ? '' : 'none';
  }
  title.setAttribute('aria-label', 'Mostrar ou esconder o painel XTC');
  title.onclick = () => { open = !open; draw(); };
  bBlind.onclick = () => {
    if (!filter) return say('Importa primeiro o filtro');
    if (blind) { const t = blind.map((m, i) => 'ABCDEFGH'[i] + ' = ' + filter.modes[m].label).join(', '); blind = null; draw(); say(t); return; }
    blind = filter.modes.map((_, i) => i);
    for (let i = blind.length - 1; i > 0; i--) { const j = crypto.getRandomValues(new Uint32Array(1))[0] % (i + 1); [blind[i], blind[j]] = [blind[j], blind[i]]; }
    select(blind[0]);
  };
  bLoad.onclick = () => file.click();
  file.onchange = async () => {
    const f = file.files[0]; file.value = '';
    if (!f) return;
    try {
      const text = await f.text(); filter = parse(text); GM_setValue('filter', text);
      mode = 0; blind = null; draw();
      if (graph) build();
      select(mode); say('Carregado: ' + filter.name);
    } catch (e) { say('Não deu: ' + e.message); }
  };

  // ---------- keep up with the page ----------
  // Counts dropouts: when the audio engine misses a deadline, its clock falls behind the real one.
  const buf = new Float32Array(2048);
  function watch() {
    if (ctx.state !== 'running' || document.hidden) { ref = null; return; }
    const lag = performance.now() / 1000 - ctx.currentTime;
    if (ref === null || lag < ref) ref = lag;
    else if (lag - ref > 0.03) { if (++calm >= 2) { late++; ref = lag; calm = 0; } return; }
    calm = 0;
    if (late && !noise) say(filter.name + ' · saltos: ' + late);
  }
  setInterval(() => {
    if (!box.isConnected && document.body) document.body.append(box);
    if (!graph) return;
    try { hook(); } catch (e) { say('Erro: ' + e.message); }
    watch();
    graph.an.getFloatTimeDomainData(buf);
    if (buf.some(x => Math.abs(x) > 1)) { clipAt = Date.now(); title.style.background = '#b3261e'; }
    else if (Date.now() - clipAt > 3000) title.style.background = '#0b6e5f';
  }, 500);
  const saved = GM_getValue('filter', '');
  if (saved) try { filter = parse(saved); } catch (e) { filter = null; }
  say(filter ? filter.name + ': toca num botão' : 'Importa o filtro para começar');
  draw();
})();
