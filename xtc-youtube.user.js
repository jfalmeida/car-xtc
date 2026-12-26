// ==UserScript==
// @name         XTC for YouTube
// @namespace    xtc-car-test
// @version      1.1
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
  const MODES = ['original', 'soft', 'strong'], NAMES = { original: 'Original', soft: 'Suave', strong: 'Forte' };
  let filter = null, ctx = null, graph = null, mode = 'original', blind = null, open = true, clipAt = 0, late = 0, ref = null, calm = 0;
  const hooked = new WeakMap();

  // ---------- filter file ----------
  function parse(text) {
    const j = JSON.parse(text);
    if (j.type !== 'xtc-filter' || j.fs !== 48000) throw new Error('não é um filtro XTC');
    const out = { name: String(j.name), delay: j.delay, original: { gain: j.original.gain } };
    for (const m of ['soft', 'strong']) {
      const b = atob(j[m].ir), u = new Uint8Array(b.length);
      for (let i = 0; i < b.length; i++) u[i] = b.charCodeAt(i);
      const f = new Float32Array(u.buffer);
      if (!f.length || f.length % 4 || !f.every(Number.isFinite)) throw new Error('ficheiro estragado');
      out[m] = { gain: j[m].gain, ir: f };          // 4 blocks: L>L, L>R, R>L, R>R
    }
    return trim(out);
  }
  // Drops the near-silent ends of the filters (under -70 dB of their energy), so the phone has less to compute.
  function trim(f) {
    let lead = f.delay, end = 0;
    for (const m of ['soft', 'strong']) {
      const ir = f[m].ir, len = ir.length / 4, e = new Float64Array(len);
      for (let i = 0; i < ir.length; i++) e[i % len] += ir[i] * ir[i];
      const lim = e.reduce((a, b) => a + b, 0) * 1e-7;
      let a = 0, b = len, s = 0;
      while (a < len && (s += e[a]) < lim) a++;
      s = 0; while (b > a + 1 && (s += e[b - 1]) < lim) b--;
      lead = Math.min(lead, a); end = Math.max(end, b);
    }
    for (const m of ['soft', 'strong']) {
      const ir = f[m].ir, len = ir.length / 4, n = end - lead, o = new Float32Array(4 * n);
      for (let c = 0; c < 4; c++) o.set(ir.subarray(c * len + lead, c * len + end), c * n);
      f[m].ir = o;
    }
    f.delay -= lead; f.taps = end - lead;
    return f;
  }

  // ---------- audio: video > in > (delay | convolver | convolver) > own gain > out ----------
  // Only the branch in use is connected. A new one runs silently for WARM seconds, then they crossfade.
  const WARM = 0.25;
  let turn = 0;
  function build() {
    if (!ctx) ctx = new AudioContext({ sampleRate: 48000, latencyHint: 'playback' });
    if (graph) { graph.input.disconnect(); graph.out.disconnect(); }
    const input = new GainNode(ctx, { channelCount: 2, channelCountMode: 'explicit' }), out = new GainNode(ctx), g = {}, n = {};
    for (const m of MODES) {
      if (m === 'original') n[m] = new DelayNode(ctx, { maxDelayTime: 1, delayTime: filter.delay / 48000 });
      else {
        const len = filter[m].ir.length / 4, buf = ctx.createBuffer(4, len, 48000);
        for (let c = 0; c < 4; c++) buf.copyToChannel(filter[m].ir.slice(c * len, (c + 1) * len), c);
        n[m] = ctx.createConvolver(); n[m].normalize = false; n[m].buffer = buf;
      }
      g[m] = new GainNode(ctx, { gain: m === mode ? filter[m].gain : 0 });
      n[m].connect(g[m]).connect(out);
      if (m === mode) input.connect(n[m]);
    }
    const an = new AnalyserNode(ctx, { fftSize: 2048 });
    out.connect(an); out.connect(ctx.destination);
    graph = { input, out, g, n, an }; turn++; late = 0; ref = null;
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
    if (s.to !== graph.input) { s.node.disconnect(); s.node.connect(graph.input); s.to = graph.input; }
    return true;
  }
  function select(m) {
    mode = m;
    if (!filter) return say('Importa primeiro o filtro');
    try {
      if (!hook()) return say('Abre um vídeo primeiro');
      ctx.resume();
      const G = graph, me = ++turn;
      G.input.connect(G.n[m]);
      setTimeout(() => {
        if (me !== turn || G !== graph) return;
        const t = ctx.currentTime;
        for (const k of MODES) {
          const p = G.g[k].gain;
          p.cancelScheduledValues(t); p.setValueAtTime(p.value, t); p.linearRampToValueAtTime(k === m ? filter[k].gain : 0, t + 0.03);
        }
        setTimeout(() => {
          if (me !== turn || G !== graph) return;
          for (const k of MODES) if (k !== m) try { G.input.disconnect(G.n[k]); } catch (e) { /* was not connected */ }
        }, 300);
      }, WARM * 1000);
      say(filter.name);
    } catch (e) { say('Erro: ' + e.message); }
    draw();
  }

  // ---------- panel (no innerHTML: YouTube forbids it) ----------
  const el = (tag, css, text) => { const e = document.createElement(tag); e.style.cssText = css; if (text) e.textContent = text; return e; };
  const BTN = 'all:unset;box-sizing:border-box;min-width:44px;height:40px;line-height:40px;padding:0 12px;text-align:center;border-radius:8px;cursor:pointer;font:600 14px/40px sans-serif;color:#fff;background:#3a3f47;';
  const box = el('div', 'position:fixed;left:8px;bottom:72px;z-index:2147483647;background:#15181dee;color:#fff;border-radius:12px;padding:8px;font:13px sans-serif;max-width:calc(100vw - 32px);');
  box.id = 'xtc-panel';
  const row = el('div', 'display:flex;gap:6px;flex-wrap:wrap;'), row2 = el('div', 'display:flex;gap:6px;margin-top:6px;'), msg = el('div', 'margin:6px 4px 0;color:#c8ced8;');
  const title = el('button', BTN + 'background:#0b6e5f;', 'XTC'), btns = MODES.map(() => el('button', BTN));
  const bBlind = el('button', BTN), bLoad = el('button', BTN, 'Importar filtro'), file = el('input', 'display:none');
  file.type = 'file';
  row.append(title, ...btns); row2.append(bBlind, bLoad, file); box.append(row, row2, msg);
  const say = t => { msg.textContent = t; };
  function draw() {
    const list = blind || MODES;
    btns.forEach((b, i) => {
      b.textContent = blind ? 'ABC'[i] : NAMES[MODES[i]];
      const on = !!graph && list[i] === mode;
      b.style.background = on ? '#e8eaed' : '#3a3f47'; b.style.color = on ? '#111' : '#fff';
      b.setAttribute('aria-pressed', on); b.style.display = open ? '' : 'none';
    });
    bBlind.textContent = blind ? 'Revelar' : 'Modo cego';
    row2.style.display = open ? 'flex' : 'none'; msg.style.display = open ? '' : 'none';
  }
  title.onclick = () => { open = !open; draw(); };
  btns.forEach((b, i) => { b.onclick = () => select((blind || MODES)[i]); });
  bBlind.onclick = () => {
    if (blind) { const t = blind.map((m, i) => 'ABC'[i] + ' = ' + NAMES[m]).join(', '); blind = null; draw(); say(t); return; }
    blind = [...MODES];
    for (let i = 2; i > 0; i--) { const j = crypto.getRandomValues(new Uint32Array(1))[0] % (i + 1); [blind[i], blind[j]] = [blind[j], blind[i]]; }
    select(blind[0]);
  };
  bLoad.onclick = () => file.click();
  file.onchange = async () => {
    const f = file.files[0]; file.value = '';
    if (!f) return;
    try {
      const text = await f.text(); filter = parse(text); GM_setValue('filter', text);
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
    if (late) say(filter.name + ' · saltos: ' + late);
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
