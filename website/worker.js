let compiled, engine, read, told, shown, settled = new Map(), files = new Map(), open = [], made = new Map();
const text = new TextEncoder(), LARGEST = 512 * 2 ** 20, RUN = 16 * 2 ** 20;
const bytes = (at, n) => new Uint8Array(engine.memory.buffer, at, n);
const words = (at, n) => new TextDecoder().decode(bytes(at, n));
const packed = file => new Blob(file.runs.sort((a, b) => a.at - b.at).flatMap(r => r.parts));
const disk = {
  open: (at, n) => { const file = files.get(words(at, n)); return file ? open.push(file) - 1 : -1; },
  size: id => open[id].size,
  saved: id => Math.floor((open[id].lastModified ?? 0) / 1000),
  pull: (id, from, to, n) => {
    try {
      const got = new Uint8Array(new FileReaderSync().readAsArrayBuffer(open[id].slice(from, from + n)));
      bytes(to, got.length).set(got);
      read += got.length;
      if (performance.now() - told > 150) { told = performance.now(); postMessage({ step: read }); }
      return got.length;
    } catch { return -1; }
  },
  make: (at, n) => { const file = { runs: [] }; made.set(words(at, n), file); return open.push(file) - 1; },
  push: (id, from, at, n) => {
    const { runs } = open[id];
    let run = runs.at(-1);
    if (run?.at + run?.size !== from) runs.push(run = { at: from, size: 0, loose: 0, parts: [] });
    run.parts.push(bytes(at, n).slice());
    run.size += n;
    run.loose += n;
    if (run.loose > RUN) { run.parts = [new Blob(run.parts)]; run.loose = 0; }
  },
  renamed: (a, n, b, m) => { const from = words(a, n), file = made.get(from); if (!file) return -1; made.delete(from); files.set(words(b, m), packed(file)); return 0; },
  progress: (done, whole) => { if (performance.now() - (shown ?? 0) > 200) { shown = performance.now(); postMessage({ tried: done, whole }); } },
  settled: (tag, start, end) => settled.get(`${tag >>> 0} ${start} ${end}`) ?? -3,
  hit: (tag, start, end, change, sure) => postMessage({ hunt: `${tag >>> 0} ${start} ${end}`, change, sure }),
  swept: (tag, start, end) => postMessage({ hunt: `${tag >>> 0} ${start} ${end}`, swept: true }),
  removed: (at, n) => made.delete(words(at, n)) ? 0 : -1,
};
const start = () => { open = []; engine = new WebAssembly.Instance(compiled, { disk }).exports; };
const put = data => { const at = engine.reserve(data.length); bytes(at, data.length).set(data); return [at, data.length]; };
const say = line => put(text.encode(line));
const out = () => bytes(engine.output_at(), engine.output_len()).slice();
const note = () => words(engine.note_at(), engine.note_len());
const reasons = () => words(engine.detail_at(), engine.detail_len());

const jobs = {
  async bare({ file }) {
    const good = engine.bare(...put(new Uint8Array(await file.arrayBuffer())));
    return { good, blob: new Blob([out()], { type: file.type }) };
  },
  find({ file }) {
    files = new Map([['card', file]]);
    return { good: engine.find(...say('card')), note: note() };
  },
  protect({ list, base, target, percent }) {
    files = new Map(list);
    const good = engine.protect(...say(base), ...say(list.map(f => f[0]).join('\n')), ...say(target), percent);
    return { good, note: note(), blob: files.get(target) };
  },
  inspect({ list, spare }) {
    files = new Map(list);
    return { good: engine.inspect(...say(spare)), note: note() };
  },
  restore({ which }) {
    const good = engine.restore(which, ...say('restored'));
    const blob = files.get('restored');
    files.delete('restored');
    return { good, note: note(), blob };
  },
};

onmessage = async ({ data }) => {
  if (data.compiled) { compiled = data.compiled; return; }
  if (data.job) {
    read = told = 0;
    try {
      if (!engine) start();
      postMessage({ done: true, ...await jobs[data.job](data) });
    } catch {
      engine = null;
      postMessage({ done: true, good: 0, note: 'it stopped unexpectedly' });
    }
    return;
  }
  const answer = (state, note = '', out = new Uint8Array(), more = 0, detail = null) => postMessage({ id: data.id, state, note, out, more, detail, memory: engine?.memory.buffer.byteLength }, [out.buffer]);
  settled = new Map(data.settled);
  const others = data.others ?? [];
  if (data.file.size > LARGEST || others.reduce((n, f) => n + f.size, 0) > LARGEST) return answer(7, 'It is larger than 512 MB. The program for your computer can go further.');
  try {
    if (!engine) start();
    const extra = others.length ? new Uint8Array(await new Blob(others.flatMap(f => [new Uint32Array([f.size]), f])).arrayBuffer()) : text.encode(data.password ?? '');
    const file = put(new Uint8Array(await data.file.arrayBuffer()));
    engine.sit(data.seat ?? 0, data.seats ?? 1, data.quick ? 1 : 0);
    const state = engine.repair(...file, ...say(data.ending), ...put(extra), data.password === undefined ? 0 : 1, data.draw || 0);
    const [result, words, more] = [out(), note(), engine.more()];
    answer(state, words, result, more, JSON.parse(`{${reasons()}}`));
    if (engine.memory.buffer.byteLength > 400e6) engine = null;
  } catch (e) {
    engine = null;
    e?.name === 'NotReadableError' ? answer(6) : answer(4, 'the repair stopped unexpectedly');
  }
};
