let hireHelper;

function helper() {
  const worker = hireHelper();
  let done, step;
  worker.onmessage = ({ data }) => data.done ? done(data) : step?.(data.step);
  worker.onerror = () => done({ good: 0, note: 'it stopped unexpectedly' });
  return { ask: (data, moved) => new Promise(yes => { done = yes; step = moved; worker.postMessage(data); }), end: () => worker.terminate() };
}

const tell = words => { if (items.length) toast(words, null, null, false, /%$/.test(words) ? 0 : 12000); else { $('news').textContent = words; $('news').hidden = !words; } };
const share = (word, size) => done => tell(`${word} ${Math.min(99, Math.floor(100 * done / Math.max(1, size)))}%`);
const total = found => found.reduce((n, f) => n + f.file.size, 0);

function begin() {
  ready ??= (async () => {
    const packed = Uint8Array.from(atob($('engine').textContent), c => c.charCodeAt(0));
    const wasm = await new Response(new Blob([packed]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
    const compiled = await WebAssembly.compile(wasm);
    const code = URL.createObjectURL(new Blob([$('worker').textContent], { type: 'text/javascript' }));
    const hire = slot => {
      slot.worker = new Worker(code);
      slot.worker.postMessage({ compiled });
      slot.worker.onmessage = ({ data }) => {
        if (slot.team) return slot.team.hear(slot, data);
        if (!('tried' in data)) return finish(slot, data.state, data.out, data.note, data.more, data.detail);
        if (!slot.item) return;
        clearTimeout(slot.timer);
        slot.timer = setTimeout(slot.late, LIMIT);
        slot.item.began ??= performance.now();
        slot.item.tried = data;
        if (slot.item === here) told(here);
        rows();
      };
      slot.worker.onerror = () => { if (slot.team) return slot.team.end({ state: 4, out: new Uint8Array(), note: '' }); slot.worker.terminate(); hire(slot); finish(slot, 4, new Uint8Array(), ''); };
    };
    hireHelper = () => { const worker = new Worker(code); worker.postMessage({ compiled }); return worker; };
    pool = Array.from({ length: Math.min(9, Math.max(1, (navigator.hardwareConcurrency || 4) - 1)) }, () => ({}));
    pool.forEach(slot => { slot.hire = () => hire(slot); slot.hire(); });
  })();
  return ready;
}

function finish(slot, state, out, note = '', more = 0, detail = null) {
  clearTimeout(slot.timer);
  const item = slot.item;
  slot.item = null;
  if (item) spent(item);
  if (more && [4, 9].includes(state) && items.includes(item)) {
    item.state = 'waiting';
    hard.push(item);
  } else close(item, state, out, note, detail);
  feed();
  draw();
}

const spent = item => { item.took = (item.took ?? 0) + (performance.now() - item.since) / 1000; };

function close(item, state, out, note, detail) {
  if (item) item.password = undefined;
  if (item && items.includes(item)) {
    item.state = STATES[state];
    item.note = note;
    item.detail = detail;
    item.jpg = out[0] === 255 && out[1] === 216 && out[2] === 255 && !/\.(jpe?g|jpe|jfif)$/i.test(item.path);
    item.zip = out[0] === 80 && out[1] === 75 && /\.rar$/i.test(item.path);
    item.out = out.length ? new Blob([out], { type: item.jpg ? 'image/jpeg' : /\.svg$/i.test(item.path) ? 'image/svg+xml' : item.file.type || 'application/octet-stream' }) : null;
    item.spots = null;
    item.places = null;
    item.thumb = null;
    if (item.found && !item.out) item.out = item.file;
    if ($('bare').checked) undress(item);
    if (item.older && (item.out || item.state === 'damaged')) older(item);
    if (item === here) show(item);
    else if (!chosenByHand && REPAIRED.includes(item.state) && inFolder(item.path, at) && !roomAt(at)) { chosenByHand = true; pick(item); jump = true; }
  }
}

const TOGETHER = 1200;

function crew(size) {
  const mb = size / 1e6, each = 60 + 26 * mb;
  return Math.max(1, Math.min(8, Math.floor(TOGETHER / each)));
}

function gather(item) {
  const slots = pool.slice(pool.length > 2 ? 1 : 0).slice(0, crew(item.file.size)), settled = new Map();
  let hunts, answers, tried, late;
  const leave = () => { clearTimeout(late); slots.forEach(s => { s.worker.terminate(); s.team = s.item = null; s.hire(); }); };
  const wait = () => { clearTimeout(late); late = setTimeout(() => team?.end({ state: 5, out: new Uint8Array(), note: '' }), LIMIT); };
  const go = () => {
    hunts = new Map(); answers = new Map(); tried = new Map();
    slots.forEach((s, seat) => {
      s.item = item; s.team = team;
      s.worker.postMessage({ id: 0, file: item.file, others: item.others, password: item.password, draw: item.draw, ending: cut(item.path)[1].slice(1).toLowerCase(), seat, seats: slots.length, settled });
    });
    wait();
  };
  const settle = (key, value) => { settled.set(key, value); leave(); go(); };
  const agree = found => found.length === 1 ? found[0] : -2;
  team = {
    item,
    size: slots.length,
    end(data) { leave(); team = null; spent(item); close(item, data.state, data.out, data.note, data.detail); feed(); draw(); },
    stop() { leave(); team = null; },
    hear(slot, data) {
      wait();
      if ('tried' in data) {
        tried.set(slot, data.tried);
        item.began ??= performance.now();
        item.tried = { tried: [...tried.values()].reduce((a, b) => a + b, 0) / slots.length, whole: data.whole };
        if (item === here) told(here);
        return rows();
      }
      if ('hunt' in data) {
        const hunt = hunts.get(data.hunt) ?? { found: new Set(), done: new Set() };
        hunts.set(data.hunt, hunt);
        if (data.swept) hunt.done.add(slot); else hunt.found.add(data.change);
        if (data.sure) return settle(data.hunt, data.change);
        if (hunt.done.size === slots.length) {
          if (hunt.found.size) return settle(data.hunt, agree([...hunt.found]));
          settled.set(data.hunt, -1);
        }
        return;
      }
      answers.set(slot, data);
      if (answers.size < slots.length) return;
      for (const [key, hunt] of hunts) if (hunt.found.size && !settled.has(key)) return settle(key, agree([...hunt.found]));
      team.end(data);
    },
  };
  item.state = 'working';
  item.tried = item.began = null;
  item.since = performance.now();
  go();
}

function feed() {
  for (const slot of pool) {
    if (slot.item) continue;
    const item = queue.shift();
    if (!item) break;
    slot.item = item;
    item.state = 'working';
    slot.late = () => { slot.worker.terminate(); slot.hire(); finish(slot, 5, new Uint8Array()); };
    slot.timer = setTimeout(slot.late, LIMIT);
    item.tried = item.began = null;
    item.since = performance.now();
    slot.worker.postMessage({ id: 0, file: item.file, others: item.others, password: item.password, draw: item.draw, ending: cut(item.path)[1].slice(1).toLowerCase(), quick: true });
  }
  if (!team && hard.length && !queue.length && pool.every(s => !s.item)) gather(hard.shift());
}

function undress(item) {
  if (item.found || item.saved || item.state !== 'clear' || !BARE.test(item.path)) return;
  item.out = $('bare').checked ? item.file : null;
}

async function older(item) {
  const back = item.older;
  item.older = null;
  const { good, blob } = await back();
  if (!good || !items.includes(item)) return;
  Object.assign(item, { state: 'proven', note: 'it is exactly as it was when it was protected', out: blob, thumb: null });
  if (item === here) show(item);
  draw();
}

async function rescue(card) {
  const { ask, end } = helper(), name = cut(card.path.split('/').pop())[0];
  const { good, note } = await ask({ job: 'find', file: card.file }, share(`Looking through ${name}:`, card.file.size));
  end();
  if (!good) return [];
  return note.split('\n').filter(Boolean).map((line, n) => {
    const [at, size, ending, whole] = line.split('\t');
    const file = new File([card.file.slice(+at, +at + +size)], `${String(n + 1).padStart(5, '0')}.${ending}`, { lastModified: card.file.lastModified });
    return { path: `${name} rescued/${file.name}`, file, found: whole === '1' ? 'whole' : 'broken' };
  });
}

async function mended(spare, all) {
  const base = spare.path.slice(0, spare.path.lastIndexOf('/') + 1), near = all.filter(f => f.path.startsWith(base));
  const { ask, end } = helper();
  let line = Promise.resolve();
  const back = which => line = line.then(() => ask({ job: 'restore', which }));
  const { good, note } = await ask({ job: 'inspect', list: near.map(f => [f.path, f.file]), spare: spare.path }, share('Comparing with the spare file:', total(near)));
  if (!good) { end(); return { failed: note }; }
  const at = new Map(near.map(f => [f.path, f])), ready = [];
  let edited = 0;
  for (const [which, text] of note.split('\n').filter(Boolean).entries()) {
    const cutAt = text.indexOf('\t'), state = text.slice(0, cutAt), path = text.slice(cutAt + 1), f = at.get(path);
    if (state === 'fine') { f.ready = { state: 'clear', kept: true }; continue; }
    if (state === 'edited') { if (PICTURE.test(path)) f.older = () => back(which); else edited++; continue; }
    const { good, note, blob } = await back(which);
    const answer = { state: good ? 'proven' : 'damaged', note: good ? 'it is exactly as it was when it was protected' : note, out: good ? blob : null };
    if (f) { if (good || !PICTURE.test(path)) f.ready = answer; }
    else if (good) ready.push({ path, file: new File([], path.split('/').pop()), root: spare.root, gone: true, ready: { ...answer, state: 'unsure', note: 'it is gone since it was protected, and can come back exactly as it was' } });
  }
  return { ready, edited };
}

async function protect(found, root) {
  const spare = found.find(f => f.path.split('/').length === 2 && f.path.endsWith(`/${SPARE}`));
  const list = found.filter(f => !SPARES.test(f.path)), base = list[0]?.path.split('/')[0];
  if (!total(list)) return tell('There is nothing to protect there.');
  tell('Protecting: 0%');
  await begin();
  const { ask, end } = helper();
  const pairs = list.map(f => [f.path, f.file]);
  if (spare) {
    const { good, note } = await ask({ job: 'inspect', list: [...pairs, [spare.path, spare.file]], spare: spare.path }, share('Comparing with the last time:', total(list)));
    const broken = good ? note.split('\n').filter(l => l.startsWith('broken')).length : 0;
    if (broken) { end(); return tell(`${plural(broken)} broke since the last time, so the old spare file was kept. Choose that folder to repair it first.`); }
  }
  const { good, note, blob } = await ask({ job: 'protect', list: pairs, base, target: `${base}/${SPARE}`, percent: 10 }, share('Protecting:', total(list)));
  end();
  if (!good) return tell(`It could not be protected: ${note}.`);
  if (root) await write(await root.getFileHandle(SPARE, { create: true }), blob); else download(blob, SPARE);
  const size = blob.size < 1e6 ? `${Math.ceil(blob.size / 1000)} KB` : `${(blob.size / 1e6).toFixed(1)} MB`;
  tell(`Protected ${plural(list.length)}. ${root ? `The spare file is in that folder (${size}).` : `Put the spare file (${size}) into that folder.`} If something breaks, choose the folder here again.`);
}

async function chooseProtect() {
  if (!window.showDirectoryPicker) return $('pick-protect').click();
  let root;
  try { root = await showDirectoryPicker({ id: 'pictures', startIn: 'pictures', mode: 'readwrite' }); } catch { return; }
  await opened(await walk(root, root, `${root.name}/`, []));
}

const opened = async found => {
  const root = found[0]?.root;
  for (const f of found) f.file ??= await f.handle.getFile();
  try { await protect(found, root); } catch { tell('It could not be protected. A file may have changed or be locked.'); }
};

async function add(all) {
  const spares = all.filter(f => SPARES.test(f.path)), cards = all.filter(f => CARD.test(f.path));
  let found = all.filter(f => PICTURE.test(f.path) && !f.path.includes(BACKUP)), words = '';
  if (spares.length || cards.length) {
    try { await begin(); } catch { return tell('This browser is too old to run the repair.'); }
    if (spares.length) for (const f of all) f.file ??= await f.handle.getFile();
    for (const spare of spares) {
      const { ready, edited, failed } = await mended(spare, all);
      if (failed) { words = 'A spare file there is too damaged to use.'; continue; }
      found = [...new Set([...found, ...all.filter(f => f.ready)]), ...ready];
      words = edited ? `${plural(edited)} changed since being protected. If that was you, protect the folder again.` : '';
    }
    for (const card of cards) {
      card.file ??= await card.handle.getFile();
      const back = await rescue(card);
      if (!back.length) words = `No photos or videos were found in ${card.path.split('/').pop()}.`;
      found.push(...back);
    }
  }
  await list(found);
  if (words) tell(words);
}

async function list(found) {
  const known = new Set(items.map(i => i.key));
  const fresh = found.map(f => ({ ...f, key: `${f.path}|${f.file.size}|${f.file.lastModified}`, state: 'waiting' })).filter(f => !known.has(f.key) && known.add(f.key));
  for (const f of fresh) if (f.ready) Object.assign(f, f.ready);
  if (!fresh.length) return tell(found.length ? 'Those are on the list already.' : 'There is nothing in there that this page can repair.');
  $('news').hidden = true;
  items.push(...fresh);
  order();
  queue.push(...fresh.filter(f => !f.ready));
  if ($('bare').checked) fresh.forEach(undress);
  $('start').hidden = true;
  $('two').hidden = false;
  lay();
  if (!here) pick(under[0] ?? items[0]);
  try { await begin(); feed(); } catch { tell('This browser is too old to run the repair.'); }
  draw();
}

async function walk(dir, root, path, found) {
  for await (const entry of dir.values()) {
    if (entry.name.startsWith('.')) continue;
    if (entry.kind === 'directory') await walk(entry, root, `${path}${entry.name}/`, found);
    else {
      try { found.push({ path: path + entry.name, file: PICTURE.test(entry.name) || SPARES.test(entry.name) ? await entry.getFile() : null, handle: entry, dir, root }); } catch { continue; }
    }
  }
  return found;
}

function readAll(reader) {
  return new Promise((yes, no) => {
    const all = [];
    const next = () => reader.readEntries(some => some.length ? (all.push(...some), next()) : yes(all), no);
    next();
  });
}

async function walkEntry(entry, path, found) {
  if (entry.name.startsWith('.')) return;
  if (entry.isDirectory) for (const e of await readAll(entry.createReader())) await walkEntry(e, `${path}${entry.name}/`, found);
  else found.push({ path: path + entry.name, file: await new Promise((yes, no) => entry.file(yes, no)) });
}

async function chooseFolder() {
  if (!window.showDirectoryPicker) return $('pick-folder').click();
  let root;
  try { root = await showDirectoryPicker({ id: 'pictures', startIn: 'pictures' }); } catch { return; }
  await add(await walk(root, root, `${root.name}/`, []));
}

const chosen = input => {
  const found = [...input.files].filter(f => !(f.webkitRelativePath || '').split('/').some(p => p.startsWith('.')));
  input.value = '';
  return found.map(file => ({ path: file.webkitRelativePath || file.name, file }));
};

async function dropped(transfer) {
  const list = [...transfer.items].filter(i => i.kind === 'file');
  const handles = list.map(i => i.getAsFileSystemHandle?.());
  const entries = list.map(i => i.webkitGetAsEntry?.());
  const files = list.map(i => i.getAsFile());
  const found = [];
  for (let n = 0; n < list.length; n++) {
    const handle = await Promise.resolve(handles[n]).catch(() => null);
    if (handle?.kind === 'directory') await walk(handle, handle, `${handle.name}/`, found);
    else if (entries[n]) await walkEntry(entries[n], '', found);
    else if (files[n]) found.push({ path: files[n].name, file: files[n] });
  }
  await add(found);
}

