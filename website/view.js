const TYPES = {
  perfect: ['Perfect repair', 'Every byte is exactly as before, and the file itself proves it.'],
  full: ['Full repair', 'Everything is back and nothing is made up.'],
  start: ['Full repair, new start', 'The whole picture is back.'],
  patched: ['Patched', 'It works again, but a piece was gone, so that piece is filled in and not real.'],
  partly: ['Partly saved', 'What you see is real. The rest is gone.'],
  guess: ['Best guess', 'It wasn\'t clear what was broken, so you decide if this is better.'],
  back: ['Can come back', 'It is gone since you protected this folder. It can come back exactly as it was.'],
  whole: ['Came off whole', 'It came off the card without damage.'],
  hurt: ['Still damaged', 'It came off the card, but it is damaged.'],
  lost: ['Can\'t be saved', 'There isn\'t enough left in it to work with.'],
  slow: ['Took too long', 'It was stopped after two minutes. The program for your computer can go further.'],
  failed: ['Couldn\'t be read', 'Your browser could not open this file. It may have moved or changed.'],
  locked: ['Needs its password', 'Type it to repair the files inside. It never leaves your device.'],
  unknown: ['Can\'t check this', 'It may be perfectly fine. We just don\'t know how this kind of file is built.'],
  fine: ['Nothing wrong', 'No damage was found, so you don\'t need to download it.'],
  busy: ['Checking', ''],
};
const BY_STATE = { proven: 'perfect', likely: 'full', rebuilt: 'partly', unsure: 'guess', damaged: 'lost', slow: 'slow', failed: 'failed', locked: 'locked', clear: 'fine', other: 'unknown', unsupported: 'unknown', waiting: 'busy', working: 'busy' };

function typeOf(item) {
  if (item.inner) return item.part ? 'partly' : 'whole';
  if (item.gone) return 'back';
  if (item.kept) return 'fine';
  if (item.found && item.state === 'clear') return 'whole';
  if (item.found && item.out === item.file && !['waiting', 'working'].includes(item.state)) return 'hurt';
  if (item.draw && item.state === 'rebuilt') return 'patched';
  if (REPAIRED.includes(item.state) || item.state === 'unsure') return TYPES[item.detail?.type] ? item.detail.type : BY_STATE[item.state];
  return BY_STATE[item.state];
}

const real = item => item.detail?.percent ?? null;
const neat = p => p >= 99.95 ? '100' : p >= 10 && p < 90 ? String(Math.round(p)) : String(+p.toFixed(1));
const clock = s => s < 0.95 ? `${Math.max(0.1, s).toFixed(1)} s` : s < 10 ? `${+s.toFixed(1)} s` : s < 90 ? `${Math.round(s)} s` : `${Math.round(s / 60)} min`;
const effort = s => s < 1 ? ['Easy', 1] : s < 10 ? ['Medium', 2] : ['Hard', 3];
const capital = s => s && s[0].toUpperCase() + s.slice(1);
const few = list => list.slice(0, 4).join(', ') + (list.length > 4 ? ` and ${list.length - 4} more` : '');

function wrong({ lost }) {
  const groups = new Map();
  for (const l of lost) groups.set(l.why, [...groups.get(l.why) ?? [], l.what]);
  return [...groups].map(([reason, what]) => `Gone: ${few(what)}${reason ? `, because ${reason}` : ''}.`);
}

function searching(item) {
  const { tried, whole } = item.tried, gone = (performance.now() - item.began) / 1000, left = gone * (whole - tried) / Math.max(1, tried);
  return `Looking for the flipped bit: ${(tried / 1e6).toFixed(1)} of ${(whole / 1e6).toFixed(1)} million bits tried.${gone > 2 ? ` Up to ${left < 5400 ? clock(left) : `${(left / 3600).toFixed(1)} hours`} left.` : ''} You can keep using the other files.`;
}

function explain(item) {
  const kind = typeOf(item), plain = TYPES[kind][1], d = item.detail, photo = SEEN.test(item.path);
  if (item.inner) return item.part ? 'The ZIP was damaged here, so only this part is left.' : 'It is whole, exactly as it went in.';
  if (kind === 'perfect' && (PACKED.test(item.path) || item.zip || /\.(7z|rar|gz|tgz|xz|txz|bz2|tbz2?|zst|tzst|lz4)$/i.test(item.path))) return 'Every file inside is exactly as before, and its own checksums prove it.';
  if (kind === 'busy') return item.tried ? searching(item) : item.state === 'waiting' ? 'Waiting for its turn.' : 'Looking for damage.';
  if (item.kept) return 'It is exactly as it was when you protected it.';
  if (/as it was when it was protected/.test(item.note)) return 'Your spare file put every byte back, exactly as it was when you protected it.';
  if (kind === 'full' && /^its (checksum|list)/.test(item.note)) return `${capital(item.note)}.`;
  if (kind === 'full' && WATCHED.test(item.path) && d?.fixed?.length) return `Back: ${few(d.fixed)}. Play it to be sure.`;
  if (kind === 'full' && (/\.(psd|psb|svg)$/i.test(item.path) || PLAIN.test(item.path))) return `${capital(item.note)}.`;
  if (kind === 'full') return `${/sent as if it were text/.test(item.note) ? 'It was sent as if it were text, which changed bytes all over it. All of them are back.' : plain} ${photo ? 'A photo can\'t prove that by itself, so give it a quick look.' : 'This kind of file can\'t prove that by itself, so have a quick look.'}`;
  if (photo && ['patched', 'partly'].includes(kind) && holed(item)) return `${neat(100 - real(item))}% of the picture is missing from the file and can't come back. The rest is real.${/best guess/.test(d.why) ? ' The colours after the hole are a best guess.' : ''}`;
  if (kind === 'patched') return photo ? `A piece of the picture was gone, because ${d?.lost?.[0]?.why || 'it is missing from the file'}. That piece is filled in and not real. The rest is yours.` : plain;
  if (kind === 'partly' && photo && d?.lost?.length) return `The top is real, but ${d.lost[0].why}. Below that it's only filled in.`;
  if (['full', 'partly', 'patched'].includes(kind) && !d?.lost?.length && d?.fixed?.[0] && item.note.startsWith(d.fixed[0]) && item.note.length > 24) return `${capital(item.note)}.`;
  if (['partly', 'start'].includes(kind) && d) return [d.fixed?.length ? kind === 'start' ? plain : `Back: ${few(d.fixed)}.` : plain, ...wrong(d), d.why && `${capital(d.why)}.`].filter(Boolean).join(' ');
  if (kind === 'guess') return photo ? 'The photo still opened, but part of it looked broken. Point at it to see how it was before.' : `${capital(item.note)}. Look before you use it.`;
  if (kind === 'lost') return `${d?.why ? `${capital(d.why)}.` : plain} If you have another copy somewhere, even a broken one, they can fix each other.`;
  if (kind === 'fine') return /checksums are right/.test(item.note) ? 'It checked itself, and every byte is right.' : `No damage was found.${photo || WATCHED.test(item.path) || HEARD.test(item.path) ? WATCHED.test(item.path) || HEARD.test(item.path) ? ' It can\'t see a short glitch inside a picture or sound yet, so play it to be sure.' : ' Very small damage can be missed.' : ''}`;
  if (kind === 'unknown' && item.note) return `${capital(item.note)}.`;
  return plain;
}

const PICTURES = { most: 1600, cell: 16 };

const TURNS = [null, [1, 0, 0, 1], [-1, 0, 0, 1], [-1, 0, 0, -1], [1, 0, 0, -1], [0, 1, 1, 0], [0, -1, 1, 0], [0, -1, -1, 0], [0, 1, -1, 0]];

async function turned(blob) {
  const v = new DataView(await blob.slice(0, 131072).arrayBuffer());
  if (v.byteLength < 4 || v.getUint16(0) !== 0xffd8) return 1;
  for (let at = 2; at + 18 < v.byteLength && v.getUint8(at) === 255 && v.getUint8(at + 1) !== 0xda; at += 2 + v.getUint16(at + 2)) {
    if (v.getUint8(at + 1) !== 0xe1 || v.getUint32(at + 4) !== 0x45786966) continue;
    const from = at + 10, little = v.getUint16(from) === 0x4949, list = from + v.getUint32(from + 4, little);
    if (list + 2 > v.byteLength) return 1;
    for (let n = 0, at = list + 2; n < v.getUint16(list, little) && at + 12 <= v.byteLength; n++, at += 12) if (v.getUint16(at, little) === 0x112) { const way = v.getUint16(at + 8, little); return TURNS[way] ? way : 1; }
    return 1;
  }
  return 1;
}

async function holes(item) {
  const from = item.ways?.plain.out ?? item.out, way = await turned(from).catch(() => 1), [a, b, c, d] = TURNS[way], picture = await createImageBitmap(from), [w, h] = way > 4 ? [picture.height, picture.width] : [picture.width, picture.height];
  picture.close();
  return (item.detail?.made ?? []).map(([x, y, wide, high]) => {
    const spots = [[x, y], [Math.min(w, x + wide), Math.min(h, y + high)]].map(([x, y]) => [x / w - 0.5, y / h - 0.5]).map(([x, y]) => [a * x + b * y + 0.5, c * x + d * y + 0.5]);
    const [l, r] = [spots[0][0], spots[1][0]].sort((p, q) => p - q), [t, e] = [spots[0][1], spots[1][1]].sort((p, q) => p - q);
    return { x: l, y: t, w: r - l, h: e - t, kind: 'made' };
  });
}

async function shade(blob) {
  const picture = await createImageBitmap(blob), size = Math.min(1, PICTURES.most / Math.max(picture.width, picture.height)), whole = [picture.width, picture.height];
  const canvas = new OffscreenCanvas(Math.max(1, Math.round(picture.width * size)), Math.max(1, Math.round(picture.height * size))), c = canvas.getContext('2d', { willReadFrequently: true });
  c.drawImage(picture, 0, 0, canvas.width, canvas.height);
  picture.close();
  return Object.assign(c.getImageData(0, 0, canvas.width, canvas.height), { whole });
}

function changes(a, b, made) {
  const { width: w, height: h } = b, S = PICTURES.cell, W = Math.ceil(w / S), H = Math.ceil(h / S), hits = new Uint16Array(W * H), filled = new Uint8Array(w * h), boxes = [];
  if (a.width !== w || a.height !== h) return boxes;
  for (const m of made) for (let y = Math.max(0, Math.floor(m.y * h)); y < Math.min(h, Math.ceil((m.y + m.h) * h)); y++) filled.fill(1, y * w + Math.max(0, Math.floor(m.x * w)), y * w + Math.min(w, Math.ceil((m.x + m.w) * w)));
  for (let i = 0, q = 0; i < b.data.length; i += 4, q++) if (!filled[q] && Math.abs(a.data[i] - b.data[i]) + Math.abs(a.data[i + 1] - b.data[i + 1]) + Math.abs(a.data[i + 2] - b.data[i + 2]) > 45) hits[Math.floor(q / w / S) * W + Math.floor(q % w / S)]++;
  const inMade = (x, y) => filled[Math.min(h - 1, y * S + (S >> 1)) * w + Math.min(w - 1, x * S + (S >> 1))];
  for (let s = 0; s < hits.length; s++) {
    if (hits[s] < 10) continue;
    const todo = [s], rows = new Map();
    let size = 0;
    hits[s] = 0;
    while (todo.length) {
      const c = todo.pop(), x = c % W, y = (c - x) / W, row = rows.get(y);
      size++;
      if (row) { row[0] = Math.min(row[0], x); row[1] = Math.max(row[1], x); } else rows.set(y, [x, x]);
      for (let dy = -2; dy <= 2; dy++) for (let dx = -2; dx <= 2; dx++) {
        const nx = x + dx, ny = y + dy, k = ny * W + nx;
        if (nx >= 0 && ny >= 0 && nx < W && ny < H && hits[k] >= 10) { hits[k] = 0; todo.push(k); }
      }
    }
    boxes.push(...split(rows, inMade).map(([l, t, r, d]) => ({ x: l * S / w, y: t * S / h, w: Math.min(1, (r + 1) * S / w) - l * S / w, h: Math.min(1, (d + 1) * S / h) - t * S / h, size })));
  }
  return boxes.sort((x, y) => y.size - x.size || y.w * y.h - x.w * x.h).slice(0, 12);
}

function split(rows, inMade) {
  const ys = [...rows.keys()], [t, d] = [Math.min(...ys), Math.max(...ys)], spans = [...rows.values()], l = Math.min(...spans.map(s => s[0])), r = Math.max(...spans.map(s => s[1]));
  const free = (l, t, r, d) => { for (let y = t; y <= d; y++) for (let x = l; x <= r; x++) if (inMade(x, y)) return false; return true; };
  if (free(l, t, r, d)) return [[l, t, r, d]];
  const parts = [];
  for (let y = t; y <= d; y++) {
    const [from, to] = rows.get(y) ?? [1, 0];
    for (let x = from; x <= to; x++) {
      if (inMade(x, y)) continue;
      let end = x;
      while (end < to && !inMade(end + 1, y)) end++;
      const above = parts.find(p => p[3] === y - 1 && p[0] === x && p[2] === end);
      if (above) above[3] = y; else parts.push([x, y, end, y]);
      x = end;
    }
  }
  return parts;
}

async function places(item) {
  if (item.places) return item.places;
  const made = await holes(item), before = await shade(item.file).catch(() => null), kind = typeOf(item) === 'guess' ? 'maybe' : 'back';
  return item.places = [...before ? changes(before, await shade(item.out), made).map(b => ({ ...b, kind })) : [], ...made];
}

function outline(boxes) {
  const cuts = (from, size) => [...new Set(boxes.flatMap(b => [b[from], b[from] + b[size]]).map(v => Math.round(1000 * v)))].sort((a, b) => a - b);
  const xs = cuts('x', 'w'), ys = cuts('y', 'h'), full = (i, j) => { const x = (xs[i] + xs[i + 1]) / 2000, y = (ys[j] + ys[j + 1]) / 2000; return boxes.some(b => x > b.x && x < b.x + b.w && y > b.y && y < b.y + b.h); };
  let path = '';
  for (let i = 0; i < xs.length; i++) for (let j = 0; j < ys.length; j++) {
    if (j + 1 < ys.length && full(i - 1, j) !== full(i, j)) path += `M${xs[i]} ${ys[j]}V${ys[j + 1]}`;
    if (i + 1 < xs.length && full(i, j - 1) !== full(i, j)) path += `M${xs[i]} ${ys[j]}H${xs[i + 1]}`;
  }
  return path;
}

let marks = true;
const PLACE = { back: 'Repaired', maybe: 'Changed', made: 'Made up' };

function picture(stage, item, url) {
  const both = twin(item) && !item.found, fixed = item.out && item.out !== item.file ? item.out : item.file;
  const pair = box('div', 'pair'), deep = box('div', 'deep'), tag = box('span', 'tag'), tools = box('div', 'tools'), lines = box('div', 'lines');
  const good = Object.assign(document.createElement('img'), { src: url(fixed), alt: item.path.split('/').pop(), draggable: false });
  const old = both ? Object.assign(document.createElement('img'), { src: url(item.file), alt: '', className: 'old', draggable: false }) : null;
  let zoom = 1, x = 0, y = 0, hover = !!old, from = null, moved = false, broken = false;
  const level = Object.assign(box('button'), { title: 'Back to the whole picture', hidden: true }), eye = box('button');
  if (item.way === 'clear') good.className = 'see';
  deep.append(good, ...(old ? [old] : []), lines);
  pair.append(deep, tag);
  tag.hidden = true;
  stage.append(pair, tools);
  tools.append(level);
  good.onerror = () => { pair.remove(); tools.remove(); stage.append(box('p', 'none', 'Your browser cannot show this picture.')); };
  if (old) old.onerror = () => { broken = true; old.remove(); };
  const place = () => {
    const w = pair.clientWidth, h = pair.clientHeight;
    x = Math.min(0, Math.max(w - w * zoom, x)); y = Math.min(0, Math.max(h - h * zoom, y));
    deep.style.transform = `translate(${x}px,${y}px) scale(${zoom})`;
    deep.style.setProperty('--thin', 1 / zoom);
    pair.classList.toggle('big', zoom > 1);
    level.textContent = `${Math.round(zoom * 100)}%`; level.hidden = zoom === 1;
  };
  const near = (px, py, next) => { next = Math.max(1, Math.min(16, next)); x = px - (px - x) * next / zoom; y = py - (py - y) * next / zoom; zoom = next; place(); };
  level.onclick = () => { zoom = 1; place(); };
  const paint = () => { lines.hidden = !marks; eye.textContent = marks ? 'Hide boxes' : 'Show what changed'; eye.setAttribute('aria-pressed', marks); };
  eye.onclick = () => { marks = !marks; paint(); };
  if (fixed === item.out && SEEN.test(item.path)) places(item).then(list => {
    if (item !== here || !list.length) return;
    tools.append(eye);
    lines.innerHTML = Object.keys(PLACE).map(kind => `<svg class="${kind}" viewBox="0 0 1000 1000" preserveAspectRatio="none" aria-hidden="true"><path d="${outline(list.filter(b => b.kind === kind))}"/></svg>`).join('');
    for (const kind of Object.keys(PLACE)) {
      const own = list.filter(b => b.kind === kind), b = own.reduce((a, b) => b.w * b.h > a.w * a.h ? b : a, own[0]);
      if (!b) continue;
      const line = box('i', kind, box('b', b.h > 0.14 ? '' : b.y > 0.12 ? 'over' : 'under', kind === 'made' && item.way === 'clear' ? 'Empty' : PLACE[kind]));
      for (const [k, v] of [['left', b.x], ['top', b.y], ['width', b.w], ['height', b.h]]) line.style[k] = `${100 * v}%`;
      lines.append(line);
    }
    paint();
  }).catch(() => {});
  const fingers = new Map();
  let apart = 0;
  const say = e => {
    if (!old || broken) return;
    const before = e.pointerType === 'touch' ? !!from && !moved : hover && !from, r = pair.getBoundingClientRect();
    pair.classList.toggle('before', before);
    tag.hidden = !!from && e.pointerType !== 'touch';
    tag.textContent = before ? e.pointerType === 'touch' ? 'Before' : 'Before · click to stop comparing' : e.pointerType === 'touch' ? 'Hold to see before' : 'Repaired · click to compare';
    tag.style.left = `${Math.max(8, Math.min(e.clientX - r.left + 16, r.width - tag.offsetWidth - 8))}px`;
    tag.style.top = `${Math.max(8, Math.min(e.clientY - r.top + 18, r.height - tag.offsetHeight - 8))}px`;
  };
  pair.onpointerenter = say;
  pair.onpointerdown = e => {
    fingers.set(e.pointerId, e);
    pair.setPointerCapture(e.pointerId);
    from = { x: e.clientX, y: e.clientY, px: x, py: y }; moved = fingers.size > 1;
    if (fingers.size === 2) { const [a, b] = fingers.values(); apart = Math.hypot(a.clientX - b.clientX, a.clientY - b.clientY); }
    say(e);
  };
  pair.onpointermove = e => {
    if (fingers.has(e.pointerId)) fingers.set(e.pointerId, e);
    if (fingers.size === 2) {
      const [a, b] = fingers.values(), now = Math.hypot(a.clientX - b.clientX, a.clientY - b.clientY), r = pair.getBoundingClientRect();
      near((a.clientX + b.clientX) / 2 - r.left, (a.clientY + b.clientY) / 2 - r.top, zoom * now / Math.max(1, apart));
      apart = now;
    } else if (from) {
      if (Math.hypot(e.clientX - from.x, e.clientY - from.y) > 5) moved = true;
      if (moved && zoom > 1) { x = from.px + e.clientX - from.x; y = from.py + e.clientY - from.y; pair.classList.add('moving'); place(); }
    }
    say(e);
  };
  pair.onpointerup = pair.onpointercancel = e => {
    fingers.delete(e.pointerId);
    pair.classList.remove('moving');
    if (!moved && e.type === 'pointerup' && e.pointerType !== 'touch') hover = !hover;
    if (!fingers.size) from = null;
    say(e);
  };
  pair.onpointerleave = () => { if (!from) { pair.classList.remove('before'); tag.hidden = true; } };
  pair.addEventListener('wheel', e => { e.preventDefault(); const r = pair.getBoundingClientRect(); near(e.clientX - r.left, e.clientY - r.top, zoom * Math.exp(-Math.max(-60, Math.min(60, e.deltaY)) * 0.004)); }, { passive: false });
}

const MOST_SPOTS = 12;

async function spots(item, acts) {
  if (!item.spots) {
    const [old, fixed] = (await Promise.all([item.file.arrayBuffer(), item.out.arrayBuffer()])).map(b => new Uint8Array(b)), found = [];
    if (old.length !== fixed.length) return;
    for (let i = 0; i < old.length && found.length <= MOST_SPOTS; i++) if (old[i] !== fixed[i]) found.push({ at: i, was: old[i], now: fixed[i], on: true });
    if (found.length < 2 || found.length > MOST_SPOTS) return;
    item.spots = found;
    item.fixed = fixed;
  }
  if (item !== here) return;
  acts.prepend(...item.spots.map((spot, n) => Object.assign(box('button', '', `${spot.on ? 'Undo' : 'Redo'} change ${n + 1}`), { onclick: () => {
    spot.on = !spot.on;
    const bytes = item.fixed.slice();
    for (const s of item.spots) bytes[s.at] = s.on ? s.now : s.was;
    item.out = new Blob([bytes], { type: item.file.type });
    item.places = item.thumb = null;
    show(item);
    draw();
  } })));
}

let looked = 0;

function show(item) {
  urls.forEach(u => URL.revokeObjectURL(u));
  urls = [];
  const url = blob => { const u = URL.createObjectURL(blob); urls.push(u); return u; }, turn = ++looked;
  const stage = $('stage'), acts = $('acts');
  stage.replaceChildren(); acts.replaceChildren();
  if (!item) { $('words').replaceChildren(); return; }
  const blob = item.out ?? item.file, kind = typeOf(item), none = words => stage.append(box('p', 'none', words)), busy = kind === 'busy';
  const late = async make => { const node = await make().catch(() => null); if (turn !== looked) return; node ? stage.replaceChildren(node, ...(node.matches('.plain, .inside') ? [] : [box('small', 'simple', 'A simple view. The real file keeps its own look.')])) : none('There is no preview for this file, but you can still download it.'); };
  if (kind === 'lost' && SEEN.test(item.path)) none('There is no picture left in it to show.');
  else if (item.jpg && item.out || SEEN.test(item.path)) picture(stage, item, url);
  else if (HEARD.test(item.path)) stage.append(Object.assign(document.createElement('audio'), { controls: true, preload: 'metadata', src: url(blob) }));
  else if (WATCHED.test(item.path)) stage.append(Object.assign(document.createElement('video'), { controls: true, playsInline: true, preload: 'metadata', src: url(blob) }));
  else if (busy || ['lost', 'locked', 'slow', 'failed'].includes(kind)) none(cut(item.path)[1].slice(1).toUpperCase());
  else if (/\.pdf$/i.test(item.path) && navigator.pdfViewerEnabled) stage.append(Object.assign(document.createElement('iframe'), { src: url(new Blob([blob], { type: 'application/pdf' })), title: item.path }));
  else if (/\.ps[db]$/i.test(item.path)) late(() => layered(blob));
  else if (/\.svg$/i.test(item.path)) stage.append(Object.assign(document.createElement('img'), { src: url(new Blob([blob], { type: 'image/svg+xml' })), alt: '', className: 'layered vector' }));
  else if (WRITTEN.test(item.path) || PLAIN.test(item.path)) late(() => page(blob, item.path, url));
  else if (opens(item)) late(async () => { const list = await contents(blob); return list && box('div', 'inside', ...list.slice(0, 8).map(e => box('div', '', box('span', '', e.name), box('i', TORN.test(e.name) ? 'partly' : 'whole', TORN.test(e.name) ? 'Partly' : 'Whole'))), ...(list.length > 8 ? [box('p', 'none', `and ${list.length - 8} more`)] : [])); });
  else none('There is no preview for this kind of file, but you can still download it.');
  told(item);
  const act = (words, main, press) => { const b = box('button', main ? 'main' : '', words); b.onclick = press; acts.append(b); return b; };
  if (kind === 'locked') {
    const form = box('form'), input = Object.assign(document.createElement('input'), { type: 'password', placeholder: 'Password', autocomplete: 'off' });
    input.setAttribute('aria-label', 'Password');
    form.append(input, box('button', 'main', 'Unlock'));
    form.onsubmit = e => { e.preventDefault(); if (input.value) again(item, { password: input.value }); };
    acts.append(form);
  }
  if (item.inner) { act('Download', true, () => save([item])); return; }
  if (REPAIRED.concat('unsure').includes(item.state) && /\.(jpe?g|jpe|jfif)$/i.test(item.path) && !item.gone && item.out && kind !== 'patched') spots(item, acts).catch(() => {});
  if (!item.gone && ['damaged', 'rebuilt', 'likely', 'unsure', 'other', 'unsupported', 'slow'].includes(item.state)) act('I have another copy', kind === 'lost', () => $('pick-second').click()).title = FILM.test(item.path) ? 'A working video from the same camera, or other copies of this one' : 'Other copies of the same file, as many as you have. For a photo, a good one from the same camera helps too';
  if (opens(item)) (at !== item.path) && act('Look inside', false, () => enter(item));
  if (item.out) act(saveWord(item), true, () => save([item]));
}

function told(item) {
  const kind = typeOf(item), at = item.path.lastIndexOf('/'), words = $('words'), photo = SEEN.test(item.path), share = photo ? real(item) ?? (['perfect', 'full'].includes(kind) ? 100 : null) : null;
  const where = box('small', 'where', at < 0 ? '' : `${item.path.slice(0, at).replaceAll('/', ' / ')} / `, box('b', '', item.path.slice(at + 1)));
  where.title = item.path;
  const parts = [where, box('h2', kind, item.inner ? item.part ? 'Partly there' : 'Whole' : TYPES[kind][0]), box('p', '', explain(item))];
  if (kind === 'busy' && item.tried) { const bar = box('div', 'far', box('i')); bar.firstChild.style.width = `${percent(item)}%`; parts.push(bar); }
  if (share !== null && !['fine', 'whole'].includes(kind)) {
    const bar = box('div', '', box('i')), rest = +(100 - share).toFixed(1);
    bar.firstChild.style.width = `${share}%`;
    parts.push(box('div', 'real', bar, box('b', '', `${neat(share)}% real`), ...(rest > 0.04 ? [box('span', '', `${neat(rest)}% ${holed(item) ? 'missing' : kind === 'partly' ? 'gone' : 'filled in'}`)] : [])));
  }
  if (holed(item)) parts.push(filler(item, kind));
  if (item.took && (REPAIRED.includes(item.state) || item.state === 'unsure') && !item.gone) {
    const [word, n] = effort(item.took), dots = box('span', '', ...[1, 2, 3].map(i => box('i', i <= n ? 'on' : '')));
    parts.push(box('div', 'hard', dots, `${word} to fix, took ${clock(item.took)}${item.tried?.tried > 1e5 ? ` and ${(item.tried.tried / 1e6).toFixed(1)} million guesses` : ''}`));
  }
  words.replaceChildren(...parts);
}

const percent = item => Math.floor(100 * item.tried.tried / Math.max(1, item.tried.whole));

const WAYS = {
  plain: ['Plain', 'Filled with plain colours, like a patch.'],
  drawn: ['Drawn in', 'Drawn to match what is around it. It looks better, but it is a guess.'],
  clear: ['See-through', 'Left empty. It is saved as a PNG, because a JPG cannot be see-through.'],
};
const holed = item => item.state === 'rebuilt' && !item.gone && !item.inner && !!item.out && !!item.detail?.made?.length && real(item) !== null && /\.(jpe?g|jpe|jfif)$/i.test(item.path);

function filler(item, kind) {
  const way = item.filling ?? item.way ?? 'plain', row = box('div', 'fill', box('span', '', 'Missing piece'), box('div', 'pick'), box('small', '', item.filling === 'drawn' ? 'Drawing it…' : WAYS[way][1]));
  row.children[1].setAttribute('role', 'group');
  row.children[1].setAttribute('aria-label', 'What to put in the missing piece');
  for (const [name, [word]] of Object.entries(WAYS)) {
    if (name === 'drawn' && kind === 'partly') continue;
    const b = box('button', '', word);
    b.setAttribute('aria-pressed', name === way);
    b.disabled = !!item.filling;
    b.onclick = () => fill(item, name);
    row.children[1].append(b);
  }
  return row;
}

async function fill(item, way) {
  if (item.filling || way === (item.way ?? 'plain')) return;
  const ways = item.ways ??= { plain: { out: item.out, detail: item.detail, note: item.note } };
  if (!ways[way]) {
    item.filling = way;
    if (item === here) told(item);
    try { ways[way] = way === 'drawn' ? await drawnIn(item) : { ...ways.plain, out: await emptied(item, ways.plain) }; } catch { toast(way === 'drawn' ? 'It could not be drawn in.' : 'This picture is too big to make see-through here.'); }
    item.filling = null;
    if (item.ways !== ways) return;
    if (!ways[way]) return item === here && told(item);
  }
  Object.assign(item, ways[way], { way, draw: way === 'drawn' ? 2 : 0, places: null, saved: null });
  if (item === here) show(item);
  draw();
}

async function drawnIn(item) {
  await begin();
  const worker = hireHelper();
  try {
    const { state, out, note, detail } = await new Promise((yes, no) => {
      worker.onmessage = ({ data }) => 'state' in data && yes(data);
      worker.onerror = no;
      worker.postMessage({ id: 0, file: item.file, others: item.others, draw: 2, ending: 'jpg' });
    });
    if (STATES[state] !== 'rebuilt' || !out.length) throw new Error('nothing was drawn');
    return { out: new Blob([out], { type: 'image/jpeg' }), note, detail };
  } finally { worker.terminate(); }
}

async function emptied(item, plain) {
  const list = await holes(item), picture = await createImageBitmap(plain.out), { width: w, height: h } = picture, pad = new OffscreenCanvas(w, h), pen = pad.getContext('2d');
  pen.drawImage(picture, 0, 0);
  picture.close();
  for (const b of list) { const x = Math.round(b.x * w), y = Math.round(b.y * h); pen.clearRect(x, y, Math.round((b.x + b.w) * w) - x, Math.round((b.y + b.h) * h) - y); }
  return pad.convertToBlob({ type: 'image/png' });
}

function again(item, extra) {
  Object.assign(item, extra, { way: null, ways: null, filling: null, draw: 0, state: 'waiting', out: null, note: '', took: 0, places: null, spots: null, saved: null });
  queue.unshift(item);
  feed();
  show(item);
  draw();
}
