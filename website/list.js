const ROWS = { head: 38, row: 48 };
const GROUPS = [['whole', 'Whole'], ['part', 'Partly there'], ['fixed', 'Repaired'], ['look', 'You decide'], ['lock', 'Locked'], ['busy', 'Still working'], ['bad', 'Could not be fixed'], ['other', "Can't check"], ['fine', 'Nothing wrong']];
const draws = (name, d) => `<svg class="${name}" viewBox="0 0 24 24" aria-hidden="true"><path d="${d}"/></svg>`;
const SIGN = { get: draws('i', 'M12 4v11m-5-5 5 5 5-5M5 20h14'), got: draws('i', 'm5 13 4 4L19 7'), plus: draws('i', 'M12 5v14M5 12h14'), off: draws('i', 'M6 6l12 12M18 6 6 18'), folder: draws('f', 'M3 6a2 2 0 0 1 2-2h4.6l2 2.2H19a2 2 0 0 1 2 2V18a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2z'), file: draws('i', 'M6 3h8l4 4v14H6zM14 3v4h4') };
const PATH = '\u0000';

let at = '', lines = [], tall = 0, on = null, rowsNow = new Map(), rooms = new Map(), drawing = 0, base = '', under = [];

const nameOf = path => path.slice(path.lastIndexOf('/') + 1);
const parent = path => path.includes('/') ? path.slice(0, path.lastIndexOf('/')) : '';
const inFolder = (path, folder) => !folder || path.startsWith(`${folder}/`);
const roomAt = path => { for (let p = path; p; p = parent(p)) if (rooms.has(p)) return rooms.get(p); return null; };
const canSave = item => !!item.out || !!item.inner && !item.entry.locked;
const busyNow = item => item.state === 'waiting' || item.state === 'working';

function groupOf(item) {
  if (item.inner) return item.part ? 'part' : 'whole';
  if (busyNow(item)) return 'busy';
  if (item.found && item.out === item.file) return item.state === 'clear' ? 'whole' : 'part';
  if (REPAIRED.includes(item.state)) return 'fixed';
  return { unsure: 'look', locked: 'lock', clear: 'fine', damaged: 'bad', slow: 'bad', failed: 'bad' }[item.state] ?? 'other';
}

function sums(list) {
  const n = {};
  for (const item of list) { const g = groupOf(item); n[g] = (n[g] ?? 0) + 1; }
  const words = [[n.fixed, 'repaired'], [n.look, 'to decide'], [n.lock, 'locked'], [n.bad, 'not fixed'], [n.part, 'partly there'], [n.whole, 'whole'], [n.busy, 'to check']].filter(([k]) => k).map(([k, w]) => `${k} ${w}`);
  return words.length ? words.join(', ') : n.fine ? 'Nothing wrong' : "Can't check";
}

function draw() { drawing ||= setTimeout(() => { drawing = 0; lay(); }, 16); }

function lay() {
  clearTimeout(drawing); drawing = 0;
  if (!items.length) return;
  const roots = new Set(items.map(i => i.path.includes('/') ? i.path.slice(0, i.path.indexOf('/')) : PATH));
  base = roots.size === 1 && !roots.has(PATH) ? [...roots][0] : '';
  if (at !== base && !inFolder(at, base)) at = base;
  const room = roomAt(at);
  under = (room ? room.inside : items).filter(i => inFolder(i.path, at));
  if (!under.length && at !== base && !room) { at = parent(at); return lay(); }
  const from = at ? at.length + 1 : 0, folders = new Map(), groups = new Map();
  for (const item of under) {
    const cutAt = item.path.indexOf('/', from);
    if (cutAt >= 0) { const name = item.path.slice(from, cutAt); folders.has(name) ? folders.get(name).push(item) : folders.set(name, [item]); }
    else { const g = groupOf(item); groups.has(g) ? groups.get(g).push(item) : groups.set(g, [item]); }
  }
  lines = []; tall = 0;
  const line = (kind, more) => { lines.push({ kind, top: tall, ...more }); tall += kind === 'head' ? ROWS.head : ROWS.row; };
  if (folders.size) line('head', { title: 'Folders', n: folders.size });
  for (const [name, list] of folders) line('folder', { key: `${at ? `${at}/` : ''}${name}`, name, list });
  for (const [key, title] of GROUPS) {
    const list = groups.get(key);
    if (!list) continue;
    line('head', { title, n: list.length });
    for (const item of list) line('item', { key: item.path, item });
  }
  crumbs();
  far();
  if (jump) { jump = false; reveal(); }
  rows();
  drawSave();
}

function crumbs() {
  const steps = [], top = $('path');
  if (!base) steps.push(['Your files', '']);
  if (at) at.split('/').forEach((s, i, parts) => steps.push([s, parts.slice(0, i + 1).join('/')]));
  const key = steps.map(s => s[1]).join('\n') + base;
  if (top.dataset.key === key) return;
  top.dataset.key = key;
  const parts = steps.flatMap(([name, path], i) => {
    const b = box('button', i === steps.length - 1 ? 'last' : '', name);
    b.onclick = () => go(path);
    b.title = name;
    return i ? [box('span', '', '›'), b] : [b];
  });
  top.replaceChildren(...parts);
}

function far() {
  const left = items.filter(busyNow).length, n = items.length;
  $('check').firstElementChild.textContent = left ? `${n - left} of ${n} checked` : `${plural(n)} checked`;
  $('far').hidden = !left;
  $('far').firstElementChild.style.width = `${100 * (1 - left / n)}%`;
}

function badge(item) {
  if (item.inner) return item.part ? ['partly', TORN_SHARE.exec(item.path)?.[0].slice(1, -1) ?? 'Partly'] : ['', ''];
  if (busyNow(item)) return ['', item.tried ? `Searching ${percent(item)}%` : item.state === 'waiting' ? 'Waiting' : 'Checking'];
  const kind = typeOf(item);
  return [kind, item.kept ? 'As protected' : ['fine', 'whole'].includes(kind) ? '' : TYPES[kind === 'start' ? 'full' : kind][0]];
}

function row(line) {
  const node = document.createElement('div');
  if (line.kind === 'head') { node.className = 'h'; node.append(line.title, ' ', box('i', '', String(line.n))); return node; }
  node.className = 'r';
  node.setAttribute('role', 'option');
  const folder = line.kind === 'folder', item = line.item, name = folder ? line.name : nameOf(item.path), room = !!item?.inner;
  const picture = box('span', 'th'), title = box('b', '', name), word = box('span', 'w'), end = box('button', folder ? 'go' : 'get'), off = box('button', 'off');
  node.title = folder ? name : item.path;
  if (folder) { picture.innerHTML = SIGN.folder; const s = sums(line.list); word.textContent = s; }
  else {
    const kind = kindOf(item.path), [type, words] = badge(item);
    if (item.thumb) picture.append(Object.assign(document.createElement('img'), { src: item.thumb, alt: '' }));
    else if (kind) picture.append(Object.assign(document.createElement('img'), { src: ICONS[kind], alt: '', className: 'kind' }));
    else picture.innerHTML = SIGN.file;
    if (words) word.append(box('u', type, words));
    if (item.took && (REPAIRED.includes(item.state) || item.state === 'unsure')) word.append(box('i', '', clock(item.took)));
  }
  off.innerHTML = SIGN.off;
  off.title = 'Take off the list (your file stays)';
  off.setAttribute('aria-label', `Take ${name} off the list`);
  off.onclick = e => { e.stopPropagation(); takeOff(folder ? line.list : [item], name); };
  if (folder) { end.innerHTML = '›'; end.tabIndex = -1; end.setAttribute('aria-hidden', 'true'); }
  else if (canSave(item)) {
    end.innerHTML = item.saved ? SIGN.got : SIGN.get;
    if (item.saved) end.classList.add('got');
    end.title = item.saved ? `${item.saved}. Click to save it again` : saveWord(item);
    end.setAttribute('aria-label', `${saveWord(item)} ${name}`);
    end.onclick = e => { e.stopPropagation(); save([item]); };
  } else end.style.visibility = 'hidden';
  node.append(picture, title, word, room || folder && roomAt(at) ? document.createElement('span') : off, end);
  node.onclick = () => { chosenByHand = true; on = line.key; if (folder) go(line.key); else if (opens(item)) enter(item); else { pick(item); open(); } rows(); };
  return node;
}

const signature = line => line.kind === 'head' ? `h${line.title}${line.n}` : line.kind === 'folder' ? `f${line.key}|${sums(line.list)}` : [line.key, line.item.state, line.item.saved, line.item.thumb, line.item.took, badge(line.item), !!line.item.out, ways()].join('|');

function rows() {
  const list = $('list'), start = list.scrollTop - 300, end = list.scrollTop + list.clientHeight + 300, next = new Map(), fresh = [];
  $('rows').style.height = `${tall}px`;
  for (const line of lines) {
    if (line.top + ROWS.row < start || line.top > end) continue;
    const key = signature(line), node = rowsNow.get(key) ?? row(line);
    node.style.top = `${line.top}px`;
    const lit = line.kind !== 'head' && (on ?? here?.path) === line.key;
    node.classList.toggle('here', lit);
    if (line.kind !== 'head') node.setAttribute('aria-selected', lit);
    next.set(key, node);
    fresh.push(node);
    if (line.item && !line.item.thumb) wantThumb(line.item);
  }
  for (const [key, node] of rowsNow) if (next.get(key) !== node) node.remove();
  fresh.forEach((node, i) => { if ($('rows').children[i] !== node) $('rows').insertBefore(node, $('rows').children[i] ?? null); });
  rowsNow = next;
}

function reveal() {
  const list = $('list'), line = lines.find(l => l.key && l.key === (on ?? here?.path));
  if (!line) return;
  if (line.top - ROWS.head < list.scrollTop) list.scrollTop = line.top - ROWS.head;
  else if (line.top + ROWS.row > list.scrollTop + list.clientHeight) list.scrollTop = line.top + ROWS.row - list.clientHeight;
}

let thumbs = [], making = 0;

function wantThumb(item) {
  const from = item.entry ?? item.out ?? item.file;
  if (item.thumbed === from || !(item.jpg || SEEN.test(item.path)) || busyNow(item)) return;
  item.thumbed = from;
  thumbs.push(item);
  makeThumbs();
}

async function makeThumbs() {
  if (making >= 3) return;
  making++;
  for (let item; (item = thumbs.pop());) {
    try {
      const blob = item.inner ? await fetched(item) : item.out ?? item.file, whole = await createImageBitmap(blob), side = Math.min(whole.width, whole.height);
      const pad = new OffscreenCanvas(76, 76), pen = pad.getContext('2d');
      pen.imageSmoothingQuality = 'high';
      pen.drawImage(whole, (whole.width - side) / 2, (whole.height - side) / 2, side, side, 0, 0, 76, 76);
      whole.close();
      item.thumb = URL.createObjectURL(await pad.convertToBlob({ type: 'image/jpeg', quality: 0.8 }));
      rows();
    } catch { continue; }
  }
  making--;
}

const TORN = /\((?:first [\d.]+%|damaged)\)/, TORN_SHARE = TORN;
const opens = item => (PACKED.test(item.path) || !!item.zip) && !busyNow(item) && !['locked', 'damaged', 'slow', 'failed'].includes(item.state) && !(item.inner && item.entry.locked);

async function fetched(item) {
  if (!item.out) item.out = item.file = await unpack(item.from.out ?? item.from.file, item.entry);
  return item.out;
}

async function enter(item) {
  let list = null;
  try { const blob = item.inner ? await fetched(item) : item.out ?? item.file; list = await contents(blob); } catch { list = null; }
  if (!list?.length) { pick(item); open(); rows(); return; }
  item.inside = list.map(entry => ({ path: `${item.path}/${entry.name}`, inner: true, entry, from: item, part: TORN.test(entry.name), state: 'clear' })).sort((a, b) => a.path.localeCompare(b.path, undefined, { numeric: true }));
  rooms.set(item.path, item);
  at = item.path; on = null;
  $('list').scrollTop = 0;
  pick(item);
  lay();
}

function go(path) {
  at = path; on = null;
  $('list').scrollTop = 0;
  lay();
  const room = rooms.get(at);
  if (room) pick(room);
  else {
    const best = under.find(i => groupOf(i) === 'fixed' && !opens(i)) ?? under.find(i => groupOf(i) === 'fixed') ?? under[0];
    if (best && !(here && under.includes(here))) { pick(best); if (best.inner) fetched(best).then(() => { if (here === best) show(best); }).catch(() => {}); }
  }
  rows();
}

let undoing;

function toast(words, button, press, logo, wait = 8000) {
  const bar = $('undo');
  clearTimeout(undoing);
  bar.hidden = !words;
  bar.children[0].hidden = !logo;
  bar.children[1].textContent = words;
  bar.children[1].title = words;
  bar.children[2].hidden = !button;
  bar.children[2].textContent = button ?? '';
  bar.children[2].onclick = () => { bar.hidden = true; press?.(); };
  if (words && logo) play(bar.children[0]);
  if (words && wait) undoing = setTimeout(() => { bar.hidden = true; }, wait);
}

function takeOff(list, name) {
  const gone = new Set(list), left = here;
  queue = queue.filter(i => !gone.has(i));
  hard = hard.filter(i => !gone.has(i));
  if (team && gone.has(team.item)) { team.stop(); feed(); }
  items = items.filter(i => !gone.has(i));
  if (gone.has(here)) here = null;
  if (!items.length) $('list').firstElementChild.replaceChildren(), rowsNow.clear();
  toast(`${name} is off the list. Your file${list.length > 1 ? 's are' : ' is'} still there.`, 'Undo', () => {
    for (const item of list) {
      items.push(item);
      if (busyNow(item) && !pool.some(s => s.item === item)) { item.state = 'waiting'; queue.push(item); }
    }
    order();
    if (left && !here) pick(left);
    feed();
    lay();
  });
  lay();
  if (!here) items.length ? go(at) : (show(null), $('path').replaceChildren(), $('path').dataset.key = '', drawSave());
}

const order = () => items.sort((a, b) => a.path.localeCompare(b.path, undefined, { numeric: true }));
const open = () => { if (!$('two').classList.contains('open') && matchMedia('(max-width:820px)').matches) { $('two').classList.add('open'); history.pushState({ file: 1 }, ''); } };
addEventListener('popstate', () => $('two').classList.remove('open'));
$('back').onclick = () => history.back();

$('list').onscroll = rows;
addEventListener('resize', () => { if (items.length) rows(); });
$('list').onkeydown = e => {
  const own = lines.filter(l => l.kind !== 'head'), now = own.findIndex(l => l.key === (on ?? here?.path)), step = { ArrowDown: 1, ArrowUp: -1, PageDown: 10, PageUp: -10, Home: -1e9, End: 1e9 }[e.key];
  if (step && own.length) {
    e.preventDefault();
    const next = own[Math.min(own.length - 1, Math.max(0, now + step))];
    chosenByHand = true;
    on = next.key;
    if (next.item) pick(next.item);
    reveal();
    rows();
  } else if (e.key === 'Enter' && now >= 0) { e.preventDefault(); chosenByHand = true; const { item, key } = own[now]; if (!item) go(key); else if (opens(item)) enter(item); else open(); }
  else if (e.key === 'Backspace' && at !== base) { e.preventDefault(); const was = at; go(parent(at)); on = was; reveal(); rows(); }
  else if (e.key === 'Delete' && now >= 0 && !roomAt(at)) { e.preventDefault(); const { item, key, list, name } = own[now]; takeOff(item ? [item] : list, item ? nameOf(key) : name); }
};

const line = $('line');
line.onpointerdown = e => { line.setPointerCapture(e.pointerId); line.classList.add('on'); };
line.onpointermove = e => { if (line.classList.contains('on')) $('two').style.setProperty('--left', `${Math.max(280, Math.min(innerWidth - 360, e.clientX - 10))}px`); };
line.onpointerup = line.onpointercancel = () => { line.classList.remove('on'); rows(); };
