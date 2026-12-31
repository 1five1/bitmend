const direct = item => !!(item.dir || item.gone && item.root) && !item.inner;
const picked = name => document.querySelector(`input[name=${name}]:checked`)?.value;
const ways = () => `${picked('way')}${picked('names')}`;
const beside = item => picked('way') === 'beside' && direct(item);
const replaces = item => beside(item) && picked('names') === 'same' && !item.gone && !item.draw && item.way !== 'clear' && !item.found;
const saveWord = item => replaces(item) ? 'Replace the broken one' : beside(item) ? 'Save next to it' : 'Download';
const plan = () => under.filter(i => canSave(i) && (i.inner || i.state !== 'unsure' || i.gone && $('gone').checked));

function savedName(item, name) {
  if (item.gone || item.inner) return name;
  if (item.way === 'clear') name = `${cut(name)[0]}.png`;
  else if ((item.jpg || item.zip) && item.out) name = `${cut(name)[0]}.${item.jpg ? 'jpg' : 'zip'}`;
  const [stem, ext] = cut(name);
  if (item.found) return stem + (FOUND[item.state] ?? '_repaired') + ext;
  if (item.draw) return `${stem}_drawn${ext}`;
  return picked('names') === 'add' ? stem + clean($('ending').value) + ext : name;
}

function drawSave() {
  const room = rooms.get(at), whole = room && room.out && !room.inner, list = plan(), left = list.filter(i => !i.saved), here = whole ? [room] : left.length ? left : list, n = here.length;
  const own = items.some(direct), go = $('all'), folder = at !== base ? ' in this folder' : '';
  $('beside').hidden = !own;
  if (!own && picked('way') === 'beside') document.querySelector('input[name=way][value=each]').checked = true;
  $('backup-row').hidden = !(own && picked('way') === 'beside' && picked('names') === 'same');
  $('gone-row').hidden = !items.some(i => i.gone);
  $('bare-row').hidden = !items.some(i => BARE.test(i.path));
  if (saving) return;
  go.disabled = !n;
  const next = n > 0 && here.every(beside), over = n > 0 && here.some(replaces), word = over ? 'Replace' : next ? 'Save' : 'Download';
  go.textContent = !n ? items.some(busyNow) ? 'Checking…' : 'Nothing to download' : whole ? `${word} the whole ZIP` : !left.length ? `${word} ${n > 1 ? `all ${n}` : 'it'} again` : n === 1 ? `${word} 1 file${folder}` : `${word} all ${n}${folder}`;
}

async function free(dir, name) {
  const [stem, ext] = cut(name);
  for (let n = 1; ; n++) {
    const tried = n === 1 ? name : `${stem} (${n})${ext}`;
    try { await dir.getFileHandle(tried); } catch (e) { if (e.name === 'NotFoundError') return tried; if (e.name !== 'TypeMismatchError') throw e; }
  }
}

async function write(handle, blob) {
  const out = await handle.createWritable();
  try { await out.write(blob); await out.close(); } catch (e) { await out.abort().catch(() => {}); throw e; }
  if ((await handle.getFile()).size !== blob.size) throw new Error('short write');
}

async function ready4(item) {
  const blob = item.inner ? await fetched(item) : item.out;
  if (!$('bare').checked || !BARE.test(item.path)) return blob;
  const { ask, end } = helper(), { good, blob: bare } = await ask({ job: 'bare', file: blob });
  end();
  if (!good) throw new Error('its details could not be taken out');
  return bare;
}

async function saveBeside(list, moved) {
  for (const root of new Set(list.map(i => i.root))) if (await root.requestPermission({ mode: 'readwrite' }) !== 'granted') return 'Saving in that folder was not allowed.';
  const now = new Date(), two = n => String(n).padStart(2, '0');
  const stamp = `${BACKUP} ${now.getFullYear()}-${two(now.getMonth() + 1)}-${two(now.getDate())} ${two(now.getHours())}.${two(now.getMinutes())}.${two(now.getSeconds())}`;
  let missed = 0;
  for (const item of list) {
    moved();
    try {
      const file = nameOf(item.path), out = await ready4(item);
      if (item.gone) {
        let to = item.root;
        for (const part of item.path.split('/').slice(1, -1)) to = await to.getDirectoryHandle(part, { create: true });
        await write(await to.getFileHandle(await free(to, file), { create: true }), out);
      } else if (!replaces(item)) await write(await item.dir.getFileHandle(await free(item.dir, savedName(item, file)), { create: true }), out);
      else {
        const now = await item.handle.getFile();
        if (now.size !== item.file.size || now.lastModified !== (item.stamp ?? item.file.lastModified)) throw new Error('changed');
        const original = new File([await now.arrayBuffer()], file, { type: now.type, lastModified: now.lastModified });
        if ($('backup').checked) {
          let to = await item.root.getDirectoryHandle(stamp, { create: true });
          for (const part of item.path.split('/').slice(1, -1)) to = await to.getDirectoryHandle(part, { create: true });
          await write(await to.getFileHandle(file, { create: true }), original);
        }
        item.file = original;
        await write(item.handle, out);
      }
      item.saved = 'Saved';
    } catch { missed++; }
  }
  return missed ? `${plural(missed)} could not be saved. The file changed or is locked.` : '';
}

const TABLE = Uint32Array.from({ length: 256 }, (_, n) => { for (let k = 0; k < 8; k++) n = n & 1 ? 0xedb88320 ^ (n >>> 1) : n >>> 1; return n; });
const crc = bytes => { let c = -1; for (const b of bytes) c = TABLE[(c ^ b) & 255] ^ (c >>> 8); return ~c >>> 0; };

async function zip(entries) {
  const parts = [], index = [], text = new TextEncoder();
  let at = 0;
  for (const [path, blob] of entries) {
    const name = text.encode(path), sum = crc(new Uint8Array(await blob.arrayBuffer()));
    const head = new DataView(new ArrayBuffer(30)), end = new DataView(new ArrayBuffer(46));
    head.setUint32(0, 0x04034b50, true); end.setUint32(0, 0x02014b50, true); end.setUint16(4, 20, true);
    for (const [v, o] of [[head, 4], [end, 6]]) {
      v.setUint16(o, 20, true); v.setUint16(o + 2, 0x800, true); v.setUint16(o + 8, 0x21, true);
      v.setUint16(o + 6, 0, true); v.setUint32(o + 10, sum, true); v.setUint32(o + 14, blob.size, true); v.setUint32(o + 18, blob.size, true); v.setUint16(o + 22, name.length, true);
    }
    end.setUint32(42, at, true);
    parts.push(head, name, blob); index.push(end, name);
    at += 30 + name.length + blob.size;
  }
  const size = index.reduce((n, p) => n + p.byteLength, 0), last = new DataView(new ArrayBuffer(22));
  last.setUint32(0, 0x06054b50, true); last.setUint16(8, entries.length, true); last.setUint16(10, entries.length, true); last.setUint32(12, size, true); last.setUint32(16, at, true);
  return new Blob([...parts, ...index, last], { type: 'application/zip' });
}

function download(blob, name) {
  const a = Object.assign(document.createElement('a'), { href: URL.createObjectURL(blob), download: name });
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 60000);
}

const calm = ms => new Promise(yes => setTimeout(yes, ms));

async function saveDown(list, moved) {
  const used = new Set(), entries = [], packs = picked('way') === 'zip' && list.length > 1, from = at ? at.length + 1 : 0;
  let missed = 0;
  for (const [n, item] of list.entries()) {
    moved();
    let blob;
    try { blob = await ready4(item); } catch { missed++; continue; }
    const name = savedName(item, nameOf(item.path));
    item.saved = 'Downloaded';
    if (!packs) { if (n) await calm(300); download(blob, name); continue; }
    if (blob.size > 1e9) { download(blob, name); continue; }
    const folder = item.path.slice(from, item.path.lastIndexOf('/') + 1), [stem, ext] = cut(name);
    let path = folder + name;
    for (let k = 2; used.has(path.toLowerCase()); k++) path = `${folder}${stem} (${k})${ext}`;
    used.add(path.toLowerCase());
    entries.push([path, blob]);
  }
  const groups = [[]];
  let size = 0;
  for (const e of entries) {
    if (groups.at(-1).length && (size + e[1].size > 1e9 || groups.at(-1).length >= 60000)) { groups.push([]); size = 0; }
    groups.at(-1).push(e); size += e[1].size;
  }
  if (entries.length) for (const [n, group] of groups.entries()) download(await zip(group), groups.length > 1 ? `repaired files ${n + 1}.zip` : 'repaired files.zip');
  return missed ? `${plural(missed)} could not be downloaded.` : '';
}

async function save(list, sure = false) {
  if (saving || !list.length) return;
  const over = list.filter(replaces);
  if (over.length && !sure) return toast(`Write over ${over.length > 1 ? `${over.length} files` : nameOf(over[0].path)}?`, 'Replace', () => save(list, true));
  const next = list.filter(beside), down = list.filter(i => !beside(i)), before = new Map(list.map(i => [i, i.saved])), words = [];
  let n = 0;
  const moved = () => { n++; if (list.length > 1) $('all').textContent = `${down.length ? 'Downloading' : 'Saving'} ${n} of ${list.length}`; rows(); };
  saving = true;
  $('all').disabled = list.length > 1;
  for (const item of list) item.saved = null;
  try {
    if (next.length) words.push(await saveBeside(next, moved));
    if (down.length) words.push(await saveDown(down, moved));
  } catch { words.push('Saving did not finish.'); }
  saving = false;
  const done = list.filter(i => i.saved);
  for (const item of list) item.saved ??= before.get(item);
  lay();
  const trouble = words.filter(Boolean).join(' ');
  if (trouble) toast(trouble);
  celebrate(done, done.filter(i => !before.get(i)), !!trouble);
}

$('all').onclick = () => { const room = rooms.get(at), list = plan(), left = list.filter(i => !i.saved); save(room && room.out && !room.inner ? [room] : left.length ? left : list); };
$('more').onclick = e => { e.stopPropagation(); $('opts').hidden = !$('opts').hidden; $('add').hidden = true; };
$('plus').onclick = e => { e.stopPropagation(); $('add').hidden = !$('add').hidden; $('opts').hidden = true; };
addEventListener('click', e => { if (!e.target.closest('.menu') || e.target.closest('#add button')) $('add').hidden = true; if (!e.target.closest('#opts')) $('opts').hidden = true; });
addEventListener('keydown', e => { if (e.key === 'Escape') $('add').hidden = $('opts').hidden = true; });
$('opts').onchange = () => { drawSave(); rows(); if (here) show(here); };
$('ending').oninput = () => { document.querySelector('input[name=names][value=add]').checked = true; };
$('bare').onchange = () => { items.forEach(undress); lay(); if (here) show(here); };
