const PACKED = /\.(zip|cbz|jar|apk|aab|ipa|war|ear|xpi|whl|nupkg|vsix|procreate|3mf|kmz|usdz|sb3|mcpack|mcworld|mcaddon|mctemplate|kra|ora|pk3|ggb|mscz|mxl)$/i, WRITTEN = /\.(docx|docm|dotx|dotm|xlsx|xlsm|xltx|xltm|pptx|pptm|potx|ppsx|ppsm|odt|ott)$/i, PLAIN = /\.(txt|md|csv|tsv|json|geojson|ipynb|gltf|har|jsonl|ndjson|xml|gpx|kml|tcx|plist|fb2|drawio|dae|html?|css|js|ts|py|rs|c|h|cpp|java|log|ini|cfg|toml|yml|yaml|srt|vtt|sh|bat)$/i;
const MOST_TEXT = 200000;

async function contents(blob) {
  const tail = new Uint8Array(await blob.slice(Math.max(0, blob.size - 66000)).arrayBuffer()), v = new DataView(tail.buffer);
  let end = tail.length - 22;
  while (end >= 0 && v.getUint32(end, true) !== 0x06054b50) end--;
  if (end < 0) return null;
  const count = v.getUint16(end + 10, true), size = v.getUint32(end + 12, true), start = v.getUint32(end + 16, true);
  if (count === 65535 || start === 0xffffffff || start + size > blob.size) return null;
  const list = new DataView(await blob.slice(start, start + size).arrayBuffer()), found = [];
  for (let at = 0, n = 0; n < count && at + 46 <= size; n++) {
    if (list.getUint32(at, true) !== 0x02014b50) return null;
    const flags = list.getUint16(at + 8, true), long = list.getUint16(at + 28, true), more = list.getUint16(at + 30, true) + list.getUint16(at + 32, true);
    const name = new TextDecoder(flags & 0x800 ? 'utf-8' : 'windows-1252').decode(new Uint8Array(list.buffer, at + 46, long));
    if (!name.endsWith('/')) found.push({ name: name.replaceAll('\\', '/'), method: list.getUint16(at + 10, true), packed: list.getUint32(at + 20, true), size: list.getUint32(at + 24, true), start: list.getUint32(at + 42, true), locked: !!(flags & 1) });
    at += 46 + long + more;
  }
  return found;
}

async function unpack(blob, entry, type = '') {
  const head = new DataView(await blob.slice(entry.start, entry.start + 30).arrayBuffer());
  const from = entry.start + 30 + head.getUint16(26, true) + head.getUint16(28, true), raw = blob.slice(from, from + entry.packed);
  if (entry.locked || ![0, 8].includes(entry.method)) throw new Error('cannot be opened here');
  const data = entry.method ? await new Response(raw.stream().pipeThrough(new DecompressionStream('deflate-raw'))).blob() : raw;
  return new Blob([data], { type });
}

const tree = text => new DOMParser().parseFromString(text, 'application/xml');
const all = (node, name) => [...node.getElementsByTagName('*')].filter(n => n.localName === name);
const kid = (node, name) => node && [...node.children].find(n => n.localName === name);
const attr = (node, name) => node ? [...node.attributes].find(a => a.localName === name)?.value : undefined;
const box = (tag, className, ...inside) => { const n = document.createElement(tag); if (className) n.className = className; n.append(...inside); return n; };

async function parcel(blob) {
  const list = await contents(blob);
  if (!list) throw new Error('not a package');
  const at = new Map(list.map(e => [e.name, e]));
  const text = async name => at.has(name) ? (await unpack(blob, at.get(name))).text() : null;
  const links = async name => new Map(all(tree(await text(name) ?? '<x/>'), 'Relationship').map(r => [r.getAttribute('Id'), r.getAttribute('Target')]));
  return { at, text, links, take: name => at.has(name) ? unpack(blob, at.get(name)) : null };
}

async function wordPage(blob, url) {
  const file = await parcel(blob), body = kid(tree(await file.text('word/document.xml')).documentElement, 'body'), links = await file.links('word/_rels/document.xml.rels');
  if (!body) throw new Error('no text in it');
  const page = box('article', 'paper');
  let left = 3000;
  const words = async (p, into) => {
    for (const r of all(p, 'r')) {
      const look = kid(r, 'rPr'), on = n => { const k = kid(look, n); return k && !['0', 'false', 'none'].includes(attr(k, 'val')); };
      for (const part of r.children) {
        let node = null;
        if (part.localName === 't') node = document.createTextNode(part.textContent);
        else if (part.localName === 'tab') node = document.createTextNode('\u2003');
        else if (part.localName === 'br' || part.localName === 'cr') node = document.createElement('br');
        else if (part.localName === 'drawing') {
          const target = links.get(attr(all(part, 'blip')[0], 'embed')), picture = target && await file.take(`word/${target.replace(/^\/?(word\/)?/, '')}`);
          if (picture) node = Object.assign(document.createElement('img'), { src: url(picture), alt: '' });
        }
        if (!node) continue;
        for (const [name, tag] of [['b', 'b'], ['i', 'i'], ['u', 'u'], ['strike', 's']]) if (on(name)) node = box(tag, '', node);
        into.append(node);
      }
    }
  };
  const blocks = async (from, into) => {
    for (const n of from.children) {
      if (!left--) return;
      if (n.localName === 'p') {
        const look = kid(n, 'pPr'), style = attr(kid(look, 'pStyle'), 'val') ?? '', level = /^(title|heading ?1|berschrift ?1)/i.test(style) ? 'h1' : /^heading ?[2-9]/i.test(style) ? 'h2' : kid(look, 'numPr') || /^list/i.test(style) ? 'li' : 'p', line = document.createElement(level);
        await words(n, line);
        if (level === 'li') { if (into.lastElementChild?.localName !== 'ul') into.append(document.createElement('ul')); into.lastElementChild.append(line); } else into.append(line);
      } else if (n.localName === 'tbl') {
        const table = document.createElement('table');
        for (const tr of [...n.children].filter(x => x.localName === 'tr')) {
          const line = document.createElement('tr');
          for (const tc of [...tr.children].filter(x => x.localName === 'tc')) { const cell = document.createElement('td'); await blocks(tc, cell); line.append(cell); }
          table.append(line);
        }
        into.append(table);
      } else if (n.localName === 'sdt') await blocks(kid(n, 'sdtContent') ?? n, into);
    }
  };
  await blocks(body, page);
  return page;
}

async function openPage(blob) {
  const file = await parcel(blob), body = all(tree(await file.text('content.xml')), 'text')[0], page = box('article', 'paper');
  if (!body) throw new Error('no text in it');
  for (const n of all(body, 'h').concat(all(body, 'p')).sort((a, b) => a.compareDocumentPosition(b) & 4 ? -1 : 1).slice(0, 3000)) page.append(box(n.localName === 'h' ? 'h1' : 'p', '', n.textContent));
  return page;
}

const column = n => { let s = ''; for (n++; n; n = Math.floor((n - 1) / 26)) s = String.fromCharCode(65 + (n - 1) % 26) + s; return s; };

async function sheetPage(blob) {
  const file = await parcel(blob), book = tree(await file.text('xl/workbook.xml')), links = await file.links('xl/_rels/workbook.xml.rels');
  const shared = all(tree(await file.text('xl/sharedStrings.xml') ?? '<x/>'), 'si').map(s => all(s, 't').map(t => t.textContent).join(''));
  const looks = tree(await file.text('xl/styles.xml') ?? '<x/>'), own = new Map(all(looks, 'numFmt').map(f => [f.getAttribute('numFmtId'), f.getAttribute('formatCode')]));
  const dated = [...kid(looks.documentElement, 'cellXfs')?.children ?? []].map(x => { const id = x.getAttribute('numFmtId'); return +id >= 14 && +id <= 22 || /[ymd]/i.test((own.get(id) ?? '').replace(/"[^"]*"|\[[^\]]*\]/g, '')); });
  const sheets = all(book, 'sheet').map(s => ({ name: s.getAttribute('name'), path: `xl/${(links.get(attr(s, 'id')) ?? '').replace(/^\/?(xl\/)?/, '')}` })).filter(s => file.at.has(s.path));
  if (!sheets.length) throw new Error('no table in it');
  const page = box('div', 'sheet'), tabs = box('div', 'tabs'), room = box('div', 'cells');
  const open = async (sheet, tab) => {
    [...tabs.children].forEach(t => t.setAttribute('aria-pressed', t === tab));
    const grid = [];
    let wide = 0;
    for (const row of all(tree(await file.text(sheet.path)), 'row').slice(0, 300)) {
      const y = (+row.getAttribute('r') || grid.length + 1) - 1, line = grid[y] = [];
      if (y > 2000) break;
      for (const c of row.children) {
        const letters = (c.getAttribute('r') ?? '').replace(/\d/g, ''), x = letters ? [...letters].reduce((n, l) => n * 26 + l.charCodeAt(0) - 64, 0) - 1 : line.length;
        if (x >= 40) continue;
        const kind = c.getAttribute('t'), v = kid(c, 'v')?.textContent ?? '';
        line[x] = kind === 's' ? shared[+v] ?? '' : kind === 'inlineStr' ? all(c, 't').map(t => t.textContent).join('') : kind === 'b' ? (v === '1' ? 'TRUE' : 'FALSE') : kind === 'str' || kind === 'e' || v === '' ? v
          : dated[+c.getAttribute('s')] ? new Date(Math.round((+v - 25569) * 864e5)).toISOString().slice(0, +v % 1 ? 16 : 10).replace('T', ' ') : +(+v).toPrecision(12);
        wide = Math.max(wide, x + 1);
      }
    }
    const table = document.createElement('table');
    table.append(box('tr', '', box('th'), ...Array.from({ length: wide }, (_, x) => box('th', '', column(x)))));
    for (let y = 0; y < Math.min(grid.length, 300); y++) table.append(box('tr', '', box('th', '', String(y + 1)), ...Array.from({ length: wide }, (_, x) => { const v = grid[y]?.[x] ?? ''; return box('td', typeof v === 'number' ? 'n' : '', String(v)); })));
    room.replaceChildren(table);
  };
  for (const s of sheets.slice(0, 20)) { const tab = box('button', '', s.name); tab.onclick = () => open(s, tab); tabs.append(tab); }
  page.append(room, ...(sheets.length > 1 ? [tabs] : []));
  await open(sheets[0], tabs.firstElementChild);
  return page;
}

async function slidePage(blob) {
  const file = await parcel(blob), names = [...file.at.keys()].filter(n => /^ppt\/slides\/slide\d+\.xml$/.test(n)).sort((a, b) => parseInt(a.slice(16)) - parseInt(b.slice(16))), page = box('div', 'slides');
  if (!names.length) throw new Error('no slides in it');
  for (const [n, name] of names.slice(0, 100).entries()) {
    const slide = box('article', 'slide', box('small', '', `${n + 1}`));
    for (const [k, p] of all(tree(await file.text(name)), 'p').entries()) { const words = all(p, 't').map(t => t.textContent).join(''); if (words) slide.append(box(k ? 'p' : 'h1', '', words)); }
    page.append(slide);
  }
  return page;
}

async function page(blob, path, url) {
  const ending = cut(path)[1].toLowerCase();
  if (/^\.do[ct][xm]$/.test(ending)) return wordPage(blob, url);
  if (/^\.o(dt|tt)$/.test(ending)) return openPage(blob);
  if (/^\.xl[st][xm]$/.test(ending)) return sheetPage(blob);
  if (/^\.p(pt|ot|ps)[xm]$/.test(ending)) return slidePage(blob);
  const text = await blob.slice(0, MOST_TEXT).text();
  return box('pre', 'plain', blob.size > MOST_TEXT ? `${text}\n…` : text);
}

async function layered(blob) {
  const v = new DataView(await blob.arrayBuffer()), big = v.getUint16(4) === 2, tones = v.getUint16(12), h = v.getUint32(14), w = v.getUint32(18), mode = v.getUint16(24);
  if (v.getUint16(22) !== 8 || ![1, 3].includes(mode) || w * h > 6e7) return null;
  let at = 26;
  at += 4 + v.getUint32(at);
  at += 4 + v.getUint32(at);
  at += big ? 8 + Number(v.getBigUint64(at)) : 4 + v.getUint32(at);
  const packed = v.getUint16(at), all = new Uint8Array(tones * h * w), src = new Uint8Array(v.buffer);
  at += 2;
  if (packed === 0) all.set(src.subarray(at, at + all.length));
  else if (packed === 1) {
    let from = at + tones * h * (big ? 4 : 2);
    for (let row = 0; row < tones * h; row++) {
      const end = from + (big ? v.getUint32(at + row * 4) : v.getUint16(at + row * 2));
      let to = row * w;
      while (from < end) {
        const n = src[from++];
        if (n < 128) { all.set(src.subarray(from, from + n + 1), to); from += n + 1; to += n + 1; }
        else if (n > 128) { all.fill(src[from++], to, to + 257 - n); to += 257 - n; }
      }
    }
  } else return null;
  const canvas = Object.assign(document.createElement('canvas'), { width: w, height: h }), pad = canvas.getContext('2d'), image = pad.createImageData(w, h), size = w * h;
  for (let i = 0; i < size; i++) {
    for (let c = 0; c < 3; c++) image.data[i * 4 + c] = all[(mode === 3 ? c * size : 0) + i];
    image.data[i * 4 + 3] = 255;
  }
  pad.putImageData(image, 0, 0);
  canvas.className = 'layered';
  return canvas;
}
