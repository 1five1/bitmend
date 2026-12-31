const COLOURS = ['#ffb938', '#3b82f6', '#4b8dfa', '#ffffff', '#4fbf7f'];
const ASKED = 'bitflip-repair-star';
let bits = [], canvas, last, seen = false, partied = false, thanked = 0, askedNow = false, starTimer, touched = 0;

function confetti(box) {
  if (matchMedia('(prefers-reduced-motion:reduce)').matches) return;
  const at = box.getBoundingClientRect(), x = at.left + at.width * 0.73, y = at.top + at.height / 2;
  if (!canvas) {
    canvas = Object.assign(document.createElement('canvas'), { id: 'party', popover: 'manual' });
    document.body.append(canvas);
    canvas.showPopover?.();
    last = 0;
    requestAnimationFrame(fall);
  }
  canvas.width = innerWidth * devicePixelRatio;
  canvas.height = innerHeight * devicePixelRatio;
  for (let i = 0; i < 46; i++) {
    const way = -Math.PI / 2 + (Math.random() - 0.5) * 1.9, speed = 380 + Math.random() * 520;
    bits.push({ x, y, vx: Math.cos(way) * speed, vy: Math.sin(way) * speed, size: 5 + Math.random() * 6, spin: Math.random() * 6, turn: (Math.random() - 0.5) * 14, flip: Math.random() * 6, age: 0, life: 1.1 + Math.random() * 0.6, colour: COLOURS[i % COLOURS.length] });
  }
}

function fall(now) {
  const step = Math.min(0.032, last ? (now - last) / 1000 : 0.016), pen = canvas.getContext('2d');
  last = now;
  pen.setTransform(devicePixelRatio, 0, 0, devicePixelRatio, 0, 0);
  pen.clearRect(0, 0, innerWidth, innerHeight);
  bits = bits.filter(b => (b.age += step) < b.life);
  for (const b of bits) {
    b.vy += 1150 * step; b.vx *= 1 - 1.6 * step; b.x += b.vx * step; b.y += b.vy * step; b.spin += b.turn * step; b.flip += 11 * step;
    pen.save();
    pen.globalAlpha = Math.min(1, (b.life - b.age) * 3);
    pen.translate(b.x, b.y); pen.rotate(b.spin); pen.scale(Math.cos(b.flip), 1);
    pen.fillStyle = b.colour;
    pen.fillRect(-b.size / 2, -b.size / 2, b.size, b.size);
    pen.restore();
  }
  if (bits.length) return requestAnimationFrame(fall);
  canvas.remove();
  canvas = null;
}

function play(box, landed) {
  box.classList.remove('fixed');
  void box.offsetWidth;
  box.classList.add('fixed');
  if (landed) box.querySelector('.ring').addEventListener('animationstart', landed, { once: true });
}

function outcome(item) {
  const kind = typeOf(item), share = item.detail?.percent;
  return [item.kept || kind === 'perfect' ? 'Exactly as before' : kind === 'patched' && share ? `${neat(share)}% real` : kind === 'partly' && share ? `${neat(share)}% saved` : TYPES[kind][0], ['patched', 'partly', 'guess', 'hurt'].includes(kind)];
}

const alreadyAsked = () => { try { return askedNow || !!localStorage.getItem(ASKED); } catch { return askedNow; } };

function starSoon(wait = 10000) {
  clearTimeout(starTimer);
  if (thanked >= 3 && !alreadyAsked()) starTimer = setTimeout(askStar, wait);
}

function askStar() {
  if (alreadyAsked()) return;
  const busy = saving || document.querySelector('dialog[open]') || performance.now() - touched < 2000 || items.some(i => i.state === 'waiting' || i.state === 'working');
  if (busy) return starSoon(1000);
  askedNow = true;
  try { localStorage.setItem(ASKED, '1'); } catch { $('star-once').hidden = true; }
  $('star').showModal();
}

function celebrate(saved, fresh, trouble) {
  const done = saved.filter(i => !i.inner);
  if (!done.length) { if (saved.length && !trouble) toast(`${saved.length > 1 ? plural(saved.length) : nameOf(saved[0].path)} downloaded.`, null, null, true, 4000); return; }
  const all = done.map(item => [savedName(item, nameOf(item.path)), ...outcome(item)]);
  const parts = all.filter(f => f[2]).length, exact = all.filter(f => f[1] === 'Exactly as before').length;
  thanked += fresh.filter(i => !i.ours && !i.inner && REPAIRED.includes(i.state)).length;
  if (seen && (!parts || done.length === 1)) {
    if (!trouble) toast(done.length > 1 ? `${plural(done.length)} saved.` : `${all[0][0]} saved. ${all[0][1]}.`, null, null, true, 4000);
    starSoon();
    return;
  }
  $('result-title').textContent = `${plural(done.length)} saved`;
  $('result-words').textContent = exact === all.length ? (exact > 1 ? 'All exactly as they were before.' : 'Exactly as it was before.')
    : parts ? `${parts === all.length ? (parts > 1 ? 'None of them is complete' : 'It is not complete') : `${parts} of them ${parts > 1 ? 'are' : 'is'} not complete`}, so look before you throw anything away.` : 'Have a look before you throw the broken ones away.';
  const order = [...all].sort((a, b) => b[2] - a[2]), rows = order.slice(0, order.length > 6 ? 5 : 6).map(([name, words, part]) => {
    const row = document.createElement('li'), dot = document.createElement('i'), title = document.createElement('b'), says = document.createElement('span');
    dot.className = part ? 'part' : '';
    title.textContent = title.title = name;
    says.textContent = words;
    row.append(dot, title, says);
    return row;
  });
  if (order.length > 6) rows.push(Object.assign(document.createElement('li'), { textContent: `and ${plural(order.length - 5).replace('file', 'more file')}` }));
  $('result-list').replaceChildren(...rows);
  $('result').showModal();
  const box = document.querySelector('#result .logo');
  const party = !partied && parts < all.length;
  play(box, party ? () => confetti(box) : null);
  partied ||= party;
  seen = true;
}

$('undo').firstElementChild.innerHTML = document.querySelector('#result .logo').innerHTML.replaceAll('tile', 'tile-small');
$('result-close').onclick = () => $('result').close();
$('result').onclose = () => starSoon();
for (const kind of ['pointerdown', 'keydown', 'wheel']) addEventListener(kind, () => { touched = performance.now(); }, { passive: true, capture: true });
$('star-no').onclick = $('star-yes').onclick = () => $('star').close();
$('result').onclick = e => { if (e.target === $('result')) $('result').close(); };

