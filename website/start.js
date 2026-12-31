function pick(item) {
  here = item;
  if (!item.inner || item.out) return show(item);
  $('stage').replaceChildren(); $('acts').replaceChildren();
  told(item);
  fetched(item).then(() => { if (here === item) show(item); }).catch(() => { if (here === item) $('stage').replaceChildren(box('p', 'none', 'This one cannot be opened here. Download the whole ZIP instead.')); });
}

function startOver() {
  if (saving) return;
  queue = [];
  hard = [];
  team?.stop();
  pool.forEach(slot => { if (slot.item) { clearTimeout(slot.timer); slot.worker.terminate(); slot.item = null; slot.hire(); } });
  for (const item of items) if (item.thumb) URL.revokeObjectURL(item.thumb);
  items = []; at = base = ''; on = null; chosenByHand = false; under = []; lines = [];
  here = null;
  rooms.clear();
  rowsNow.clear();
  $('rows').replaceChildren();
  $('path').dataset.key = '';
  show(null);
  toast('');
  $('news').hidden = true;
  $('two').classList.remove('open');
  $('start').hidden = false; $('two').hidden = true;
}

function samples() {
  const list = Object.entries(JSON.parse($('samples').textContent)).filter(([name]) => name !== 'sunset-fixed.jpg');
  const type = name => /\.jpg$/.test(name) ? 'image/jpeg' : 'application/zip';
  return list.map(([name, data]) => ({ path: `Our broken files/${name}`, ours: true, file: new File([Uint8Array.from(atob(data), c => c.charCodeAt(0))], name, { type: type(name), lastModified: 0 }) }));
}

const [broken, fixed] = $('demo').querySelectorAll('img'), sample = JSON.parse($('samples').textContent);
broken.src = `data:image/jpeg;base64,${sample['sunset.jpg']}`;
fixed.src = `data:image/jpeg;base64,${sample['sunset-fixed.jpg']}`;
$('try').onclick = () => add(samples());
document.querySelectorAll('[data-add]').forEach(b => { b.onclick = () => b.dataset.add === 'folder' ? chooseFolder() : $('pick-files').click(); });
$('over').onclick = startOver;
$('pick-second').onchange = e => { const others = [...e.target.files]; e.target.value = ''; if (here && others.length) again(here, { others }); };
$('pick-files').onchange = e => add(chosen(e.target));
$('pick-folder').onchange = e => add(chosen(e.target));
$('pick-card').onchange = e => { $('card').close(); add(chosen(e.target)); };
$('pick-protect').onchange = e => opened(chosen(e.target));
$('protect').onclick = () => $('guard').showModal();
$('guard-go').onclick = () => { $('guard').close(); chooseProtect(); };
$('memory').onclick = () => $('card').showModal();
$('card-go').onclick = () => $('pick-card').click();
for (const id of ['card', 'guard']) { $(id).onclick = e => { if (e.target === $(id)) $(id).close(); }; $(`${id}-no`).onclick = () => $(id).close(); }
$('keep').href = location.pathname;
$('keep').hidden = location.protocol === 'file:';
let deep = 0;
addEventListener('dragenter', e => { e.preventDefault(); if (e.dataTransfer?.types.includes('Files')) { deep++; $('drop').hidden = false; } });
addEventListener('dragleave', () => { if (--deep <= 0) { deep = 0; $('drop').hidden = true; } });
addEventListener('dragover', e => e.preventDefault());
addEventListener('drop', e => { e.preventDefault(); deep = 0; $('drop').hidden = true; dropped(e.dataTransfer); });
addEventListener('beforeunload', e => { if (saving || items.some(i => !i.ours && !i.saved && i.out && REPAIRED.includes(i.state))) e.preventDefault(); });
