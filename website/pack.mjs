import fs from 'node:fs';
import zlib from 'node:zlib';
const [, , wasm, to] = process.argv;
const read = f => fs.readFileSync(new URL(f, import.meta.url), 'utf8');
const parts = {
  STYLE: read('page.css'),
  WORKER: read('worker.js').replaceAll('</', '<\\/'),
  ENGINE: zlib.gzipSync(fs.readFileSync(wasm), { level: 9 }).toString('base64'),
  ICONS: JSON.stringify(Object.fromEntries(['photo', 'video', 'sound', 'pdf', 'zip', 'word', 'excel', 'powerpoint', 'sqlite', 'minecraft'].map(n => [n, read(`../images/icons/${n}.svg`).trim()]))).replaceAll('</', '<\\/'),
  LOGO: read('../images/icon.svg').trim(),
  SAMPLES: JSON.stringify(Object.fromEntries(['city.jpg', 'glass.jpg', 'lake trip.zip', 'sunset.jpg', 'sunset-fixed.jpg'].map(n => [n, fs.readFileSync(new URL(`samples/${n}`, import.meta.url)).toString('base64')]))),
  APP: ['app', 'core', 'inside', 'view', 'list', 'save', 'party', 'start'].map(n => read(`${n}.js`)).join('\n').replaceAll('</script', '<\\/script'),
};
const page = read('page.html').replace(/\{\{(\w+)\}\}/g, (_, k) => parts[k]);
fs.writeFileSync(to, page);
console.log(`${to}: ${(page.length / 1e6).toFixed(1)} MB`);
