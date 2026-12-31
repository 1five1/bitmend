const $ = id => document.getElementById(id);
const STATES = ['unsupported', 'clear', 'proven', 'unsure', 'damaged', 'slow', 'failed', 'other', 'likely', 'rebuilt', 'locked'];
const REPAIRED = ['proven', 'likely', 'rebuilt'];
const PICTURE = /\.(jpg|jpeg|jpe|jfif|png|gif|webp|heic|heif|avif|cr2|cr3|nef|arw|dng|raf|pdf|zip|docm|dotx|dotm|xlsm|xltx|xltm|xlsb|pptm|potx|ppsx|ppsm|vsdx|ott|ots|otp|odg|odf|odb|pages|numbers|key|apk|aab|ipa|war|ear|xpi|whl|nupkg|vsix|3mf|kmz|usdz|sb3|mcpack|mcworld|mcaddon|mctemplate|kra|ora|cbr|cb7|svgz|pk3|ggb|mscz|mxl|wav|wave|aif|aiff|aifc|avi|doc|dot|xls|xlt|ppt|pps|pot|msg|vsd|pub|tif|tiff|bmp|dib|procreate|m4b|m4r|3gp|3g2|3gpp|insv|lrv|360|f4v|zst|tzst|pack|lz4|psd|psb|jxl|svg|xml|gpx|kml|tcx|plist|fb2|drawio|dae|json|geojson|ipynb|gltf|har|jsonl|ndjson|docx|xlsx|pptx|odt|ods|odp|epub|cbz|jar|gz|tgz|tar|xz|txz|bz2|bzip2|tbz|tbz2|7z|rar|mp3|flac|ogg|oga|opus|mkv|webm|mka|mp4|m4v|mov|m4a|mca|mcr|nbt|dat|schem|litematic|db|sqlite|sqlite3)$/i;
const SEEN = /\.(bmp|jpe?g|jpe|jfif|png|gif|webp|heic|heif|avif)$/i;
const HEARD = /\.(wav|wave|mp3|flac|ogg|oga|opus|m4a|m4b|m4r)$/i;
const WATCHED = /\.(3gp|3g2|insv|lrv|360|f4v|mp4|m4v|mov|mkv|webm)$/i;
const FILM = /\.(3gp|3g2|insv|lrv|360|f4v|m4b|mp4|m4v|mov|m4a)$/i;
const ICONS = Object.fromEntries(Object.entries(JSON.parse($('icons').textContent)).map(([k, v]) => [k, `data:image/svg+xml,${encodeURIComponent(v)}`]));
const KINDS = { photo: 'jxl psd psb svg tif tiff bmp dib jpg jpeg jpe jfif png gif webp heic heif avif cr2 cr3 nef arw dng raf', video: 'avi 3gp 3g2 3gpp insv lrv 360 f4v mp4 m4v mov mkv webm', sound: 'm4b m4r wav wave aif aiff aifc mp3 flac ogg oga opus m4a mka', pdf: 'pdf', word: 'doc dot docx docm dotx dotm odt ott pages', excel: 'xls xlt xlsx xlsm xltx xltm xlsb ods ots numbers', powerpoint: 'ppt pps pot pptx pptm potx ppsx ppsm odp otp key', sqlite: 'db sqlite sqlite3', minecraft: 'mca mcr nbt dat schem litematic' };
const kindOf = path => { const e = cut(path)[1].slice(1).toLowerCase(); return Object.keys(KINDS).find(k => KINDS[k].split(' ').includes(e)) ?? (PICTURE.test(path) && !PLAIN.test(path) ? 'zip' : null); };
const BACKUP = 'Originals before repair';
const SPARE = 'spare parts.bitflip', SPARES = /\.bitflip$/i, CARD = /\.(img|dd|iso)$/i, BARE = /\.(jpe?g|jpe|jfif|png)$/i;
const FOUND = { clear: '', other: '', damaged: '_damaged' };
const LIMIT = 120000;

let items = [], here = null, saving = false, chosenByHand = false, jump = false, urls = [];
let pool = [], queue = [], hard = [], team = null, ready;

const plural = n => `${n} file${n === 1 ? '' : 's'}`;
const clean = s => s.replace(/[\\/:*?"<>|\u0000-\u001f]/g, '').replace(/[. ]+$/, '');
const cut = name => { const at = name.lastIndexOf('.'); return at > 0 ? [name.slice(0, at), name.slice(at)] : [name, '']; };
const twin = item => !!item?.out && item.out !== item.file && !item.gone;
