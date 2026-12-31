#![allow(dead_code)]

pub(crate) const VERSION: &str = "0.9.2.4";

#[path = "../src/byte_repair.rs"]
mod byte_repair;
#[path = "../src/deep.rs"]
mod deep;
#[path = "../src/detail.rs"]
mod detail;
#[path = "../src/disk.rs"]
mod disk;
#[path = "../src/raw.rs"]
mod raw;
#[path = "../src/rescue.rs"]
mod rescue;
#[path = "../src/rules.rs"]
mod rules;
#[path = "../src/sent.rs"]
mod sent;
#[path = "../src/spare/mod.rs"]
mod spare;
#[path = "../src/strip.rs"]
mod strip;
#[path = "../src/film/mod.rs"]
mod film;
#[path = "../src/jpeg/mod.rs"]
mod jpeg;
#[path = "../src/mend.rs"]
mod mend;
#[path = "../src/world/mod.rs"]
mod world;
#[path = "../src/table/mod.rs"]
mod table;
#[path = "../src/gif/mod.rs"]
mod gif;
#[path = "../src/mp3/mod.rs"]
mod mp3;
#[path = "../src/webp/mod.rs"]
mod webp;
#[path = "../src/riff/mod.rs"]
mod riff;
#[path = "../src/ole/mod.rs"]
mod ole;
#[path = "../src/fit.rs"]
mod fit;
#[path = "../src/zst/mod.rs"]
mod zst;
#[path = "../src/git.rs"]
mod git;
#[path = "../src/jxl/mod.rs"]
mod jxl;
#[path = "../src/text/mod.rs"]
mod text;
#[path = "../src/psd/mod.rs"]
mod psd;
#[path = "../src/lz4.rs"]
mod lz4;
#[path = "../src/tiff/mod.rs"]
mod tiff;
#[path = "../src/bmp.rs"]
mod bmp;
#[path = "../src/heif/mod.rs"]
mod heif;
#[path = "../src/hevc/mod.rs"]
mod hevc;
#[path = "../src/numpy.rs"]
mod numpy;
#[path = "../src/png/mod.rs"]
mod png;
#[path = "../src/repetition.rs"]
mod repetition;
#[path = "../src/salvage.rs"]
mod salvage;
#[path = "../src/twins.rs"]
mod twins;
#[path = "../src/util.rs"]
mod util;
#[path = "../src/sums/mod.rs"]
mod sums;

use std::cell::RefCell;
use std::path::{Path, PathBuf};

use jpeg::realign::Drawing;
use mend::Verdict;
use spare::{Seen, Spare, State};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Format {
    Jpeg,
    Png,
}

thread_local! {
    static OUTPUT: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
    static NOTE: RefCell<String> = const { RefCell::new(String::new()) };
    static DETAIL: RefCell<String> = const { RefCell::new(String::new()) };
    static SPARE: RefCell<Option<(Spare, Vec<Seen>)>> = const { RefCell::new(None) };
}

#[no_mangle]
pub extern "C" fn reserve(len: usize) -> *mut u8 {
    let mut buffer = vec![0u8; len].into_boxed_slice();
    let at = buffer.as_mut_ptr();
    std::mem::forget(buffer);
    at
}

unsafe fn taken(at: *mut u8, len: usize) -> Box<[u8]> {
    unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(at, len)) }
}

#[no_mangle]
pub extern "C" fn sit(seat: usize, seats: usize, quick: u32) {
    sums::progress::sit(seat, seats);
    sums::quickly(quick != 0);
}

#[no_mangle]
pub extern "C" fn more() -> u32 {
    sums::more_to_try() as u32
}

fn parts(mut all: &[u8]) -> Vec<Vec<u8>> {
    let mut list = Vec::new();
    while let Some((size, rest)) = all.split_first_chunk::<4>() {
        let n = (u32::from_le_bytes(*size) as usize).min(rest.len());
        list.push(rest[..n].to_vec());
        all = &rest[n..];
    }
    list
}

#[no_mangle]
pub unsafe extern "C" fn repair(
    data: *mut u8,
    data_len: usize,
    ending: *mut u8,
    ending_len: usize,
    extra: *mut u8,
    extra_len: usize,
    locked: u32,
    draw: u32,
) -> u32 {
    let (data, ending, extra) = unsafe { (taken(data, data_len), taken(ending, ending_len), taken(extra, extra_len)) };
    let ending = String::from_utf8_lossy(&ending);
    jpeg::realign::draw_in(match draw {
        0 => Drawing::Off,
        1 => Drawing::Fast,
        _ => Drawing::Long,
    });
    let result = if locked != 0 {
        mend::unlock(&data, &String::from_utf8_lossy(&extra))
    } else if extra.is_empty() {
        mend::mend_any(&data, &ending)
    } else {
        mend::mend_many(&data, &ending, &parts(&extra))
    };
    DETAIL.with(|d| *d.borrow_mut() = {
        let full = detail::Detail::complete(&result);
        format!("{},{}", full.json(), full.places())
    });
    OUTPUT.with(|o| *o.borrow_mut() = result.output.unwrap_or_default());
    NOTE.with(|n| *n.borrow_mut() = result.note);
    match result.verdict {
        Verdict::Unknown => 0,
        Verdict::Healthy => 1,
        Verdict::Proven => 2,
        Verdict::Unsure => 3,
        Verdict::Broken => 4,
        Verdict::CannotRead => 7,
        Verdict::Likely => 8,
        Verdict::Rebuilt => 9,
        Verdict::Locked => 10,
    }
}

#[no_mangle]
pub extern "C" fn output_at() -> *const u8 {
    OUTPUT.with(|o| o.borrow().as_ptr())
}

#[no_mangle]
pub extern "C" fn output_len() -> usize {
    OUTPUT.with(|o| o.borrow().len())
}

#[no_mangle]
pub extern "C" fn note_at() -> *const u8 {
    NOTE.with(|n| n.borrow().as_ptr())
}

#[no_mangle]
pub extern "C" fn note_len() -> usize {
    NOTE.with(|n| n.borrow().len())
}

fn said(answer: Result<String, String>) -> u32 {
    let good = answer.is_ok();
    NOTE.with(|n| *n.borrow_mut() = answer.unwrap_or_else(|e| e));
    good as u32
}

unsafe fn words(at: *mut u8, len: usize) -> String {
    String::from_utf8_lossy(&unsafe { taken(at, len) }).into_owned()
}

#[no_mangle]
pub unsafe extern "C" fn bare(data: *mut u8, len: usize) -> u32 {
    let out = strip::strip(&unsafe { taken(data, len) });
    let good = out.is_some();
    OUTPUT.with(|o| *o.borrow_mut() = out.unwrap_or_default());
    good as u32
}

#[no_mangle]
pub unsafe extern "C" fn find(card: *mut u8, len: usize) -> u32 {
    let card = unsafe { words(card, len) };
    said((|| {
        let mut list = String::new();
        rescue::Card::open(Path::new(&card))?.find(|_, at, found| {
            list += &format!("{at}\t{}\t{}\t{}\n", found.len, found.ending, found.whole as u8);
            Ok(())
        })?;
        Ok(list)
    })())
}

#[no_mangle]
pub unsafe extern "C" fn protect(base: *mut u8, base_len: usize, names: *mut u8, names_len: usize, target: *mut u8, target_len: usize, percent: usize) -> u32 {
    let (base, names, target) = unsafe { (words(base, base_len), words(names, names_len), words(target, target_len)) };
    let names: Vec<PathBuf> = names.split('\n').map(PathBuf::from).collect();
    said(spare::protect(Path::new(&base), &names, Path::new(&target), percent).map(|(files, bytes, size)| format!("{files}\t{bytes}\t{size}")))
}

#[no_mangle]
pub unsafe extern "C" fn inspect(name: *mut u8, len: usize) -> u32 {
    let name = unsafe { words(name, len) };
    said(Spare::open(Path::new(&name)).map(|spare| {
        let seen = spare.inspect();
        let list = seen
            .iter()
            .map(|s| {
                let state = match s.state {
                    State::Fine => "fine",
                    State::Edited => "edited",
                    State::Broken => "broken",
                    State::Gone => "gone",
                };
                format!("{state}\t{}\n", s.path.display())
            })
            .collect();
        SPARE.with(|s| *s.borrow_mut() = Some((spare, seen)));
        list
    }))
}

#[no_mangle]
pub unsafe extern "C" fn restore(which: usize, target: *mut u8, len: usize) -> u32 {
    let target = unsafe { words(target, len) };
    said(SPARE.with(|s| match &*s.borrow() {
        Some((spare, seen)) if which < seen.len() => spare.restore(seen, which, Path::new(&target)).map(|()| String::new()),
        _ => Err("the spare file was closed".into()),
    }))
}

#[no_mangle]
pub extern "C" fn detail_at() -> *const u8 {
    DETAIL.with(|n| n.borrow().as_ptr())
}

#[no_mangle]
pub extern "C" fn detail_len() -> usize {
    DETAIL.with(|n| n.borrow().len())
}
