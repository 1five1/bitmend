mod finish;
mod lean;
mod plan;
mod weave;

use super::share;

pub(super) type Colour = [f32; 3];
pub(super) type Hint<'a> = Option<&'a (dyn Fn(usize, usize) -> Colour + Sync)>;

#[derive(Clone)]
pub(super) struct Picture {
    pub wide: usize,
    pub high: usize,
    pub pixels: Vec<Colour>,
    pub hole: Vec<bool>,
}

impl Picture {
    fn at(&self, x: f32, y: isize) -> Colour {
        let y = y.clamp(0, self.high as isize - 1) as usize;
        let x = x.clamp(0., (self.wide - 1) as f32);
        let left = x as usize;
        let right = (left + 1).min(self.wide - 1);
        mix(self.pixels[y * self.wide + left], self.pixels[y * self.wide + right], x - left as f32)
    }

    fn cut(&self, columns: (usize, usize), rows: (usize, usize)) -> Picture {
        let near = |y: usize| y * self.wide + columns.0..y * self.wide + columns.1;
        Picture {
            wide: columns.1 - columns.0,
            high: rows.1 - rows.0,
            pixels: (rows.0..rows.1).flat_map(|y| &self.pixels[near(y)]).copied().collect(),
            hole: (rows.0..rows.1).flat_map(|y| &self.hole[near(y)]).copied().collect(),
        }
    }
}

struct Band {
    from: usize,
    to: usize,
    top: Vec<usize>,
    end: Vec<usize>,
}

impl Band {
    fn wide(&self) -> usize {
        self.to - self.from
    }

    fn rows(&self) -> (usize, usize) {
        let top = self.top.iter().min().copied().unwrap_or(0);
        (top, self.end.iter().max().copied().unwrap_or(top))
    }

    fn deepest(&self) -> usize {
        self.top.iter().zip(&self.end).map(|(t, e)| e - t).max().unwrap_or(0)
    }

    fn moved(&self, columns: usize, rows: usize) -> Band {
        Band {
            from: self.from - columns,
            to: self.to - columns,
            top: self.top.iter().map(|t| t - rows).collect(),
            end: self.end.iter().map(|e| e - rows).collect(),
        }
    }

    fn spots(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        (0..self.wide()).flat_map(|x| (self.top[x]..self.end[x]).map(move |y| (x, y)))
    }
}

fn differ(a: Colour, b: Colour) -> f32 {
    (a[0] - b[0]).abs() + 0.6 * ((a[1] - b[1]).abs() + (a[2] - b[2]).abs())
}

fn mix(a: Colour, b: Colour, t: f32) -> Colour {
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]
}

fn blur(v: &[f32], wide: usize, high: usize, reach: usize) -> Vec<f32> {
    let mut across = vec![0f32; v.len()];
    for y in 0..high {
        let row = &v[y * wide..(y + 1) * wide];
        let mut sum: f32 = row[..reach.min(wide)].iter().fold(0., |s, x| s + x);
        let mut n = reach.min(wide) as f32;
        for x in 0..wide {
            if x + reach < wide {
                sum += row[x + reach];
                n += 1.;
            }
            if x > reach {
                sum -= row[x - reach - 1];
                n -= 1.;
            }
            across[y * wide + x] = sum / n;
        }
    }
    let mut out = vec![0f32; v.len()];
    let mut sums = vec![0f32; wide];
    let mut n = 0.;
    for y in 0..reach.min(high) {
        sums.iter_mut().zip(&across[y * wide..]).for_each(|(s, x)| *s += x);
        n += 1.;
    }
    for y in 0..high {
        if y + reach < high {
            sums.iter_mut().zip(&across[(y + reach) * wide..]).for_each(|(s, x)| *s += x);
            n += 1.;
        }
        if y > reach {
            sums.iter_mut().zip(&across[(y - reach - 1) * wide..]).for_each(|(s, x)| *s -= x);
            n -= 1.;
        }
        out[y * wide..].iter_mut().zip(&sums).for_each(|(o, s)| *o = s / n);
    }
    out
}

fn bands(picture: &Picture) -> Vec<Band> {
    let (wide, high) = (picture.wide, picture.high);
    let mut open: Vec<Band> = Vec::new();
    let mut done = Vec::new();
    for x in 0..wide {
        let mut next = Vec::new();
        let mut y = 0;
        while y < high {
            let start = y;
            while y < high && picture.hole[y * wide + x] {
                y += 1;
            }
            if y == start {
                y += 1;
                continue;
            }
            let touching = open.iter().position(|b| {
                let last = b.top.len() - 1;
                b.to == x && b.top[last] < y && start < b.end[last]
            });
            next.push(match touching {
                Some(k) => {
                    let mut band = open.remove(k);
                    band.to = x + 1;
                    band.top.push(start);
                    band.end.push(y);
                    band
                }
                None => Band { from: x, to: x + 1, top: vec![start], end: vec![y] },
            });
        }
        done.append(&mut open);
        open = next;
    }
    done.append(&mut open);
    done
}

pub(super) fn paint(picture: &mut Picture, hint: Hint, long: bool) {
    let all = bands(picture);
    let done: Vec<Vec<(usize, Colour)>> = if all.len() > 6 {
        let hands = all.len().min(12);
        share((0..hands).collect(), |k| {
            all.iter().skip(k).step_by(hands).flat_map(|band| patch(picture, band, hint, long)).collect()
        })
    } else {
        all.iter().map(|band| patch(picture, band, hint, long)).collect()
    };
    for (i, colour) in done.into_iter().flatten() {
        picture.pixels[i] = colour;
    }
}

fn patch(whole: &Picture, band: &Band, hint: Hint, long: bool) -> Vec<(usize, Colour)> {
    let (top, end) = band.rows();
    let tall = end - top;
    let (above, beside) =
        if long { ((tall * 5 / 2 + 60).min(460), tall * 4 + 240) } else { ((tall * 3 / 2 + 60).min(300), tall * 3 + 160) };
    let rows = (top.saturating_sub(above), (end + above).min(whole.high));
    let columns = (band.from.saturating_sub(beside) / 8 * 8, (band.to + beside).min(whole.wide));
    let mut picture = whole.cut(columns, rows);
    let band = &band.moved(columns.0, rows.0);
    let lean = lean::find(&picture, band);
    let agree = plan::agree(&picture, band, &lean.lean);
    let mut plan = plan::draw(&mut picture, band, &lean);
    let wide = picture.wide;
    for (x, y) in band.spots() {
        let sure = (0.22 + agree[x]).min(1.);
        let i = y * wide + band.from + x;
        plan.trust[i] = plan.trust[i].sqrt().max(0.75 * sure) * sure;
    }
    if let Some(hint) = hint {
        plan::follow(&mut picture, band, rows.0, &|x, y| hint(columns.0 / 8 + x, y));
        for (x, y) in band.spots() {
            let i = y * wide + band.from + x;
            plan.calm[i] = 1.;
            plan.trust[i] = plan.trust[i].max(0.35);
        }
    }
    weave::weave(&mut picture, band, &plan, long);
    finish::blend(&mut picture, band);
    finish::grain(&mut picture, band, if long { 0.8 } else { 0.9 });
    let place = |(x, y): (usize, usize)| {
        let here = picture.pixels[y * wide + band.from + x];
        ((rows.0 + y) * whole.wide + columns.0 + band.from + x, here)
    };
    band.spots().map(place).collect()
}
