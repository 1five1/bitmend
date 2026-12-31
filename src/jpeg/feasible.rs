use super::Repairer;

type Axis = [f64; 3];

const RED: Axis = [0.299, -0.168736, 0.5];
const GREEN: Axis = [0.587, -0.331264, -0.418688];
const BLUE: Axis = [0.114, 0.5, -0.081312];
const Y: Axis = [1., 0., 0.];
const CB: Axis = [0., 1., 0.];
const CR: Axis = [0., 0., 1.];

const fn dot(a: Axis, b: Axis) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

const fn cross(a: Axis, b: Axis) -> Axis {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

struct Plane {
    normal: Axis,
    extent: f64,
}

impl Plane {
    const fn new(normal: Axis) -> Self {
        let width = dot(normal, RED).abs() + dot(normal, GREEN).abs() + dot(normal, BLUE).abs();
        Self {
            normal,
            extent: 127.5 * width,
        }
    }

    #[inline]
    fn separates(&self, center: Axis, radius: Axis) -> bool {
        dot(self.normal, center).abs() > self.extent + dot(self.normal.map(f64::abs), radius) + 1e-7
    }
}

const PLANES: [Plane; 15] = [
    Plane::new(CB),
    Plane::new(CR),
    Plane::new(cross(Y, RED)),
    Plane::new(cross(Y, GREEN)),
    Plane::new(cross(Y, BLUE)),
    Plane::new(Y),
    Plane::new(cross(GREEN, BLUE)),
    Plane::new(cross(BLUE, RED)),
    Plane::new(cross(RED, GREEN)),
    Plane::new(cross(CB, RED)),
    Plane::new(cross(CB, GREEN)),
    Plane::new(cross(CB, BLUE)),
    Plane::new(cross(CR, RED)),
    Plane::new(cross(CR, GREEN)),
    Plane::new(cross(CR, BLUE)),
];

fn incompatible(dc: [i64; 3], unit: Axis, subsampled: bool) -> bool {
    let center = [
        dc[0] as f64 * unit[0] + 0.5,
        dc[1] as f64 * unit[1],
        dc[2] as f64 * unit[2],
    ];
    let mut radius = unit.map(|q| 0.5 * q + 0.25 / 8. + 0.51);
    let axes = if subsampled {
        radius[1] += 0.5;
        radius[2] += 0.5;
        5
    } else {
        15
    };
    PLANES[..axes].iter().any(|p| p.separates(center, radius))
}

pub(super) fn conflicts(r: &Repairer, mcu_index: usize) -> bool {
    let geo = r.geo();
    let hdr = r.d.hdr();
    if !r.d.valid
        || mcu_index >= r.d.n
        || geo.ncomp != 3
        || !hdr.allow_ycbcr
        || r.data.get(2..4) != Some(&[255, 224])
        || r.data.get(6..11) != Some(b"JFIF\0")
        || !hdr.scan.iter().map(|s| s.id).eq([1, 2, 3])
        || !hdr.comps.iter().map(|c| c.id).eq([1, 2, 3])
        || geo.hv[1..] != [(1, 1), (1, 1)]
    {
        return false;
    }
    let (h, v) = geo.hv[0];
    if !matches!((h, v), (1, 1) | (2, 1) | (2, 2))
        || (mcu_index % geo.mcux + 1) * h * 8 > geo.x
        || (mcu_index / geo.mcux + 1) * v * 8 > geo.y
    {
        return false;
    }
    let start = mcu_index * r.ns;
    let cb = start + h * v;
    let dc = [r.d.dc[start], r.d.dc[cb], r.d.dc[cb + 1]];
    let unit = std::array::from_fn(|k| f64::from(r.qdc[k]));
    incompatible(dc, unit, h * v > 1)
}
