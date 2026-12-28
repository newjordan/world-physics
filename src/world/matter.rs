//! Matter: what everything is made of, and the book that says where every
//! part of it is.
//!
//! The cloud a world's sun was born from is so much of each of thirty-five
//! elements, and that is all the matter there will ever be in its sky. This
//! module holds the elements (how much of each our own sun's cloud held,
//! and how cold the disc must be before each freezes out of the gas into
//! dust), the arithmetic for moving matter from one place to another
//! without losing or making any, and what each rock of the realm is made
//! of.
//!
//! The first twenty-three of them (`N_MAJOR`) are the book's original; they
//! are what a weight is (`weight`) and every sum of the sky's weights counts
//! them alone. The last twelve (Li, Be, B, F, Co, Cu, Zn, Zr, Ag, Sn, Au, Pb:
//! the gems' and the ores' elements) are TRACES: carried through every
//! chapter exactly like the rest (the same `put`, `take` and `share`, so
//! the book still adds up to the cloud element by element) but not counted
//! in a weight. All twelve together are 7.8 parts in a million of the cloud
//! and about a part in a thousand of a rocky world's stone (cobalt, zinc,
//! copper and fluorine most), and counting them would shift every body's
//! weight, hence its width, its pull and every choice made on them, in every
//! world the book has made. `trace_weight` is theirs.
//!
//! Weights are whole numbers of **pico-Earths** (million-millionths of our
//! own world's weight, about six thousand million tonnes each), so a sun's
//! weight of gas and a mountain's weight of thorium can be counted in the
//! same book. `super::cosmos` keeps the book; its tests hold it to the
//! rule that the places always add up to the cloud.
//!
//! The figures for our own cloud are the measured ones for the Sun's
//! (rounded; Lodders 2003 and Asplund 2009), as are the freezing heats
//! (Lodders 2003, at a ten-thousandth of our air's pressure).

use super::geology::Rock;

/// The elements of the book's original twenty-three (hydrogen to uranium).
pub const N_MAJOR: usize = 23;
/// All of the elements: the original twenty-three and the twelve traces.
pub const N_EL: usize = 35;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[repr(u8)]
pub enum El {
    H,
    He,
    C,
    N,
    O,
    Ne,
    Na,
    Mg,
    Al,
    Si,
    P,
    S,
    Cl,
    Ar,
    K,
    Ca,
    Ti,
    Cr,
    Mn,
    Fe,
    Ni,
    Th,
    U,
    // The traces (after the original twenty-three: every discriminant of
    // those stays what it was).
    Li,
    Be,
    B,
    F,
    Co,
    Cu,
    Zn,
    Zr,
    Ag,
    Sn,
    Au,
    Pb,
}

pub const ELS: [El; N_EL] = [
    El::H,
    El::He,
    El::C,
    El::N,
    El::O,
    El::Ne,
    El::Na,
    El::Mg,
    El::Al,
    El::Si,
    El::P,
    El::S,
    El::Cl,
    El::Ar,
    El::K,
    El::Ca,
    El::Ti,
    El::Cr,
    El::Mn,
    El::Fe,
    El::Ni,
    El::Th,
    El::U,
    El::Li,
    El::Be,
    El::B,
    El::F,
    El::Co,
    El::Cu,
    El::Zn,
    El::Zr,
    El::Ag,
    El::Sn,
    El::Au,
    El::Pb,
];

/// The elements a world's identity (`Cosmos::fingerprint`) and the tests'
/// seals hash: the original twenty-three, so that adding the traces moved no
/// seal. A fingerprint is a world's identity, and re-sealing it to cover the
/// traces is the operator's call.
pub const ELS_SEALED: &[El] = ELS.split_at(N_MAJOR).0;

/// One Earth, in the units weights are kept in.
pub const EARTH: i64 = 1_000_000_000_000;
/// One Sun.
pub const SUN: i64 = 333_000 * EARTH;
/// Everything but hydrogen and helium in our own sun's cloud, parts in ten
/// thousand by weight.
pub const OUR_DUST: i64 = 149;
/// Kilograms in a pico-Earth.
pub const KG: i64 = 5_972_000_000_000;

impl El {
    pub fn name(self) -> &'static str {
        match self {
            El::H => "hydrogen",
            El::He => "helium",
            El::C => "carbon",
            El::N => "nitrogen",
            El::O => "oxygen",
            El::Ne => "neon",
            El::Na => "sodium",
            El::Mg => "magnesium",
            El::Al => "aluminium",
            El::Si => "silicon",
            El::P => "phosphorus",
            El::S => "sulphur",
            El::Cl => "chlorine",
            El::Ar => "argon",
            El::K => "potassium",
            El::Ca => "calcium",
            El::Ti => "titanium",
            El::Cr => "chromium",
            El::Mn => "manganese",
            El::Fe => "iron",
            El::Ni => "nickel",
            El::Th => "thorium",
            El::U => "uranium",
            El::Li => "lithium",
            El::Be => "beryllium",
            El::B => "boron",
            El::F => "fluorine",
            El::Co => "cobalt",
            El::Cu => "copper",
            El::Zn => "zinc",
            El::Zr => "zirconium",
            El::Ag => "silver",
            El::Sn => "tin",
            El::Au => "gold",
            El::Pb => "lead",
        }
    }

    pub fn sign(self) -> &'static str {
        match self {
            El::H => "H",
            El::He => "He",
            El::C => "C",
            El::N => "N",
            El::O => "O",
            El::Ne => "Ne",
            El::Na => "Na",
            El::Mg => "Mg",
            El::Al => "Al",
            El::Si => "Si",
            El::P => "P",
            El::S => "S",
            El::Cl => "Cl",
            El::Ar => "Ar",
            El::K => "K",
            El::Ca => "Ca",
            El::Ti => "Ti",
            El::Cr => "Cr",
            El::Mn => "Mn",
            El::Fe => "Fe",
            El::Ni => "Ni",
            El::Th => "Th",
            El::U => "U",
            El::Li => "Li",
            El::Be => "Be",
            El::B => "B",
            El::F => "F",
            El::Co => "Co",
            El::Cu => "Cu",
            El::Zn => "Zn",
            El::Zr => "Zr",
            El::Ag => "Ag",
            El::Sn => "Sn",
            El::Au => "Au",
            El::Pb => "Pb",
        }
    }

    /// One of the twelve traces (`N_MAJOR`): carried in the book, not
    /// counted in a weight.
    pub fn is_trace(self) -> bool {
        self as usize >= N_MAJOR
    }

    /// How much of it our own sun's cloud held when the sun was born, parts
    /// in a million million by weight. (Hydrogen and helium are worked out
    /// from the rest: `cloud`.) Thorium and uranium are what there was
    /// then, before four and a half thousand million years of decay.
    pub fn in_ours(self) -> i64 {
        match self {
            El::H | El::He => 0,
            El::O => 6_600_000_000,
            El::C => 2_500_000_000,
            El::Ne => 1_400_000_000,
            El::Fe => 1_400_000_000,
            El::N => 770_000_000,
            El::Si => 760_000_000,
            El::Mg => 740_000_000,
            El::S => 370_000_000,
            El::Ar => 85_000_000,
            El::Ni => 80_000_000,
            El::Ca => 70_000_000,
            El::Al => 62_000_000,
            El::Na => 37_000_000,
            El::Cr => 18_000_000,
            El::Mn => 13_000_000,
            El::Cl => 8_000_000,
            El::P => 7_000_000,
            El::K => 4_000_000,
            El::Ti => 3_500_000,
            El::Th => 260,
            El::U => 150,
            // The traces: Lodders 2003 Table 2 N(El)0, atoms per 10^6 Si,
            // as a mass fraction of the proto-Sun's cloud, w = N A / (N(H)0
            // A(H) / X0) with N(H)0 = 2.431e10 and X0 = 0.7110 (the same
            // table's note) and A the CIAAW 2024 abridged atomic weight
            // (source notes: ore-metals.md sections 1 and 5), to four
            // figures. (The conversion gives the original rows within 7 in
            // a hundred, bar Mn, Cr, Ne, Ar, Cl and U.) Each scales with the
            // cloud's dust like the others.
            El::Co => 3_972_000,  // N 2323
            El::Zn => 2_326_000,  // N 1226
            El::Cu => 971_700,    // N 527.0
            El::F => 463_600,     // N 841.1
            El::Zr => 29_990,     // N 11.33
            El::Pb => 19_590,     // N 3.258
            El::Sn => 12_860,     // N 3.733
            El::Li => 11_170,     // N 55.47
            El::B => 5_432,       // N 17.32
            El::Ag => 1_538,      // N 0.4913
            El::Au => 1_117,      // N 0.1955
            El::Be => 193,        // N 0.7374
        }
    }

    /// The heat, in degrees above absolute cold, below which half of it has
    /// frozen out of the disc's gas into dust; `None` for what never does
    /// in a disc, or does by its own rule (`split`: oxygen with the rock
    /// and the ice, carbon and nitrogen as tar and as ices).
    pub fn freezes_at(self) -> Option<i64> {
        match self {
            El::Th => Some(1659),
            El::Al => Some(1653),
            El::U => Some(1610),
            El::Ti => Some(1582),
            El::Ca => Some(1517),
            El::Ni => Some(1353),
            El::Mg => Some(1336),
            El::Fe => Some(1334),
            El::Si => Some(1310),
            El::Cr => Some(1296),
            El::P => Some(1229),
            El::Mn => Some(1158),
            El::K => Some(1006),
            El::Na => Some(958),
            El::Cl => Some(948),
            El::S => Some(664),
            // The traces: Lodders 2003 Table 8, "50% TC (K)" at 1e-4 bar.
            El::Zr => Some(1741), // ZrO2
            El::Be => Some(1452), // melilite
            El::Co => Some(1352), // Fe alloy
            El::Li => Some(1142), // forsterite + enstatite
            El::Au => Some(1060), // Fe alloy
            El::Cu => Some(1037), // Fe alloy
            El::Ag => Some(996),  // Fe alloy
            El::B => Some(908),   // feldspar
            El::F => Some(734),   // F apatite
            El::Pb => Some(727),  // Fe alloy
            El::Zn => Some(726),  // forsterite + enstatite
            El::Sn => Some(704),  // Fe alloy
            El::H | El::He | El::C | El::N | El::O | El::Ne | El::Ar => None,
        }
    }
}

impl El {
    /// The freezing heat the Sossi 2022 model uses (`split_sossi`): the
    /// book's own (Lodders 2003) except where the paper's Supplementary
    /// Table 2, "Tc50 (K) refs 22,76", has another for an element the book
    /// holds (source notes: volatility-core.md section 5e): Si 1265, K
    /// 915, Na 960, Cl 400, and Zn 650 (the book's Lodders row: 726). (The
    /// same table agrees with the book on Th 1659, Al 1653, U 1610, Ca 1517,
    /// Mg 1336, Mn 1158 and the traces it lists: Zr 1741, Be 1452, Li 1142, B
    /// 908, F 734, Pb 727, Sn 704. It lists no Ti, Fe, Ni, Cr, P or S, being
    /// lithophile only, nor Co, Cu, Ag or Au, being siderophile.)
    pub fn freezes_at_sossi(self) -> Option<i64> {
        match self {
            El::Si => Some(1265),
            El::K => Some(915),
            El::Na => Some(960),
            El::Cl => Some(400),
            El::Zn => Some(650),
            _ => self.freezes_at(),
        }
    }
}

/// So much of each element, in pico-Earths.
pub type Stuff = [i64; N_EL];

/// A count for each of the book's elements, indexed by `El as usize`, for a
/// struct that derives `Default`: std gives `Default` only to arrays of up to
/// thirty-two, and the book has thirty-five. It is the array (`Deref`), and
/// `0` of anything `Default` by default.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PerEl<T>(pub [T; N_EL]);

impl<T: Copy + Default> Default for PerEl<T> {
    fn default() -> Self {
        PerEl([T::default(); N_EL])
    }
}

impl<T> std::ops::Deref for PerEl<T> {
    type Target = [T; N_EL];
    fn deref(&self) -> &[T; N_EL] {
        &self.0
    }
}

impl<T> std::ops::DerefMut for PerEl<T> {
    fn deref_mut(&mut self) -> &mut [T; N_EL] {
        &mut self.0
    }
}
pub const NOTHING: Stuff = [0; N_EL];

pub fn muldiv(a: i64, b: i64, c: i64) -> i64 {
    (i128::from(a) * i128::from(b) / i128::from(c.max(1))) as i64
}

/// The weight of a heap: its original twenty-three elements (`N_MAJOR`),
/// the traces not counted (`trace_weight`; see the module's account of why).
pub fn weight(s: &Stuff) -> i64 {
    s[..N_MAJOR].iter().sum()
}

/// The weight of a heap's twelve traces, which `weight` leaves out.
pub fn trace_weight(s: &Stuff) -> i64 {
    s[N_MAJOR..].iter().sum()
}

pub fn put(into: &mut Stuff, what: &Stuff) {
    for k in 0..N_EL {
        into[k] += what[k];
    }
}

/// So many parts in so many of every element of a heap, rounded down.
pub fn share(of: &Stuff, parts: i64, whole: i64) -> Stuff {
    let mut out = NOTHING;
    for k in 0..N_EL {
        out[k] = muldiv(of[k], parts, whole);
    }
    out
}

/// Take a share out of a heap: what is taken is no longer in it.
pub fn take(from: &mut Stuff, parts: i64, whole: i64) -> Stuff {
    let out = share(from, parts.min(whole), whole);
    for k in 0..N_EL {
        from[k] -= out[k];
    }
    out
}

/// Take all of a heap.
pub fn empty(from: &mut Stuff) -> Stuff {
    std::mem::replace(from, NOTHING)
}

/// A cloud of a weight: how much of each element it holds. `dust` is all
/// but hydrogen and helium, parts in ten thousand; `spark` is how near the
/// dying star stood (0 to 100), which sets how much thorium and uranium
/// its blast seeded. A cloud richer in the heavy elements is richer in
/// helium too, since both are the ash of earlier stars.
pub fn cloud(whole: i64, dust: i64, spark: i64) -> Stuff {
    const MILLION_MILLION: i64 = 1_000_000_000_000;
    let mut s = NOTHING;
    let mut heavy = 0;
    for el in ELS {
        let mut parts = el.in_ours() * dust / OUR_DUST;
        if matches!(el, El::Th | El::U) {
            parts = parts * (60 + spark * 8 / 10) / 100;
        }
        s[el as usize] = muldiv(whole, parts, MILLION_MILLION);
        // (The traces are not counted in the helium or the weight: the cloud
        // is `whole` of its original twenty-three, the traces on top.)
        if !el.is_trace() {
            heavy += parts;
        }
    }
    s[El::He as usize] = muldiv(whole, 248_500_000_000 + heavy * 17 / 10, MILLION_MILLION);
    s[El::H as usize] = whole - weight(&s);
    s
}

/// How much of an element has frozen out of the gas at a heat, parts in a
/// thousand: half at its own freezing heat, all of it a sixth colder than
/// that, none a sixth hotter.
pub fn frozen(el: El, heat: i64) -> i64 {
    el.freezes_at().map_or(0, |at| (500 + (at - heat) * 3000 / at).clamp(0, 1000))
}

/// How much of an element has frozen out of the gas at a heat, parts in a
/// thousand, along Sossi et al. 2022's eq. 1,
/// `0.5 (1 + erf((Tc50 - T) / (sigma sqrt 2)))`, with their Tc50
/// (`El::freezes_at_sossi`) and a curve `sigma` kelvin wide (the file's
/// section 5a: 57 K for Vesta, a near-step; 226 K for Earth, "a gradual
/// curve"; the sourced disc takes Earth's, `cosmos::SOSSI_WIDTH`). Resolved to
/// a part in a thousand: an element more than 3.3 widths under the heat has
/// none.
pub fn frozen_step(el: El, heat: f64, sigma: f64) -> i64 {
    el.freezes_at_sossi().map_or(0, |at| {
        let part = 0.5 * (1.0 + libm::erf((at as f64 - heat) / (sigma * std::f64::consts::SQRT_2)));
        ((part * 1000.0).round() as i64).clamp(0, 1000)
    })
}

/// The carbon carriers of the dust and the heat each is destroyed at: parts
/// in a thousand million of the cosmic carbon, and kelvin. The shares are Li,
/// Bergin, Blake, Ciesla & Hirschmann 2021 (Sci. Adv. 7, eabd3632), Table
/// S5: half of the carbon is in the dust (refractory organics 0.30,
/// aromatics 0.05, aliphatics 0.05, amorphous carbon 0.05, and "others"
/// 0.05) and the other half is ice. The heats are their Table S2: aliphatics
/// 394 K and aromatics 425 K; the refractory organics at the 500 K the paper
/// "adopt[s] as the effective sublimation temperature of refractory carbon
/// carriers" (their Table S1: kerogen I and II 508 and 478 K for a hundred
/// years' heating; Gail & Trieloff 2017's pyrolysis law: 425-450 K);
/// amorphous carbon 1100 K (Li's Table S2, Gail & Trieloff's Table 1). Left
/// out: the "others" (their 50 K, assumed, is an ice's, so they go with the
/// book's ices, and a step 57 K wide at 50 K is not a step), and silicon
/// carbide (2.5e-6 of the carbon, "> 1100 K"; about a part per million of a
/// hot body's rock, and it would make a ring too hot to freeze anything hold
/// some).
const SOOT: [(i64, f64); 4] = [(50_000_000, 394.0), (50_000_000, 425.0), (300_000_000, 500.0), (50_000_000, 1100.0)];
/// The whole, parts in a thousand million.
const SOOT_WHOLE: i64 = 1_000_000_000;

/// How much of the carbon is still in the dust of a body that formed at a
/// heat, parts in a thousand million: each carrier survives as a near-step
/// about its own destruction heat, `0.5 (1 + erf((T_i - T) / (sigma sqrt 2)))`
/// like `frozen_step` (the carriers are lost for good, so a body keeps the
/// carbon that had not yet gone at the hottest the dust it gathered ever got,
/// Li et al.'s "irreversible sublimation"). `sigma` is the one step width
/// the stone's steps use: the spread of the heats a body's precursors
/// carry (Sossi et al. 2022), a judgment applied to the carbon's carriers
/// (neither Li nor Gail & Trieloff gives a width for them).
pub fn soot_kept(heat: f64, sigma: f64) -> i64 {
    let kept: f64 = SOOT.iter().map(|(part, at)| *part as f64 * 0.5 * (1.0 + libm::erf((at - heat) / (sigma * std::f64::consts::SQRT_2)))).sum();
    kept.round() as i64
}

/// Whether the sourced disc's carbon is the soot line's (`soot_kept`, with
/// the core's share by `cosmos::CORE_D_C`) or the rule's hundredth in the metal
/// and tenth as tar. OFF: the soot line alone is not adopted.
///
/// The finding (source notes: carbon-deficit.md; the rule is built and
/// tested, `split_sossi_with(.., true)`): dust carbon survives to its
/// carriers' destruction heats (Li et al. 2021 Table S2: aliphatics 394 K,
/// aromatics 425 K, refractory organics 500 K), but amorphous carbon, a tenth
/// of the dust's carbon, lasts to 1100 K (Li; Gail & Trieloff 2017), and the
/// Sossi disc's rings at the Earth's distance lie at 1100-1250 K. With it ON,
/// our cloud's Earth analogue (1187 K, the merger of the rings at 1222 K and
/// 1105 K) holds 6975 ppm carbon bulk and 2020 ppm in its silicate (the core
/// takes 79 in 100 with D_C = 10), against Marty 2012's 526 +- 206 and the
/// bulk silicate Earth's 140 +- 40 (Hirschmann 2018): thirteen times too
/// much, and seed 22 (940 K, all its amorphous carbon kept) holds 2.4 wt%,
/// Li's own 1.7 wt% upper bound. What takes the rest of Earth's carbon away
/// is not in the book: magma-ocean degassing and loss (Bower et al. 2022:
/// 96-98% of the carbon outgassed from a molten mantle), chondrule flash
/// heating (Gail & Trieloff), oxygen erosion of the grains inside 5 AU (Lee et
/// al. 2010) and the differentiated planetesimals' loss (Li; Blanchard et
/// al. 2022). Until one of those is modelled the switch stays off and the
/// sourced disc holds the rule's carbon, as before.
pub const SOOT_CARBON: bool = false;

/// The oxygen the traces' stone-forming oxides would hold in a heap of rock
/// (Li2O, BeO, B2O3, ZrO2 by the weights of their oxides, as `split`'s table
/// counts the others': CIAAW 2024 atomic weights, O 15.999): what `split`
/// leaves out of a rock's oxygen so as not to move it. The other traces freeze
/// as metal, sulphide, fluoride or phosphate and bind none here.
pub fn trace_oxygen(rock: &Stuff) -> i64 {
    // Parts in a thousand of the metal's weight: Li2O 15.999 / (2 x 6.94),
    // BeO 15.999 / 9.0122, B2O3 3 x 15.999 / (2 x 10.81), ZrO2 2 x 15.999 / 91.222.
    const PER_THOUSAND: [(El, i64); 4] = [(El::Li, 1153), (El::Be, 1775), (El::B, 2220), (El::Zr, 351)];
    PER_THOUSAND.iter().map(|(el, per)| rock[*el as usize] * per / 1000).sum()
}

/// `split` with the stone-makers freezing along eq. 1's curve (`frozen_step`)
/// about `stone` kelvin, `sigma` wide, while oxygen's binding and every ice (water, the nitrogen
/// and carbon ices) keep `split`'s rules at `heat`. The carbon in the dust is
/// the rule's unless `SOOT_CARBON`.
pub fn split_sossi(ring: &Stuff, heat: i64, stone: f64, sigma: f64) -> (Stuff, Stuff, i64) {
    split_sossi_with(ring, heat, stone, sigma, SOOT_CARBON)
}

/// `split_sossi` with the carbon chosen: with `soot` it is not the rule's
/// but what the soot line leaves (`soot_kept` at `stone`: about 500 K), in
/// place of the rule's hundredth in the metal and tenth as tar; the nitrogen
/// is as in `split` either way.
pub fn split_sossi_with(ring: &Stuff, heat: i64, stone: f64, sigma: f64, soot: bool) -> (Stuff, Stuff, i64) {
    split_by(ring, heat, &|el| frozen_step(el, stone, sigma), soot.then(|| soot_kept(stone, sigma)))
}

/// One ring of the disc at a given heat, split by what has frozen out of
/// its gas: the rock dust, the ice, and (within the ice) how much is water.
/// What is left of the ring is gas.
///
/// - The metals and the stone-makers freeze by their own heats, hottest
///   first (`frozen`); oxygen freezes with them as far as they bind it (in
///   magnesia, silica, alumina, lime and the rest), and a little carbon
///   and nitrogen go into the metal.
/// - Under 230 degrees a tenth of the carbon and a fiftieth of the
///   nitrogen hold on as tar in the dust.
/// - Under 170 degrees, the snow line, water freezes: all the oxygen not
///   bound in stone or locked up with carbon as its oxide, with its
///   hydrogen.
/// - Under 123 degrees some of the nitrogen freezes with hydrogen, and
///   under 40 the rest of the carbon with the oxygen and hydrogen it holds.
pub fn split(ring: &Stuff, heat: i64) -> (Stuff, Stuff, i64) {
    split_by(ring, heat, &|el| frozen(el, heat), None)
}

/// `split`, with how much of each stone-maker has frozen (parts in a
/// thousand) given by `frozen_of`; the ices go by `heat` as in `split`. The
/// carbon in the dust is the rule's unless `soot` (parts in a thousand
/// million of the carbon kept, `soot_kept`) is given.
fn split_by(ring: &Stuff, heat: i64, frozen_of: &dyn Fn(El) -> i64, soot: Option<i64>) -> (Stuff, Stuff, i64) {
    let mut rock = NOTHING;
    let mut ice = NOTHING;
    let of = |el: El| ring[el as usize];
    for el in ELS {
        rock[el as usize] = of(el) * frozen_of(el) / 1000;
    }
    // Oxygen bound in the stone, by the weights of the oxides: each part is
    // counted only as far as its metal has frozen. (The traces' oxides, Li2O,
    // BeO, B2O3 and ZrO2 (the rest are metal, sulphide or fluoride), are not
    // in the table: they would add about two parts in a hundred thousand to the
    // rock's oxygen and so move every world's, which the traces' being
    // additions forbids; `trace_oxygen` is what they hold.)
    const BOUND: [(El, i64); 9] =
        [(El::Mg, 658), (El::Si, 1139), (El::Al, 889), (El::Ca, 399), (El::Ti, 668), (El::Na, 348), (El::K, 205), (El::P, 1291), (El::Fe, 43)];
    let stone = |frozen: &Stuff| BOUND.iter().map(|(el, per)| frozen[*el as usize] * per / 1000).sum::<i64>();
    rock[El::O as usize] = stone(&rock).min(of(El::O));
    // A hundredth of the carbon and a twenty-thousandth of the nitrogen
    // are taken up in the metal as it freezes; and under 230 degrees a
    // tenth of the carbon and a fiftieth of the nitrogen hold on as tar.
    let metal = frozen_of(El::Fe);
    rock[El::C as usize] = of(El::C) / 100 * metal / 1000;
    rock[El::N as usize] = of(El::N) / 20_000 * metal / 1000;
    if heat < 230 {
        rock[El::C as usize] += of(El::C) / 10;
        rock[El::N as usize] += of(El::N) / 50;
    }
    // On the sourced disc the carbon in the dust is what the soot line
    // leaves, not the rule's hundredth and tenth.
    if let Some(kept) = soot {
        rock[El::C as usize] = muldiv(of(El::C), kept, SOOT_WHOLE);
    }
    // Half the free carbon is in the gas as its oxide, and holds that
    // much oxygen back from the water.
    let free_carbon = of(El::C) - of(El::C) / 10 - of(El::C) / 100;
    let with_carbon = (free_carbon / 2 * 16 / 12).min(of(El::O));
    let mut water = 0;
    if heat < 170 {
        let o = (of(El::O) - stone(ring).min(of(El::O)) - with_carbon).max(0);
        let h = (o * 2 / 16).min(of(El::H));
        ice[El::O as usize] += o;
        ice[El::H as usize] += h;
        water = o + h;
    }
    if heat < 123 {
        // (Fifteen parts in a hundred of the nitrogen: the part that is
        // bound with hydrogen. The rest stays gas however cold the disc.)
        let n = (of(El::N) - rock[El::N as usize]) * 15 / 100;
        let h = (n * 3 / 14).min(of(El::H) - ice[El::H as usize]);
        ice[El::N as usize] += n;
        ice[El::H as usize] += h;
    }
    if heat < 40 {
        let c = of(El::C) - rock[El::C as usize];
        let o = with_carbon.min(of(El::O) - rock[El::O as usize] - ice[El::O as usize]);
        let h = (c / 2 * 4 / 12).min(of(El::H) - ice[El::H as usize]);
        ice[El::C as usize] += c;
        ice[El::O as usize] += o;
        ice[El::H as usize] += h;
    }
    (rock, ice, water)
}

/// What a rock of the realm is made of, parts in a thousand by weight.
pub fn made_of(rock: Rock) -> &'static [(El, i64)] {
    match rock {
        // The shields' old crust and the granite that rises into it.
        Rock::Gneiss | Rock::Granite => &[(El::O, 485), (El::Si, 330), (El::Al, 78), (El::K, 34), (El::Na, 27), (El::Fe, 20), (El::Ca, 14), (El::Mg, 6), (El::Ti, 3), (El::H, 2), (El::P, 1)],
        Rock::Schist | Rock::Breccia => &[(El::O, 470), (El::Si, 285), (El::Al, 88), (El::Fe, 58), (El::K, 28), (El::Mg, 24), (El::Ca, 16), (El::Na, 15), (El::Ti, 6), (El::H, 7), (El::C, 2), (El::P, 1)],
        Rock::Seafloor | Rock::Basalt => &[(El::O, 440), (El::Si, 232), (El::Fe, 86), (El::Al, 80), (El::Ca, 74), (El::Mg, 46), (El::Na, 20), (El::Ti, 11), (El::K, 6), (El::Mn, 2), (El::P, 2), (El::H, 1)],
        Rock::Tuff => &[(El::O, 471), (El::P, 1), (El::Si, 288), (El::Al, 86), (El::Fe, 44), (El::Ca, 40), (El::Na, 28), (El::K, 20), (El::Mg, 14), (El::Ti, 5), (El::H, 3)],
        Rock::Sandstone => &[(El::O, 522), (El::Si, 418), (El::Al, 24), (El::Fe, 10), (El::Ca, 10), (El::K, 9), (El::Mg, 4), (El::Na, 3)],
        Rock::Quartzite => &[(El::O, 531), (El::Si, 463), (El::Al, 4), (El::Fe, 2)],
        Rock::Shale | Rock::Slate => &[(El::O, 482), (El::Si, 272), (El::Al, 88), (El::Fe, 48), (El::K, 30), (El::Ca, 22), (El::Mg, 15), (El::C, 12), (El::Na, 10), (El::H, 8), (El::Ti, 5), (El::S, 5), (El::P, 1), (El::N, 2)],
        // Lime: calcium, carbon and oxygen as shell.
        Rock::Limestone | Rock::Chalk | Rock::Marble => &[(El::O, 478), (El::Ca, 386), (El::C, 116), (El::Mg, 12), (El::Si, 6), (El::Fe, 2)],
        Rock::Peat => &[(El::C, 560), (El::O, 340), (El::H, 62), (El::N, 18), (El::S, 4), (El::Si, 10), (El::Al, 4), (El::Ca, 2)],
        Rock::Coal => &[(El::C, 800), (El::O, 96), (El::H, 52), (El::N, 15), (El::S, 12), (El::Si, 14), (El::Al, 8), (El::Fe, 3)],
        // Rock salt, with a little of the gypsum laid down before it.
        Rock::Salt => &[(El::Cl, 560), (El::Na, 363), (El::O, 37), (El::Ca, 23), (El::S, 17)],
        Rock::Ironstone => &[(El::Fe, 480), (El::O, 372), (El::Si, 110), (El::Al, 14), (El::Mn, 10), (El::Ca, 8), (El::P, 4), (El::H, 2)],
    }
}

/// Millions of tonnes in a pico-Earth.
pub const MT: i64 = 5972;

/// What the realm's ground holds, to a depth: millions of tonnes of each
/// element and of each rock. Every cell is a square kilometre, so a metre
/// of a rock under it is a thousand tonnes for each kilogram the rock
/// weighs to the cubic metre.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Ground {
    /// How deep it was counted, metres below the surface.
    pub depth: i32,
    pub whole: i64,
    pub of: Stuff,
    pub rocks: Vec<(Rock, i64)>,
}

impl Ground {
    /// Count the realm's ground down to `depth` metres: the beds as they
    /// lie, and the basement under them band by band (and any granite in
    /// it), a quarter of a kilometre at a time.
    pub fn of(g: &super::geology::Geology, depth: i32) -> Ground {
        use super::geology::{xy, N, ROCKS};
        let mut by_rock = [0i64; 18];
        for i in 0..N {
            let (x, y) = xy(i);
            let mut deep = 0;
            for u in g.cols[i].iter().rev() {
                let thick = u.thick.min(depth - deep);
                if thick <= 0 {
                    break;
                }
                by_rock[u.rock as usize] += i64::from(thick) * u.rock.density() / 1000;
                deep += thick;
            }
            while deep < depth {
                let step = (depth - deep).min(250);
                let rock = g.rock_under(x, y, deep + step / 2);
                by_rock[rock as usize] += i64::from(step) * rock.density() / 1000;
                deep += step;
            }
        }
        let mut of = NOTHING;
        for rock in ROCKS {
            for (el, parts) in made_of(rock) {
                of[*el as usize] += by_rock[rock as usize] * parts / 1000;
            }
        }
        let mut rocks: Vec<(Rock, i64)> = ROCKS.iter().map(|r| (*r, by_rock[*r as usize])).filter(|(_, mt)| *mt > 0).collect();
        rocks.sort_by_key(|(_, mt)| std::cmp::Reverse(*mt));
        Ground { depth, whole: by_rock.iter().sum(), of, rocks }
    }

    pub fn rock(&self, rock: Rock) -> i64 {
        self.rocks.iter().find(|(r, _)| *r == rock).map_or(0, |(_, mt)| *mt)
    }
}

#[cfg(test)]
#[path = "../../tests/world/matter__tests.rs"]
mod tests;
