//! From gas to a world: the chapters before the first rock, with every
//! part of the cloud's matter kept in the book from first to last.
//!
//! A seed gives four numbers and no more: how heavy a cloud of gas was, how
//! fast it turned, how much of it was anything but hydrogen and helium, and
//! how near the dying star stood whose blast tipped it into falling. That
//! cloud is so much of each of thirty-five elements (`super::matter`: the
//! original twenty-three and twelve traces, which go through every chapter
//! with the rest but are not counted in a weight), and
//! from then on matter is only ever moved:
//!
//! 1. **Gas into the sun.** The cloud falls in on itself. Its turning
//!    quickens as it shrinks until the gas round its middle can fall no
//!    further and lies out in a disc. Part becomes the star, part the disc,
//!    and the rest is thrown off into the dark. The heart heats as it is
//!    squeezed, and when it passes ten million degrees it lights; from then
//!    on it turns hydrogen to helium and a little of its weight to light.
//! 2. **The worlds gather.** The disc is forty-eight rings, hot near the
//!    star and cold far out. In each, every element is dust or gas by
//!    whether the ring is colder than that element's freezing heat: metal
//!    and stone everywhere, sulphur and the salts' metals not in the
//!    hottest rings, tar past the tar line, water past the snow line, and
//!    the vapour of the warm rings freezing in a heap just beyond it. Each
//!    ring's dust gathers into one body. A body of eight of our worlds in
//!    cold gas swallows it and becomes a giant. The gas not caught drains
//!    into the star and at last is blown away. A giant throws its
//!    neighbours about: most into the dark, some into the star, a little
//!    onto the inner worlds (which is where they get their water), and the
//!    ground just inside it is left as a belt of rubble. Then the inner
//!    bodies strike and join until those left stand far enough apart to
//!    last.
//! 3. **The world's own birth.** The realm's world is the rocky one the
//!    star warms neither too little nor too much. What it is made of is
//!    what its ring froze and what was thrown at it: its iron sinks to a
//!    core, its width and pull follow from its weight and its make, its
//!    thorium, uranium and potassium (decayed to today) are the fire in
//!    its deep, and what air and water it can hold follows from its pull.
//!
//! At every step what leaves one place is put in another: the star, a
//! body, the rubble, or one of four ways into the dark. `Cosmos::accounted`
//! adds the places up, and the tests hold that sum to the cloud, element by
//! element.
//!
//! A cloud that makes no such world is another star in the sky, and the
//! next is tried. What the world is then goes to `super::geology`, whose
//! twenty-four epochs are the last chapter.
//!
//! `Cosmos::of` is the book as above. `Cosmos::of_with(seed, Disc::Sossi2022)`
//! is the opt-in sourced variant: the rings' heat from a steadily accreting
//! disc's midplane (Sossi et al. 2022), the stone-makers frozen by their eq. 1
//! (a cumulative normal in each one's freezing heat, as wide as Earth's own
//! fit: `SOSSI_WIDTH`, so a moderately volatile element is depleted by the
//! measured trend, not stripped), each world's core taking the share of each
//! element that Earth's core holds (Fischer & McDonough). (The dust's carbon
//! as the soot line leaves it, Li et al. 2021, less what the core takes,
//! `CORE_D_C`, is built but off: `matter::SOOT_CARBON`.) The book is exact in
//! both.
//!
//! Whole numbers throughout, so a seed makes the same sky on every machine
//! (the opt-in disc's one stretch of floating point goes through `libm`, and
//! is rounded to whole parts before it touches the book).
//! Weights are pico-Earths, distances thousandths of our world's distance
//! from its sun.

use super::matter::{self, empty, muldiv, put, share, split, split_sossi_with, take, weight, El, Stuff, ELS_SEALED, NOTHING, SOOT_CARBON};
use super::will::{Chaos, Thing};
use crate::hash;
use std::sync::{Arc, Mutex};

pub use super::matter::{EARTH, SUN};

pub const RINGS: usize = 48;
/// Steps of the cloud's fall.
pub const FALL_STEPS: usize = 14;
/// Steps of the disc, a quarter of a million years each.
pub const DISC_STEPS: usize = 24;
/// Our own seas' weight.
pub const OUR_SEAS: i64 = 230_000_000;
/// Our own air's weight.
pub const OUR_AIR: i64 = 862_000;
/// The heat, in thousands of millions of watts, that the decay of
/// thorium, uranium and potassium gives our own world today.
pub const OUR_FIRE: i64 = 19_300;
const TRIES: u32 = 200;

/// How the disc's heat and its worlds' cores are worked out. `Rule` is the
/// book as it has always been (a rule-made heat per ring, each element
/// freezing on a broad ramp round its own heat, a core of fixed shares of
/// iron, nickel and sulphur) and is what `Cosmos::of` makes. `Sossi2022` is
/// the opt-in sourced model: the ring's heat is a steadily accreting
/// disc's midplane (`midplane`), each stone-maker freezes by their eq. 1, a
/// cumulative normal about its own freezing heat `SOSSI_WIDTH` wide
/// (`matter::split_sossi`), and a core takes the
/// shares of each element that Earth's core holds
/// (`Body::core_parts`). (Built but off, `matter::SOOT_CARBON`: the dust's
/// carbon is what the soot line leaves, `matter::soot_kept`, a share of it
/// going to the core, `CORE_D_C`.)
/// Oxygen's binding, the snow line and every ice are the same rules in both.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Disc {
    #[default]
    Rule,
    Sossi2022,
}

// The midplane heat of a high-opacity disc in steady accretion, after
// Sossi, Stotz, Jacobson, Morbidelli & O'Neill 2022 (Nature Astronomy 6:
// 951), eq. 2, with their Methods' opacity and surface density; see
// source notes: volatility-core.md section 5 (5a, 5b, 5c).
//
//     T = (9 tau G M Mdot / (64 pi sigma_B d^3))^(1/4),  tau = kappa Sigma / 2
//
/// Their best-fit accretion rate, solar masses a year (5b: "1.08(+-0.17) x
/// 10^-7"), for the Sun.
const SOSSI_MDOT: f64 = 1.08e-7;
/// The Rosseland mean opacity, m^2 per kg (5c: "~0.3 m2/kg in the range 100
/// - 1500 K").
const SOSSI_KAPPA: f64 = 0.3;
/// The gas surface density at one AU for a rate of 1e-8 solar masses a year,
/// kg per m^2 (5c: "Sigma = 3500 (Mdot/10^-8) (d/AU)^-3/4").
const SOSSI_SIGMA_1AU: f64 = 3500.0;
/// The width of a planet's depletion curve, kelvin, eq. 1's sigma for Earth:
/// "a gradual curve at high sigma (226+-16 K, Earth)" (5a), the weighted fit
/// to the bulk silicate Earth's lithophiles (T0 1144+-12 K; RMS 0.071 over
/// n = 35, Fig. 1's caption). A planet is a sum of precursors each with a
/// step-function pattern and its own T0, so the width is the spread of the
/// T0 of what it gathered ("the higher standard deviation in T0 of the
/// Earth indicates that it collected material with a wider range of
/// temperatures than did Vesta"; Methods: "larger planets should have more
/// gradual depletion patterns (high-sigma) than smaller ones"). Each ring
/// here carries it: judgment, the one width the source measures for a planet
/// (it gives none for other sizes), applied whatever the body that gathers
/// the ring grows to. (Their embryo's, the precursors of one feeding zone
/// about +-0.1 AU wide, is 87+-24 K, Methods; at it a ring at Earth's heat
/// would still hold no zinc, since its own Grand Tack runs gather Earth from
/// 0.7 to 3 AU and 6 to 8 AU, and the book's bodies gather a ring or a few.)
pub const SOSSI_WIDTH: f64 = 226.0;
/// Vesta's fit, kelvin: "approximating a step-function at low sigma (57+-17
/// K, Vesta)" (5a; T0 1081+-29 K). One precursor's width, which the disc
/// used for every ring until `SOSSI_WIDTH`: a ring is a feeding zone's worth
/// of precursors, and 57 K left every element whose freezing heat lay more
/// than three widths (about 170 K) under the ring's with none at all (Zn, Pb,
/// S, Cl, F... in a ring at Earth's heat), where the bulk silicate Earth holds
/// them at 0.002 to 0.15 of the chondritic share. Not used by the disc; kept as
/// the record of the number.
pub const SOSSI_STEP: f64 = 57.0;
/// An Earth's weight in kilograms (Wang, Lineweaver & Ireland 2018, section
/// 4.1 in the same file: 5972.2 x 10^21 kg); the Sun is `SUN / EARTH` of them
/// in this book.
const EARTH_KG: f64 = 5.9722e24;
// SI 2019 defining constants (exact by definition; not in the source file):
// Planck's, Boltzmann's, the speed of light. The Stefan-Boltzmann constant
// follows from them, and the Julian year is 365.25 days of 86400 seconds.
const PLANCK: f64 = 6.626_070_15e-34;
const BOLTZMANN: f64 = 1.380_649e-23;
const LIGHT: f64 = 299_792_458.0;
const YEAR: f64 = 31_557_600.0;
const PI: f64 = std::f64::consts::PI;
/// sigma_B = 2 pi^5 k^4 / (15 h^3 c^2), watts per m^2 per K^4.
const STEFAN_BOLTZMANN: f64 = 2.0 * PI * PI * PI * PI * PI * BOLTZMANN * BOLTZMANN * BOLTZMANN * BOLTZMANN / (15.0 * PLANCK * PLANCK * PLANCK * LIGHT * LIGHT);

/// The midplane heat, kelvin, of the disc at a distance (thousandths of an
/// AU) round a star of a weight (thousandths of our sun's).
///
/// G M for the star is Kepler's third law in the units of the sun and our
/// year (G M = 4 pi^2 AU^3 a year^-2 for one sun), so the AU cancels out of
/// eq. 2. Ring heats are fixed for the disc's life (the paper's
/// planetesimals all form at one time, at the one rate).
pub fn midplane(at: i64, star: i64) -> f64 {
    let (d, m) = (at.max(1) as f64 / 1000.0, star.max(1) as f64 / 1000.0);
    // judgment: their best-fit rate is the Sun's, and the file gives no
    // scaling with a star's weight; a star of m suns takes m times it (the
    // same share of the star accreted each year, whatever the star).
    let rate = SOSSI_MDOT * m;
    let sigma = SOSSI_SIGMA_1AU * (rate / 1e-8) * libm::pow(d, -0.75);
    let tau = SOSSI_KAPPA * sigma / 2.0;
    let sun_kg = (SUN / EARTH) as f64 * EARTH_KG;
    let fourth = 9.0 * PI / 16.0 * tau * m * rate * sun_kg / (STEFAN_BOLTZMANN * d * d * d * YEAR * YEAR * YEAR);
    libm::pow(fourth, 0.25)
}

/// What the seed gives: all the chance there is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Cloud {
    /// Its weight, thousandths of our sun's.
    pub mass: i64,
    /// How fast it turned: the share of its own pull its turning held off,
    /// in thousandths.
    pub spin: i64,
    /// What was not hydrogen or helium, parts in ten thousand (ours: 149).
    pub metal: i64,
    /// How near the dying star stood, 0 far to 100 close: how much thorium
    /// and uranium its dust carried in, and how hard it baked the first
    /// rock dry.
    pub spark: i64,
}

/// One step of the fall.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fall {
    /// How far out the cloud reaches, in our world's distance from its sun.
    pub reach: i64,
    /// The size of the hot heart, thousandths of our sun's (0 before there
    /// is one).
    pub core: i64,
    /// The heat at the heart, degrees above absolute cold.
    pub heat: i64,
    /// How far the cloud has been spun out flat, thousandths.
    pub flat: i64,
    pub lit: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Class {
    Orange,
    Yellow,
    White,
}

impl Class {
    pub fn name(self) -> &'static str {
        match self {
            Class::Orange => "orange",
            Class::Yellow => "yellow",
            Class::White => "white",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Star {
    /// Thousandths of our sun's weight.
    pub mass: i64,
    pub class: Class,
    /// Its light when it first lit, and now, thousandths of our sun's today.
    pub young: i64,
    pub light: i64,
    /// How long it will burn, and how long it has, millions of years.
    pub life: i64,
    pub age: i64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Kind {
    Rock,
    /// A world drowned: a tenth of it or more is ice or water.
    Sea,
    /// A core under deep air it could not turn into a giant's.
    Shroud,
    Giant,
}

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Rock => "rock",
            Kind::Sea => "drowned",
            Kind::Shroud => "shrouded",
            Kind::Giant => "giant",
        }
    }
}

/// The part of each element's whole in Earth's core, in a hundred: Fischer
/// & McDonough, "Earth's core composition and core formation", Table 7
/// "% of Earth's inventory in the core" (source notes: volatility-core.md
/// section 3f): Fe 80, Ni 90, S 95, P 95, Cr 55, Mn 40, and for the traces
/// Co 90, Cu 70, Zn 55, Ag 95, Sn 70, Pb 80, and Au 99 (a highly siderophile
/// element: the table's "HSEs 99", its list at the chapter's section 3.2).
/// The book's other elements are lithophile there (Table 4: none in the core,
/// bar Si at 3.5 weight per cent, which Table 7 gives no share for; the book
/// keeps its Si in the stone), among them the traces Li, Be, B, F and Zr
/// (Table 4: core 0).
pub const EARTH_CORE: [(El, i64); 13] = [
    (El::Fe, 80),
    (El::Ni, 90),
    (El::S, 95),
    (El::P, 95),
    (El::Cr, 55),
    (El::Mn, 40),
    (El::Co, 90),
    (El::Cu, 70),
    (El::Zn, 55),
    (El::Ag, 95),
    (El::Sn, 70),
    (El::Au, 99),
    (El::Pb, 80),
];

/// Carbon's metal/silicate ratio at core formation, by weight, for the
/// sourced disc: the core takes `D f / (D f + 1 - f)` of a body's carbon,
/// `f` its core's share of the rock (so Earth's 0.32 gives 0.82).
/// source notes: carbon-deficit.md section 6. A single number, a
/// judgment between two measurements that disagree: Fischer et al. 2020 find
/// D_C = 1 to 100 at 37-59 GPa and 4200-5200 K (centre 10 on a log scale);
/// Blanchard et al. 2022 find 23-157 at 49-71 GPa and 3600-4000 K (centre 60)
/// and say Fischer's are about ten times too low (their way of counting the
/// carbon in quenched silicate), while the low-pressure runs give 1e2-1e4.
/// Ten is what both papers' whole-Earth results come to: Fischer's core of
/// 0.09-0.20 wt% C against their 120 ppm mantle is 7.5 to 17 times, and
/// Blanchard's 1270 ppm core against the 140 ppm of the silicate Earth is 9
/// times (their 23-157 comes down to that by partial equilibration, to my
/// reading of the 0.16-9.9% of the mantle that meets the accreted metal in
/// each event, which a one-step core does not have). A one-step core at 60
/// would leave 26 ppm in a silicate Earth of 526 ppm bulk (my arithmetic),
/// a fifth of the 140 +- 40 ppm measured.
pub const CORE_D_C: i64 = 10;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Body {
    /// Its distance from the star.
    pub at: i64,
    /// What it is made of, by how it came: frozen as stone and metal, frozen
    /// as ice, or swallowed as gas.
    pub rock: Stuff,
    pub ice: Stuff,
    pub gas: Stuff,
    /// How much of its ice is water.
    pub water: i64,
    /// Great strikes taken, and the last: the smaller's share of the
    /// larger in thousandths, the smaller's weight, and how it fell.
    pub hits: u8,
    pub last: (i64, i64, u32),
    /// Born past the snow line, where iron rusts into the stone and does
    /// not sink.
    pub cold: bool,
    /// How its disc's heat and its core were worked out.
    pub disc: Disc,
    ring: usize,
    /// The rings it gathers from, first to last.
    feeds: (usize, usize),
}

impl Body {
    /// Its whole weight, pico-Earths.
    pub fn mass(&self) -> i64 {
        weight(&self.rock) + weight(&self.ice) + weight(&self.gas)
    }

    /// Its weight in thousandths of ours.
    pub fn weight(&self) -> i64 {
        self.mass() / (EARTH / 1000)
    }

    /// All it is made of, however it came.
    pub fn stuff(&self) -> Stuff {
        let mut all = self.rock;
        put(&mut all, &self.ice);
        put(&mut all, &self.gas);
        all
    }

    /// The ring it first gathered in: its name through the disc's history
    /// (when two strike and join, the heavier's is kept).
    pub fn born_in(&self) -> usize {
        self.ring
    }

    pub fn kind(&self) -> Kind {
        let m = self.mass().max(1);
        if weight(&self.gas) * 2 >= m && m >= 30 * EARTH {
            Kind::Giant
        } else if weight(&self.gas) * 50 >= m {
            Kind::Shroud
        } else if weight(&self.ice) * 10 >= m {
            Kind::Sea
        } else {
            Kind::Rock
        }
    }

    /// What sinks to its middle, element by element, pico-Earths: `core` is
    /// its weight and `super::chem::mantle::silicate_stock` is what is left
    /// of the rock, so the two cannot disagree.
    ///
    /// `Disc::Rule`: most of its iron and nickel and half its sulphur (a
    /// cold-born body's iron mostly rusted instead); a judgment, not a
    /// sourced law. The traces are the exception: the rule has none for the
    /// ore metals, so they take Earth's shares (`EARTH_CORE`, the only sourced
    /// ones) here too; Li, Be, B, F and Zr take none.
    ///
    /// `Disc::Sossi2022`: the share of each element that Earth's core holds
    /// (`EARTH_CORE`), with the same rusting of a cold-born body's iron; and
    /// if `SOOT_CARBON`, carbon by its metal/silicate ratio (`CORE_D_C`),
    /// which is not adopted (no carbon in the core on this disc, as before).
    pub fn core_parts(&self) -> Stuff {
        self.core_parts_with(SOOT_CARBON)
    }

    /// `core_parts` with the sourced disc's carbon chosen: with `soot` the
    /// core takes carbon by `CORE_D_C`.
    pub fn core_parts_with(&self, soot: bool) -> Stuff {
        let mut sunk = NOTHING;
        match self.disc {
            Disc::Rule => {
                sunk[El::Fe as usize] = self.rock[El::Fe as usize] * if self.cold { 20 } else { 85 } / 100;
                sunk[El::Ni as usize] = self.rock[El::Ni as usize] * 95 / 100;
                sunk[El::S as usize] = self.rock[El::S as usize] / 2;
                for (el, share) in EARTH_CORE.iter().filter(|(el, _)| el.is_trace()) {
                    sunk[*el as usize] = self.rock[*el as usize] * share / 100;
                }
            }
            Disc::Sossi2022 => {
                for (el, share) in EARTH_CORE {
                    sunk[el as usize] = self.rock[el as usize] * share / 100;
                }
                if self.cold {
                    sunk[El::Fe as usize] = self.rock[El::Fe as usize] * 20 / 100;
                }
                if soot {
                    // Carbon goes into the metal by its metal/silicate ratio
                    // (`CORE_D_C`), the core's share of the rock being what
                    // the other elements make of it.
                    let (metal, rock) = (weight(&sunk), weight(&self.rock));
                    let metal_d = CORE_D_C * metal;
                    sunk[El::C as usize] = muldiv(self.rock[El::C as usize], metal_d, metal_d + (rock - metal).max(1));
                }
            }
        }
        sunk
    }

    /// The metal that sinks to its middle (`core_parts`, all of it).
    pub fn core(&self) -> i64 {
        weight(&self.core_parts())
    }

    /// The stone over the core.
    pub fn mantle(&self) -> i64 {
        weight(&self.rock) - self.core()
    }

    /// Its width, thousandths of ours. A body of stone and ice is as wide
    /// as its weight to the power 0.27, a little wider for a small core
    /// or for ice; a gas giant is about eleven of our world across however
    /// heavy; a shrouded world is swollen by its air.
    pub fn radius(&self) -> i64 {
        let solid = (weight(&self.rock) + weight(&self.ice)).max(1);
        let thousandths = (solid / (EARTH / 1000)).max(1);
        let base = 1000 + (icbrt(thousandths * 1_000_000) - 1000) * 81 / 100;
        let (core, wet) = (self.core() * 1000 / solid, weight(&self.ice) * 1000 / solid);
        let stone = (base * (1000 + (325 - core) * 2 / 10 + wet * 55 / 100) / 1000).max(50);
        match self.kind() {
            Kind::Giant => {
                let earths = self.mass() / EARTH;
                if earths >= 150 { 11_200 } else { 6000 + (earths - 30).max(0) * 5200 / 120 }
            }
            Kind::Shroud => (stone * (1000 + 6 * (weight(&self.gas) * 1000 / self.mass().max(1))) / 1000).min(stone.max(4500)),
            _ => stone,
        }
    }

    /// Its pull at the ground, thousandths of ours.
    pub fn gravity(&self) -> i64 {
        let r = self.radius().max(1);
        self.weight() * 1_000_000 / (r * r)
    }

    /// Kilograms to a cubic metre, the whole body through.
    pub fn density(&self) -> i64 {
        let r = self.radius().max(1);
        muldiv(5514 * self.weight(), 1_000_000, r * r * r)
    }

    /// How fast a thing must go to leave it for good, metres a second.
    pub fn escape(&self) -> i64 {
        11_186 * isqrt(self.weight() * 1_000_000 / self.radius().max(1)) / 1000
    }

    /// Its width in kilometres.
    pub fn across(&self) -> i64 {
        12_742 * self.radius() / 1000
    }
}

/// The disc at one moment: how much of its gas is left (thousandths), and
/// every body in it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Scene {
    pub gas: i64,
    pub bodies: Vec<Body>,
    /// True once the gas is gone and the bodies are striking one another.
    pub striking: bool,
}

/// What has gone into the dark, by the way it went.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Dark {
    /// Thrown off as the cloud fell in and the star formed.
    pub shed: Stuff,
    /// The disc's last gas, blown away by the young star's wind.
    pub blown: Stuff,
    /// Bodies thrown clean out by the giants.
    pub thrown: Stuff,
    /// Air too light for the world that had it, leaked off to space.
    pub leaked: Stuff,
}

impl Default for Dark {
    /// (Not derived: std gives `Default` only to arrays of up to thirty-two.)
    fn default() -> Self {
        Dark { shed: NOTHING, blown: NOTHING, thrown: NOTHING, leaked: NOTHING }
    }
}

/// The fire in a world's deep today, thousands of millions of watts, by
/// what gives it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Fire {
    pub heavy_uranium: i64,
    pub light_uranium: i64,
    pub thorium: i64,
    pub potassium: i64,
}

impl Fire {
    pub fn all(&self) -> i64 {
        self.heavy_uranium + self.light_uranium + self.thorium + self.potassium
    }
}

/// The realm's world.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Home {
    /// Which of the system's bodies it is.
    pub index: usize,
    /// Weight, width and pull, thousandths of ours.
    pub mass: i64,
    pub radius: i64,
    pub gravity: i64,
    /// Its metal core's share of it, thousandths (ours: 325).
    pub core: i64,
    /// Its year in our days, its day in hours, its tilt in degrees.
    pub year: i64,
    pub day: i64,
    pub tilt: i64,
    /// Its moon, thousandths of ours (0: none), and the pull of its tides,
    /// thousandths of ours.
    pub moon: i64,
    pub tide: i64,
    /// The star's light on it, thousandths of what ours gets.
    pub flux: i64,
    /// The warmth of its air, degrees above absolute cold (ours: 288).
    pub warmth: i64,
    /// Its water as a sea over the whole of it, metres deep (ours: 2700).
    pub seas: i64,
    /// The weight of its air on the ground, thousandths of ours.
    pub air: i64,
    /// The fire in its deep today.
    pub fire: Fire,
    /// That fire for each part of its surface, thousandths of ours: how
    /// hard its plates drive.
    pub heat: i64,
    /// How many of the realm's seven plates are first crust gone cold.
    pub shields: usize,
    /// Falls from the sky to expect in the realm's own epochs.
    pub falls: usize,
    /// Millions of years after the star lit: the last great strike, the
    /// first rain, the first plates.
    pub struck_at: i64,
    pub rain_at: i64,
    pub plates_at: i64,
}

/// What the geology takes from the sky, each held inside what the realm
/// can be built on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Given {
    /// How hard the plates drive, thousandths (750 to 1300).
    pub vigor: i32,
    pub shields: usize,
    /// Plates of sea floor among the six round the heart.
    pub oceans: usize,
    pub falls: usize,
    /// The sea's standing level against ours, metres.
    pub sea_shift: i32,
    /// How many epochs the wet span and the dry span run.
    pub wet: usize,
    pub dry: usize,
    /// How high the snow lies, metres above the sea.
    pub snow: i32,
    /// How high a range can be pushed against the world's pull, thousandths.
    pub heft: i32,
}

impl Given {
    /// A world like ours: what the geology was first tuned on.
    pub const OURS: Given = Given { vigor: 1000, shields: 2, oceans: 1, falls: 5, sea_shift: 0, wet: 6, dry: 5, snow: 2800, heft: 1000 };
}

pub struct Cosmos {
    pub seed: u32,
    /// How its disc's heat and its worlds' cores were worked out.
    pub disc: Disc,
    /// How many clouds fell before one made a world for the realm.
    pub tried: u32,
    pub cloud: Cloud,
    /// The cloud's matter: all there is.
    pub first: Stuff,
    pub fall: Vec<Fall>,
    pub star: Star,
    /// The star's matter today: what it was made of, what fell into it
    /// after, and the hydrogen it has since burnt to helium.
    pub star_stuff: Stuff,
    /// The hydrogen the star has burnt, and the part of that weight it has
    /// turned to light (the rest is helium, in `star_stuff`).
    pub burnt: i64,
    pub lit: i64,
    /// The disc: its weight against the star's (thousandths), how far it
    /// reached, where water froze in it, and the step its gas was blown off.
    pub disc_share: i64,
    pub disc_reach: i64,
    pub snow: i64,
    pub cleared: usize,
    /// The disc's history, a scene a step and then one a strike.
    pub scenes: Vec<Scene>,
    /// The bodies left, nearest the star first.
    pub bodies: Vec<Body>,
    /// What never gathered or was broken off, lying in three places:
    /// among the inner worlds, in the belt inside the first giant, and out
    /// past the last body.
    pub rubble: [Stuff; 3],
    /// The belt of rubble inside the first giant: from, to and its weight.
    pub belt: Option<(i64, i64, i64)>,
    pub dark: Dark,
    pub home: Home,
}

pub(crate) fn isqrt(v: i64) -> i64 {
    (v.max(0) as u64).isqrt() as i64
}

pub(crate) fn icbrt(v: i64) -> i64 {
    let (mut lo, mut hi) = (0i64, 2_000_000i64);
    while lo < hi {
        let mid = (lo + hi + 1) / 2;
        if mid * mid * mid <= v {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    lo
}

/// The fourth root of a number given in thousandths, in thousandths.
fn fourth_root(v: i64) -> i64 {
    isqrt(isqrt(v * 1000) * 1000)
}

/// How warm a bare body stands at a distance from a star of a light,
/// degrees above absolute cold: 255 at our distance from our sun, rising
/// as the fourth root of the light and falling as the root of the
/// distance. (Worked from the light and the distance apart, so that a far
/// world's faint light is not rounded away to nothing.)
fn bare(light: i64, at: i64) -> i64 {
    255 * fourth_root(light) / 1000 * isqrt(1_000_000_000 / at.max(1)) / 1000
}

/// The light of a grown star of a weight, thousandths of our sun's (its
/// weight to the power three and a half).
fn grown_light(mass: i64) -> i64 {
    mass * mass * mass * isqrt(mass * 1000) / 1_000_000_000
}

/// How far a body's own pull beats the star's, for a weight at a distance.
fn hill(at: i64, mass: i64, star: i64) -> i64 {
    at * icbrt(muldiv(mass, 1_000_000_000_000_000, 3 * star)) / 100_000
}

/// How far apart two bodies stand, in thousandths of the reach of the two
/// together (worked without rounding the reach to a whole step first: for
/// small bodies it is only a step or two).
fn apart(a: &Body, b: &Body, star: i64) -> i64 {
    let reach = (a.at + b.at) / 2 * icbrt(muldiv(a.mass() + b.mass(), 1_000_000_000_000_000, 3 * star));
    muldiv((b.at - a.at) * 1000, 100_000, reach.max(1))
}

/// What is left of a weight of something that halves every `half` million
/// years, after `age` million.
pub fn decayed(amount: i64, age: i64, half: i64) -> i64 {
    // Two to the power of minus sixteenths, in 65536ths.
    const STEPS: [i64; 17] = [65536, 62757, 60097, 57549, 55109, 52773, 50535, 48393, 46341, 44376, 42495, 40693, 38968, 37316, 35734, 34219, 32768];
    let halvings = (age / half).min(62);
    let part = (age % half) * 16;
    let (k, between) = ((part / half) as usize, part % half);
    let scale = STEPS[k] + (STEPS[k + 1] - STEPS[k]) * between / half;
    muldiv(amount >> halvings, scale, 65536)
}

/// The fire a heap of rock gives today, from the thorium, uranium and
/// potassium it was made with `age` million years ago. A quarter of the
/// first uranium was the light kind, and one part in 680 of the potassium
/// was the kind that decays; each kind halves in its own time and gives
/// its own heat for its weight.
pub fn fire(rock: &Stuff, age: i64) -> Fire {
    let (u, th, k) = (rock[El::U as usize], rock[El::Th as usize], rock[El::K as usize]);
    Fire {
        heavy_uranium: decayed(u * 758 / 1000, age, 4468) * 565 / 1000,
        light_uranium: decayed(u * 242 / 1000, age, 704) * 3398 / 1000,
        thorium: decayed(th, age, 14_050) * 1577 / 10_000,
        potassium: decayed(k * 147 / 100_000, age, 1251) * 1744 / 10_000,
    }
}

/// The fire of a world of our weight made from the dust of a cloud like
/// ours at our distance, as this book works it out: the measure other
/// worlds' fire is taken against.
fn our_fire() -> i64 {
    let dust = split(&matter::cloud(1000 * EARTH, matter::OUR_DUST, 50), 754).0;
    fire(&share(&dust, EARTH, weight(&dust)), 4567).all()
}

impl Cosmos {
    /// The sky a seed makes, made once and kept.
    pub fn of(seed: u32) -> Arc<Cosmos> {
        Cosmos::of_with(seed, Disc::Rule)
    }

    /// The sky a seed makes with the disc worked out one way or the other,
    /// made once and kept. `Disc::Rule` is `Cosmos::of`.
    pub fn of_with(seed: u32, disc: Disc) -> Arc<Cosmos> {
        static KEPT: Mutex<Vec<Arc<Cosmos>>> = Mutex::new(Vec::new());
        {
            let kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
            if let Some(c) = kept.iter().find(|c| c.seed == seed && c.disc == disc) {
                return c.clone();
            }
        }
        let made = Arc::new(Cosmos::make_with(seed, disc));
        let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
        if kept.len() >= 8 {
            kept.remove(0);
        }
        kept.push(made.clone());
        made
    }

    pub fn make(seed: u32) -> Cosmos {
        Cosmos::make_with(seed, Disc::Rule)
    }

    pub fn make_with(seed: u32, disc: Disc) -> Cosmos {
        Cosmos::make_soot(seed, disc, SOOT_CARBON)
    }

    /// `make_with` with the sourced disc's carbon chosen (`SOOT_CARBON` is
    /// what `make_with` takes).
    pub fn make_soot(seed: u32, disc: Disc, soot: bool) -> Cosmos {
        for tried in 0..TRIES {
            let h = |n: i32| i64::from(hash(n, tried as i32, seed ^ 0xc105_0001));
            let cloud = Cloud { mass: 1000 + h(1) % 800, spin: 4 + h(2) % 28, metal: 80 + h(3) % 180, spark: h(4) % 101 };
            if let Some(c) = Cosmos::play_soot(seed, tried, cloud, true, false, disc, soot) {
                return c;
            }
        }
        Cosmos::ours_soot(seed, disc, soot)
    }

    /// The sky a seed's first cloud makes with the will's hand held still
    /// or not, whether or not it has a world fit for the realm: for
    /// measuring what the will's chaos does to a sky (`super::will`).
    pub fn first_cloud(seed: u32, still: bool) -> Cosmos {
        let h = |n: i32| i64::from(hash(n, 0, seed ^ 0xc105_0001));
        let cloud = Cloud { mass: 1000 + h(1) % 800, spin: 4 + h(2) % 28, metal: 80 + h(3) % 180, spark: h(4) % 101 };
        Cosmos::play(seed, 0, cloud, false, still, Disc::Rule).expect("a world is always chosen when none is asked to fit")
    }

    /// A cloud like our own sun's, and the likeliest world of what it
    /// makes: what a seed gets if none of two hundred clouds made one, and
    /// the measure the tests hold the book against.
    pub fn ours(seed: u32) -> Cosmos {
        Cosmos::ours_with(seed, Disc::Rule)
    }

    /// `ours` with the disc worked out one way or the other.
    pub fn ours_with(seed: u32, disc: Disc) -> Cosmos {
        Cosmos::ours_soot(seed, disc, SOOT_CARBON)
    }

    /// `ours_with` with the sourced disc's carbon chosen.
    pub fn ours_soot(seed: u32, disc: Disc, soot: bool) -> Cosmos {
        let ours = Cloud { mass: 1370, spin: 10, metal: matter::OUR_DUST, spark: 50 };
        Cosmos::play_soot(seed, TRIES, ours, false, false, disc, soot).expect("a world is always chosen when none is asked to fit")
    }

    fn play(seed: u32, tried: u32, cloud: Cloud, fit: bool, still: bool, model: Disc) -> Option<Cosmos> {
        Cosmos::play_soot(seed, tried, cloud, fit, still, model, SOOT_CARBON)
    }

    fn play_soot(seed: u32, tried: u32, cloud: Cloud, fit: bool, still: bool, model: Disc, soot: bool) -> Option<Cosmos> {
        let dice = |n: i32, m: i32| hash(n, m, seed ^ tried.wrapping_mul(0x9e37_79b9) ^ 0xc105_0002);
        // The will's hand in this sky: it sways how much of each thing
        // moves, never the sum (every move below is a taking from one heap
        // and a putting into another).
        let will = if still { Chaos::still(seed ^ tried) } else { Chaos::of(seed ^ tried.wrapping_mul(0x9e37_79b9)) };
        let mut dark = Dark::default();

        // ── 1. Gas into the sun ─────────────────────────────────────────
        // The faster the cloud turns, the more of it is thrown off or left
        // lying in the disc, and the wider the disc.
        let shed = will.sway(250 + cloud.spin * 5, Thing::Cloud, 1, 0);
        let disc_share = 8 + cloud.spin * 2;
        let whole = SUN / 1000 * cloud.mass;
        let first = matter::cloud(whole, cloud.metal, cloud.spark);
        let star_whole = muldiv(whole, 1000 - shed, 1000 + disc_share);
        let disc_whole = muldiv(star_whole, disc_share, 1000);
        let mut left = first;
        let mut star_stuff = take(&mut left, star_whole, whole);
        let disc = take(&mut left, disc_whole, whole - star_whole);
        dark.shed = left;
        let mass = muldiv(star_whole, 1000, SUN);
        let disc_reach = 12 + cloud.spin * 4;
        let rest = 200 + mass * 8 / 10;
        let mut fall = Vec::with_capacity(FALL_STEPS);
        let (mut reach, mut core) = (10_000i64, 0i64);
        for _ in 0..FALL_STEPS {
            reach = (reach * 3 / 5).max(disc_reach);
            if reach <= 1500 {
                core = if core == 0 { 4_000_000 } else { (core * 2 / 5).max(rest) };
            }
            // Squeezed gas heats: by its weight over its width.
            let heat = if core == 0 { 10 } else { 15_000_000 * mass / core };
            fall.push(Fall { reach, core, heat, flat: (disc_reach * 1000 / reach).min(1000), lit: heat >= 10_000_000 });
        }
        // (The young star's light, by the weight it lit with: what warms
        // the disc. Its light as a settled star is worked out below, when
        // all that will fall into it has.)
        let grown = grown_light(mass);

        // ── 2. The worlds gather ────────────────────────────────────────
        let mut at = [0i64; RINGS];
        at[0] = 250;
        for k in 1..RINGS {
            at[k] = at[k - 1] * 1114 / 1000;
        }
        // Gas lies thicker near the star but the rings are wider far out:
        // a ring's share goes as the root of its distance.
        let lot: Vec<i64> = at.iter().map(|&a| if a <= disc_reach * 1000 { isqrt(a) } else { 0 }).collect();
        let lots: i64 = lot.iter().sum::<i64>().max(1);
        let ring: Vec<Stuff> = lot.iter().map(|w| share(&disc, *w, lots)).collect();
        // (What the sharing rounds off falls into the star with the rest.)
        let mut placed = NOTHING;
        for r in &ring {
            put(&mut placed, r);
        }
        for k in 0..matter::N_EL {
            star_stuff[k] += disc[k] - placed[k];
        }
        let first_gas: i64 = ring.iter().map(weight).sum::<i64>().max(1);
        // The snow line, where the disc is at 170 degrees. Inside it the
        // young disc is heated by its own falling as well as by the star,
        // and warms steeply toward the middle (as the distance to the power
        // minus one and a half) until, at 1250 degrees, its own dust begins
        // to boil off and holds it there. Beyond it cools as the root of
        // the distance.
        let snow = 2700 * isqrt(grown * 1000) / 1000;
        let heat_at = |a: i64| {
            if a < snow {
                let nearer = snow * 1000 / a;
                (170 * nearer / 1000 * isqrt(nearer * 1000) / 1000).min(1250)
            } else {
                170 * isqrt(snow * 1_000_000 / a) / 1000
            }
        };
        let mut gas = ring.clone();
        let mut rock_left = vec![NOTHING; RINGS];
        let mut ice_left = vec![NOTHING; RINGS];
        let mut water_left = vec![0i64; RINGS];
        for k in 0..RINGS {
            let (rock, ice, water) = match model {
                Disc::Rule => split(&ring[k], heat_at(at[k])),
                // The ices keep the rule's heat; the stone-makers freeze by
                // the midplane's, along eq. 1's curve for a planet.
                Disc::Sossi2022 => split_sossi_with(&ring[k], heat_at(at[k]), midplane(at[k], mass), SOSSI_WIDTH, soot),
            };
            for e in 0..matter::N_EL {
                gas[k][e] -= rock[e] + ice[e];
            }
            (rock_left[k], ice_left[k], water_left[k]) = (rock, ice, water);
        }
        // Two fifths of the dust inside the snow line drifts into the star
        // before it gathers.
        for k in (0..RINGS).filter(|&k| at[k] < snow) {
            put(&mut star_stuff, &take(&mut rock_left[k], will.sway(400, Thing::Gathering, k as i32, -1), 1000));
        }
        // The warm rings' water vapour drifts out and freezes just past the
        // snow line, until the first cold rings hold three times their own
        // ice (or the vapour runs out).
        let cold: Vec<usize> = (0..RINGS).filter(|&k| at[k] >= snow && at[k] < snow * 14 / 10 && water_left[k] > 0).collect();
        let warm: Vec<usize> = (0..RINGS).filter(|&k| at[k] < snow).collect();
        let vapour = |g: &Stuff, all: &Stuff| {
            let carbon = all[El::C as usize] - all[El::C as usize] / 10;
            (g[El::O as usize] - (carbon / 2 * 16 / 12).min(g[El::O as usize])).max(0)
        };
        let want: i64 = cold.iter().map(|&k| 2 * water_left[k] * 16 / 18).sum();
        let have: i64 = warm.iter().map(|&k| vapour(&gas[k], &ring[k])).sum();
        if want > 0 && have > 0 {
            let (mut o_pool, mut h_pool) = (0i64, 0i64);
            for &k in &warm {
                let o = muldiv(vapour(&gas[k], &ring[k]), want.min(have), have);
                let h = (o * 2 / 16).min(gas[k][El::H as usize]);
                gas[k][El::O as usize] -= o;
                gas[k][El::H as usize] -= h;
                o_pool += o;
                h_pool += h;
            }
            let wet: i64 = cold.iter().map(|&k| water_left[k]).sum::<i64>().max(1);
            let (o_all, h_all) = (o_pool, h_pool);
            for (n, &k) in cold.iter().enumerate() {
                let last = n + 1 == cold.len();
                let o = if last { o_pool } else { muldiv(o_all, water_left[k], wet) };
                let h = if last { h_pool } else { muldiv(h_all, water_left[k], wet) };
                o_pool -= o;
                h_pool -= h;
                ice_left[k][El::O as usize] += o;
                ice_left[k][El::H as usize] += h;
                water_left[k] += o + h;
            }
        }
        let mut bodies: Vec<Body> = (0..RINGS)
            .filter(|&k| weight(&rock_left[k]) + weight(&ice_left[k]) > 0)
            .map(|k| Body { at: at[k], rock: NOTHING, ice: NOTHING, gas: NOTHING, water: 0, hits: 0, last: (0, 0, 0), cold: at[k] >= snow, disc: model, ring: k, feeds: (k, k) })
            .collect();
        let cleared = (8 + disc_share / 5) as usize;
        let mut scenes = Vec::new();
        for t in 0..DISC_STEPS {
            for b in &mut bodies {
                // A body gathers from the ring it was born in, and from the
                // rings of any it has since joined with.
                for k in b.feeds.0..=b.feeds.1 {
                    // Dust gathers by how thick it lies and how fast the
                    // ring goes round: quickly near the star, slowly far off.
                    let rate = will.sway((40_000_000 * cloud.metal / 140 / (at[k] * isqrt(at[k])).max(1)).min(500), Thing::Gathering, k as i32, t as i32);
                    let rock = take(&mut rock_left[k], rate, 1000);
                    let ice = take(&mut ice_left[k], rate, 1000);
                    let water = muldiv(water_left[k], rate, 1000);
                    water_left[k] -= water;
                    if at[k] < snow {
                        // Warm rock takes a little water into itself from
                        // the gas: as much of its weight as our seas are
                        // of our world, less where the dying star's fire
                        // baked it.
                        let wet = muldiv(weight(&rock), OUR_SEAS * (1000 - 7 * cloud.spark) / 1000, EARTH);
                        let o = (wet * 16 / 18).min(gas[k][El::O as usize]);
                        let h = (o * 2 / 16).min(gas[k][El::H as usize]);
                        gas[k][El::O as usize] -= o;
                        gas[k][El::H as usize] -= h;
                        b.ice[El::O as usize] += o;
                        b.ice[El::H as usize] += h;
                        b.water += o + h;
                    }
                    put(&mut b.rock, &rock);
                    put(&mut b.ice, &ice);
                    b.water += water;
                }
                if t >= cleared {
                    continue;
                }
                let (lo, hi) = b.feeds;
                let heart = weight(&b.rock) + weight(&b.ice);
                if heart >= 8 * EARTH && at[lo] >= snow {
                    // A heart this heavy in cold gas swallows it: a giant.
                    for j in lo.saturating_sub(2)..=(hi + 2).min(RINGS - 1) {
                        put(&mut b.gas, &take(&mut gas[j], will.sway(150, Thing::Gas, j as i32, t as i32), 1000));
                    }
                    // And the gas it parts drags it slowly inward.
                    b.at = b.at * 990 / 1000;
                } else if heart >= 3 * EARTH {
                    let have = weight(&gas[lo]);
                    put(&mut b.gas, &take(&mut gas[lo], will.sway(heart * 15 / 1000, Thing::Gas, lo as i32, t as i32 + 1000).min(have), have.max(1)));
                }
            }
            // Even in the gas, two growing bodies nearer than seven and a
            // half of their reaches cannot keep apart: they join, gently
            // (the gas takes up what a strike would throw off), and the
            // one body gathers from both their rings.
            while t < cleared {
                let near = (0..bodies.len().saturating_sub(1)).find(|&k| {
                    let (a, b) = (&bodies[k], &bodies[k + 1]);
                    let giant = |x: &Body| weight(&x.rock) + weight(&x.ice) >= 8 * EARTH && x.cold;
                    !giant(a) && !giant(b) && apart(a, b, star_whole) < 7500
                });
                let Some(k) = near else { break };
                let (a, b) = (bodies[k], bodies[k + 1]);
                let big = if a.mass() >= b.mass() { a } else { b };
                let both = (a.mass() + b.mass()).max(1);
                let mut joined = Body { at: muldiv(a.at, a.mass(), both) + muldiv(b.at, b.mass(), both), water: a.water + b.water, feeds: (a.feeds.0, b.feeds.1), ..big };
                (joined.rock, joined.ice, joined.gas) = (a.rock, a.ice, a.gas);
                put(&mut joined.rock, &b.rock);
                put(&mut joined.ice, &b.ice);
                put(&mut joined.gas, &b.gas);
                bodies[k] = joined;
                bodies.remove(k + 1);
            }
            for (k, g) in gas.iter_mut().enumerate() {
                // The disc drains into the star, and at last the young
                // star's wind blows off what is left.
                if t + 1 >= cleared {
                    put(&mut dark.blown, &empty(g));
                } else {
                    put(&mut star_stuff, &take(g, will.sway(80, Thing::Gas, k as i32, -1 - t as i32), 1000));
                }
            }
            scenes.push(Scene { gas: muldiv(gas.iter().map(weight).sum::<i64>(), 1000, first_gas), bodies: bodies.clone(), striking: false });
        }
        // What never gathered into anything a hundredth of our world's
        // weight stays where it lies, as rubble.
        let mut scrap: Vec<Stuff> = (0..RINGS)
            .map(|k| {
                let mut s = rock_left[k];
                put(&mut s, &ice_left[k]);
                s
            })
            .collect();
        bodies.retain(|b| {
            let keep = b.mass() >= EARTH / 100;
            if !keep {
                put(&mut scrap[b.ring], &b.stuff());
            }
            keep
        });

        // The giants throw their neighbours about. Of what a giant
        // scatters, one part in two thousand strikes an inner world, a
        // quarter in all goes inward and the rest of that falls into the
        // star, and three quarters are thrown out into the dark.
        let giants: Vec<Body> = bodies.iter().filter(|b| b.kind() == Kind::Giant).copied().collect();
        let mut rubble = [NOTHING; 3];
        let (mut struck_rock, mut struck_ice, mut struck_water) = (NOTHING, NOTHING, 0i64);
        let mut belt = None;
        let inner_edge = giants.first().map(|g| g.at * 55 / 100);
        if let Some(first_giant) = giants.first() {
            let gap = first_giant.at - 4 * hill(first_giant.at, first_giant.mass(), star_whole);
            let mut kept = Vec::with_capacity(bodies.len());
            for b in bodies.drain(..) {
                let near = giants.iter().any(|g| (b.at - g.at).abs() < 4 * hill(g.at, g.mass(), star_whole));
                let stunted = b.at < first_giant.at && b.at >= first_giant.at * 55 / 100;
                if b.kind() == Kind::Giant || (!near && !stunted) {
                    kept.push(b);
                    continue;
                }
                let (mut rock, mut ice, mut air, mut water) = (b.rock, b.ice, b.gas, b.water);
                if stunted && !near {
                    // Three parts in a hundred of it stays as the belt.
                    put(&mut rubble[1], &take(&mut rock, 3, 100));
                    put(&mut rubble[1], &take(&mut ice, 3, 100));
                    put(&mut rubble[1], &take(&mut air, 3, 100));
                    water -= water * 3 / 100;
                }
                put(&mut struck_rock, &take(&mut rock, 1, 2000));
                put(&mut struck_ice, &take(&mut ice, 1, 2000));
                struck_water += water / 2000;
                for heap in [&mut rock, &mut ice] {
                    put(&mut star_stuff, &take(heap, 499, 1999));
                    put(&mut dark.thrown, &empty(heap));
                }
                put(&mut star_stuff, &take(&mut air, 1, 4));
                put(&mut dark.thrown, &air);
            }
            bodies = kept;
            if weight(&rubble[1]) > 0 && gap > first_giant.at * 55 / 100 {
                belt = Some((first_giant.at * 55 / 100, gap, 0));
            }
        }

        // With the gas gone, paths cross: the nearest pair strike and
        // join, until every pair stands far enough apart to last.
        let mut strikes = 0;
        loop {
            bodies.sort_by_key(|b| b.at);
            let mut worst: Option<(i64, usize)> = None;
            for k in 0..bodies.len().saturating_sub(1) {
                let (a, b) = (&bodies[k], &bodies[k + 1]);
                let giants = (a.kind() == Kind::Giant, b.kind() == Kind::Giant);
                if giants.0 != giants.1 {
                    continue;
                }
                // Twenty-two reaches apart lasts among the inner worlds;
                // the slow outer ones need fewer, and two giants closer
                // than five become one.
                let inner = inner_edge.is_none_or(|e| b.at < e) && b.at < snow.max(inner_edge.unwrap_or(snow));
                let need = if giants.0 {
                    5_000
                } else if inner {
                    22_000
                } else {
                    14_000
                };
                let far = apart(a, b, star_whole);
                if far < need && worst.is_none_or(|(w, _)| far * 22_000 / need < w) {
                    worst = Some((far * 22_000 / need, k));
                }
            }
            let Some((_, k)) = worst else {
                // Every such pair now stands apart. A lesser body that the
                // joining has left within five reaches of a giant does not
                // keep its path either: the giant throws it, as it threw
                // its first neighbours.
                let near = (0..bodies.len().saturating_sub(1)).find(|&k| {
                    let (a, b) = (&bodies[k], &bodies[k + 1]);
                    (a.kind() == Kind::Giant) != (b.kind() == Kind::Giant) && apart(a, b, star_whole) < 5_000
                });
                let Some(k) = near else { break };
                let lesser = bodies.remove(if bodies[k].kind() == Kind::Giant { k + 1 } else { k });
                let (mut rock, mut ice, mut air) = (lesser.rock, lesser.ice, lesser.gas);
                put(&mut struck_rock, &take(&mut rock, 1, 2000));
                put(&mut struck_ice, &take(&mut ice, 1, 2000));
                struck_water += lesser.water / 2000;
                for heap in [&mut rock, &mut ice] {
                    put(&mut star_stuff, &take(heap, 499, 1999));
                    put(&mut dark.thrown, &empty(heap));
                }
                put(&mut star_stuff, &take(&mut air, 1, 4));
                put(&mut dark.thrown, &air);
                scenes.push(Scene { gas: 0, bodies: bodies.clone(), striking: true });
                continue;
            };
            let (a, b) = (bodies[k], bodies[k + 1]);
            let (big, small) = if a.mass() >= b.mass() { (a, b) } else { (b, a) };
            let both = (a.mass() + b.mass()).max(1);
            strikes += 1;
            let mut joined = Body {
                at: muldiv(a.at, a.mass(), both) + muldiv(b.at, b.mass(), both),
                rock: a.rock,
                ice: a.ice,
                gas: a.gas,
                water: a.water + b.water,
                hits: big.hits + 1,
                last: (muldiv(small.mass(), 1000, big.mass().max(1)), small.weight(), dice(strikes, 7)),
                cold: big.cold,
                disc: model,
                ring: big.ring,
                feeds: big.feeds,
            };
            put(&mut joined.rock, &b.rock);
            put(&mut joined.ice, &b.ice);
            put(&mut joined.gas, &b.gas);
            // What is thrown off in the strike stays near as rubble: three
            // parts in a hundred of the stone and the ice.
            let near = usize::from(joined.at >= snow) * 2;
            let off = will.sway(30, Thing::Strike, strikes, 0);
            put(&mut rubble[near], &take(&mut joined.rock, off, 1000));
            put(&mut rubble[near], &take(&mut joined.ice, off, 1000));
            joined.water -= joined.water * off / 1000;
            bodies[k] = joined;
            bodies.remove(k + 1);
            scenes.push(Scene { gas: 0, bodies: bodies.clone(), striking: true });
        }
        bodies.sort_by_key(|b| b.at);

        // What the giants threw at the inner worlds lands on them, the
        // heavier and farther-out catching more.
        let inner: Vec<usize> = (0..bodies.len()).filter(|&k| matches!(bodies[k].kind(), Kind::Rock | Kind::Sea) && bodies[k].at < snow).collect();
        let reach_of = |b: &Body| muldiv(b.mass(), b.at, 1000);
        let catch: i64 = inner.iter().map(|&k| reach_of(&bodies[k])).sum::<i64>().max(1);
        let (mut rock_out, mut ice_out) = (struck_rock, struck_ice);
        for &k in &inner {
            let part = reach_of(&bodies[k]);
            let (rock, ice) = (share(&struck_rock, part, catch), share(&struck_ice, part, catch));
            for e in 0..matter::N_EL {
                rock_out[e] -= rock[e];
                ice_out[e] -= ice[e];
            }
            put(&mut bodies[k].rock, &rock);
            put(&mut bodies[k].ice, &ice);
            bodies[k].water += muldiv(struck_water, part, catch);
        }
        // (With no inner world to catch it, or by the rounding, into the star.)
        put(&mut star_stuff, &rock_out);
        put(&mut star_stuff, &ice_out);
        // (The count of water is kept beside the ice it is part of, and
        // rounds a little differently: it is never more than the ice.)
        for b in &mut bodies {
            b.water = b.water.min(weight(&b.ice));
        }

        // What never gathered lies in three places.
        for k in 0..RINGS {
            let place = match inner_edge {
                Some(edge) if at[k] < edge => 0,
                Some(_) if giants.first().is_some_and(|g| at[k] < g.at) => 1,
                Some(_) => 2,
                None => usize::from(at[k] >= snow) * 2,
            };
            put(&mut rubble[place], &scrap[k]);
        }
        if let Some(b) = &mut belt {
            b.2 = weight(&rubble[1]);
        }

        // The star as it settles: its weight now that the disc has drained
        // into it sets its colour, how bright it burns and how long.
        let settled = muldiv(weight(&star_stuff), 1000, SUN);
        let life = 10_000 * 1_000_000_000 / (settled * settled * isqrt(settled * 1000)).max(1);
        let age = (life * 6 / 10).min(4600);
        let young = 700 * grown_light(settled) / 1000;
        let star = Star {
            mass: settled,
            class: if settled < 800 {
                Class::Orange
            } else if settled < 1100 {
                Class::Yellow
            } else {
                Class::White
            },
            young,
            light: young * (1000 + 940 * age / life.max(1)) / 1000,
            life,
            age,
        };

        // Air a world cannot hold leaks away: hydrogen and helium go from
        // any body they move too fast for (six times slower than it takes
        // to leave is slow enough to stay).
        let flux_at = |a: i64| muldiv(star.light, 1_000_000, (a * a).max(1));
        // (How fast a gas moves at the top of a world's air, three times as
        // hot as the bare world: 157 metres a second times the root of its
        // heat over its grain's weight.)
        let quick = |a: i64, grain: i64| 1574 * isqrt(300 * bare(star.light, a) / grain) / 100;
        for b in &mut bodies {
            if b.kind() == Kind::Giant {
                continue;
            }
            for (el, grain) in [(El::H, 2), (El::He, 4)] {
                if b.escape() < 6 * quick(b.at, grain) {
                    dark.leaked[el as usize] += std::mem::take(&mut b.gas[el as usize]);
                }
            }
        }

        // The star has burnt since it lit: seven parts in a thousand of
        // the hydrogen it fuses becomes light, the rest helium.
        let lit = muldiv(22_510_000_000 * ((star.young + star.light) / 2), star.age, 1000);
        let burnt = (lit * 1000 / 7).min(star_stuff[El::H as usize]);
        let lit = burnt * 7 / 1000;
        star_stuff[El::H as usize] -= burnt;
        star_stuff[El::He as usize] += burnt - lit;
        let burning_star = (burnt, lit);

        // ── 3. The world's own birth ────────────────────────────────────
        let seas = |b: &Body| {
            let r = b.radius().max(1);
            muldiv(2700 * b.water / OUR_SEAS.max(1), 1_000_000, r * r)
        };
        let rocky = |b: &Body| b.kind() == Kind::Rock;
        let fits = |b: &Body| rocky(b) && (300..=3500).contains(&b.weight()) && (700..=1400).contains(&flux_at(b.at)) && (200..=12_000).contains(&seas(b));
        let index = match (0..bodies.len()).filter(|&k| fits(&bodies[k])).min_by_key(|&k| (flux_at(bodies[k].at) - 1000).abs()) {
            Some(k) => k,
            None if fit => return None,
            None => (0..bodies.len()).filter(|&k| rocky(&bodies[k])).min_by_key(|&k| (flux_at(bodies[k].at) - 1000).abs())?,
        };
        let b = bodies[index];
        let (ratio, struck_by, how) = b.last;
        // A strike by something a thirtieth of its weight or more,
        // more often than not a glancing one, throws up a moon. (Our moon
        // is 12.3 thousandths of our world. A moon is at most three
        // hundredths of its own.)
        let thrown_up = (struck_by * (4 + i64::from((how >> 8) % 12)) / 100).min(b.weight() * 3 / 100);
        // And it is kept only by a world whose own reach against the star
        // is wide enough to hold it through the star's tides: a hundred
        // and fifty of its own half-widths (ours reaches 235). A world
        // close in to a dim star loses its moon.
        let holds = hill(b.at, b.mass(), SUN / 1000 * star.mass) * 149_598 >= 150 * b.across() / 2;
        let moon = if (30..=1000).contains(&ratio) && how % 100 < 60 && holds { (thrown_up * 10_000 / 123).min(2500) } else { 0 };
        let first_day = 4 + i64::from((how >> 12) % 9);
        // A moon's tides slow the day, by the moon's weight and the time.
        let day = first_day + 18 * moon / 1000 * star.age / 4600;
        // A heavy moon holds the tilt steady; without one it wanders.
        let struck_tilt = i64::from((how >> 16) % 46) * (ratio * 4).min(1000) / 1000;
        let tilt = if moon >= 300 { struck_tilt } else { (struck_tilt + i64::from(dice(index as i32, 11) % 40)).min(60) };
        let (f, sea_deep, gravity, radius) = (flux_at(b.at), seas(&b), b.gravity(), b.radius().max(1));
        // Its air: the nitrogen that came as ice, a tenth of what is bound
        // in its stone, and the noble gases, pressing by its pull.
        let breath = b.ice[El::N as usize] + b.rock[El::N as usize] / 10 + b.gas[El::Ne as usize] + b.gas[El::Ar as usize];
        let air = muldiv(breath * 1000 / OUR_AIR, gravity * 1000, radius * radius);
        // Warmth: what the star gives a bare world, and the blanket of its
        // air and its seas' vapour.
        let warmth = bare(star.light, b.at) + 33 * (500 + 250 * air.min(4000) / 1000 + 250 * sea_deep.min(5400) / 2700) / 1000;
        // The fire in its deep, and how much of it comes up through each
        // part of its surface, against a world like ours.
        let burning = fire(&b.rock, star.age);
        let heat = muldiv(burning.all() * 1000, 1_000_000, our_fire().max(1) * radius * radius);
        let year = 365 * (b.at * isqrt(b.at * 1000) / 1000) / isqrt(star.mass * 1000).max(1);
        let rubble_weight = weight(&rubble[1]) / (EARTH / 1000);
        let home = Home {
            index,
            mass: b.weight(),
            radius,
            gravity,
            core: b.core() * 1000 / b.mass().max(1),
            year,
            day,
            tilt,
            moon,
            tide: moon + 460 * star.mass / 1000 * 1_000_000 / (b.at * b.at).max(1) * 1000 / b.at.max(1),
            flux: f,
            warmth,
            seas: sea_deep,
            air,
            fire: burning,
            heat,
            shields: (star.age * 1000 / heat.max(1) / 1700).clamp(1, 3) as usize,
            falls: (3 + rubble_weight / 12).clamp(3, 8) as usize,
            struck_at: 10 + 12 * i64::from(b.hits),
            rain_at: 40 + 12 * i64::from(b.hits) + sea_deep / 60 + (f - 1000).max(0) / 10,
            plates_at: 300 + (1300 - heat).clamp(0, 1000),
        };
        let (burnt, lit) = burning_star;
        Some(Cosmos { seed, disc: model, tried, cloud, first, fall, star, star_stuff, burnt, lit, disc_share, disc_reach, snow, cleared, scenes, bodies, rubble, belt, dark, home })
    }

    /// Every place matter can be, added up: the star, every body, the
    /// rubble, the four ways into the dark, and the weight turned to light
    /// (counted as the hydrogen it was). It is the cloud, element by
    /// element, or the book is wrong.
    pub fn accounted(&self) -> Stuff {
        let mut all = self.star_stuff;
        for b in &self.bodies {
            put(&mut all, &b.stuff());
        }
        for heap in self.rubble.iter().chain([&self.dark.shed, &self.dark.blown, &self.dark.thrown, &self.dark.leaked]) {
            put(&mut all, heap);
        }
        // Hydrogen burnt is helium and light now; for the count it goes
        // back as the hydrogen it was.
        all[El::H as usize] += self.burnt;
        all[El::He as usize] -= self.burnt - self.lit;
        all
    }

    /// The star's light on a body, thousandths of what our world gets.
    pub fn flux(&self, b: &Body) -> i64 {
        muldiv(self.star.light, 1_000_000, (b.at * b.at).max(1))
    }

    /// How warm a bare body stands in that light, degrees above absolute
    /// cold.
    pub fn bare_warmth(&self, b: &Body) -> i64 {
        bare(self.star.light, b.at)
    }

    /// What the geology takes from the sky.
    pub fn given(&self) -> Given {
        let h = &self.home;
        Given {
            vigor: h.heat.clamp(750, 1300) as i32,
            shields: h.shields,
            oceans: 1 + usize::from(h.seas >= 4500),
            falls: h.falls,
            sea_shift: ((h.seas - 2700) / 40).clamp(-60, 80) as i32,
            wet: (5 + (h.warmth - 288) / 6 + (h.seas - 2700) / 1500).clamp(4, 8) as usize,
            dry: (5 - (h.seas - 2700) / 1500 + (h.flux - 1000) / 150).clamp(3, 7) as usize,
            snow: (2800 + (h.warmth - 288) * 120).clamp(1800, 3800) as i32,
            heft: (1_000_000 / h.gravity.max(1)).clamp(800, 1250) as i32,
        }
    }

    pub fn giants(&self) -> usize {
        self.bodies.iter().filter(|b| b.kind() == Kind::Giant).count()
    }

    /// A number that changes if anything about the sky does, in the original
    /// twenty-three elements (`matter::ELS_SEALED`: the traces are not hashed, so
    /// adding them moved no world's identity; re-sealing it to cover them is the
    /// operator's call).
    pub fn fingerprint(&self) -> u64 {
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        let mut eat = |v: i64| {
            h ^= v as u64;
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        };
        for v in [self.cloud.mass, self.cloud.spin, self.cloud.metal, self.cloud.spark, self.star.mass, self.star.light, self.snow, self.lit] {
            eat(v);
        }
        for b in &self.bodies {
            eat(b.at);
            eat(b.water);
            let all = b.stuff();
            for el in ELS_SEALED {
                eat(all[*el as usize]);
            }
        }
        for heap in self.rubble.iter().chain([&self.star_stuff, &self.dark.shed, &self.dark.blown, &self.dark.thrown, &self.dark.leaked]) {
            for el in ELS_SEALED {
                eat(heap[*el as usize]);
            }
        }
        let m = &self.home;
        for v in [m.index as i64, m.day, m.tilt, m.moon, m.warmth, m.seas, m.heat, m.air, m.shields as i64, m.falls as i64] {
            eat(v);
        }
        h
    }
}

#[cfg(test)]
#[path = "../../tests/world/cosmos__tests.rs"]
mod tests;
