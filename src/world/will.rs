//! The will: what the world is moved by, and the only thing that changes it.
//!
//! In this world energy has a name. Nothing rises, falls, burns, wears or is
//! built without will being spent, and none is ever made or lost: it changes
//! form and it changes hands, and that is all.
//!
//! **One will** is the work of lifting a cubic kilometre of rock one
//! kilometre against our own world's pull. Everything else is counted in
//! it, in thousandths (`Motes`):
//!
//! - a range a kilometre high holds half a will under every square
//!   kilometre of it, put there by the heat of the deep;
//! - a metre of coal under a square kilometre holds more than a will:
//!   sunlight a swamp caught and the ground kept;
//! - the star lays about three tenths of a will on a square kilometre every
//!   year, and the deep sends up a ten-thousandth of one;
//! - the rare things hold what their making cost: starmetal the whole of
//!   its fall from the sky, adamant its rise from the root of the world.
//!
//! Two accounts are kept. **Where it lies** (`Stores`) is read off a world
//! as it stands. **Whose it is** (`Ledger`) is a million parts: at the
//! world's making every part is the Maker's, and will passes to another
//! hand only by being granted. To change the world is to spend will, so
//! today one hand can.

//!
//! **Its chaos.** The will is also in every change the world makes of its
//! own accord. One part in thirty of each is the will's and not the law's
//! (`CHAOS`, 3.33 in a hundred): every amount the world moves (a range's
//! rise, a year's rain, what a river cuts, how much a ring of dust
//! gathers, what a wood grows) is swayed by up to a thirtieth either way,
//! and every rule that chooses between things is broken one time in
//! thirty. Nothing is made or lost by it: it sways how much moves, never
//! the sum. Today its hand falls by its own dice (`Chaos`); no one has yet
//! said where it should fall.

use super::geology::{vnoise, Geology, Rock, Water, N};
use crate::hash;
use crate::strata::Critical;
use std::collections::BTreeMap;

/// Thousandths of a will.
pub type Motes = i64;
/// One will: a cubic kilometre of rock lifted a kilometre.
pub const WILL: Motes = 1000;
/// The parts the whole will is held in.
pub const WHOLE: u32 = 1_000_000;
/// The weight of the rock a will is measured by, kilograms to a cubic metre.
pub const MEASURE_ROCK: i64 = 2700;
/// The side of one cell of the realm's map, metres.
pub const CELL_M: i64 = 1000;

/// Starlight on one cell in a year, on a world lit as ours is.
pub const SUN_YEAR: Motes = 290;
/// The deep's heat up through one cell in ten thousand years, on a world as
/// hot within as ours.
pub const DEEP_TEN_THOUSAND_YEARS: Motes = 1000;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Holder {
    /// The one whose will made the world.
    Maker,
    /// Any other hand, by its number.
    Other(u32),
}

/// Whose the will is. A million parts, never more and never fewer.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Ledger {
    held: BTreeMap<Holder, u32>,
}

impl Ledger {
    /// The world as it is made: all of it the Maker's.
    pub fn at_the_making() -> Ledger {
        Ledger { held: BTreeMap::from([(Holder::Maker, WHOLE)]) }
    }

    pub fn share(&self, who: Holder) -> u32 {
        self.held.get(&who).copied().unwrap_or(0)
    }

    pub fn holders(&self) -> impl Iterator<Item = (Holder, u32)> + '_ {
        self.held.iter().map(|(h, p)| (*h, *p))
    }

    /// Only a hand that holds will can change the world.
    pub fn can_change(&self, who: Holder) -> bool {
        self.share(who) > 0
    }

    /// Will passes from one hand to another: the only way it moves. What
    /// is given is no longer the giver's.
    pub fn grant(&mut self, from: Holder, to: Holder, parts: u32) -> Result<(), &'static str> {
        if parts == 0 || from == to {
            return Ok(());
        }
        let have = self.share(from);
        if have < parts {
            return Err("THAT MUCH WILL IS NOT YOURS TO GIVE");
        }
        if have == parts {
            self.held.remove(&from);
        } else {
            self.held.insert(from, have - parts);
        }
        *self.held.entry(to).or_default() += parts;
        Ok(())
    }

    pub fn whole(&self) -> u32 {
        self.held.values().sum()
    }
}

/// The will's part in every change: one in so many. Thirty: 3.33 in a
/// hundred.
pub const CHAOS: i64 = 30;

/// The kinds of change the will's chaos has a hand in. Each has its own
/// dice, so the sway on one is not the sway on another.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Thing {
    /// The sky: how much of the cloud is thrown off, how fast a ring's
    /// dust gathers and drifts, how much gas a body takes and the star
    /// drains, what a strike throws off.
    Cloud,
    Gathering,
    Gas,
    Strike,
    /// The ground: what the plates raise and sink, what melt builds, what
    /// a fall from the sky digs, the rain, what rivers cut, what settles
    /// and grows in water, what burial cooks.
    Heave,
    Melt,
    Fall,
    Rain,
    Wear,
    Bed,
    Cook,
    /// The living world: how warm and how windy, what the air drinks, how
    /// deep the water and the soil lie and how rich the soil is, what
    /// grows, what covers the land, and what reaches the layers under it.
    Warmth,
    Wind,
    Thirst,
    Table,
    Soil,
    Richness,
    Growth,
    Cover,
    Deep,
    /// What lives: a kind's own measures, where it settles, how many.
    Kind,
    Range,
    Number,
}

pub const THINGS: [Thing; 23] = [
    Thing::Cloud,
    Thing::Gathering,
    Thing::Gas,
    Thing::Strike,
    Thing::Heave,
    Thing::Melt,
    Thing::Fall,
    Thing::Rain,
    Thing::Wear,
    Thing::Bed,
    Thing::Cook,
    Thing::Warmth,
    Thing::Wind,
    Thing::Thirst,
    Thing::Table,
    Thing::Soil,
    Thing::Richness,
    Thing::Growth,
    Thing::Cover,
    Thing::Deep,
    Thing::Kind,
    Thing::Range,
    Thing::Number,
];

/// The will's hand in one world's changes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Chaos {
    seed: u32,
    still: bool,
}

impl Chaos {
    pub fn of(seed: u32) -> Chaos {
        Chaos { seed: seed ^ 0x7711_c4a0, still: false }
    }

    /// The will's hand held still: the world as its laws alone would make
    /// it. For measuring what the chaos does; no world is made this way.
    pub fn still(seed: u32) -> Chaos {
        Chaos { still: true, ..Chaos::of(seed) }
    }

    pub fn is_still(&self) -> bool {
        self.still
    }

    fn salt(&self, what: Thing) -> u32 {
        self.seed ^ (what as u32 + 1).wrapping_mul(0x9e37_79b9)
    }

    /// How far the will leans on one thing, told apart from others of its
    /// kind by two numbers: from -1000 (a thirtieth less) to 1000 (a
    /// thirtieth more).
    pub fn lean(&self, what: Thing, a: i32, b: i32) -> i64 {
        if self.still {
            return 0;
        }
        i64::from(hash(a, b, self.salt(what)) % 2001) - 1000
    }

    /// The same over ground. Here the lean changes smoothly from place to
    /// place, as weather does, and afresh each time: a whole valley is
    /// leant on together, not each square kilometre by its own lot.
    pub fn lean_over(&self, what: Thing, x: i32, y: i32, when: i32) -> i64 {
        if self.still {
            return 0;
        }
        let v = i64::from(vnoise(x, y, 11, self.salt(what) ^ (when as u32).wrapping_mul(0x85eb_ca6b)));
        ((v - 128) * 2000 / 128).clamp(-1000, 1000)
    }

    /// An amount moved by a lean. What does not come out whole is rounded
    /// up or down by lot, in proportion, so that small amounts are swayed
    /// too and none is pushed one way more than the other.
    pub fn moved(&self, amount: i64, lean: i64, what: Thing, a: i32, b: i32) -> i64 {
        if self.still || amount == 0 || lean == 0 {
            return amount;
        }
        let span = i128::from(1000 * CHAOS);
        let by = i128::from(amount) * i128::from(lean);
        let rest = by.rem_euclid(span) as u32;
        let up = hash(b, a, self.salt(what) ^ 0x5bd1_e995) % (span as u32) < rest;
        amount + by.div_euclid(span) as i64 + i64::from(up)
    }

    /// An amount as the will leaves it: up to a thirtieth more or less.
    pub fn sway(&self, amount: i64, what: Thing, a: i32, b: i32) -> i64 {
        self.moved(amount, self.lean(what, a, b), what, a, b)
    }

    /// An amount on the ground, at a place and a time.
    pub fn sway_over(&self, amount: i64, what: Thing, x: i32, y: i32, when: i32) -> i64 {
        self.moved(amount, self.lean_over(what, x, y, when), what, y * 4096 + x, when)
    }

    /// Whether the will breaks a rule here: one time in thirty.
    pub fn strays(&self, what: Thing, a: i32, b: i32) -> bool {
        !self.still && hash(a, b, self.salt(what) ^ 0x1b87_3593) % CHAOS as u32 == 0
    }

    /// The will's own lot, for choosing what happens when it does.
    pub fn lot(&self, what: Thing, a: i32, b: i32) -> u32 {
        hash(a, b, self.salt(what) ^ 0xcc9e_2d51)
    }
}

/// The will it takes to lift rock: so many cubic metres of a rock, so many
/// metres, on a world of a given pull (thousandths of ours).
pub fn to_lift(rock: Rock, cubic_m: i64, metres: i64, gravity: i64) -> Motes {
    // A will lifts a thousand million cubic metres of the measure rock a
    // thousand metres.
    let weight = i128::from(cubic_m) * i128::from(rock.density()) * i128::from(gravity) / 1000;
    (weight * i128::from(metres) * i128::from(WILL) / (i128::from(MEASURE_ROCK) * 1_000_000_000 * 1000)) as Motes
}

/// The will held in a metre of a rock under one cell: sunlight the ground
/// kept. Coal burns for about twenty-four million joules a kilogram, and
/// peat for a third of that; nothing else in the beds burns.
pub fn in_a_metre(rock: Rock) -> Motes {
    match rock {
        Rock::Coal => 1180,
        Rock::Peat => 280,
        _ => 0,
    }
}

/// The will in a kilogram of a rare thing, as the height its making would
/// lift it: starmetal fell from the sky at twenty kilometres a second,
/// adamant came up from the root of the world, deepglass from the melt
/// under a rift, mithril from the hot water in a range's root, sunstone
/// from the roof of a granite body. Kilometres.
pub fn rise_of(what: Critical) -> i64 {
    match what {
        Critical::Starmetal => 20_000,
        Critical::Adamant => 200,
        Critical::Deepglass => 30,
        Critical::Mithril => 10,
        Critical::Sunstone => 5,
    }
}

/// Where the realm's will lies, read off the world as it stands.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Stores {
    /// What the star lays on the whole realm in a year.
    pub sun_year: Motes,
    /// What the deep sends up through the whole realm in a year.
    pub deep_year: Motes,
    /// Held in the height of the land above the sea.
    pub height: Motes,
    /// Held in buried sunlight: coal and peat.
    pub buried: Motes,
    /// Spent by the deep raising the land, over the realm's epochs.
    pub lifted: Motes,
    /// Spent by rain and rivers bringing it down again.
    pub worn: Motes,
}

/// The will held in one cell's height: its rock lifted, on average, half
/// its own height.
pub fn in_height(metres: i64, gravity: i64) -> Motes {
    let m = metres.max(0);
    m * m / 2 * gravity / 1000 * WILL / 1_000_000
}

impl Stores {
    pub fn of(g: &Geology) -> Stores {
        let home = &g.sky.home;
        let mut height = 0;
        let mut buried = 0;
        for i in 0..N {
            if g.water[i] == Water::Land {
                height += in_height(i64::from(g.height(i) - g.sea), home.gravity);
            }
            for u in &g.cols[i] {
                buried += in_a_metre(u.rock) * i64::from(u.thick);
            }
        }
        Stores {
            sun_year: SUN_YEAR * home.flux / 1000 * N as i64,
            deep_year: DEEP_TEN_THOUSAND_YEARS * home.heat / 1000 * N as i64 / 10_000,
            height,
            buried,
            lifted: g.lifted,
            worn: g.worn,
        }
    }
}

/// The will of the whole sky, in wills. These are far past what the
/// realm's count runs to: a star's fire is a thousand million million
/// million wills and more.
pub type Great = i128;

/// Where the sky's will lies and where it has gone.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Heavens {
    /// Let go as the cloud fell into the star: half kept as the star's
    /// heat, half shone away.
    pub fall: Great,
    /// Made by the star's burning since it lit, and shone away.
    pub burnt: Great,
    /// What the star has yet to make before it burns out.
    pub to_burn: Great,
    /// For each body, nearest first: the heat of its making (what its own
    /// falling together let go), the will in its going round the star, what
    /// of the star's light it catches in a year, and what its deep gives
    /// up in a year.
    pub bodies: Vec<Held>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Held {
    pub making: Great,
    pub going: Great,
    pub light_year: Great,
    pub deep_year: Great,
}

impl Heavens {
    /// Read the sky's will off a system as it stands. The figures the
    /// rest are scaled from are our own: the Sun let go 8.6 million
    /// million million million wills falling together, a pico-Earth of
    /// matter turned to light is twenty million million wills,
    /// our world let go 8.5 thousand million million in its making, holds
    /// a hundred thousand million million in its going round, catches two
    /// hundred million wills of light a year, and a thousand million
    /// watts for a year is 1.19 wills.
    pub fn of(c: &super::cosmos::Cosmos) -> Heavens {
        use super::cosmos::fire;
        use super::matter::El;
        let star = Great::from(c.star.mass);
        // A settled star is about as wide, against the Sun, as it is heavy
        // to the power 0.8.
        let wide = Great::from(200 + c.star.mass * 8 / 10);
        const LIGHT: Great = 20_287_000_000_000;
        let hydrogen = Great::from(c.star_stuff[El::H as usize] + c.burnt);
        let bodies = c
            .bodies
            .iter()
            .map(|b| {
                let (m, r, at) = (Great::from(b.weight()), Great::from(b.radius().max(1)), Great::from(b.at.max(1)));
                Held {
                    making: 8_466_000_000_000_000 * m * m / (r * 1000),
                    going: 100_150_000_000_000_000 * star / 1000 * m / at,
                    light_year: 207_500_000 * Great::from(c.flux(b)) / 1000 * r * r / 1_000_000,
                    deep_year: Great::from(fire(&b.rock, c.star.age).all()) * 1193 / 1000,
                }
            })
            .collect();
        Heavens {
            fall: 8_617_000_000_000_000_000_000_000 * star * star / (wide * 1000),
            burnt: Great::from(c.lit) * LIGHT,
            // A star burns about a tenth of its hydrogen before it leaves
            // the long steady part of its life.
            to_burn: (hydrogen / 10 - Great::from(c.burnt)).max(0) * 7 / 1000 * LIGHT,
            bodies,
        }
    }
}

#[cfg(test)]
#[path = "../../tests/world/will__tests.rs"]
mod tests;
