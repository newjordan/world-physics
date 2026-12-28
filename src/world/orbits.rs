//! Newton's check on a finished sky.
//!
//! `super::cosmos` does not work out the pull of each body on every other
//! while the worlds gather: that is a hundred million years of orbits, far
//! past what can be played. It spaces the bodies by a rule (how many of
//! their reaches apart they must stand to last). This module tests what
//! the rule left: it sets the star and every body going round, each
//! pulling on all the rest by Newton's law, and follows them for a span of
//! years to see whether the system holds, how far each path strays from
//! round, and how near any two come.
//!
//! It is a check on a sky, not part of making one: it works in fractions
//! (`f64`), nothing here feeds the world's facts, and a span that can be
//! played says nothing certain about a thousand million years.

use super::cosmos::{Cosmos, SUN};
use crate::hash;

/// One body's path over the span.
#[derive(Clone, Copy, Debug)]
pub struct Path {
    /// Where the book put it, in our world's distance from its sun.
    pub at: f64,
    /// The nearest and the farthest it came to the star.
    pub near: f64,
    pub far: f64,
}

impl Path {
    /// How far from round its path was: 0 a circle.
    pub fn stretch(&self) -> f64 {
        (self.far - self.near) / (self.far + self.near)
    }

    /// How far its middle distance moved from where the book put it, as a
    /// share of that.
    pub fn strayed(&self) -> f64 {
        ((self.far + self.near) / 2.0 - self.at).abs() / self.at
    }
}

#[derive(Clone, Debug)]
pub struct Trial {
    pub years: f64,
    pub steps: u64,
    /// How far the system's whole energy drifted over the span, as a share
    /// of itself: how well the sums were done.
    pub drift: f64,
    /// The nearest any two bodies came to each other, in reaches of the
    /// two together.
    pub nearest: f64,
    pub paths: Vec<Path>,
}

impl Trial {
    /// It held: no two bodies came within three and a half reaches, no
    /// path stretched past a fifth from round or moved a twentieth from
    /// where it began, and the sums kept the energy to one part in ten
    /// thousand.
    pub fn held(&self) -> bool {
        self.nearest > 3.5 && self.drift.abs() < 1e-4 && self.paths.iter().all(|p| p.stretch() < 0.2 && p.strayed() < 0.05)
    }
}

/// Follow a sky's star and bodies for a span of years. Distances are our
/// world's from its sun, time is our years, weights our sun's, so the pull
/// between two weights is four pi squared times their product over the
/// square of the distance.
pub fn follow(c: &Cosmos, years: f64) -> Trial {
    const G: f64 = 4.0 * std::f64::consts::PI * std::f64::consts::PI;
    let star = c.star.mass as f64 / 1000.0;
    let n = c.bodies.len() + 1;
    let mut mass = vec![star];
    let mut pos = vec![(0.0f64, 0.0f64)];
    let mut vel = vec![(0.0f64, 0.0f64)];
    for (k, b) in c.bodies.iter().enumerate() {
        let (a, m) = (b.at as f64 / 1000.0, b.mass() as f64 / SUN as f64);
        // Each starts on a round path, somewhere on it by lot.
        let turn = f64::from(hash(k as i32, 17, c.seed ^ 0x0b17) % 62_832) / 10_000.0;
        let speed = (G * (star + m) / a).sqrt();
        mass.push(m);
        pos.push((a * turn.cos(), a * turn.sin()));
        vel.push((-speed * turn.sin(), speed * turn.cos()));
    }
    // The star is given the push that leaves the whole at rest.
    let (px, py) = (1..n).fold((0.0, 0.0), |(x, y), k| (x + mass[k] * vel[k].0, y + mass[k] * vel[k].1));
    vel[0] = (-px / star, -py / star);

    let pulls = |pos: &[(f64, f64)], acc: &mut [(f64, f64)]| {
        acc.fill((0.0, 0.0));
        for i in 0..n {
            for j in i + 1..n {
                let (dx, dy) = (pos[j].0 - pos[i].0, pos[j].1 - pos[i].1);
                let d2 = dx * dx + dy * dy;
                let pull = G / (d2 * d2.sqrt());
                acc[i].0 += pull * mass[j] * dx;
                acc[i].1 += pull * mass[j] * dy;
                acc[j].0 -= pull * mass[i] * dx;
                acc[j].1 -= pull * mass[i] * dy;
            }
        }
    };
    let energy = |pos: &[(f64, f64)], vel: &[(f64, f64)]| {
        let mut e = 0.0;
        for i in 0..n {
            e += 0.5 * mass[i] * (vel[i].0 * vel[i].0 + vel[i].1 * vel[i].1);
            for j in i + 1..n {
                let (dx, dy) = (pos[j].0 - pos[i].0, pos[j].1 - pos[i].1);
                e -= G * mass[i] * mass[j] / (dx * dx + dy * dy).sqrt();
            }
        }
        e
    };
    // Sixty steps to the innermost body's year.
    let inner = c.bodies.iter().map(|b| b.at as f64 / 1000.0).fold(f64::MAX, f64::min);
    let dt = inner.powf(1.5) / star.sqrt() / 60.0;
    let steps = (years / dt).ceil() as u64;
    let mut acc = vec![(0.0, 0.0); n];
    let first = energy(&pos, &vel);
    let mut paths: Vec<Path> = c.bodies.iter().map(|b| Path { at: b.at as f64 / 1000.0, near: f64::MAX, far: 0.0 }).collect();
    let reach: Vec<Vec<f64>> = (1..n)
        .map(|i| (1..n).map(|j| ((mass[i] + mass[j]) / (3.0 * star)).cbrt() * (paths[i - 1].at + paths[j - 1].at) / 2.0).collect())
        .collect();
    let mut nearest = f64::MAX;
    pulls(&pos, &mut acc);
    for step in 0..steps {
        for k in 0..n {
            vel[k].0 += acc[k].0 * dt / 2.0;
            vel[k].1 += acc[k].1 * dt / 2.0;
            pos[k].0 += vel[k].0 * dt;
            pos[k].1 += vel[k].1 * dt;
        }
        pulls(&pos, &mut acc);
        for k in 0..n {
            vel[k].0 += acc[k].0 * dt / 2.0;
            vel[k].1 += acc[k].1 * dt / 2.0;
        }
        // Every eighth step, measure.
        if step % 8 == 0 {
            for i in 1..n {
                let d = ((pos[i].0 - pos[0].0).powi(2) + (pos[i].1 - pos[0].1).powi(2)).sqrt();
                paths[i - 1].near = paths[i - 1].near.min(d);
                paths[i - 1].far = paths[i - 1].far.max(d);
                for j in i + 1..n {
                    let gap = ((pos[i].0 - pos[j].0).powi(2) + (pos[i].1 - pos[j].1).powi(2)).sqrt();
                    nearest = nearest.min(gap / reach[i - 1][j - 1]);
                }
            }
        }
    }
    Trial { years: steps as f64 * dt, steps, drift: (energy(&pos, &vel) - first) / first.abs(), nearest, paths }
}

#[cfg(test)]
#[path = "../../tests/world/orbits__tests.rs"]
mod tests;
