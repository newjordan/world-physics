//! Solid solutions for `equilibrate`: the mixed crystals that coexist with a
//! silicate melt (olivine, orthopyroxene, clinopyroxene, spinel, garnet,
//! feldspar; then amphibole, biotite, ilmenite), each by the same
//! pseudocompound method as the liquid (`melt.rs`): a column of the linear
//! program per composition, found by pricing the LP's element potentials out
//! of the solution's own Gibbs energy.
//!
//! Sources (copies at source notes: raw-melt/; every number below and in
//! `ss_data.rs` is the a-x file's own text; the generator that read the files
//! is `source notes: scripts-melt/gen_ss.py`):
//! - `SsSet::Ig`: the igneous set of Green, Holland, Powell, Weller & Riel
//!   (2025, J. Petrology 66 egae079), `g25/.../tc-ig51G25.txt.nl`, with the
//!   dataset it is written for, `tc-ds636.txt.nl`: ol_H18 (Holland et al.
//!   2018), g_W24, opx_W24, cpx_W24, ilm_W24 (Weller et al. 2024), spl_T21
//!   (Tomlinson & Holland 2021), fsp_H22 (Holland et al. 2022), bi_G25 and
//!   amp_G16 (Green et al. 2016). It goes with the `LiqModel::G25` melt.
//! - `SsSet::Mb`: the metabasite set of Green et al. (2016, J. Metamorphic
//!   Geol. 34:845), `mb/.../tc-mb50NCKFMASHTO.txt` with `tc-ds62.txt`: hb, aug,
//!   opx, g, ol, plc, sp (mt), ilm, bi. It goes with `LiqModel::G16`, and its
//!   THERMOCALC 3.50 benchmark outputs (`mb/bench/`) test it.
//!
//! The a-x file's model of one solution, in the form used here. The phase has
//! n end-members with proportions p_i (sum 1; an ordered end-member's
//! proportion may be negative: the site fractions are what must be positive).
//! Every site fraction in these files is s_j = (sum_i num_ji p_i) /
//! (sum_i den_ji p_i): for true sites the denominator is the sum of p (= 1)
//! and the numerator is the site's occupancy in the pure end-members; the one
//! model of "mixing sites (not true sites)", the metabasite spinel, has a
//! denominator 1 + p_usp. `gen_ss.py` finds num and den EXACTLY (rational
//! arithmetic) from the a-x file's own polynomials for the site fractions
//! and the proportions and checks them at random points, so the model is the
//! file's. The Gibbs energy of one mole of mixing units is
//!   G = sum_i p_i (G_i + RT ln pre_i) + RT sum_j c_j ln s_j + G_ex
//!   G_i = (sum of dataset species of the end-member's recipe, each in its
//!         ordered / disordered / equilibrium state) + a + b T + c P
//!   c_j = sum_i p_i pow_ij   (the exponents of the a-x file's ideal activities
//!         a_i = pre_i prod_j s_j^pow_ij, so sum_i p_i RT ln a_i is this)
//!   G_ex = (p U p) / (2 A),  U_ij = 2 alpha_i alpha_j W_ij / (alpha_i +
//!         alpha_j), A = sum alpha_i p_i  (asymmetric van Laar of Holland &
//!         Powell 2003, the same closed form as the liquid; alpha = 1 for the
//!         symmetric formalism); W = a + b T + c P.
//! The G is homogeneous of degree 1 in p, so mu_k = dG/dp_k is the chemical
//! potential of end-member k exactly (checked against THERMOCALC's benchmark
//! mu0, gamma, ideal activity and RT ln a in the tests).
//!
//! The Gibbs energy of a dataset species is `G633` of the dataset authors
//! (Mathematica, `impl/g633.pdf`: Cp polynomial, modified Tait with Einstein
//! thermal pressure, Landau transition, and the Bragg-Williams order-disorder
//! of flag-2 records in the three states the a-x files ask for), transcribed
//! in `g633` below.
//!
//! Pricing (`SsCtx::price`): a damped Newton minimisation of the reduced cost
//! r(p) = G(p) - y . A(p) over the affine hull sum p = 1 with the analytic
//! gradient and Hessian; the site fractions must stay positive, which the
//! entropy term enforces from the inside.

use super::ss_data::{IG_SET, MB_SET, RECS_IG, RECS_MB};
use super::melt::{halton, HALTON_BASES};
use super::{solve_dense, R_KJ, T0};
use crate::world::matter::{El, N_EL};

/// Most end-members of any solution here (the amphibole has 11).
pub const NE: usize = 12;
/// Most sites (the amphibole has 18).
pub const NS: usize = 18;

/// What the dataset record flags (`g633`).
#[derive(Clone, Copy, Debug)]
pub enum SsKind {
    Plain,
    /// Flag 1: tricritical Landau: Tc (K), Smax (kJ/K), Vmax (kJ/kbar).
    Landau { tc: f64, smax: f64, vmax: f64 },
    /// Flag 2: Bragg-Williams order-disorder (Holland & Powell 1996): dH, dV
    /// of disordering, W and WV, n Si per Al, the scale fac.
    Sf { dh: f64, dv: f64, w: f64, wv: f64, n: f64, fac: f64 },
}

/// One dataset record (ds62 or ds636), kJ, K, kbar.
#[derive(Clone, Copy, Debug)]
pub struct SsRec {
    pub name: &'static str,
    /// First line of the record in the dataset file.
    pub line: u16,
    pub formula: &'static [(El, f64)],
    pub h: f64,
    pub s: f64,
    pub v: f64,
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub d: f64,
    pub alpha0: f64,
    pub k0: f64,
    pub k1: f64,
    pub k2: f64,
    pub kind: SsKind,
}

/// One end-member of a solution, as the a-x file has it.
pub struct SsEm {
    pub name: &'static str,
    /// The dataset species it is made of: (record name, state, coefficient);
    /// state 0 equilibrium (the dataset's own default), 1 ordered, 2
    /// disordered.
    pub recipe: &'static [(&'static str, u8, f64)],
    /// DeltaG = a + b T + c P (kJ, K, kbar).
    pub dg: (f64, f64, f64),
    /// The size parameter alpha.
    pub alpha: f64,
    /// The prefactor of the ideal activity.
    pub pre: f64,
    /// The exponents of the sites in the ideal activity: (site, power).
    pub pow: &'static [(u8, f64)],
}

pub struct SsDef {
    /// The a-x file's name of the phase.
    pub name: &'static str,
    pub short: &'static str,
    /// The first line of the phase in the a-x file.
    pub line: u16,
    pub sites: &'static [&'static str],
    /// Site fraction j = (sum_i num[j][i] p_i) / (sum_i den[j][i] p_i).
    pub num: &'static [&'static [f64]],
    pub den: &'static [&'static [f64]],
    pub ems: &'static [SsEm],
    /// (i, j, a, b, c): W_ij = a + b T + c P.
    pub w: &'static [(u8, u8, f64, f64, f64)],
    pub asym: bool,
}

/// Which family of solution models (and dataset).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SsSet {
    /// The igneous set of 2025 on ds636 (with `LiqModel::G25`).
    Ig,
    /// The metabasite set of 2016 on ds62 (with `LiqModel::G16`).
    Mb,
}

pub fn defs(set: SsSet) -> &'static [SsDef] {
    match set {
        SsSet::Ig => &IG_SET,
        SsSet::Mb => &MB_SET,
    }
}

pub fn records(set: SsSet) -> &'static [SsRec] {
    match set {
        SsSet::Ig => &RECS_IG,
        SsSet::Mb => &RECS_MB,
    }
}

/// The dataset record `name` of a set.
pub fn record_of(set: SsSet, name: &str) -> &'static SsRec {
    records(set).iter().find(|r| r.name == name).unwrap_or_else(|| panic!("no dataset record {name}"))
}

fn ln(x: f64) -> f64 {
    libm::log(x.max(1e-300))
}

// ---------------------------------------------------------------------------
// The Gibbs energy of a dataset record: G633
// ---------------------------------------------------------------------------

/// R as `G633` has it (0.0083144 kJ/K); the rest of the module uses the exact
/// SI value, as the liquid does.
const R_G633: f64 = 0.0083144;

/// `G633[thermo, p, t, odmod]` of the dataset authors, kJ per formula unit:
/// `mode` 0 equilibrium, 1 ordered, 2 disordered (the order-disorder of flag-1
/// and flag-2 records; no effect on a flag-0 record). Pressure is absolute,
/// the Tait integral runs from the dataset's own P0 = 0.001 kbar.
pub fn g633(r: &SsRec, p: f64, t: f64, mode: u8) -> f64 {
    let (t0, p0) = (T0, 0.001);
    let natoms: f64 = r.formula.iter().map(|e| e.1).sum();
    let theta = 10636.0 / (r.s * 1000.0 / natoms + 6.44);
    let cpterms = r.a * (t - t0) + r.b * (t * t - t0 * t0) / 2.0 - r.c * (1.0 / t - 1.0 / t0) + 2.0 * r.d * (libm::sqrt(t) - libm::sqrt(t0))
        - t * (2.0 * r.a * (ln(libm::sqrt(t)) - ln(libm::sqrt(t0))) + r.b * (t - t0) - r.c / 2.0 * (1.0 / (t * t) - 1.0 / (t0 * t0)) - 2.0 * r.d * (1.0 / libm::sqrt(t) - 1.0 / libm::sqrt(t0)));
    let u0 = theta / t0;
    let xi0 = libm::exp(u0) * u0 * u0 / ((libm::exp(u0) - 1.0) * (libm::exp(u0) - 1.0));
    let pth = theta * r.alpha0 * r.k0 / xi0 * (1.0 / (libm::exp(theta / t) - 1.0) - 1.0 / (libm::exp(u0) - 1.0));
    let (k0, k1, k2) = (r.k0, r.k1, r.k2);
    let ta = (1.0 + k1) / (1.0 + k1 + k0 * k2);
    let tb = (k1 + k1 * k1 - k0 * k2) / (k0 * (1.0 + k1));
    let tc = (1.0 + k1 + k0 * k2) / (k1 + k1 * k1 - k0 * k2);
    let vterm = r.v * ((p - p0) * (1.0 - ta) + ta * (-libm::pow(1.0 + tb * (p - pth), 1.0 - tc) + libm::pow(1.0 + tb * (p0 - pth), 1.0 - tc)) / (tb * (tc - 1.0)))
        / ((1.0 - ta) + ta * libm::pow(1.0 + tb * p0, -tc));
    let gbase = r.h - t * r.s + cpterms + vterm;
    let god = match r.kind {
        SsKind::Plain => 0.0,
        SsKind::Sf { dh, dv, w, wv, n, fac } => match mode {
            1 => 0.0,
            2 => {
                let sfds = if fac < 0.0 {
                    fac * R_G633 * (ln(1.0 / (n + 1.0)) + n * ln(n / (n + 1.0))) * (1.0 / fac - n) / (n + 1.0)
                } else {
                    fac * R_G633 * (ln(1.0 / (n + 1.0)) + n * ln(n / (n + 1.0)))
                };
                dh + sfds * t + dv * p
            }
            _ => {
                // the equilibrium order parameter q by interval halving
                let f = |q: f64| -> f64 {
                    if fac < 0.0 {
                        dh + p * dv + (w + p * wv) * (2.0 * q - 1.0) + n / (n + 1.0) * R_G633 * t * (ln(n * (1.0 - q) / (1.0 + n * q)) - fac * ln((1.0 - q) / (n + q)))
                    } else {
                        dh + p * dv + (w + p * wv) * (2.0 * q - 1.0) + fac * n / (n + 1.0) * R_G633 * t * ln(n * (1.0 - q) * (1.0 - q) / ((1.0 + n * q) * (n + q)))
                    }
                };
                let (mut lo, mut hi) = (1e-8, 1.0 - 1e-8);
                let (flo, fhi) = (f(lo), f(hi));
                let q = if flo * fhi > 0.0 {
                    if flo.abs() < fhi.abs() {
                        lo
                    } else {
                        hi
                    }
                } else {
                    for _ in 0..80 {
                        let mid = 0.5 * (lo + hi);
                        if f(mid) * flo > 0.0 {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    0.5 * (lo + hi)
                };
                let sod = if fac < 0.0 {
                    ((1.0 + n * q) * ln((1.0 + n * q) / (n + 1.0)) + n * (1.0 - q) * ln(n * (1.0 - q) / (n + 1.0))
                        - fac * (n * (1.0 - q) * ln((1.0 - q) / (n + 1.0)) + n * (n + q) * ln((n + q) / (n + 1.0))))
                        / (n + 1.0)
                } else {
                    fac * ((1.0 + n * q) * ln((1.0 + n * q) / (n + 1.0)) + n * (1.0 - q) * ln((1.0 - q) / (n + 1.0)) + n * (1.0 - q) * ln(n * (1.0 - q) / (n + 1.0))
                        + n * (n + q) * ln((n + q) / (n + 1.0)))
                        / (n + 1.0)
                };
                dh + p * dv + q * (w - dh + p * (wv - dv)) - q * q * (w + p * wv) + R_G633 * t * sod
            }
        },
        SsKind::Landau { tc: tc0, smax, vmax } => {
            let q20 = libm::sqrt(1.0 - t0 / tc0);
            match mode {
                1 => smax * tc0 * (-2.0 / 3.0 + q20 * (1.0 - q20 * q20 / 3.0)) - t * smax * (q20 - 1.0) + p * vmax * (q20 - 1.0),
                2 => smax * tc0 * q20 * (1.0 - q20 * q20 / 3.0) - t * smax * q20 + p * vmax * q20,
                _ => {
                    let tcp = tc0 + if vmax == 0.0 { 0.0 } else { p * vmax / smax };
                    let q2 = if t > tcp { 0.0 } else { libm::sqrt((tcp - t) / tc0) };
                    smax * (tc0 * (q20 * (1.0 - q20 * q20 / 3.0) + q2 * q2 * q2 / 3.0) - q2 * tcp) - t * smax * (q20 - q2) + p * vmax * q20
                }
            }
        }
    };
    gbase + god
}

// ---------------------------------------------------------------------------
// One solution at one (P, T)
// ---------------------------------------------------------------------------

/// A solution model at one (P, T): end-member energies, the van Laar matrix,
/// the site structure, precomputed.
pub struct SsCtx {
    pub def: &'static SsDef,
    pub set: SsSet,
    pub p_kbar: f64,
    pub t_k: f64,
    /// RT, kJ.
    pub rt: f64,
    pub n: usize,
    ns: usize,
    /// G_i + DeltaG_i at (P, T), kJ.
    pub g: [f64; NE],
    alpha: [f64; NE],
    u: [[f64; NE]; NE],
    /// Element counts of each end-member's formula.
    pub f: [[f64; N_EL]; NE],
    lpre: [f64; NE],
    pw: [[f64; NS]; NE],
    num: [[f64; NE]; NS],
    den: [[f64; NE]; NS],
}

impl SsCtx {
    pub fn new(set: SsSet, def: &'static SsDef, p_kbar: f64, t_k: f64) -> SsCtx {
        let n = def.ems.len();
        let ns = def.sites.len();
        assert!(n <= NE && ns <= NS, "{}: {n} end-members, {ns} sites", def.name);
        let mut g = [0.0; NE];
        let mut alpha = [1.0; NE];
        let mut f = [[0.0; N_EL]; NE];
        let mut lpre = [0.0; NE];
        let mut pw = [[0.0; NS]; NE];
        for (i, em) in def.ems.iter().enumerate() {
            let mut gi = em.dg.0 + em.dg.1 * t_k + em.dg.2 * p_kbar;
            for &(sp, mode, co) in em.recipe {
                let rec = record_of(set, sp);
                gi += co * g633(rec, p_kbar, t_k, mode);
                for &(e, c) in rec.formula {
                    f[i][e as usize] += co * c;
                }
            }
            g[i] = gi;
            alpha[i] = em.alpha;
            lpre[i] = ln(em.pre);
            for &(s, pwr) in em.pow {
                pw[i][s as usize] = pwr;
            }
        }
        let mut u = [[0.0; NE]; NE];
        for &(i, j, a, b, c) in def.w {
            let (i, j) = (i as usize, j as usize);
            let wij = a + b * t_k + c * p_kbar;
            let v = 2.0 * alpha[i] * alpha[j] * wij / (alpha[i] + alpha[j]);
            u[i][j] = v;
            u[j][i] = v;
        }
        let mut num = [[0.0; NE]; NS];
        let mut den = [[0.0; NE]; NS];
        for j in 0..ns {
            for i in 0..n {
                num[j][i] = def.num[j][i];
                den[j][i] = def.den[j][i];
            }
        }
        SsCtx { def, set, p_kbar, t_k, rt: R_KJ * t_k, n, ns, g, alpha, u, f, lpre, pw, num, den }
    }

    pub fn em_name(&self, i: usize) -> &'static str {
        self.def.ems[i].name
    }

    /// The site fractions and the denominators of their ratios.
    pub fn sites(&self, p: &[f64; NE]) -> ([f64; NS], [f64; NS]) {
        let mut s = [0.0; NS];
        let mut d = [1.0; NS];
        for j in 0..self.ns {
            let (mut a, mut b) = (0.0, 0.0);
            for i in 0..self.n {
                a += self.num[j][i] * p[i];
                b += self.den[j][i] * p[i];
            }
            d[j] = b;
            s[j] = a / b;
        }
        (s, d)
    }

    /// The ideal activities of the end-members at `p`.
    pub fn ideal(&self, p: &[f64; NE]) -> [f64; NE] {
        let (s, _) = self.sites(p);
        let mut out = [0.0; NE];
        for i in 0..self.n {
            let mut l = self.lpre[i];
            for j in 0..self.ns {
                if self.pw[i][j] != 0.0 {
                    l += self.pw[i][j] * ln(s[j]);
                }
            }
            out[i] = libm::exp(l);
        }
        out
    }

    fn up(&self, p: &[f64; NE]) -> ([f64; NE], f64, f64) {
        let mut a = 0.0;
        let mut q = [0.0; NE];
        let mut pup = 0.0;
        for i in 0..self.n {
            a += self.alpha[i] * p[i];
        }
        for i in 0..self.n {
            let mut x = 0.0;
            for j in 0..self.n {
                x += self.u[i][j] * p[j];
            }
            q[i] = x;
            pup += p[i] * x;
        }
        (q, pup, a)
    }

    /// RT ln gamma_i, kJ.
    pub fn rt_ln_gamma(&self, p: &[f64; NE]) -> [f64; NE] {
        let (q, pup, a) = self.up(p);
        let mut out = [0.0; NE];
        for i in 0..self.n {
            out[i] = q[i] / a - self.alpha[i] * pup / (2.0 * a * a);
        }
        out
    }

    /// G of one mole of mixing units at proportions `p`, kJ; infinite where a
    /// site fraction is negative.
    pub fn g_of(&self, p: &[f64; NE]) -> f64 {
        let (s, d) = self.sites(p);
        let mut g = 0.0;
        for i in 0..self.n {
            g += p[i] * (self.g[i] + self.rt * self.lpre[i]);
        }
        for j in 0..self.ns {
            if !(d[j] > 0.0) || s[j] < -1e-12 {
                return f64::INFINITY;
            }
            let mut c = 0.0;
            for i in 0..self.n {
                c += p[i] * self.pw[i][j];
            }
            if s[j] > 1e-300 {
                g += self.rt * c * libm::log(s[j]);
            } else if c.abs() > 1e-9 {
                return f64::INFINITY;
            }
        }
        let (_, pup, a) = self.up(p);
        if !(a > 0.0) {
            return f64::INFINITY;
        }
        g + pup / (2.0 * a)
    }

    /// The chemical potentials mu_k = dG/dp_k = G_k + RT ln a_k + RT ln gamma_k
    /// (kJ), for a `p` all of whose sites are positive where they matter.
    pub fn mu(&self, p: &[f64; NE]) -> [f64; NE] {
        let a = self.ideal(p);
        let gm = self.rt_ln_gamma(p);
        let mut out = [0.0; NE];
        for i in 0..self.n {
            out[i] = self.g[i] + self.rt * ln(a[i]) + gm[i];
        }
        out
    }

    /// Element moles of one mixing unit.
    pub fn elements(&self, p: &[f64; NE]) -> [f64; N_EL] {
        let mut el = [0.0; N_EL];
        for i in 0..self.n {
            if p[i] != 0.0 {
                for e in 0..N_EL {
                    el[e] += p[i] * self.f[i][e];
                }
            }
        }
        el
    }

    /// dG/dp (the gradient of the objective, homogeneous of degree 1) and,
    /// if asked, the Hessian d2G/dp dp. Sites must be positive.
    fn grad_hess(&self, p: &[f64; NE], want_h: bool) -> ([f64; NE], [[f64; NE]; NE]) {
        let n = self.n;
        let rt = self.rt;
        let (s, d) = self.sites(p);
        let mut grad = [0.0; NE];
        let mut hess = [[0.0; NE]; NE];
        for k in 0..n {
            grad[k] = self.g[k] + rt * self.lpre[k];
        }
        for j in 0..self.ns {
            let sj = s[j].max(1e-300);
            let mut c = 0.0;
            for i in 0..n {
                c += p[i] * self.pw[i][j];
            }
            let ls = libm::log(sj);
            // ds/dp_k = (num_k - s den_k) / D
            let mut ds = [0.0; NE];
            for k in 0..n {
                ds[k] = (self.num[j][k] - sj * self.den[j][k]) / d[j];
            }
            for k in 0..n {
                grad[k] += rt * (self.pw[k][j] * ls + c / sj * ds[k]);
            }
            if want_h {
                // A site species no end-member present carries (an absent end-member's own: the Cr of a rock with no Cr) has `c` exactly 0 and `sj`
                // at its floor of 1e-300, and `c / (sj * sj)` was then 0/0 (`sj * sj` underflows to 0): one NaN, and with it the whole Hessian. The
                // species adds nothing to G along the end-members that are present, so its curvature term is 0. (11-28: until this, `price`'s Newton
                // never took a step for any solution with such a species: garnet, the two pyroxenes. Every other number is as it was, to the bit.)
                let c_over_s2 = if c == 0.0 { 0.0 } else { c / (sj * sj) };
                for k in 0..n {
                    for l in 0..n {
                        let dds = -(self.den[j][k] * ds[l] + self.den[j][l] * ds[k]) / d[j];
                        hess[k][l] += rt * (self.pw[k][j] * ds[l] / sj + self.pw[l][j] * ds[k] / sj - c_over_s2 * ds[k] * ds[l] + c / sj * dds);
                    }
                }
            }
        }
        let (q, pup, a) = self.up(p);
        for k in 0..n {
            grad[k] += q[k] / a - self.alpha[k] * pup / (2.0 * a * a);
        }
        if want_h {
            for k in 0..n {
                for l in 0..n {
                    hess[k][l] += self.u[k][l] / a - self.alpha[l] * q[k] / (a * a) - self.alpha[k] * q[l] / (a * a) + self.alpha[k] * self.alpha[l] * pup / (a * a * a);
                }
            }
        }
        (grad, hess)
    }

    /// The reduced-cost gradient: dG/dp_k - y . F_k.
    pub fn tangent(&self, p: &[f64; NE], y: &[f64; N_EL]) -> [f64; NE] {
        let (g, _) = self.grad_hess(p, false);
        let mut out = [0.0; NE];
        for k in 0..self.n {
            out[k] = g[k] - (0..N_EL).map(|e| y[e] * self.f[k][e]).sum::<f64>();
        }
        out
    }

    /// The element potentials' worth of one mixing unit at `p`.
    fn worth(&self, p: &[f64; NE], y: &[f64; N_EL]) -> f64 {
        let mut w = 0.0;
        for i in 0..self.n {
            if p[i] != 0.0 {
                w += p[i] * (0..N_EL).map(|e| y[e] * self.f[i][e]).sum::<f64>();
            }
        }
        w
    }

    /// Reduced cost r(p) = G(p) - y . A(p), kJ per mixing unit.
    pub fn reduced(&self, p: &[f64; NE], y: &[f64; N_EL]) -> f64 {
        self.g_of(p) - self.worth(p, y)
    }

    /// Minimise the reduced cost over the end-members `act` (the others are
    /// exactly 0) from `start`, sum p = 1: a damped Newton with the analytic
    /// Hessian. Returns the minimiser and its reduced cost, or `None` if the
    /// start is infeasible.
    pub fn price(&self, act: &[bool; NE], y: &[f64; N_EL], start: &[f64; NE]) -> Option<([f64; NE], f64)> {
        let idx: Vec<usize> = (0..self.n).filter(|&i| act[i]).collect();
        let m = idx.len();
        if m == 0 {
            return None;
        }
        let mut p = [0.0; NE];
        if m == 1 {
            p[idx[0]] = 1.0;
            let r = self.reduced(&p, y);
            return r.is_finite().then_some((p, r));
        }
        // an interior start: the start pulled a hair toward the centroid
        let eps = 1e-4;
        let tot: f64 = idx.iter().map(|&i| start[i]).sum();
        for &i in &idx {
            p[i] = (1.0 - eps) * start[i] / tot + eps / m as f64;
        }
        let mut r = self.reduced(&p, y);
        if !r.is_finite() {
            return None;
        }
        let fy: Vec<f64> = idx.iter().map(|&i| (0..N_EL).map(|e| y[e] * self.f[i][e]).sum::<f64>()).collect();
        for _ in 0..100 {
            let (g, h) = self.grad_hess(&p, true);
            let f: Vec<f64> = (0..m).map(|k| g[idx[k]] - fy[k]).collect();
            let mut lam = 0.0;
            let mut step: Option<(Vec<f64>, f64)> = None;
            for _ in 0..16 {
                let mut a = vec![vec![0.0; m + 1]; m + 1];
                for k in 0..m {
                    for l in 0..m {
                        a[k][l] = h[idx[k]][idx[l]];
                    }
                    a[k][k] += lam * self.rt;
                    a[k][m] = 1.0;
                    a[m][k] = 1.0;
                }
                let mut rhs: Vec<f64> = f.iter().map(|x| -x).collect();
                rhs.push(0.0);
                if let Some(sol) = solve_dense(a, rhs) {
                    let slope: f64 = (0..m).map(|k| f[k] * sol[k]).sum();
                    if slope.is_finite() && slope < -1e-15 {
                        step = Some((sol[..m].to_vec(), slope));
                        break;
                    }
                }
                lam = if lam == 0.0 { 1e-4 } else { lam * 10.0 };
            }
            let Some((d, slope)) = step else { break };
            let mut alpha = 1.0;
            let mut took = false;
            while alpha > 1e-13 {
                let mut pn = p;
                for k in 0..m {
                    pn[idx[k]] += alpha * d[k];
                }
                let rn = self.reduced(&pn, y);
                if rn.is_finite() && rn <= r + 1e-4 * alpha * slope {
                    p = pn;
                    r = rn;
                    took = true;
                    break;
                }
                alpha *= 0.5;
            }
            let dmax = d.iter().fold(0.0f64, |a, x| a.max(x.abs()));
            if !took || -slope < 1e-13 || dmax * alpha < 1e-11 {
                break;
            }
        }
        Some((p, r))
    }

    /// Successive substitution down the reduced cost: p_k <- p_k exp(-eta (g_k -
    /// mean g) / RT), g_k = dG/dp_k - y.F_k (exact, with ideal mixing, for the
    /// stationary point), with the longest of three step lengths that lowers the
    /// reduced cost, until none does or 40 steps; the proportions stay positive.
    fn mirror(&self, idx: &[usize], y: &[f64; N_EL], start: &[f64; NE]) -> [f64; NE] {
        let m = idx.len();
        let mut p = [0.0; NE];
        let tot: f64 = idx.iter().map(|&i| start[i].max(0.0)).sum();
        for &i in idx {
            p[i] = (1.0 - 1e-3) * start[i].max(0.0) / tot.max(1e-300) + 1e-3 / m as f64;
        }
        let mut r = self.reduced(&p, y);
        if !r.is_finite() {
            return *start;
        }
        for _ in 0..40 {
            let g = self.tangent(&p, y);
            let lam: f64 = idx.iter().map(|&i| p[i] * g[i]).sum();
            let mut moved = false;
            for eta in [1.0, 0.3, 0.1] {
                let mut q = p;
                let mut s = 0.0;
                for &i in idx {
                    q[i] = p[i] * libm::exp((-eta * (g[i] - lam) / self.rt).clamp(-8.0, 8.0));
                    s += q[i];
                }
                for &i in idx {
                    q[i] = (q[i] / s).max(1e-12);
                }
                let rq = self.reduced(&q, y);
                if rq.is_finite() && rq < r - 1e-12 {
                    p = q;
                    r = rq;
                    moved = true;
                    break;
                }
            }
            if !moved {
                break;
            }
        }
        p
    }

    /// The stability test: the local minima of the reduced cost over the whole
    /// composition space of `act` that lie below minus `tol` (kJ per mixing
    /// unit), found by minimising from several starts at once: the net, and
    /// `n_halton` quasi-random points (the Halton sequence, u^3 toward the
    /// faces), screened by their reduced cost; `price` runs from the `n_starts`
    /// lowest of them that are at least 0.2 apart (L1), the centroid and each of
    /// the `extra` compositions (the assemblage's own, and their means), each
    /// start as it is and after successive substitution (`mirror`). A column
    /// with a negative reduced cost at the LP's element potentials `y` is a
    /// phase the assemblage is missing. Deterministic. Sorted, lowest first.
    pub fn unstable(&self, act: &[bool; NE], y: &[f64; N_EL], tol: f64, n_halton: usize, n_starts: usize, extra: &[[f64; NE]]) -> Vec<([f64; NE], f64)> {
        let idx: Vec<usize> = (0..self.n).filter(|&i| act[i]).collect();
        let m = idx.len();
        if m == 0 {
            return Vec::new();
        }
        let mut cand = self.net(act);
        if m > 1 {
            for h in 1..=n_halton {
                let mut p = [0.0; NE];
                let mut s = 0.0;
                for (d, &k) in idx.iter().enumerate() {
                    let u = halton(h, HALTON_BASES[d % HALTON_BASES.len()]);
                    p[k] = u * u * u;
                    s += p[k];
                }
                if s > 0.0 {
                    for x in p.iter_mut() {
                        *x /= s;
                    }
                    cand.push(p);
                }
            }
        }
        // the start `price` itself would take: a hair toward the centroid
        let eps = 1e-4;
        let mut scored: Vec<(f64, [f64; NE])> = Vec::new();
        for c in cand {
            let tot: f64 = idx.iter().map(|&i| c[i]).sum();
            let mut p = [0.0; NE];
            for &i in &idx {
                p[i] = (1.0 - eps) * c[i] / tot + eps / m as f64;
            }
            let r = self.reduced(&p, y);
            if r.is_finite() {
                scored.push((r, c));
            }
        }
        scored.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        let mut starts: Vec<[f64; NE]> = Vec::new();
        for (_, c) in &scored {
            if starts.len() >= n_starts {
                break;
            }
            if starts.iter().all(|s| (0..NE).map(|i| (s[i] - c[i]).abs()).sum::<f64>() > 0.2) {
                starts.push(*c);
            }
        }
        // and the compositions the assemblage already has (and its means)
        starts.extend(extra.iter().copied());
        // and the centroid
        let mut c = [0.0; NE];
        for &i in &idx {
            c[i] = 1.0 / m as f64;
        }
        starts.push(c);
        let mut out: Vec<([f64; NE], f64)> = Vec::new();
        for st in &starts {
            // a start is minimised twice: by Newton as it is, and by Newton from
            // where successive substitution takes it (a Newton minimisation
            // alone ends, from most starts, on a stationary point of a poor basin
            // of this function, which is not convex)
            let mirrored = self.mirror(&idx, y, st);
            for s0 in [st, &mirrored] {
                if let Some((p, r)) = self.price(act, y, s0) {
                    if r < -tol && out.iter().all(|(q, _)| (0..NE).map(|i| (q[i] - p[i]).abs()).sum::<f64>() > 1e-3) {
                        out.push((p, r));
                    }
                }
            }
        }
        out.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));
        out
    }

    /// The first discretisation of the composition space of the end-members
    /// `act`: the pure end-members, every pair at 1/4, 1/2 and 3/4, and the
    /// centroid.
    pub fn net(&self, act: &[bool; NE]) -> Vec<[f64; NE]> {
        let idx: Vec<usize> = (0..self.n).filter(|&i| act[i]).collect();
        let mut out = Vec::new();
        for &k in &idx {
            let mut p = [0.0; NE];
            p[k] = 1.0;
            out.push(p);
        }
        for (a, &i) in idx.iter().enumerate() {
            for &j in &idx[a + 1..] {
                for w in [0.25, 0.5, 0.75] {
                    let mut p = [0.0; NE];
                    p[i] = w;
                    p[j] = 1.0 - w;
                    out.push(p);
                }
            }
        }
        let mut c = [0.0; NE];
        for &k in &idx {
            c[k] = 1.0 / idx.len() as f64;
        }
        out.push(c);
        out
    }
}

/// The end-members of `def` that a bulk with the elements in `present` can
/// make (every element of the formula present).
pub fn active_ems(ctx: &SsCtx, present: &[bool; N_EL]) -> [bool; NE] {
    let mut a = [false; NE];
    for i in 0..ctx.n {
        a[i] = (0..N_EL).all(|e| ctx.f[i][e].abs() < 1e-9 || present[e]);
    }
    a
}

/// A solid solution of an equilibrium: whole moles of each element it holds
/// (the floor of what the linear program gave), and its composition.
#[derive(Clone, Debug)]
pub struct SolidSolution {
    pub set: SsSet,
    /// The a-x file's name (`ol_H18`, `hb`, ...).
    pub name: &'static str,
    pub short: &'static str,
    pub elements: [i64; N_EL],
    /// Mixing units (moles of the phase on its end-member basis).
    pub units: f64,
    /// End-member proportions (sum 1), by name; an ordered end-member's can
    /// be negative.
    pub proportions: Vec<(&'static str, f64)>,
    /// G at its composition, kJ.
    pub g_kj: f64,
    pub mass_g: f64,
}

impl SolidSolution {
    pub fn proportion(&self, name: &str) -> f64 {
        self.proportions.iter().find(|e| e.0 == name).map_or(0.0, |e| e.1)
    }
}
