//! The CIPW norm: a rock's oxide analysis turned into the standard mineral
//! assemblage it would crystallise as, so cooled lava (a glass, a whole-mole
//! element vector) becomes the minerals the rest of the chemistry can weather.
//!
//! Source (copy of the rules at source notes: cipw.md): Washington, H. S.,
//! 1917, Chemical analyses of igneous rocks, U.S. Geological Survey
//! Professional Paper 99, Appendix 3 "Calculation of the norm", pp. 1162-1165
//! (`W17` below; rule numbers 1-9 are the paper's). The USGS restatement by
//! Stuckless, 1983, Open-File Report 83-913 (`S83`) is read beside it: where
//! the two differ the code follows W17 and says so. Every rule below cites
//! the paper's rule number; a decision the paper does not make is marked
//! `// judgment:`.
//!
//! The calculation runs in moles of the oxide formula units (SiO2, Al2O3,
//! Na2O, ..., S and Cl in moles of atoms), as W17 does ("amount" = weight
//! percent / molecular weight), so a mineral's amount here is the amount of
//! its base oxide: orthoclase and albite are K2O.Al2O3.6SiO2 and
//! Na2O.Al2O3.6SiO2 (two feldspar formula units each), diopside is
//! CaO.(Mg,Fe)O.2SiO2, hypersthene and olivine are counted in units of
//! (Mg,Fe)O. Weights are those amounts times the formula's molar mass, built
//! from an `AtomicWeights` table (`cipw` uses CIAAW 2024, `oxide::aw`, so a
//! weight equals the matching `phase::molar_mass` where the book has the
//! phase; `cipw_with` takes any table, which is how the tests meet a norm
//! calculated with the weights of its day).
//!
//! Two entry points share one allocation:
//! - `cipw`: an analysis in wt% -> the norm in wt% (`Norm`), mineral by mineral
//!   as printed in the literature (diopside and hypersthene in their
//!   wollastonite, enstatite and ferrosilite parts, olivine as forsterite and
//!   fayalite).
//! - `norm_layer`: a glass in whole moles -> a `Layer` of whole moles of
//!   `phase::Phase` minerals plus a remainder kept as glass, so the layer's
//!   element book equals the glass's exactly (`layer::Book::same`).
//!
//! Checked against the norms Murata and Richter 1966 printed beside their
//! Kilauea analyses (USGS PP 537-A, Table 1): with the atomic weights in force in
//! 1950 and W17's rules for Cl, CO2, F and Cr as the print evidently applied them,
//! all 14 printed minerals of all 20 analyses agree to the print's rounding;
//! with CIAAW 2024 weights they differ by up to 0.07 (tests, `norm__tests.rs`).
//!
//! Judgments and differences from the sources (each also at its line):
//! - No normalisation. W17's rule 1 only divides by molecular weights; S83
//!   normalises to 100 first. `cipw` follows W17, so the weights are wt% of the
//!   analysis as given (the 1966 Kilauea norms in the tests do the same).
//! - Apatite is hydroxylapatite, `Phase::Apatite`, Ca5(PO4)3(OH): `oxide::Ox`
//!   has no fluorine, and W17's apatite (3(3CaO.P2O5).CaF2, p. 1163) carries it.
//!   Its weight is 334.9 g per mole P2O5, W17's 336.2 with the F2 swapped for
//!   OH (the hydroxyl's water is not drawn from the analysis's H2O: a classical
//!   norm is anhydrous). `norm_layer` takes one H per apatite from the glass,
//!   so phosphorus of a glass with no hydrogen stays in the remainder.
//! - Water and carbon dioxide are not normative here (W17 rule 3h puts CO2 in
//!   calcite only "if the rock contains calcite", which melt does not): they
//!   are reported in `Norm::excess`.
//! - Zircon (no ZrO2), thenardite (no SO3), fluorite (no F) and sodium
//!   carbonate (needs cancrinite) are not produced; the analysis has no
//!   component for them.
//! - Rule 8d turns titanite into perofskite only as far as the silica
//!   deficiency needs (W17 writes it as a full conversion; the other
//!   deficiency steps 8c, 8e, 8f are stated as partial, and a full
//!   conversion can leave a silica excess no rule allots).
//! - Silica still short after rule 8h: S83 step 10's convention is used,
//!   olivine is taken out and its (Mg,Fe)O reported in `Norm::excess`.
//! - `norm_layer` leaves Mn and Ni out of the (Mg,Fe)O pool that rule 2 adds
//!   them to (no phase holds them), so they stay in the remainder.

use super::layer::{Glass, Layer, Origin};
use super::oxide::{aw, Ox, Oxides};
use super::phase::{ferric, formula, Phase};
use crate::world::matter::{El, N_EL};

/// W17 rule 3a: "CaO equal to 3.33 that of the P2O5". Exactly 10/3: the apatite
/// is 5 CaO to 3 P (Ca5P3, `Phase::Apatite`), i.e. 5 CaO per 1.5 P2O5.
const AP_CAO_PER_P2O5: f64 = 10.0 / 3.0;

/// The atomic weights, g/mol, a norm's molar masses are built from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AtomicWeights {
    pub h: f64,
    pub c: f64,
    pub o: f64,
    pub na: f64,
    pub mg: f64,
    pub al: f64,
    pub si: f64,
    pub p: f64,
    pub s: f64,
    pub cl: f64,
    pub k: f64,
    pub ca: f64,
    pub ti: f64,
    pub cr: f64,
    pub mn: f64,
    pub fe: f64,
    pub ni: f64,
}

impl AtomicWeights {
    /// CIAAW abridged standard atomic weights 2024, as `oxide::aw`.
    pub const CIAAW_2024: AtomicWeights = AtomicWeights {
        h: aw::H,
        c: aw::C,
        o: aw::O,
        na: aw::NA,
        mg: aw::MG,
        al: aw::AL,
        si: aw::SI,
        p: aw::P,
        s: aw::S,
        cl: aw::CL,
        k: aw::K,
        ca: aw::CA,
        ti: aw::TI,
        cr: aw::CR,
        mn: aw::MN,
        fe: aw::FE,
        ni: aw::NI,
    };

    /// Molar mass of one formula unit of an oxide, as `Ox::molar_mass` but from
    /// this table (S and Cl: the atom).
    pub fn molar_mass(&self, o: Ox) -> f64 {
        let (cations, oxygens) = o.cations_oxygens();
        let cation = match o {
            Ox::SiO2 => self.si,
            Ox::TiO2 => self.ti,
            Ox::Al2O3 => self.al,
            Ox::Fe2O3 | Ox::FeO => self.fe,
            Ox::MnO => self.mn,
            Ox::MgO => self.mg,
            Ox::CaO => self.ca,
            Ox::Na2O => self.na,
            Ox::K2O => self.k,
            Ox::P2O5 => self.p,
            Ox::Cr2O3 => self.cr,
            Ox::NiO => self.ni,
            Ox::H2O => self.h,
            Ox::CO2 => self.c,
            Ox::S => self.s,
            Ox::Cl => self.cl,
        };
        cations as f64 * cation + oxygens as f64 * self.o
    }
}

/// Oxide amounts in moles of the oxide formula as `Ox` writes it (SiO2,
/// Al2O3, Fe2O3, FeO, MgO, CaO, Na2O, K2O, P2O5, Cr2O3, TiO2); S and Cl in
/// moles of atoms.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Amounts {
    si: f64,
    ti: f64,
    al: f64,
    fe3: f64,
    /// FeO, plus MnO and NiO in `cipw` (rule 2).
    fe2: f64,
    mg: f64,
    ca: f64,
    na: f64,
    k: f64,
    p: f64,
    cr: f64,
    s: f64,
    cl: f64,
}

/// What the allotments could not place.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Left {
    p: f64,
    cr: f64,
    s: f64,
    cl: f64,
    mg: f64,
    fe2: f64,
}

/// The normative mineral amounts, in the units of the module docs.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Alloc {
    q: f64,
    c: f64,
    or: f64,
    ab: f64,
    an: f64,
    lc: f64,
    ne: f64,
    kp: f64,
    /// NaCl formula units (= Cl atoms placed).
    hl: f64,
    ac: f64,
    ns: f64,
    ks: f64,
    /// Diopside, CaO.(Mg,Fe)O.2SiO2 molecules.
    di: f64,
    wo: f64,
    /// Hypersthene, (Mg,Fe)O units.
    hy: f64,
    /// Olivine, (Mg,Fe)O units (half that many Mg2SiO4-type molecules).
    ol: f64,
    cs: f64,
    mt: f64,
    cm: f64,
    il: f64,
    hm: f64,
    tn: f64,
    pf: f64,
    ru: f64,
    /// Apatite, P2O5 units.
    ap: f64,
    /// FeS2 molecules.
    pr: f64,
    /// MgO share of the (Mg,Fe)O left after rule 5c (W17 rule 6), kept by
    /// diopside, hypersthene and olivine alike (rules 7a, 8c).
    r_mg: f64,
    left: Left,
    /// SiO2 the minerals hold beyond the rock's, after every rule.
    short: f64,
}

impl Alloc {
    /// Silica the placed minerals hold, quartz not counted.
    fn si_use(&self) -> f64 {
        self.tn
            + 4.0 * self.ac
            + self.ns
            + self.ks
            + 6.0 * (self.or + self.ab)
            + 4.0 * self.lc
            + 2.0 * (self.kp + self.ne + self.an + self.di)
            + self.wo
            + self.hy
            + 0.5 * self.ol
            + self.cs
    }
}

/// Place the oxides in the minerals W17 names (rules 2-8). `ap_cap` is the
/// most apatite, in P2O5 units, the caller allows (`f64::INFINITY` for the
/// classical anhydrous norm).
fn allocate(a: &Amounts, ap_cap: f64) -> Alloc {
    let mut m = Alloc::default();
    let (mut ca, mut na, mut fe2, mut fe3, mut al, mut k) = (a.ca, a.na, a.fe2, a.fe3, a.al, a.k);

    // Rule 3a: apatite from CaO and P2O5.
    m.ap = a.p.min(ca / AP_CAO_PER_P2O5).min(ap_cap).max(0.0);
    ca -= m.ap * AP_CAO_PER_P2O5;
    m.left.p = a.p - m.ap;
    // Rule 3b: halite, "Na2O equal to that of the Cl2": one Na2O per two Cl.
    m.hl = a.cl.min(2.0 * na);
    na -= m.hl / 2.0;
    m.left.cl = a.cl - m.hl;
    // Rule 3d: pyrite, FeO equal to half the S.
    m.pr = (a.s / 2.0).min(fe2);
    fe2 -= m.pr;
    m.left.s = a.s - 2.0 * m.pr;
    // Rule 3e: chromite, FeO equal to the Cr2O3.
    m.cm = a.cr.min(fe2);
    fe2 -= m.cm;
    m.left.cr = a.cr - m.cm;
    // Rule 3f: ilmenite, FeO equal to the TiO2; the excess TiO2 waits for CaO.
    m.il = a.ti.min(fe2);
    fe2 -= m.il;
    let ti_excess = a.ti - m.il;

    // Rules 4a, 4b: provisional orthoclase; K2O beyond the Al2O3 is potassium metasilicate.
    m.or = k.min(al);
    al -= m.or;
    k -= m.or;
    m.ks = k;
    // Rule 4c: provisional albite from the Al2O3 left and the Na2O left.
    m.ab = na.min(al);
    al -= m.ab;
    na -= m.ab;
    // Rules 4g, 5a, 5b: Na2O beyond the Al2O3 is acmite with Fe2O3, then sodium metasilicate.
    m.ac = na.min(fe3);
    fe3 -= m.ac;
    m.ns = na - m.ac;
    // Rules 4d, 4e: anorthite from the Al2O3 left and the CaO left; beyond it, corundum.
    m.an = ca.min(al);
    al -= m.an;
    ca -= m.an;
    m.c = al;
    // Rule 3f, after 4d: the excess TiO2 takes CaO for titanite, the rest is rutile.
    m.tn = ti_excess.min(ca);
    ca -= m.tn;
    m.ru = ti_excess - m.tn;
    // Rules 5c, 5d: magnetite from the Fe2O3 left and an equal FeO; beyond it, hematite.
    m.mt = fe3.min(fe2);
    fe3 -= m.mt;
    fe2 -= m.mt;
    m.hm = fe3;
    // Rule 6: the MgO : FeO proportion of what is left.
    let mgfe = a.mg + fe2;
    m.r_mg = if mgfe > 0.0 { a.mg / mgfe } else { 0.0 };
    // Rules 7a, 7b, 7c: diopside, then wollastonite from CaO left over, or
    // hypersthene from (Mg,Fe)O left over.
    m.di = ca.min(mgfe);
    m.wo = ca - m.di;
    m.hy = mgfe - m.di;

    fix_silica(&mut m, a.si);
    m
}

/// Rules 8a-8h: spend the silica, and where there is too little, turn the
/// silica-rich minerals into silica-poor ones in W17's order.
fn fix_silica(m: &mut Alloc, si: f64) {
    // Rules 8a, 8b.
    let s = si - m.si_use();
    if s >= 0.0 {
        m.q = s;
        return;
    }
    // Rule 8c, equations (1), (2): x + y = h and x + y/2 = avail.
    let h = m.hy;
    let avail = s + h;
    if avail >= h / 2.0 {
        let y = 2.0 * (h - avail);
        m.ol += y;
        m.hy = h - y;
        return;
    }
    m.ol += h;
    m.hy = 0.0;
    // Rule 8d: titanite to perofskite, as far as the shortage needs.
    // judgment: W17 converts all of it; a full conversion can overshoot (see module docs).
    let s1 = si - m.si_use();
    let freed = m.tn.min(-s1);
    m.tn -= freed;
    m.pf += freed;
    if si - m.si_use() >= -1e-12 * si.abs().max(1.0) {
        return;
    }
    // Rule 8e, equations (3), (4): x + y = ab and 6x + 2y = available silica.
    let ab = m.ab;
    let sb = si - (m.si_use() - 6.0 * ab);
    if ab > 0.0 && sb >= 2.0 * ab {
        let y = (6.0 * ab - sb) / 4.0;
        m.ne += y;
        m.ab = ab - y;
        return;
    }
    m.ne += ab;
    m.ab = 0.0;
    // Rule 8f, equations (5), (6): x + y = or and 6x + 4y = available silica.
    let or = m.or;
    let sc = si - (m.si_use() - 6.0 * or);
    if or > 0.0 && sc >= 4.0 * or {
        let y = (6.0 * or - sc) / 2.0;
        m.lc += y;
        m.or = or - y;
        return;
    }
    m.lc += or;
    m.or = 0.0;
    // Rule 8g: the CaO of wollastonite and diopside between wollastonite,
    // diopside and calcium orthosilicate, the (Mg,Fe)O of diopside between
    // diopside and olivine.
    let d0 = m.di;
    let wo = m.wo;
    let sd = si - (m.si_use() - 2.0 * d0 - wo);
    // The second case's deficit: the silica of diopside and wollastonite
    // as they stand, less what is available.
    let delta = 2.0 * d0 + wo - sd;
    if delta <= 0.0 {
        return;
    }
    if 2.0 * delta <= wo {
        // Second case: enough wollastonite; delta molecules of cs take 2 delta of its CaO.
        m.cs += delta;
        m.wo -= 2.0 * delta;
        return;
    }
    // First case, equations (7)-(9): 2d + f + c = sd, d + 2f = d0, d + 2c = d0 + wo.
    // W17 solves f + c = d0 + (d0 + wo) - sd, then d = (sd - (f + c)) / 2.
    let d = (sd - delta) / 2.0;
    if d >= 0.0 {
        let f = (d0 - d) / 2.0;
        let c = (d0 + wo - d) / 2.0;
        m.di = d;
        m.ol += 2.0 * f;
        m.cs += c;
        m.wo = 0.0;
        return;
    }
    // Rule 8h: not even enough silica for leucite. All the diopside is olivine
    // and calcium orthosilicate (d = 0), the wollastonite calcium orthosilicate.
    m.ol += d0;
    m.cs += (d0 + wo) / 2.0;
    m.di = 0.0;
    m.wo = 0.0;
    // Equations (10), (11): x + y = K2O (all in leucite so far) and 4x + 2y = available silica.
    let k = m.lc;
    let sh = si - (m.si_use() - 4.0 * k);
    if k > 0.0 && sh >= 2.0 * k {
        let y = (4.0 * k - sh) / 2.0;
        m.kp += y;
        m.lc = k - y;
        return;
    }
    m.kp += k;
    m.lc = 0.0;
    // Still short: S83 step 10's convention, olivine out and its (Mg,Fe)O in excess.
    // judgment: the sources give no further rule; half a silica is freed per (Mg,Fe)O unit.
    let mut short = m.si_use() - si;
    if short > 0.0 {
        let out = m.ol.min(2.0 * short);
        m.ol -= out;
        m.left.mg += out * m.r_mg;
        m.left.fe2 += out * (1.0 - m.r_mg);
        short -= out / 2.0;
    }
    m.short = short.max(0.0);
}

/// The norm in weight percent: each normative mineral, in the parts the
/// literature prints, plus what the allotments left unplaced.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Norm {
    pub q: f64,
    /// Corundum.
    pub c: f64,
    /// Orthoclase.
    pub or: f64,
    pub ab: f64,
    pub an: f64,
    /// Leucite.
    pub lc: f64,
    /// Nepheline (W17's "nephelite").
    pub ne: f64,
    /// Kaliophilite.
    pub kp: f64,
    /// Halite, NaCl.
    pub hl: f64,
    /// Acmite.
    pub ac: f64,
    /// Sodium metasilicate.
    pub ns: f64,
    /// Potassium metasilicate.
    pub ks: f64,
    /// Diopside's wollastonite, enstatite and ferrosilite parts (CaSiO3,
    /// MgSiO3, FeSiO3).
    pub di_wo: f64,
    pub di_en: f64,
    pub di_fs: f64,
    /// Wollastonite beyond the diopside's.
    pub wo: f64,
    /// Hypersthene's enstatite and ferrosilite parts.
    pub hy_en: f64,
    pub hy_fs: f64,
    /// Olivine's forsterite and fayalite.
    pub fo: f64,
    pub fa: f64,
    /// Calcium orthosilicate.
    pub cs: f64,
    pub mt: f64,
    /// Chromite.
    pub cm: f64,
    pub il: f64,
    /// Hematite.
    pub hm: f64,
    /// Titanite.
    pub tn: f64,
    /// Perofskite.
    pub pf: f64,
    pub ru: f64,
    /// Apatite, as hydroxylapatite (module docs).
    pub ap: f64,
    /// Pyrite.
    pub pr: f64,
    /// What no rule placed, as oxide wt% (S and Cl as the element): all of
    /// H2O and CO2, phosphorus, chromium, sulphur or chlorine beyond what the
    /// FeO, CaO or Na2O could take, and the (Mg,Fe)O of olivine taken out for
    /// lack of silica.
    pub excess: Oxides,
    /// SiO2 wt% the minerals hold beyond the rock's silica after every
    /// deficiency rule (0 for any rock the rules can place; then the minerals
    /// plus `excess` less this are the analysis).
    pub si_short: f64,
}

impl Norm {
    /// Diopside, the three parts together.
    pub fn di(&self) -> f64 {
        self.di_wo + self.di_en + self.di_fs
    }

    pub fn hy(&self) -> f64 {
        self.hy_en + self.hy_fs
    }

    pub fn ol(&self) -> f64 {
        self.fo + self.fa
    }

    /// W17's salic minerals (p. 1163): quartz, corundum, the feldspars and
    /// feldspathoids, halite.
    pub fn salic(&self) -> f64 {
        self.q + self.c + self.or + self.ab + self.an + self.lc + self.ne + self.kp + self.hl
    }

    /// W17's femic minerals (p. 1163), and the minor ones with them.
    pub fn femic(&self) -> f64 {
        self.ac
            + self.ns
            + self.ks
            + self.di()
            + self.wo
            + self.hy()
            + self.ol()
            + self.cs
            + self.mt
            + self.cm
            + self.il
            + self.hm
            + self.tn
            + self.pf
            + self.ru
            + self.ap
            + self.pr
    }

    /// Every normative mineral's weight percent together.
    pub fn total(&self) -> f64 {
        self.salic() + self.femic()
    }
}

/// W17's rules 1-9 on an analysis in oxide wt%: the CIPW norm in wt%, with
/// CIAAW 2024 atomic weights (`cipw_with` for another table).
///
/// The Fe2O3 goes to acmite, magnetite and hematite and the FeO to the
/// ferromagnesian minerals as the rules say; MnO and NiO are added to FeO
/// (rule 2). Negative entries count as zero. The weights are of the analysis
/// as given (no rescaling to 100), so the minerals plus `excess` add up to the
/// analysis, but for MnO and NiO weighed as FeO, the oxygen S and Cl take the
/// place of, and the hydroxyl of apatite (module docs). `Oxides::anhydrous`
/// rescales first, if S83's normalised norm is wanted.
pub fn cipw(ox: &Oxides) -> Norm {
    cipw_with(ox, &AtomicWeights::CIAAW_2024)
}

/// `cipw` with the molar masses built from the given atomic weights, in the
/// mole amounts and in the mineral weights alike.
pub fn cipw_with(ox: &Oxides, aw_table: &AtomicWeights) -> Norm {
    let w = |o: Ox| aw_table.molar_mass(o);
    let mol = |o: Ox| ox.get(o).max(0.0) / w(o);
    let a = Amounts {
        si: mol(Ox::SiO2),
        ti: mol(Ox::TiO2),
        al: mol(Ox::Al2O3),
        fe3: mol(Ox::Fe2O3),
        fe2: mol(Ox::FeO) + mol(Ox::MnO) + mol(Ox::NiO),
        mg: mol(Ox::MgO),
        ca: mol(Ox::CaO),
        na: mol(Ox::Na2O),
        k: mol(Ox::K2O),
        p: mol(Ox::P2O5),
        cr: mol(Ox::Cr2O3),
        s: mol(Ox::S),
        cl: mol(Ox::Cl),
    };
    let m = allocate(&a, f64::INFINITY);
    let (sio2, tio2, al2o3, fe2o3, feo, mgo, cao) =
        (w(Ox::SiO2), w(Ox::TiO2), w(Ox::Al2O3), w(Ox::Fe2O3), w(Ox::FeO), w(Ox::MgO), w(Ox::CaO));
    let (na2o, k2o, p2o5, cr2o3, h2o) = (w(Ox::Na2O), w(Ox::K2O), w(Ox::P2O5), w(Ox::Cr2O3), w(Ox::H2O));
    let r = m.r_mg;
    let mut excess = Oxides::default();
    excess.0[Ox::H2O as usize] = ox.get(Ox::H2O).max(0.0);
    excess.0[Ox::CO2 as usize] = ox.get(Ox::CO2).max(0.0);
    excess.0[Ox::P2O5 as usize] = m.left.p * p2o5;
    excess.0[Ox::Cr2O3 as usize] = m.left.cr * cr2o3;
    excess.0[Ox::S as usize] = m.left.s * aw_table.s;
    excess.0[Ox::Cl as usize] = m.left.cl * aw_table.cl;
    excess.0[Ox::MgO as usize] = m.left.mg * mgo;
    excess.0[Ox::FeO as usize] = m.left.fe2 * feo;
    Norm {
        q: m.q * sio2,
        c: m.c * al2o3,
        or: m.or * (k2o + al2o3 + 6.0 * sio2),
        ab: m.ab * (na2o + al2o3 + 6.0 * sio2),
        an: m.an * (cao + al2o3 + 2.0 * sio2),
        lc: m.lc * (k2o + al2o3 + 4.0 * sio2),
        ne: m.ne * (na2o + al2o3 + 2.0 * sio2),
        kp: m.kp * (k2o + al2o3 + 2.0 * sio2),
        hl: m.hl * (aw_table.na + aw_table.cl),
        ac: m.ac * (na2o + fe2o3 + 4.0 * sio2),
        ns: m.ns * (na2o + sio2),
        ks: m.ks * (k2o + sio2),
        di_wo: m.di * (cao + sio2),
        di_en: m.di * r * (mgo + sio2),
        di_fs: m.di * (1.0 - r) * (feo + sio2),
        wo: m.wo * (cao + sio2),
        hy_en: m.hy * r * (mgo + sio2),
        hy_fs: m.hy * (1.0 - r) * (feo + sio2),
        // An olivine molecule is two (Mg,Fe)O and one SiO2; `ol` counts the (Mg,Fe)O.
        fo: m.ol * r * (mgo + 0.5 * sio2),
        fa: m.ol * (1.0 - r) * (feo + 0.5 * sio2),
        cs: m.cs * (2.0 * cao + sio2),
        mt: m.mt * (feo + fe2o3),
        cm: m.cm * (feo + cr2o3),
        il: m.il * (feo + tio2),
        hm: m.hm * fe2o3,
        tn: m.tn * (cao + tio2 + sio2),
        pf: m.pf * (cao + tio2),
        ru: m.ru * tio2,
        // Hydroxylapatite per P2O5: 10/3 CaO, one P2O5 and 1/3 H2O (Ca5P3O13H per 1.5 P2O5).
        ap: m.ap * (AP_CAO_PER_P2O5 * cao + p2o5 + h2o / 3.0),
        pr: m.pr * (aw_table.fe + 2.0 * aw_table.s),
        excess,
        si_short: m.short * sio2,
    }
}

/// The phases `norm_moles` places, in the order the repair gives moles back
/// when rounding would take more than the glass holds (last placed first).
const GIVE_BACK: [Phase; 16] = [
    Phase::Fayalite,
    Phase::Forsterite,
    Phase::Ferrosilite,
    Phase::Enstatite,
    Phase::Hedenbergite,
    Phase::Diopside,
    Phase::Hematite,
    Phase::Magnetite,
    Phase::Ilmenite,
    Phase::Pyrite,
    Phase::Halite,
    Phase::Apatite,
    Phase::Quartz,
    Phase::Anorthite,
    Phase::Albite,
    Phase::KFeldspar,
];

/// `GIVE_BACK` for `norm_moles_with` placing the feldspathoids: the same order, then nepheline and leucite
/// (given back last: they are the feldspars' silica-poor twins, placed after the feldspars they replace).
const GIVE_BACK_FELD: [Phase; 18] = [
    Phase::Fayalite,
    Phase::Forsterite,
    Phase::Ferrosilite,
    Phase::Enstatite,
    Phase::Hedenbergite,
    Phase::Diopside,
    Phase::Hematite,
    Phase::Magnetite,
    Phase::Ilmenite,
    Phase::Pyrite,
    Phase::Halite,
    Phase::Apatite,
    Phase::Quartz,
    Phase::Anorthite,
    Phase::Albite,
    Phase::KFeldspar,
    Phase::Nepheline,
    Phase::Leucite,
];

/// What one formula unit of a phase draws on: the 23 elements, then ferric
/// iron, then ferrous iron.
const RES: usize = N_EL + 2;

fn draws(p: Phase) -> [i128; RES] {
    let mut d = [0i128; RES];
    for &(e, n) in formula(p) {
        d[e as usize] = n as i128;
    }
    let fe = d[El::Fe as usize];
    let f3 = ferric(p) as i128;
    d[N_EL] = f3;
    d[N_EL + 1] = fe - f3;
    d
}

/// Whole moles of a (non-negative) real amount, floored; the 1e-12 relative and
/// 1e-9 absolute slack keep an amount that is a whole number up to rounding
/// from falling a mole short.
fn whole(x: f64) -> i64 {
    if x <= 0.0 {
        return 0;
    }
    libm::floor(x * (1.0 + 1e-12) + 1e-9) as i64
}

/// The glass's whole moles as whole moles of phases plus a remainder glass:
/// `(phases, remainder)` with `phases` x formulas + `remainder` = `melt`
/// exactly, element by element, and the ferric iron likewise.
///
/// The allocation is `allocate`'s (the CIPW norm of the glass's oxides, Fe3+
/// as Fe2O3), each normative mineral floored to whole moles and mapped to its
/// `Phase`: orthoclase to `KFeldspar`, albite, anorthite, quartz, magnetite,
/// hematite, ilmenite, halite and pyrite one to one; diopside to `Diopside`
/// and `Hedenbergite` (CaMgSi2O6 and CaFeSi2O6) by the Mg : Fe proportion
/// of rule 6; hypersthene to `Enstatite` and `Ferrosilite` (Mg2Si2O6, so two
/// MgSiO3 a mole) and olivine to `Forsterite` and `Fayalite`, by the same
/// proportion; apatite to `Apatite`, one H of the glass each. Everything
/// without a phase stays in the remainder: nepheline, leucite, kaliophilite,
/// acmite, the metasilicates, corundum, wollastonite, calcium orthosilicate,
/// chromite, titanite, perofskite, rutile, and what no rule placed (water,
/// carbon, Mn, Ni, Cr, excess P, S, Cl), so a silica-deficient glass leaves
/// its feldspathoid part as glass (`norm_moles_with` places the nepheline and
/// the leucite as the phases `Phase::Nepheline` and `Phase::Leucite`).
///
/// judgment: rounding is down (never a mole not in the glass); if flooring
/// still leaves an element (or Fe3+, or Fe2+) short because the glass's own O
/// is not exactly the oxides' (the half-moles of `primary::element_moles`),
/// moles of the phases in `GIVE_BACK` order are returned until nothing is short.
///
/// Panics on a glass that fails `Glass::check`, as layer.rs's derived views do.
pub fn norm_moles(melt: &Glass) -> (Vec<(Phase, i64)>, Glass) {
    norm_moles_with(melt, false)
}

/// `norm_moles` with the feldspathoids placed as phases when `feldspathoids` is true (R1 of the water-in-the-rock design: a mineral is not
/// glass). The silica-deficient part of a melt that the norm turns into nepheline (rule 8e: albite to nepheline) and leucite (rule 8f:
/// orthoclase to leucite) is then `Phase::Nepheline` (NaAlSiO4, 2 per normative `ne` unit Na2O.Al2O3.2SiO2) and `Phase::Leucite` (KAlSi2O6, 2
/// per normative `lc` unit K2O.Al2O3.4SiO2) in whole moles, floored as every other phase and given back by the same repair (last). What no phase
/// holds stays in the remainder exactly as before: kaliophilite (KAlSiO4; ds62 has it as `kls` but `phase.rs` has no `Phase` for
/// it, so it is not placed), acmite, the metasilicates, and the rest `norm_moles` lists. With `feldspathoids` false this IS `norm_moles`, bit for bit (the
/// same allocation, the same phases in the same order, the same repair).
pub fn norm_moles_with(melt: &Glass, feldspathoids: bool) -> (Vec<(Phase, i64)>, Glass) {
    melt.check().unwrap_or_else(|e| panic!("invalid glass: {e}"));
    let el = |e: El| melt.el[e as usize] as f64;
    let fe3 = melt.fe3 as f64;
    // Mn and Ni stay out of the (Mg,Fe)O pool (module docs); Cr stays in: the
    // chromite of rule 3e is placed, then left in the remainder.
    let a = Amounts {
        si: el(El::Si),
        ti: el(El::Ti),
        al: el(El::Al) / 2.0,
        fe3: fe3 / 2.0,
        fe2: el(El::Fe) - fe3,
        mg: el(El::Mg),
        ca: el(El::Ca),
        na: el(El::Na) / 2.0,
        k: el(El::K) / 2.0,
        p: el(El::P) / 2.0,
        cr: el(El::Cr) / 2.0,
        s: el(El::S),
        cl: el(El::Cl),
    };
    // One H per apatite (OH): at most 1.5 H P2O5 units.
    let m = allocate(&a, 1.5 * el(El::H));
    let r = m.r_mg;
    let mut want: Vec<(Phase, f64)> = vec![
        (Phase::KFeldspar, 2.0 * m.or),
        (Phase::Albite, 2.0 * m.ab),
        (Phase::Anorthite, m.an),
        (Phase::Quartz, m.q),
        (Phase::Diopside, m.di * r),
        (Phase::Hedenbergite, m.di * (1.0 - r)),
        (Phase::Enstatite, m.hy * r / 2.0),
        (Phase::Ferrosilite, m.hy * (1.0 - r) / 2.0),
        (Phase::Forsterite, m.ol * r / 2.0),
        (Phase::Fayalite, m.ol * (1.0 - r) / 2.0),
        (Phase::Magnetite, m.mt),
        (Phase::Hematite, m.hm),
        (Phase::Ilmenite, m.il),
        (Phase::Apatite, 2.0 * m.ap / 3.0),
        (Phase::Halite, m.hl),
        (Phase::Pyrite, m.pr),
    ];
    if feldspathoids {
        want.push((Phase::Nepheline, 2.0 * m.ne));
        want.push((Phase::Leucite, 2.0 * m.lc));
    }
    let give_order: &[Phase] = if feldspathoids { &GIVE_BACK_FELD } else { &GIVE_BACK };
    let mut n: Vec<(Phase, i64)> = want.iter().map(|&(p, x)| (p, whole(x))).collect();

    let mut have = [0i128; RES];
    for i in 0..N_EL {
        have[i] = melt.el[i] as i128;
    }
    have[N_EL] = melt.fe3 as i128;
    have[N_EL + 1] = (melt.el[El::Fe as usize] - melt.fe3) as i128;
    let rem = loop {
        let mut rem = have;
        for &(p, k) in &n {
            let d = draws(p);
            for i in 0..RES {
                rem[i] -= k as i128 * d[i];
            }
        }
        let Some(i) = (0..RES).find(|&i| rem[i] < 0) else { break rem };
        let short = -rem[i];
        let give = give_order
            .iter()
            .find(|&&p| n.iter().any(|&(q, k)| q == p && k > 0) && draws(p)[i] > 0)
            .expect("an element short of zero is held by some phase taken");
        let per = draws(*give)[i];
        let entry = n.iter_mut().find(|e| e.0 == *give).expect("the phase is in the list");
        let back = ((short + per - 1) / per).min(entry.1 as i128) as i64;
        entry.1 -= back;
    };
    let mut remainder = Glass::default();
    for i in 0..N_EL {
        remainder.el[i] = rem[i] as i64;
    }
    remainder.fe3 = rem[N_EL] as i64;
    n.retain(|e| e.1 > 0);
    (n, remainder)
}

/// A rock layer of the norm's phases from a melt's whole moles, with the
/// unplaced part kept as glass (`norm_moles` says what goes where): the
/// layer's element totals equal the melt's, so `Book::same` against a layer
/// holding the melt as glass is `Ok`. `origin` is `Intruded` for melt frozen
/// in the crust, `Erupted` for lava cooled at the surface (the caller knows
/// which). Porosity and grain size are `Layer::new`'s placeholders; the
/// caller sets them with `with_texture`.
pub fn norm_layer(melt: &Glass, origin: Origin, age_ka: u32) -> Layer {
    norm_layer_with(melt, origin, age_ka, false)
}

/// `norm_layer` with the feldspathoids placed as phases (`norm_moles_with`): nepheline and leucite in the layer, not in its glass. False is
/// `norm_layer`, bit for bit.
pub fn norm_layer_with(melt: &Glass, origin: Origin, age_ka: u32, feldspathoids: bool) -> Layer {
    let (phases, remainder) = norm_moles_with(melt, feldspathoids);
    let mut l = Layer::new(origin, age_ka);
    for (p, k) in phases {
        l.add(p, k).expect("whole moles taken from the glass are in range");
    }
    l.add_glass(&remainder).expect("the remainder passed norm_moles's own checks");
    l
}

#[cfg(test)]
#[path = "../../../tests/world/chem/norm__tests.rs"]
mod tests;
